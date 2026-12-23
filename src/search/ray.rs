//! Eine Richtung der Nulllinie mit allen Grenzdehnungszuständen.

use crate::core::fiber::{Plane, Vec3, View, rotate};
use crate::core::line::sort_by_key;
use crate::section::{Limits, Section};

/// Stützstellen je Abschnitt der Grenzdehnungskurve.
const NODES: [usize; 4] = [3, 9, 10, 4];
/// Schrittweite für Ableitungen nach θ.
const DELTA: f64 = 1e-6;

/// Betonanteil und seine Ableitungen nach t und θ, globale Achsen.
#[derive(Debug, Clone, Copy, Default)]
pub(super) struct Concrete {
    pub(super) f: Vec3,
    pub(super) dt: Vec3,
    pub(super) dtheta: Vec3,
}

#[derive(Debug, Clone, Copy)]
pub(super) struct RayBar {
    /// Tiefe ab dem gedrückten Rand und ihre Ableitung nach θ.
    pub(super) depth: f64,
    pub(super) d_depth: f64,
}

/// Eine Richtung mit ihrer Grenzdehnungskurve.
#[derive(Debug)]
pub(super) struct Ray {
    pub(super) theta: f64,
    /// Kurve bei θ und bei θ ∓ `DELTA` für die Ableitung nach θ.
    pub(super) limits: [Limits; 3],
    pub(super) bars: Vec<RayBar>,
    pub(super) nodes: Vec<(f64, Concrete)>,
}

/// Rate der Dehnung ε = eps + kappa·Tiefe bei Drehung um θ.
#[derive(Debug, Clone, Copy)]
pub(super) struct Turning {
    pub(super) eps: f64,
    pub(super) kappa: f64,
    pub(super) x: f64,
}

impl Ray {
    /// Nur die Geometrie, ohne Stützstellen.
    pub(super) fn bare(section: &Section, theta: f64, active: &[bool], xi_lim: f64) -> Self {
        let limits = [0.0, -DELTA, DELTA]
            .map(|delta| Limits::new(section, theta + delta, active, xi_lim));
        let (sin, cos) = theta.sin_cos();
        let d_edge = (limits[2].edge - limits[1].edge) / (2.0 * DELTA);
        let bars = section
            .bars
            .iter()
            .map(|bar| RayBar {
                depth: bar.z * cos + bar.y * sin - limits[0].edge,
                d_depth: bar.y * cos - bar.z * sin - d_edge,
            })
            .collect();
        Self { theta, limits, bars, nodes: Vec::new() }
    }

    /// `view` muss auf θ oder θ ± π stehen.
    pub(super) fn new(section: &Section, view: &View, theta: f64, active: &[bool], xi_lim: f64) -> Self {
        let mut ray = Self::bare(section, theta, active, xi_lim);
        for (part, &count) in NODES.iter().enumerate() {
            let from = part as f64;
            if from < ray.limits[0].start() || from >= ray.limits[0].end {
                continue;
            }
            for i in 0..count {
                // Knapp neben den Abschnittsgrenzen: Dort hat die Kurve Knicke, und
                // jede Seite braucht ihre eigene Steigung.
                let mut u = i as f64 / (count - 1) as f64;
                if part == 1 {
                    // Hier entsteht die Druckzone. Kleine Lasten brauchen nur ihren
                    // Anfang, deshalb liegen die Stützstellen dort dicht.
                    u = u.powi(3);
                }
                let u = u.clamp(1e-12, 1.0 - 1e-12);
                ray.nodes.push((from + u, Concrete::default()));
            }
        }
        // Wo ein Stab die Dehnung null durchläuft, wechselt seine Kraft das Vorzeichen.
        // Der Bedarf wächst dort oft über alle Grenzen und trennt zwei Täler.
        for i in 0..ray.bars.len() {
            if let Some(t) = active[i].then(|| ray.limits[0].zero_strain(ray.bars[i].depth)).flatten() {
                ray.nodes.extend([-1e-6, 1e-6].map(|side| (t + side, Concrete::default())));
            }
        }
        let (start, end) = ray.range();
        ray.nodes.retain(|(t, _)| (start..=end).contains(t));
        sort_by_key(&mut ray.nodes, |node| node.0);
        ray.nodes.dedup_by(|b, a| b.0 - a.0 < 1e-9);
        for i in 0..ray.nodes.len() {
            ray.nodes[i].1 = ray.concrete(section, view, ray.nodes[i].0);
        }
        ray
    }

    pub(super) fn range(&self) -> (f64, f64) {
        (self.limits[0].start(), self.limits[0].end)
    }

    pub(super) fn turning(&self, t: f64) -> Turning {
        let [a, b] = [1, 2].map(|i| self.limits[i].profile(t));
        let rate = |a: f64, b: f64| (b - a) / (2.0 * DELTA);
        Turning { eps: rate(a.eps, b.eps), kappa: rate(a.kappa, b.kappa), x: rate(a.x(), b.x()) }
    }

    pub(super) fn concrete(&self, section: &Section, view: &View, t: f64) -> Concrete {
        let profile = self.limits[0].profile(t);
        let turning = self.turning(t);
        let edge = self.limits[0].edge;
        let d_edge = (self.limits[2].edge - self.limits[1].edge) / (2.0 * DELTA);
        // ε = a + b·s in Strahlrichtung; die Sicht kann entgegengesetzt stehen.
        let side = view.side(self.theta);
        let (a, b) = (profile.eps - profile.kappa * edge, profile.kappa);
        let r = view.integrate(&section.concrete, a, side * b);
        let along = |v: Vec3| {
            let v = [v[0], side * v[1], side * v[2]];
            view.to_global(r.k.map(|row| row[0] * v[0] + row[1] * v[1] + row[2] * v[2]))
        };
        Concrete {
            f: view.to_global(r.f),
            dt: along([profile.d_eps - profile.d_kappa * edge, profile.d_kappa, 0.0]),
            dtheta: along([
                turning.eps - turning.kappa * edge - profile.kappa * d_edge,
                turning.kappa,
                b,
            ]),
        }
    }

    /// Betonanteil an der Stelle t aus den Stützstellen.
    pub(super) fn estimate(&self, t: f64) -> Concrete {
        let after = self.nodes.partition_point(|node| node.0 <= t);
        self.interpolate(after.clamp(1, self.nodes.len() - 1) - 1, t)
    }

    /// Betonanteil aus den Stützstellen `i` und `i + 1`, kubisch über t.
    pub(super) fn interpolate(&self, i: usize, t: f64) -> Concrete {
        let ((t0, p), (t1, q)) = (self.nodes[i], self.nodes[i + 1]);
        let h = t1 - t0;
        let u = (t - t0) / h;
        let mix = |k: usize| {
            let (c, d) = (h * p.dt[k], h * q.dt[k]);
            let jump = q.f[k] - p.f[k];
            let (c2, c3) = (3.0 * jump - 2.0 * c - d, c + d - 2.0 * jump);
            let value = p.f[k] + u * (c + u * (c2 + u * c3));
            (value, (c + u * (2.0 * c2 + u * 3.0 * c3)) / h)
        };
        Concrete {
            f: std::array::from_fn(|k| mix(k).0),
            dt: std::array::from_fn(|k| mix(k).1),
            dtheta: std::array::from_fn(|k| p.dtheta[k] + u * (q.dtheta[k] - p.dtheta[k])),
        }
    }

    pub(super) fn plane(&self, t: f64) -> Plane {
        let p = self.limits[0].profile(t);
        let (sin, cos) = self.theta.sin_cos();
        let [eps0, kappa_y, kappa_z] =
            rotate(cos, sin, [p.eps - p.kappa * self.limits[0].edge, p.kappa, 0.0]);
        Plane { eps0, kappa_y, kappa_z }
    }
}
