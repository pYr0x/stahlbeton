//! Der Querschnitt: Beton, Stäbe, Gleichgewicht und Grenzdehnungen.
//!
//! Intern liegt der Ursprung im Schwerpunkt der Betonfasern.

use crate::core::fiber::{Fibers, Plane, Resultants, Vec3, View};
use crate::core::law::Law;

/// Warum es keine Dehnungsebene gibt.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum NoPlane {
    /// Selbst bei 100 % Dehnung fehlt noch Tragfähigkeit.
    Unbounded,
    /// Das Verfahren wurde nicht fertig, keine Aussage.
    Stalled,
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct Bar {
    pub(crate) y: f64,
    pub(crate) z: f64,
    /// Index in [`Section::steels`].
    pub(crate) law: usize,
}

#[derive(Debug)]
pub(crate) struct Section {
    pub(crate) fibers: Fibers,
    pub(crate) concrete: Law,
    pub(crate) hull: Vec<[f64; 2]>,
    pub(crate) eps_c2: f64,
    pub(crate) eps_cu2: f64,
    pub(crate) bars: Vec<Bar>,
    pub(crate) steels: Vec<Law>,
    /// Anteil des vom Stahl verdrängten Betons, der abgezogen wird.
    pub(crate) displaced: f64,
    /// Bezugslänge: halbe Diagonale des umschriebenen Rechtecks.
    pub(crate) size: f64,
}

/// Spannung eines Stabes und seine Wirkung nach Abzug des verdrängten Betons.
#[derive(Debug, Clone, Copy)]
pub(crate) struct BarStress {
    pub(crate) steel: f64,
    pub(crate) steel_tangent: f64,
    pub(crate) net: f64,
    pub(crate) net_tangent: f64,
}

impl Section {
    #[inline]
    pub(crate) fn bar_stress(&self, bar: &Bar, eps: f64) -> BarStress {
        let (steel, steel_tangent) = self.steels[bar.law].eval(eps);
        let (concrete, concrete_tangent) = self.concrete.eval(eps);
        BarStress {
            steel,
            steel_tangent,
            net: steel - self.displaced * concrete,
            net_tangent: steel_tangent - self.displaced * concrete_tangent,
        }
    }

    /// Kleinster und größter Wert von z·cos θ + y·sin θ über den Umriss.
    pub(crate) fn extent(&self, sin: f64, cos: f64) -> (f64, f64) {
        self.hull.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &[y, z]| {
            let s = z * cos + y * sin;
            (lo.min(s), hi.max(s))
        })
    }

    /// Druckkraft des Betons unter gleichmäßiger Stauchung.
    pub(crate) fn crushing_force(&self) -> f64 {
        self.fibers.area.iter().sum::<f64>() * self.concrete.eval(-self.eps_cu2).0.abs()
    }

    /// Größe der Last als Kraft, Momente über die Bezugslänge umgerechnet.
    pub(crate) fn load_scale(&self, load: &Vec3) -> f64 {
        load[0].abs().max(load[1].abs().max(load[2].abs()) / self.size)
    }

    /// Innere Schnittgrößen als Summe über alle Fasern und Stäbe.
    pub(crate) fn resultants(&self, plane: &Plane, areas: &[f64]) -> Resultants {
        let mut r = self.fibers.integrate(&self.concrete, plane);
        for (bar, &area) in self.bars.iter().zip(areas) {
            let stress = self.bar_stress(bar, plane.strain(bar.y, bar.z));
            r.add(stress.net * area, stress.net_tangent * area, [1.0, bar.z, -bar.y]);
        }
        r
    }

    /// Hält die Ebene alle Grenzdehnungen ein? Stäbe ohne Fläche zählen nicht.
    pub(crate) fn admissible(&self, plane: &Plane, areas: &[f64]) -> bool {
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for &[y, z] in &self.hull {
            let eps = plane.strain(y, z);
            lo = lo.min(eps);
            hi = hi.max(eps);
        }
        // Voll überdrückt: Drehpunkt bei (1 − εc2/εcu2)·h, siehe `Limits`.
        let ratio = self.eps_c2 / self.eps_cu2;
        let tol = 1e-9;
        lo >= -self.eps_cu2 - tol
            && ratio * lo + (1.0 - ratio) * hi >= -self.eps_c2 - tol
            && self.bars.iter().zip(areas).all(|(bar, &area)| {
                area == 0.0 || plane.strain(bar.y, bar.z) <= self.steels[bar.law].eps_max + tol
            })
    }

    /// Kann der Beton die Last ohne Bewehrung tragen? Notwendige Bedingung: Druck,
    /// und die Resultierende liegt im Umriss.
    pub(crate) fn thrust_inside(&self, load: &Vec3) -> bool {
        if load[0] >= 0.0 {
            return false;
        }
        let (y, z) = (-load[2] / load[0], load[1] / load[0]);
        let n = self.hull.len();
        let turns = (0..n).map(|i| {
            let ([y0, z0], [y1, z1]) = (self.hull[i], self.hull[(i + 1) % n]);
            (y1 - y0) * (z - z0) - (z1 - z0) * (y - y0)
        });
        let (lo, hi) = turns.fold((0.0f64, 0.0f64), |(lo, hi), t| (lo.min(t), hi.max(t)));
        lo == 0.0 || hi == 0.0
    }

    /// Dehnungsebene, die bei gegebener Bewehrung mit der Last im Gleichgewicht steht.
    ///
    /// Gesucht ist das Minimum der Formänderungsenergie. Sie ist konvex, weil alle
    /// Spannungen mit der Dehnung wachsen oder gleich bleiben. Ein Newton-Verfahren
    /// mit Liniensuche findet es ab jedem Startwert.
    ///
    /// Mit `axis` wird nur in dieser Symmetrierichtung gesucht.
    pub(crate) fn equilibrium(&self, areas: &[f64], load: &Vec3, axis: Option<&View>) -> Result<Plane, NoPlane> {
        const MAX_STEPS: usize = 80;
        const MAX_STRAIN: f64 = 1.0;
        // Gerechnet wird mit (ε0, κ·size, κ·size), dann sind alle Größen vergleichbar.
        let scale = [1.0, 1.0 / self.size, 1.0 / self.size];
        let turn = |v: Vec3| axis.map_or(v, |view| view.to_global(v));
        let mut target = turn(*load);
        if axis.is_some() {
            target[2] = 0.0; // quer zur Symmetrieachse
        }
        let tol = 1e-10 * self.load_scale(load);
        let eval = |p: &Vec3| {
            let p: Vec3 = std::array::from_fn(|i| p[i] * scale[i]);
            let mut r = match axis {
                Some(view) => view.integrate(&self.concrete, p[0], p[1]),
                None => {
                    let plane = Plane { eps0: p[0], kappa_y: p[1], kappa_z: p[2] };
                    self.fibers.integrate(&self.concrete, &plane)
                }
            };
            for (bar, &area) in self.bars.iter().zip(areas).filter(|(_, a)| **a > 0.0) {
                let d = turn([1.0, bar.z, -bar.y]);
                let stress = self.bar_stress(bar, p[0] + p[1] * d[1] + p[2] * d[2]);
                r.add(stress.net * area, stress.net_tangent * area, d);
            }
            for i in 0..3 {
                r.f[i] = (target[i] - r.f[i]) * scale[i];
                for j in 0..3 {
                    r.k[i][j] *= scale[i] * scale[j];
                }
            }
            if axis.is_some() {
                r.f[2] = 0.0;
                (r.k[0][2], r.k[1][2], r.k[2][0], r.k[2][1]) = (0.0, 0.0, 0.0, 0.0);
            }
            (r.f, r.k)
        };
        let along = |g: &Vec3, d: &Vec3| g[0] * d[0] + g[1] * d[1] + g[2] * d[2];

        let mut p = [0.0; 3];
        let (mut gap, mut stiffness) = eval(&p);
        for _ in 0..MAX_STEPS {
            if gap.iter().all(|v| v.abs() <= tol) {
                let [eps0, kappa_y, kappa_z] = turn(std::array::from_fn(|i| p[i] * scale[i]));
                return Ok(Plane { eps0, kappa_y, kappa_z });
            }
            let d = solve_spd(stiffness, gap);
            // Größter Schritt, der im betrachteten Dehnungsbereich bleibt.
            let reach = (0..3).map(|i| (MAX_STRAIN - p[i] * d[i].signum()) / d[i].abs());
            let reach = reach.fold(f64::INFINITY, f64::min);
            // Die Richtungsableitung der Energie wächst monoton. Gesucht ist grob ihre
            // Nullstelle; `start` und `slope` tragen das umgekehrte Vorzeichen.
            let start = along(&gap, &d);
            let (mut lo, mut hi) = ((0.0, start), None);
            let mut alpha = reach.min(1.0);
            let from = p;
            for _ in 0..40 {
                p = std::array::from_fn(|i| from[i] + alpha * d[i]);
                (gap, stiffness) = eval(&p);
                let slope = along(&gap, &d);
                if slope.abs() <= 0.5 * start {
                    break;
                }
                if slope > 0.0 {
                    if alpha >= reach {
                        return Err(NoPlane::Unbounded);
                    }
                    lo = (alpha, slope);
                } else {
                    hi = Some((alpha, slope));
                }
                alpha = match hi {
                    // Sekante, von den Enden ferngehalten.
                    Some(hi) => lo.0 + (hi.0 - lo.0) * (lo.1 / (lo.1 - hi.1)).clamp(0.1, 0.9),
                    None => reach.min(4.0 * alpha),
                };
            }
        }
        Err(NoPlane::Stalled)
    }

    /// Lage der Nulllinie für eine Dehnungsebene, senkrecht zu ihr gemessen.
    pub(crate) fn bending(&self, plane: &Plane, areas: &[f64]) -> Option<Bending> {
        let kappa = plane.kappa_y.hypot(plane.kappa_z);
        if kappa * self.size < 1e-9 {
            return None; // gleichmäßige Dehnung
        }
        let (cos, sin) = (plane.kappa_y / kappa, -plane.kappa_z / kappa);
        let (edge, _) = self.extent(sin, cos);
        let (mut force, mut moment, mut d_max) = (0.0, 0.0, 0.0f64);
        for (bar, &area) in self.bars.iter().zip(areas) {
            let depth = bar.z * cos + bar.y * sin - edge;
            let stress = self.bar_stress(bar, plane.strain(bar.y, bar.z));
            if stress.steel > 0.0 {
                d_max = d_max.max(depth);
                force += area * stress.steel;
                moment += area * stress.steel * depth;
            }
        }
        let x = -(plane.eps0 + kappa * edge) / kappa;
        let d = if force > 0.0 { moment / force } else { d_max };
        Some(Bending { cos, sin, edge, x, d, tension: force })
    }

    /// Zieht vom Stahl die Zugkräfte ab; der Rest der Last ist Druck in Beton und Stahl.
    pub(crate) fn couple(&self, plane: &Plane, areas: &[f64], load: &Vec3) -> Couple {
        let (mut tension, mut at) = (0.0, [0.0; 2]);
        for (bar, &area) in self.bars.iter().zip(areas) {
            let force = area * self.bar_stress(bar, plane.strain(bar.y, bar.z)).steel.max(0.0);
            tension += force;
            at[0] += force * bar.y;
            at[1] += force * bar.z;
        }
        let compression = tension - load[0];
        Couple {
            tension,
            compression,
            tension_at: at.map(|moment| moment / tension),
            compression_at: [(at[0] + load[2]) / compression, (at[1] - load[1]) / compression],
        }
    }
}

/// Druckzone und Nutzhöhe. `d` reicht bis zur Resultierenden der Zugkräfte in der
/// Bewehrung, ohne Zugkraft bis zum äußersten gezogenen Stab; 0, wenn keiner gezogen ist.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Bending {
    pub(crate) cos: f64,
    pub(crate) sin: f64,
    /// s des gedrückten Randes.
    pub(crate) edge: f64,
    pub(crate) x: f64,
    pub(crate) d: f64,
    pub(crate) tension: f64,
}

/// Zug- und Druckresultierende, Lage `[y, z]` vom Ursprung aus. Ohne Kraft ist sie `NaN`.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub(crate) struct Couple {
    pub(crate) tension: f64,
    pub(crate) compression: f64,
    pub(crate) tension_at: [f64; 2],
    pub(crate) compression_at: [f64; 2],
}

impl Couple {
    /// Ohne Druckzone bleibt nur Rundung übrig, dann gibt es keinen Hebelarm.
    pub(crate) fn has_compression(&self) -> bool {
        self.compression > 1e-4 * self.tension
    }
}

/// Löst K·x = g für positiv semidefinites K; eine kleine Dämpfung hält es regulär.
fn solve_spd(mut k: [[f64; 3]; 3], g: Vec3) -> Vec3 {
    let damping = 1e-10 * (k[0][0] + k[1][1] + k[2][2]) + f64::MIN_POSITIVE;
    let mut x = g;
    for i in 0..3 {
        k[i][i] += damping;
        for j in 0..=i {
            let mut sum = k[i][j];
            for m in 0..j {
                sum -= k[i][m] * k[j][m];
            }
            k[i][j] = if i == j { sum.max(0.5 * damping).sqrt() } else { sum / k[j][j] };
        }
        for m in 0..i {
            x[i] -= k[i][m] * x[m];
        }
        x[i] /= k[i][i];
    }
    for i in (0..3).rev() {
        for m in i + 1..3 {
            x[i] -= k[m][i] * x[m];
        }
        x[i] /= k[i][i];
    }
    x
}

/// Die Dehnungszustände an der Grenze der Tragfähigkeit für eine Richtung θ.
///
/// Alle Zustände einer Richtung liegen auf einer Kurve mit dem Parameter t, von
/// gleichmäßigem Zug (t = 0) bis gleichmäßigem Druck (t = 4):
///
/// ```text
/// 0..1  Stahl an der Grenzdehnung, gedrückter Rand noch gezogen
/// 1..2  Stahl an der Grenzdehnung, Rand gedrückt bis εcu2
/// 2..3  Rand an εcu2, Druckzonenhöhe wächst bis zur Querschnittshöhe
/// 3..4  voll überdrückt, Drehpunkt im Abstand (1 − εc2/εcu2)·h vom Rand
/// ```
///
/// Mit x/d-Grenze endet die Kurve früher.
#[derive(Debug, Clone)]
pub(crate) struct Limits {
    /// s des gedrückten Randes.
    pub(crate) edge: f64,
    height: f64,
    eps_c2: f64,
    eps_cu2: f64,
    /// Tiefe ab dem gedrückten Rand und Grenzdehnung je mitwirkendem Stab.
    bars: Vec<(f64, f64)>,
    /// Druckzonenhöhe, ab der nicht mehr der Stahl maßgebend ist.
    x_steel: f64,
    x_end: f64,
    /// Randstauchung am Ende von Abschnitt 1..2.
    crush: f64,
    pub(crate) end: f64,
}

/// ε = eps + kappa·(s − Rand) und die Ableitung nach t.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Profile {
    pub(crate) eps: f64,
    pub(crate) kappa: f64,
    pub(crate) d_eps: f64,
    pub(crate) d_kappa: f64,
}

impl Profile {
    /// Druckzonenhöhe, 0 ohne Druckzone.
    pub(crate) fn x(&self) -> f64 {
        if self.eps < 0.0 && self.kappa > 0.0 { -self.eps / self.kappa } else { 0.0 }
    }
}

impl Limits {
    pub(crate) fn new(section: &Section, theta: f64, active: &[bool], xi_lim: f64) -> Self {
        let (sin, cos) = theta.sin_cos();
        let (edge, far) = section.extent(sin, cos);
        let height = far - edge;
        let bars: Vec<_> = section
            .bars
            .iter()
            .zip(active)
            .filter(|(_, active)| **active)
            .map(|(bar, _)| {
                let depth = bar.z * cos + bar.y * sin - edge;
                (depth.max(1e-6 * height), section.steels[bar.law].eps_max)
            })
            .collect();
        let eps_cu2 = section.eps_cu2;
        let x_steel = bars
            .iter()
            .map(|&(depth, eps_max)| eps_cu2 * depth / (eps_max + eps_cu2))
            .fold(1e-6 * height, f64::max);
        // d_max: äußerster Stab, der Fläche hat oder bekommen darf.
        let d_max = bars.iter().fold(0.0, |d: f64, b| d.max(b.0));
        let x_lim = if xi_lim.is_finite() { xi_lim * d_max } else { f64::INFINITY };
        let crush = bars
            .iter()
            .filter(|&&(depth, _)| depth > x_lim)
            .map(|&(depth, eps_max)| x_lim * eps_max / (depth - x_lim))
            .fold(eps_cu2, f64::min);
        let end = if crush < eps_cu2 {
            2.0
        } else if x_lim < height {
            3.0
        } else {
            4.0
        };
        Self {
            edge,
            height,
            eps_c2: section.eps_c2,
            eps_cu2,
            bars,
            x_steel: x_steel.min(height),
            x_end: x_lim.clamp(x_steel.min(height), height),
            crush,
            end,
        }
    }

    /// Ohne Stäbe gibt es keine Zugseite.
    pub(crate) fn start(&self) -> f64 {
        if self.bars.is_empty() { 2.0 } else { 0.0 }
    }

    /// Größte Krümmung bei gegebener Randdehnung und ihre Ableitung nach dieser.
    fn steel_curvature(&self, eps: f64) -> (f64, f64) {
        let curvature = |&(depth, eps_max): &(f64, f64)| ((eps_max - eps) / depth, -1.0 / depth);
        self.bars.iter().map(curvature).fold((f64::INFINITY, 0.0), |a, b| if b.0 < a.0 { b } else { a })
    }

    /// Stelle der Kurve, an der die Dehnung in dieser Tiefe null ist.
    pub(crate) fn zero_strain(&self, depth: f64) -> Option<f64> {
        if depth <= 0.0 {
            return None;
        }
        if depth < self.x_steel {
            // Stahl maßgebend: Randdehnung, bei der κ·Tiefe sie gerade ausgleicht.
            let edge = |&(d, eps_max): &(f64, f64)| -eps_max * depth / (d - depth);
            let eps = self.bars.iter().filter(|b| b.0 > depth).map(edge).fold(f64::NEG_INFINITY, f64::max);
            return (eps >= -self.crush).then(|| 1.0 - eps / self.crush);
        }
        let t = 2.0 + (depth - self.x_steel) / (self.x_end - self.x_steel);
        (self.end >= 3.0 && t <= 3.0).then_some(t)
    }

    pub(crate) fn profile(&self, t: f64) -> Profile {
        let part = t.clamp(self.start(), self.end);
        let ratio = self.eps_c2 / self.eps_cu2;
        if part < 2.0 || self.end == 2.0 {
            let (eps, d_eps) = if part < 1.0 {
                let first = self.bars.iter().fold(f64::INFINITY, |m, b| m.min(b.1));
                (first * (1.0 - part), -first)
            } else {
                (-self.crush * (part - 1.0), -self.crush)
            };
            let (kappa, rate) = self.steel_curvature(eps);
            Profile { eps, kappa: kappa.max(0.0), d_eps, d_kappa: rate * d_eps }
        } else if part < 3.0 || self.end == 3.0 {
            let dx = self.x_end - self.x_steel;
            let x = self.x_steel + dx * (part - 2.0);
            let kappa = self.eps_cu2 / x;
            Profile { eps: -self.eps_cu2, kappa, d_eps: 0.0, d_kappa: -kappa * dx / x }
        } else {
            // Bei x = h ist κ·h = εcu2; danach nimmt die Krümmung linear ab.
            let d_kappa = -self.eps_cu2 / self.height;
            let kappa = -d_kappa * (4.0 - part);
            let lever = (1.0 - ratio) * self.height;
            Profile { eps: -self.eps_c2 - lever * kappa, kappa, d_eps: -lever * d_kappa, d_kappa }
        }
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::core::fiber::tests::grid;
    use crate::core::law::Segment;

    fn seg(eps_break: f64, c: [f64; 4]) -> Segment {
        Segment { eps_break, c }
    }

    pub(crate) fn concrete(fcd: f64) -> Law {
        let e = 0.002;
        Law::new(
            vec![
                seg(-e, [-fcd, 0.0, 0.0, 0.0]),
                seg(0.0, [0.0, 2.0 * fcd / e, fcd / (e * e), 0.0]),
                seg(f64::INFINITY, [0.0; 4]),
            ],
            -0.0035,
            f64::INFINITY,
        )
        .unwrap()
    }

    pub(crate) fn steel(fyd: f64) -> Law {
        let e = fyd / 2e5;
        Law::new(
            vec![
                seg(-e, [-fyd, 0.0, 0.0, 0.0]),
                seg(e, [0.0, 2e5, 0.0, 0.0]),
                seg(f64::INFINITY, [fyd, 0.0, 0.0, 0.0]),
            ],
            -0.025,
            0.025,
        )
        .unwrap()
    }

    /// Rechteck 300/500 mit Stäben in den Ecken, 50 mm vom Rand.
    pub(crate) fn rectangle() -> Section {
        let bar = |y, z| Bar { y, z, law: 0 };
        Section {
            fibers: grid(300.0, 500.0, 30, 100),
            concrete: concrete(17.0),
            hull: vec![[-150.0, -250.0], [150.0, -250.0], [150.0, 250.0], [-150.0, 250.0]],
            eps_c2: 0.002,
            eps_cu2: 0.0035,
            bars: vec![bar(-100.0, 200.0), bar(100.0, 200.0), bar(-100.0, -200.0), bar(100.0, -200.0)],
            steels: vec![steel(435.0)],
            displaced: 1.0,
            size: 0.5 * 500f64.hypot(300.0),
        }
    }

    #[test]
    fn grenzzustaende_schoepfen_genau_eine_grenze_aus() {
        let section = rectangle();
        for theta in [0.0, 0.7, 2.0, 4.0] {
            let limits = Limits::new(&section, theta, &[true; 4], f64::INFINITY);
            assert_eq!((limits.start(), limits.end), (0.0, 4.0));
            let plane = |t: f64, stretch: f64| {
                let p = limits.profile(t);
                let (sin, cos) = theta.sin_cos();
                Plane {
                    eps0: stretch * (p.eps - p.kappa * limits.edge),
                    kappa_y: stretch * p.kappa * cos,
                    kappa_z: -stretch * p.kappa * sin,
                }
            };
            for i in 0..=80 {
                let t = f64::from(i) / 20.0;
                assert!(section.admissible(&plane(t, 1.0), &[1.0; 4]), "θ = {theta}, t = {t}");
                assert!(!section.admissible(&plane(t, 1.001), &[1.0; 4]), "θ = {theta}, t = {t}");
            }
        }
    }

    #[test]
    fn ableitung_der_grenzzustaende_stimmt() {
        let section = rectangle();
        for xi_lim in [f64::INFINITY, 0.45, 0.1] {
            let limits = Limits::new(&section, 0.3, &[true; 4], xi_lim);
            for i in 0..40 {
                let (t, h) = (limits.end * (f64::from(i) + 0.43) / 40.0, 1e-6);
                let (a, p, b) = (limits.profile(t - h), limits.profile(t), limits.profile(t + h));
                assert!((p.d_eps - (b.eps - a.eps) / (2.0 * h)).abs() < 1e-8, "t = {t}");
                assert!((p.d_kappa - (b.kappa - a.kappa) / (2.0 * h)).abs() < 1e-9, "t = {t}");
                assert!(p.x() <= xi_lim * 500.0);
            }
        }
    }

    /// x/d-Grenze: Der letzte Zustand hat genau x = ξ·d des äußersten Stabes.
    #[test]
    fn kurve_endet_an_der_xd_grenze() {
        let section = rectangle();
        for xi_lim in [0.45, 0.25, 0.1, 0.05] {
            let limits = Limits::new(&section, 0.0, &[true; 4], xi_lim);
            let x = limits.profile(limits.end).x();
            assert!((x - xi_lim * 450.0).abs() < 1e-9, "ξ = {xi_lim}: x = {x}");
        }
    }

    #[test]
    fn nulldurchgang_der_dehnung_wird_getroffen() {
        let section = rectangle();
        for (theta, xi_lim) in [(0.0, f64::INFINITY), (0.4, f64::INFINITY), (0.4, 0.45), (2.0, 0.1)] {
            let limits = Limits::new(&section, theta, &[true; 4], xi_lim);
            let strain = |t: f64, depth: f64| {
                let p = limits.profile(t);
                p.eps + p.kappa * depth
            };
            for depth in [20.0, 50.0, 120.0, 200.0, 380.0] {
                match limits.zero_strain(depth) {
                    Some(t) => assert!(strain(t, depth).abs() < 1e-12, "Tiefe {depth}: t = {t}"),
                    None => assert!(strain(limits.end, depth) > 0.0, "Tiefe {depth}"),
                }
            }
        }
    }

    /// Aus einer vorgegebenen Ebene folgen Schnittgrößen, daraus wieder die Ebene.
    #[test]
    fn gleichgewicht_findet_die_ebene_zurueck() {
        let section = rectangle();
        let areas = [600.0, 600.0, 300.0, 300.0];
        for (e, ky, kz) in [
            (1e-3, 1.2e-5, 0.0),
            (-1e-3, 0.4e-5, 0.3e-5),
            (-1.9e-3, 0.0, 0.0),
            (5e-3, 4e-5, -2e-5),
            (2e-3, 0.0, 0.0),
        ] {
            let plane = Plane { eps0: e, kappa_y: ky, kappa_z: kz };
            let load = section.resultants(&plane, &areas).f;
            let found = section.equilibrium(&areas, &load, None).expect("Gleichgewicht");
            let back = section.resultants(&found, &areas).f;
            for i in 0..3 {
                let tol = 1e-8 * section.load_scale(&load) * if i == 0 { 1.0 } else { section.size };
                assert!((back[i] - load[i]).abs() <= tol, "{back:?} statt {load:?}");
            }
        }
    }

    #[test]
    fn ohne_gleichgewicht_kein_ergebnis() {
        let section = rectangle();
        // Beton allein: Zug, und Druck mit Resultierender außerhalb des Umrisses.
        for load in [[1e5, 0.0, 0.0], [-1e5, 3e7, 0.0], [-3e6, 0.0, 0.0]] {
            assert_eq!(section.equilibrium(&[0.0; 4], &load, None), Err(NoPlane::Unbounded));
        }
        assert!(!section.thrust_inside(&[-1e5, 3e7, 0.0]));
        assert!(!section.thrust_inside(&[1e5, 0.0, 0.0]));
        assert!(section.thrust_inside(&[-1e5, 1e7, -5e6]));
    }
}
