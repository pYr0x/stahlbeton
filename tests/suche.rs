//! Die Bewehrungssuche gegen ein Raster über alle Dehnungsebenen.
//!
//! Das Raster nutzt nichts aus dem Kern: Es bildet die Grenzdehnungen selbst, summiert
//! alle Fasern und löst das innere Problem durch Abzählen der Ecklösungen. Es kann die
//! kleinste Bewehrung nur überschätzen. Findet es weniger als der Kern, ist der Kern
//! in einem Nebenminimum hängen geblieben.

mod common;

use common::{Case, INF, Random};
use stahlbeton::{Station, Status};

struct Grid {
    planes: Vec<State>,
    bars: Vec<(f64, f64)>,
    xi_lim: f64,
}

/// Betonkräfte und Beiträge der Stäbe je mm² für eine Dehnungsebene.
struct State {
    concrete: [f64; 3],
    bars: Vec<[f64; 4]>,
    depth_ok: bool,
}

fn concrete_stress(case: &Case, eps: f64) -> f64 {
    let (e2, fcd) = (case.eps[0], -case.laws[1][0]);
    if eps >= 0.0 {
        0.0
    } else if eps <= -e2 {
        -fcd
    } else {
        -fcd * (1.0 - (1.0 + eps / e2).powi(2))
    }
}

fn steel_stress(case: &Case, eps: f64) -> f64 {
    let c = |segment: usize| &case.laws[1][16 + 4 * segment..][..4];
    let yield_strain = case.laws[0][5];
    if eps < -yield_strain {
        c(0)[0]
    } else if eps <= yield_strain {
        c(1)[1] * eps
    } else {
        c(2)[0] + c(2)[1] * eps
    }
}

impl Grid {
    fn new(case: &Case, angles: usize, depths: usize, stretches: &[f64]) -> Self {
        let (y0, z0) = (case.ref_point[0], case.ref_point[1]);
        let bars: Vec<_> = case.bars_y.iter().zip(&case.bars_z).map(|(y, z)| (y - y0, z - z0)).collect();
        let hull: Vec<_> = case.outline.chunks(2).map(|p| (p[0] - y0, p[1] - z0)).collect();
        let [e2, ecu, eud] = case.eps;
        let mut planes = Vec::new();
        for i in 0..angles {
            let (sin, cos) = (std::f64::consts::TAU * i as f64 / angles as f64).sin_cos();
            let s = |p: &(f64, f64)| p.1 * cos + p.0 * sin;
            let top = hull.iter().map(s).fold(INF, f64::min);
            let h = hull.iter().map(s).fold(-INF, f64::max) - top;
            let depth: Vec<f64> = bars.iter().map(|p| s(p) - top).collect();
            let d_max = depth.iter().fold(0.0, |a: f64, b| a.max(*b));
            for j in 0..depths {
                // Nulllinie von weit über bis weit unter dem Querschnitt.
                let u = 2.0 * (j as f64 + 0.5) / depths as f64 - 1.0;
                let x = h * (0.5 + 0.55 * u / (1.0 - u.abs().powi(3)));
                let mut kappa = depth.iter().filter(|d| **d > x).map(|d| eud / (d - x)).fold(INF, f64::min);
                if x > 0.0 {
                    kappa = kappa.min(ecu / x);
                }
                let pivot = (1.0 - e2 / ecu) * h;
                if x > pivot {
                    kappa = kappa.min(e2 / (x - pivot));
                }
                for stretch in stretches {
                    let strain = |depth: f64| stretch * kappa * (depth - x);
                    let mut concrete = [0.0; 3];
                    for ((y, z), a) in case.fibers[0].iter().zip(&case.fibers[1]).zip(&case.fibers[2]) {
                        let (y, z) = (y - y0, z - z0);
                        let force = a * concrete_stress(case, strain(z * cos + y * sin - top));
                        concrete = [concrete[0] + force, concrete[1] + force * z, concrete[2] - force * y];
                    }
                    let bars = bars.iter().zip(&depth).map(|(&(y, z), &d)| {
                        let eps = strain(d);
                        let steel = steel_stress(case, eps);
                        let net = steel - case.displaced_concrete.unwrap_or(1.0) * concrete_stress(case, eps);
                        [net, net * z, -net * y, steel.max(0.0) * (case.xi_lim * d - x)]
                    });
                    let depth_ok = x <= case.xi_lim * d_max;
                    planes.push(State { concrete, bars: bars.collect(), depth_ok });
                }
            }
        }
        Self { planes, bars, xi_lim: case.xi_lim }
    }

    /// Kleinste Fläche über alle Ebenen, je Stab frei wählbar.
    fn minimum(&self, load: [f64; 3]) -> f64 {
        let limited = self.xi_lim.is_finite();
        let rows = if limited { 4 } else { 3 };
        let mut best = INF;
        for state in self.planes.iter().filter(|s| s.depth_ok) {
            let mut columns: Vec<([f64; 4], f64)> = state.bars.iter().map(|c| (*c, 1.0)).collect();
            if limited {
                columns.push(([0.0, 0.0, 0.0, -1e3], 0.0));
            }
            let b = [load[0] - state.concrete[0], load[1] - state.concrete[1], load[2] - state.concrete[2], 0.0];
            for mask in 0u32..1 << columns.len() {
                if mask.count_ones() as usize != rows {
                    continue;
                }
                let chosen: Vec<_> = (0..columns.len()).filter(|i| mask >> i & 1 == 1).map(|i| columns[i]).collect();
                if let Some(x) = solve(&chosen, &b[..rows])
                    && x.iter().all(|v| *v >= 0.0)
                {
                    best = best.min(x.iter().zip(&chosen).map(|(x, c)| x * c.1).sum());
                }
            }
        }
        best
    }
}

/// Gauß mit Zeilentausch.
fn solve(columns: &[([f64; 4], f64)], b: &[f64]) -> Option<Vec<f64>> {
    let n = b.len();
    let scale = [1.0, 1e-2, 1e-2, 1e-2];
    let mut m: Vec<Vec<f64>> = (0..n)
        .map(|i| columns.iter().map(|c| c.0[i] * scale[i]).chain([b[i] * scale[i]]).collect())
        .collect();
    for k in 0..n {
        let pivot = (k..n).max_by(|&i, &j| m[i][k].abs().total_cmp(&m[j][k].abs()))?;
        m.swap(k, pivot);
        if m[k][k].abs() < 1e-6 {
            return None;
        }
        for i in 0..n {
            if i != k {
                let f = m[i][k] / m[k][k];
                for j in k..=n {
                    m[i][j] -= f * m[k][j];
                }
            }
        }
    }
    Some((0..n).map(|i| m[i][n] / m[i][i]).collect())
}

/// Vergleicht `count` Zufallslasten. Das Raster darf nirgends weniger finden.
fn compare(case: &Case, seed: u64, count: usize, scale: [f64; 3], grid: (usize, usize, &[f64])) {
    let mut random = Random(seed);
    let (y0, z0) = (case.ref_point[0], case.ref_point[1]);
    let mut case = case.clone().without_loads();
    for _ in 0..count {
        let n = random.next(-1.0, 0.25) * scale[0];
        let (my, mz) = (random.next(-1.0, 1.0) * scale[1], random.next(-1.0, 1.0) * scale[2]);
        case = case.load(n, my, mz);
    }
    let grid = Grid::new(&case, grid.0, grid.1, grid.2);
    let stations: Vec<Station> = case.run();
    let (mut solved, mut widest) = (0, 0.0f64);
    for (i, station) in stations.iter().enumerate() {
        let load = [0, 1, 2].map(|k| case.forces[k][i]);
        let brute = grid.minimum(load);
        let text = format!("Last {i}: {load:?}, Raster {:.3} cm²", brute / 100.0);
        assert_ne!(station.status, Status::NotConverged, "{text}");
        if station.status != Status::Ok {
            assert_eq!(brute, INF, "{text}, Kern: {:?}", station.governing);
            continue;
        }
        let area: f64 = station.bars.iter().map(|b| b.area).sum();
        assert!(area <= brute * (1.0 + 1e-3) + 0.1, "{text}, Kern {:.3} cm²", area / 100.0);
        if area > 0.0 && brute.is_finite() {
            solved += 1;
            widest = widest.max(brute / area - 1.0);
        }
        // Das Ergebnis des Kerns erfüllt das Gleichgewicht mit den Linien dieses Tests.
        let mut inner = [0.0; 3];
        let mut add = |force: f64, y: f64, z: f64| {
            inner = [inner[0] + force, inner[1] + force * z, inner[2] - force * y];
        };
        let p = station.plane;
        for ((y, z), a) in case.fibers[0].iter().zip(&case.fibers[1]).zip(&case.fibers[2]) {
            let (y, z) = (y - y0, z - z0);
            add(a * concrete_stress(&case, p.strain(y, z)), y, z);
        }
        for (bar, &(y, z)) in station.bars.iter().zip(&grid.bars) {
            let eps = p.strain(y, z);
            let displaced = case.displaced_concrete.unwrap_or(1.0) * concrete_stress(&case, eps);
            add(bar.area * (steel_stress(&case, eps) - displaced), y, z);
        }
        let force = load[0].abs().max(load[1].abs().max(load[2].abs()) / 300.0);
        for k in 0..3 {
            let tol = 1e-5 * force * if k == 0 { 1.0 } else { 300.0 };
            assert!((inner[k] - load[k]).abs() <= tol, "{text}: innen {inner:?}");
        }
    }
    println!("{solved} von {count} mit Zulage, Raster höchstens {:.2} % darüber", 100.0 * widest);
    assert!(solved * 3 >= count, "zu wenige Fälle mit Bewehrung: {solved}");
}

const ANGLES: usize = 120;
const DEPTHS: usize = 100;

fn four_corners(name: &str, b: f64, h: f64, c: f64) -> Case {
    let (y, lo, hi) = (b / 2.0 - c, c, h - c);
    [(-y, hi), (y, hi), (-y, lo), (y, lo)].iter().fold(Case::new(name), |case, p| case.layer(&[*p]))
}

#[test]
fn stuetze_zweiachsig_vier_freie_staebe() {
    let case = four_corners("rechteck-300x500-c30", 300.0, 500.0, 50.0);
    compare(&case, 1, 60, [4000.0, 400.0, 250.0], (ANGLES, DEPTHS, &[1.0]));
    compare(&case.with_displaced(), 2, 60, [4000.0, 400.0, 250.0], (ANGLES, DEPTHS, &[1.0]));
}

#[test]
fn balken_zweiachsig_vier_freie_staebe() {
    let case = four_corners("rechteck-300x500-c30", 300.0, 500.0, 50.0).beam(0.45);
    compare(&case, 3, 60, [1200.0, 400.0, 200.0], (ANGLES, DEPTHS, &[1.0]));
}

/// Zustände unterhalb der Grenzdehnungen brauchen nie weniger Bewehrung.
#[test]
fn freie_kruemmung_bringt_nichts() {
    let case = four_corners("rechteck-300x500-c30", 300.0, 500.0, 50.0);
    compare(&case, 4, 40, [4000.0, 400.0, 250.0], (60, 60, &[1.0, 0.95, 0.8, 0.6]));
    compare(&case.beam(0.45), 5, 40, [1200.0, 400.0, 200.0], (60, 60, &[1.0, 0.95, 0.8, 0.6]));
}

#[test]
fn winkel_und_hohlkasten() {
    let corners = [(50.0, 550.0), (100.0, 550.0), (200.0, 50.0), (50.0, 50.0), (350.0, 100.0)];
    let angle = corners.iter().fold(Case::new("winkel-400x600x150-c30"), |case, p| case.layer(&[*p]));
    compare(&angle, 6, 50, [3000.0, 500.0, 300.0], (ANGLES, DEPTHS, &[1.0]));
    compare(&angle.beam(0.45), 7, 50, [800.0, 400.0, 250.0], (ANGLES, DEPTHS, &[1.0]));
    let hollow = four_corners("hohlkasten-600x800x120-c30", 600.0, 800.0, 60.0);
    compare(&hollow, 8, 50, [6000.0, 1800.0, 1300.0], (ANGLES, DEPTHS, &[1.0]));
}
