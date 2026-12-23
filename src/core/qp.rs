//! Kleines quadratisches Programm mit höchstens vier Gleichungen:
//!
//! ```text
//! min  Σ (cost·x + ½·rho·x²) + ½·|s|²/SLACK     mit  Σ x·col + s = b,  0 ≤ x ≤ upper
//! ```
//!
//! Der Schlupf `s` macht das Problem immer lösbar: Ist die Gleichung erfüllbar,
//! bleibt er in der Größenordnung von `SLACK`, sonst misst er den Abstand.
//!
//! Gelöst wird das Dual. Es hat nur vier Unbekannte, egal wie viele Spalten es
//! gibt, ist streng konkav und stückweise quadratisch. Newton mit exakter
//! Liniensuche endet dort nach wenigen Schritten.

pub const ROWS: usize = 4;
pub type Row = [f64; ROWS];

/// Nachgiebigkeit des Schlupfs, bezogen auf Lasten und Kosten der Größe 1.
pub const SLACK: f64 = 1e-9;
const MAX_STEPS: usize = 200;

#[derive(Debug, Clone, Copy)]
pub struct Column {
    pub col: Row,
    pub cost: f64,
    /// Kleiner quadratischer Anteil. Er entscheidet bei gleichen Kosten für die
    /// gleichmäßige Verteilung und macht die Lösung eindeutig.
    pub rho: f64,
    pub upper: f64,
}

impl Column {
    #[inline]
    pub fn amount(&self, mu: &Row) -> f64 {
        ((dot(&self.col, mu) - self.cost) / self.rho).clamp(0.0, self.upper)
    }
}

#[inline]
pub fn dot(a: &Row, b: &Row) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
}

/// Löst das Programm ab dem Startwert `mu`, liefert die Multiplikatoren in `mu` und
/// den Zielwert. Die Mengen folgen aus [`Column::amount`].
pub fn solve(columns: &[Column], b: &Row, mu: &mut Row) -> f64 {
    let stiffest = columns.iter().fold(1.0, |m: f64, c| m.max(1.0 / c.rho));
    for _ in 0..MAX_STEPS {
        // Gradient und Hesse-Matrix des Duals.
        let mut grad: Row = std::array::from_fn(|i| b[i] - SLACK * mu[i]);
        let mut hesse = [[0.0; ROWS]; ROWS];
        for (i, row) in hesse.iter_mut().enumerate() {
            row[i] = SLACK;
        }
        for c in columns {
            let x = c.amount(mu);
            if x > 0.0 {
                for i in 0..ROWS {
                    grad[i] -= x * c.col[i];
                }
            }
            if x > 0.0 && x < c.upper {
                for i in 0..ROWS {
                    for j in 0..=i {
                        hesse[i][j] += c.col[i] * c.col[j] / c.rho;
                    }
                }
            }
        }
        // Rundung wächst mit |mu|, das bei unerfüllbaren Gleichungen sehr groß wird.
        let largest = mu.iter().fold(0.0, |m: f64, v| m.max(v.abs()));
        let tol = 1e-13 + 1e-15 * largest * stiffest;
        if grad.iter().all(|g| g.abs() <= tol) {
            break;
        }
        let step = cholesky_solve(&mut hesse, &grad);
        let alpha = line_search(columns, b, mu, &step, dot(&grad, &step));
        for i in 0..ROWS {
            mu[i] += alpha * step[i];
        }
    }
    dual_value(columns, b, mu)
}

fn dual_value(columns: &[Column], b: &Row, mu: &Row) -> f64 {
    let gain = |c: &Column| {
        let x = c.amount(mu);
        x * (dot(&c.col, mu) - c.cost - 0.5 * c.rho * x)
    };
    dot(mu, b) - 0.5 * SLACK * dot(mu, mu) - columns.iter().map(gain).sum::<f64>()
}

/// Nullstelle der Richtungsableitung. Sie fällt stückweise linear, geknickt wird sie
/// dort, wo eine Spalte ihre Schranke verlässt oder erreicht. `start` ist ihr Wert bei 0.
fn line_search(columns: &[Column], b: &Row, mu: &Row, step: &Row, start: f64) -> f64 {
    let slope = |alpha: f64| {
        let at: Row = std::array::from_fn(|i| mu[i] + alpha * step[i]);
        let taken: f64 = columns.iter().map(|c| c.amount(&at) * dot(&c.col, step)).sum();
        dot(step, b) - SLACK * dot(step, &at) - taken
    };
    let next_break = |alpha: f64| {
        let mut next = f64::INFINITY;
        for c in columns {
            let rate = dot(&c.col, step);
            let start = dot(&c.col, mu) - c.cost;
            for level in [0.0, c.rho * c.upper] {
                let hit = (level - start) / rate;
                if hit > alpha && hit < next {
                    next = hit;
                }
            }
        }
        next
    };
    let (mut lo, mut at_lo) = (0.0, start);
    for _ in 0..=2 * columns.len() {
        let hi = next_break(lo);
        // Hinter dem letzten Knick ist die Ableitung linear.
        let probe = if hi.is_finite() { hi } else { 2.0 * lo + 1.0 };
        let at_probe = slope(probe);
        if at_probe <= 0.0 || !hi.is_finite() {
            let drop = at_lo - at_probe;
            return if drop > 0.0 { lo + at_lo * (probe - lo) / drop } else { probe };
        }
        (lo, at_lo) = (hi, at_probe);
    }
    lo
}

/// Löst A·x = b für symmetrisch positiv definites A (untere Hälfte belegt).
fn cholesky_solve(a: &mut [Row; ROWS], b: &Row) -> Row {
    let mut x = *b;
    for i in 0..ROWS {
        for j in 0..=i {
            let mut sum = a[i][j];
            for k in 0..j {
                sum -= a[i][k] * a[j][k];
            }
            a[i][j] = if i == j {
                // Auslöschung darf das Pivot nicht unter den Schlupfanteil drücken.
                sum.max(0.5 * SLACK).sqrt()
            } else {
                sum / a[j][j]
            };
        }
        for k in 0..i {
            x[i] -= a[i][k] * x[k];
        }
        x[i] /= a[i][i];
    }
    for i in (0..ROWS).rev() {
        for k in i + 1..ROWS {
            x[i] -= a[k][i] * x[k];
        }
        x[i] /= a[i][i];
    }
    x
}

#[cfg(test)]
mod tests {
    use super::*;

    fn column(col: Row, cost: f64, upper: f64) -> Column {
        Column { col, cost, rho: 1e-4, upper }
    }

    fn run(columns: &[Column], b: Row) -> (Vec<f64>, f64) {
        let mut mu = [0.0; ROWS];
        let value = solve(columns, &b, &mut mu);
        (columns.iter().map(|c| c.amount(&mu)).collect(), value)
    }

    fn close(x: &[f64], expected: &[f64], tol: f64) {
        assert!(x.iter().zip(expected).all(|(a, b)| (a - b).abs() < tol), "{x:?} statt {expected:?}");
    }

    const INF: f64 = f64::INFINITY;

    #[test]
    fn guenstigere_spalte_gewinnt_bis_zur_schranke() {
        let columns = [
            column([1.0, 0.0, 0.0, 0.0], 1.0, 0.4),
            column([1.0, 0.0, 0.0, 0.0], 1.5, INF),
        ];
        close(&run(&columns, [0.3, 0.0, 0.0, 0.0]).0, &[0.3, 0.0], 1e-7);
        close(&run(&columns, [1.0, 0.0, 0.0, 0.0]).0, &[0.4, 0.6], 1e-7);
    }

    #[test]
    fn gleichstand_wird_gleichmaessig_geteilt() {
        let columns = [column([1.0, 0.5, 0.0, 0.0], 1.0, INF); 4];
        close(&run(&columns, [2.0, 1.0, 0.0, 0.0]).0, &[0.5; 4], 1e-7);
    }

    #[test]
    fn unerfuellbares_wird_teuer_statt_falsch() {
        // Verlangt wäre eine negative Menge.
        let (x, value) = run(&[column([1.0, 0.0, 0.0, 0.0], 1.0, INF)], [-0.1, 0.0, 0.0, 0.0]);
        close(&x, &[0.0], 1e-9);
        assert!(value > 1e6, "{value}");
    }

    /// Vergleich mit einer unabhängigen Lösung: Alle Ecken des linearen Programms.
    #[test]
    fn trifft_das_lineare_optimum() {
        let mut seed = 7u64;
        let mut random = || {
            seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        for _ in 0..300 {
            let columns: Vec<_> = (0..6)
                .map(|_| column([2.0 * random() - 1.0, 2.0 * random() - 1.0, 2.0 * random() - 1.0, 0.0], 1.0, INF))
                .collect();
            let truth: Vec<f64> = (0..6).map(|_| random()).collect();
            let b: Row = std::array::from_fn(|i| columns.iter().zip(&truth).map(|(c, x)| c.col[i] * x).sum());
            let mut best = INF;
            for i in 0..6 {
                for j in 0..i {
                    for k in 0..j {
                        let [p, q, r] = [i, j, k].map(|n| columns[n].col);
                        let det = |a: Row, b: Row, c: Row| {
                            a[0] * (b[1] * c[2] - b[2] * c[1]) - b[0] * (a[1] * c[2] - a[2] * c[1])
                                + c[0] * (a[1] * b[2] - a[2] * b[1])
                        };
                        let d = det(p, q, r);
                        let x = [det(b, q, r) / d, det(p, b, r) / d, det(p, q, b) / d];
                        if x.iter().all(|&v| v >= 0.0) {
                            best = best.min(x.iter().sum());
                        }
                    }
                }
            }
            let (x, _) = run(&columns, b);
            let total: f64 = x.iter().sum();
            assert!((total - best).abs() < 2e-3 * best, "{total} statt {best}");
            for i in 0..3 {
                let sum: f64 = columns.iter().zip(&x).map(|(c, x)| c.col[i] * x).sum();
                assert!((sum - b[i]).abs() < 1e-6, "Gleichung {i}: {sum} statt {}", b[i]);
            }
        }
    }
}
