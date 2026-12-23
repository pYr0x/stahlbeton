//! Spannungs-Dehnungs-Linien als stückweise Polynome bis Grad 3, Zug positiv.

/// So viele Abschnitte hat eine Linie höchstens.
pub const MAX_SEGMENTS: usize = 4;

/// σ(ε) = c0 + c1·ε + c2·ε² + c3·ε³, gültig bis einschließlich `eps_break`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Segment {
    pub eps_break: f64,
    pub c: [f64; 4],
}

// Horner ohne `mul_add`: WASM kennt kein FMA und würde es in Software nachbilden.
impl Segment {
    #[inline]
    pub fn sigma(&self, eps: f64) -> f64 {
        let c = &self.c;
        c[0] + eps * (c[1] + eps * (c[2] + eps * c[3]))
    }

    #[inline]
    pub fn tangent(&self, eps: f64) -> f64 {
        let c = &self.c;
        c[1] + eps * (2.0 * c[2] + eps * 3.0 * c[3])
    }

    /// Kleinste Steigung auf `[lo, hi]`: an den Enden oder im Scheitel.
    fn min_tangent(&self, lo: f64, hi: f64) -> f64 {
        let mut min = self.tangent(lo).min(self.tangent(hi));
        if self.c[3] != 0.0 {
            let vertex = -self.c[2] / (3.0 * self.c[3]);
            if lo < vertex && vertex < hi {
                min = min.min(self.tangent(vertex));
            }
        }
        min
    }
}

/// Eine stetige, nirgends fallende Linie mit Gültigkeitsbereich.
#[derive(Debug, Clone, PartialEq)]
pub struct Law {
    segments: Vec<Segment>,
    pub eps_min: f64,
    pub eps_max: f64,
}

impl Law {
    /// Außerhalb dieser Dehnung wird die Steigung nicht mehr geprüft.
    const CHECKED_STRAIN: f64 = 0.1;

    /// Stetigkeit und Monotonie sind Voraussetzung dafür, dass Gleichgewicht und
    /// Bewehrungssuche konvergieren. Deshalb werden sie hier erzwungen.
    pub fn new(
        mut segments: Vec<Segment>,
        eps_min: f64,
        eps_max: f64,
    ) -> Result<Self, String> {
        if segments.is_empty() || segments.len() > MAX_SEGMENTS {
            return Err(format!(
                "{} Abschnitte, erlaubt sind 1 bis {MAX_SEGMENTS}",
                segments.len()
            ));
        }
        if segments.iter().any(|s| s.c.iter().any(|c| !c.is_finite())) {
            return Err("Koeffizienten müssen endlich sein".into());
        }
        let inner_len = segments.len() - 1;
        if segments[..inner_len].iter().any(|s| !s.eps_break.is_finite())
            || segments
                .windows(2)
                .any(|w| w[0].eps_break.partial_cmp(&w[1].eps_break) != Some(std::cmp::Ordering::Less))
        {
            return Err("Bruchstellen sind nicht aufsteigend".into());
        }
        if eps_min.is_nan() || eps_max.is_nan() || eps_min >= eps_max {
            return Err(format!("Dehnungsbereich {eps_min} bis {eps_max} ist leer"));
        }
        for w in segments.windows(2) {
            let (left, right) = (w[0].sigma(w[0].eps_break), w[1].sigma(w[0].eps_break));
            if (left - right).abs() > 1e-6 * left.abs().max(right.abs()).max(1.0) {
                return Err(format!(
                    "Sprung von {left} auf {right} MPa bei ε = {}",
                    w[0].eps_break
                ));
            }
        }
        let mut lo = -Self::CHECKED_STRAIN;
        for s in &segments {
            let hi = s.eps_break.min(Self::CHECKED_STRAIN);
            let steepest = s.tangent(lo).abs().max(s.tangent(hi).abs());
            if lo < hi && s.min_tangent(lo, hi) < -1e-9 * steepest.max(1.0) {
                return Err(format!("Spannung fällt zwischen ε = {lo} und {hi}"));
            }
            lo = lo.max(hi);
        }
        // Der letzte Abschnitt gilt weiter; die Grenze setzt `eps_max`.
        segments[inner_len].eps_break = f64::INFINITY;
        Ok(Self {
            segments,
            eps_min,
            eps_max,
        })
    }

    pub fn segments(&self) -> &[Segment] {
        &self.segments
    }

    /// Spannung und Steigung.
    #[inline]
    pub fn eval(&self, eps: f64) -> (f64, f64) {
        let last = self.segments.len() - 1;
        let s = self.segments[..last]
            .iter()
            .find(|s| eps <= s.eps_break)
            .unwrap_or(&self.segments[last]);
        (s.sigma(eps), s.tangent(eps))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const INF: f64 = f64::INFINITY;

    fn seg(eps_break: f64, c: [f64; 4]) -> Segment {
        Segment { eps_break, c }
    }

    #[test]
    fn bruchstelle_gehoert_zum_linken_abschnitt() {
        let law = Law::new(
            vec![
                seg(-0.001, [-200.0, 0.0, 0.0, 0.0]),
                seg(0.001, [0.0, 2e5, 0.0, 0.0]),
                seg(INF, [200.0, 0.0, 0.0, 0.0]),
            ],
            -0.025,
            0.025,
        )
        .unwrap();
        assert_eq!(law.eval(-0.001), (-200.0, 0.0));
        assert_eq!(law.eval(0.0005), (100.0, 2e5));
        assert_eq!(law.eval(0.5), (200.0, 0.0));
    }

    #[test]
    fn unbrauchbare_linien_werden_abgelehnt() {
        let zero = [0.0; 4];
        let rejected = |segments: Vec<Segment>, text: &str| {
            let error = Law::new(segments, -1.0, 1.0).unwrap_err();
            assert!(error.contains(text), "{error}");
        };
        rejected(vec![], "Abschnitte");
        rejected(vec![seg(INF, zero); 5], "Abschnitte");
        rejected(vec![seg(0.1, zero), seg(-0.1, zero)], "aufsteigend");
        rejected(vec![seg(f64::NAN, zero), seg(INF, zero)], "aufsteigend");
        rejected(vec![seg(0.0, zero), seg(INF, [1.0, 0.0, 0.0, 0.0])], "Sprung");
        rejected(vec![seg(INF, [0.0, -1.0, 0.0, 0.0])], "fällt");
        // Fällt nur im Inneren des Abschnitts.
        rejected(vec![seg(INF, [0.0, -1e-4, 0.0, 1.0])], "fällt");
        rejected(vec![seg(INF, [f64::NAN, 0.0, 0.0, 0.0])], "endlich");
        assert!(Law::new(vec![seg(INF, zero)], 1.0, -1.0).is_err());
    }
}
