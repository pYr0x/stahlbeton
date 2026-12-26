//! Querkraft nach DIN EN 1992-1-1, 6.2.2, 6.2.3 und 9.2.2.
//!
//! Alle Querkräfte sind Beträge, σcp ist als Druck positiv. Fest eingebaut sind nur
//! Zahlen aus dem Haupttext der Norm.

/// Beiwerte und Festigkeiten, siehe die gleichnamigen Felder von [`Input`](crate::Input).
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct ShearCode {
    pub(crate) fck: f64,
    pub(crate) fcd: f64,
    pub(crate) fywd: f64,
    pub(crate) nu1: f64,
    pub(crate) alpha_cw: f64,
    pub(crate) cot_max: f64,
    pub(crate) cot_a: f64,
    pub(crate) cot_b: f64,
    pub(crate) cot_c: f64,
    pub(crate) crd_c: f64,
    pub(crate) k1: f64,
    pub(crate) vmin_coeff: [f64; 2],
    pub(crate) vmin_d: [f64; 2],
    pub(crate) z_max_ratio: f64,
    pub(crate) z_offset: f64,
    pub(crate) rho_min: [f64; 2],
}

/// Was cot θ begrenzt.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum CotSource {
    /// Kein Fachwerk nötig oder kein Nachweis.
    None = 0,
    /// Höchstwert der Norm.
    Maximum = 1,
    /// Obergrenze aus dem Betontraganteil V_Rd,cc.
    Concrete = 2,
    /// Aufgesteilt, bis die Druckstrebe hält.
    Strut = 3,
    /// Vorgabe des Anwenders.
    Given = 4,
    /// Untergrenze 1,0.
    Minimum = 5,
}

/// Steilste ausgenutzte Druckstrebe. Bei geneigten Bügeln wäre 0,58 erlaubt.
pub(crate) const COT_MIN: f64 = 1.0;
/// Eine genau ausgeschöpfte Tragfähigkeit darf nicht an der Rundung scheitern.
pub(crate) const ROUNDING: f64 = 1e-9;

/// Bügelneigung. Senkrechte Bügel haben genau cot α = 0.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Inclination {
    pub(crate) sin: f64,
    pub(crate) cot: f64,
}

impl Inclination {
    pub(crate) fn from_degrees(alpha: f64) -> Self {
        if alpha == 90.0 {
            return Self { sin: 1.0, cot: 0.0 };
        }
        let alpha = alpha.to_radians();
        Self { sin: alpha.sin(), cot: 1.0 / alpha.tan() }
    }

    pub(crate) fn vertical(self) -> bool {
        self.cot == 0.0
    }
}

impl ShearCode {
    /// Größter ansetzbarer Hebelarm, NCI zu 6.2.3 (1). `cover` ist das Verlegemaß der
    /// Längsbewehrung in der Druckzone.
    pub(crate) fn lever_limit(&self, d: f64, cover: f64) -> f64 {
        (self.z_max_ratio * d).min((d - 2.0 * cover).max(d - cover - self.z_offset))
    }

    /// Hebelarm, wenn die Biegung keinen liefert, 6.2.3 (1).
    pub(crate) fn substitute_lever(&self, d: f64, cover: f64) -> f64 {
        (0.9 * d).min(self.lever_limit(d, cover))
    }

    /// V_Rd,c nach Gl. (6.2a) und (6.2b), nie negativ.
    pub(crate) fn concrete_resistance(&self, bw: f64, d: f64, asl: f64, sigma_cp: f64) -> f64 {
        let k = (1.0 + (200.0 / d).sqrt()).min(2.0);
        let rho = (asl / (bw * d)).min(0.02);
        let axial = self.k1 * sigma_cp.min(0.2 * self.fcd);
        let ([first, second], [from, to]) = (self.vmin_coeff, self.vmin_d);
        let part = ((d - from) / (to - from)).clamp(0.0, 1.0);
        let coefficient = first + part * (second - first);
        let general = self.crd_c * k * (100.0 * rho * self.fck).cbrt();
        let least = coefficient * k.powf(1.5) * self.fck.sqrt();
        ((general.max(least) + axial) * bw * d).max(0.0)
    }

    /// Betontraganteil V_Rd,cc, NDP zu 6.2.3 (2), Gl. (6.7bDE).
    fn concrete_share(&self, bw: f64, z: f64, sigma_cp: f64) -> f64 {
        self.cot_c * self.fck.cbrt() * (1.0 - 1.2 * sigma_cp / self.fcd) * bw * z
    }

    /// Obergrenze von cot θ, NDP zu 6.2.3 (2), Gl. (6.7aDE), oder Gl. (6.7N).
    pub(crate) fn cot_limit(&self, v: f64, bw: f64, z: f64, sigma_cp: f64) -> (f64, CotSource) {
        let share = self.concrete_share(bw, z, sigma_cp);
        if share >= v {
            return (self.cot_max, CotSource::Maximum);
        }
        let cot = (self.cot_a + self.cot_b * sigma_cp / self.fcd) / (1.0 - share / v);
        if cot >= self.cot_max {
            (self.cot_max, CotSource::Maximum)
        } else if cot <= COT_MIN {
            (COT_MIN, CotSource::Minimum)
        } else {
            (cot, CotSource::Concrete)
        }
    }

    /// Querkraft, bezogen auf α_cw·ν1·fcd·b_w·z.
    pub(crate) fn strut_load(&self, v: f64, bw: f64, z: f64) -> f64 {
        v / (self.alpha_cw * self.nu1 * self.fcd * bw * z)
    }

    /// a_sw nach Gl. (6.13), mit cot α = 0 nach Gl. (6.8).
    pub(crate) fn stirrups(&self, v: f64, z: f64, cot: f64, alpha: Inclination) -> f64 {
        v / (z * self.fywd * (cot + alpha.cot) * alpha.sin)
    }

    /// Mindestquerkraftbewehrung nach Gl. (9.4), ohne und mit rechnerischem Bedarf.
    pub(crate) fn least_stirrups(&self, bw: f64, alpha: Inclination) -> [f64; 2] {
        self.rho_min.map(|rho| rho * bw * alpha.sin)
    }
}

/// Ausnutzung der Druckstrebe V/V_Rd,max nach Gl. (6.14), mit cot α = 0 nach Gl. (6.9).
pub(crate) fn strut_use(load: f64, cot: f64, alpha: Inclination) -> f64 {
    load * (1.0 + cot * cot) / (cot + alpha.cot)
}

/// Flachster Winkel, bei dem die Druckstrebe hält; `None`, wenn sie auch unter 45° versagt.
///
/// Gl. (6.14) mit V = V_Rd,max ist quadratisch in cot θ. Ab cot θ = 1 wächst die
/// Ausnutzung mit cot θ, deshalb zählt die größere Lösung.
pub(crate) fn strut_cot(load: f64, alpha: Inclination) -> Option<f64> {
    if strut_use(load, COT_MIN, alpha) > 1.0 + ROUNDING {
        return None;
    }
    let root = (1.0 - 4.0 * load * (load - alpha.cot)).max(0.0).sqrt();
    Some(((1.0 + root) / (2.0 * load)).max(COT_MIN))
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// C30/37 und B500 mit dem deutschen Nationalen Anhang.
    pub(crate) fn german() -> ShearCode {
        ShearCode {
            fck: 30.0,
            fcd: 17.0,
            fywd: 500.0 / 1.15,
            nu1: 0.75,
            alpha_cw: 1.0,
            cot_max: 3.0,
            cot_a: 1.2,
            cot_b: 1.4,
            cot_c: 0.24,
            crd_c: 0.15 / 1.5,
            k1: 0.12,
            vmin_coeff: [0.0525 / 1.5, 0.0375 / 1.5],
            vmin_d: [600.0, 800.0],
            z_max_ratio: 1.0,
            z_offset: 30.0,
            rho_min: [0.16 * 2.9 / 500.0; 2],
        }
    }

    fn close(found: f64, expected: f64, tol: f64) {
        assert!((found - expected).abs() <= tol, "{found} statt {expected}");
    }

    #[test]
    fn obergrenze_des_hebelarms_wechselt_bei_30_mm_verlegemass() {
        let code = german();
        close(code.lever_limit(450.0, 36.0), 384.0, 1e-9);
        close(code.lever_limit(450.0, 30.0), 390.0, 1e-9);
        close(code.lever_limit(450.0, 20.0), 410.0, 1e-9);
        close(code.substitute_lever(450.0, 20.0), 405.0, 1e-9);
        let plain = ShearCode { z_max_ratio: 0.9, z_offset: 0.0, ..code };
        close(plain.lever_limit(450.0, 0.0), 405.0, 1e-9);
    }

    /// Von Hand: d = 450 mm, k = 5/3, b = 300 mm.
    #[test]
    fn querkraft_ohne_buegel() {
        let code = german();
        let v = |d, asl, sigma| code.concrete_resistance(300.0, d, asl, sigma) / 1e3;
        // Ohne Zugbewehrung der Mindestwert: 0,035·(5/3)^1,5·√30·300·450.
        close(v(450.0, 0.0, 0.0), 55.69, 0.01);
        // ρl = 1,432 %: 0,1·5/3·42,97^(1/3)·300·450.
        close(v(450.0, 1933.5, 0.0), 78.81, 0.01);
        // ρl endet bei 2 %.
        close(v(450.0, 2700.0, 0.0), 88.09, 0.01);
        assert_eq!(v(450.0, 9000.0, 0.0), v(450.0, 2700.0, 0.0));
        // σcp endet bei 0,2·fcd = 3,4 MPa: 0,12·3,4·135 = 55,08 kN.
        close(v(450.0, 0.0, 3.4), 55.69 + 55.08, 0.01);
        close(v(450.0, 0.0, 9.0), v(450.0, 0.0, 3.4), 1e-9);
        // Zug mindert auch den Mindestwert, höchstens bis null.
        close(v(450.0, 0.0, -2.0), 55.69 - 32.4, 0.01);
        assert_eq!(v(450.0, 0.0, -9.0), 0.0);
        // k endet bei 2,0: 0,035·2^1,5·√30·300·100.
        close(v(100.0, 0.0, 0.0), 16.27, 0.01);
    }

    #[test]
    fn mindestwert_haengt_von_der_nutzhoehe_ab() {
        let code = german();
        for (d, coefficient) in [(600.0, 0.035), (700.0, 0.03), (800.0, 0.025), (1200.0, 0.025)] {
            let k: f64 = 1.0 + f64::sqrt(200.0 / d);
            let expected = coefficient * k.powf(1.5) * f64::sqrt(30.0) * 300.0 * d;
            close(code.concrete_resistance(300.0, d, 0.0, 0.0), expected, 1e-6 * expected);
        }
    }

    #[test]
    fn winkel_aus_dem_betontraganteil() {
        let code = german();
        let cot = |v: f64, sigma: f64| code.cot_limit(v * 1e3, 300.0, 384.0, sigma);
        // Betontraganteil 85,91 kN, unter 3,33 MPa Druck 65,69 kN.
        close(code.concrete_share(300.0, 384.0, 0.0) / 1e3, 85.91, 0.01);
        close(code.concrete_share(300.0, 384.0, 10.0 / 3.0) / 1e3, 65.69, 0.01);
        // Trägt der Beton allein oder zu mehr als 60 %, gilt der Höchstwert.
        for v in [0.0, 50.0, 85.9, 86.0, 143.0] {
            assert_eq!(cot(v, 0.0), (3.0, CotSource::Maximum), "V = {v}");
        }
        assert_eq!(cot(144.0, 0.0).1, CotSource::Concrete);
        // Starker Zug: 1,2 − 1,4·0,3 = 0,78.
        assert_eq!(cot(2000.0, -5.1), (1.0, CotSource::Minimum));
        let plain = ShearCode { cot_a: 2.5, cot_b: 0.0, cot_c: 0.0, cot_max: 2.5, ..code };
        assert_eq!(plain.cot_limit(5e5, 300.0, 405.0, 3.0), (2.5, CotSource::Maximum));
    }

    /// Ausnutzung u bei 45° und der flachste Winkel, bei dem die Strebe hält.
    #[test]
    fn aufsteilen_trifft_die_volle_ausnutzung() {
        for (alpha, u, expected) in [
            (45.0, 0.7, 1.683),
            (45.0, 0.9, 1.203),
            (60.0, 0.9, 1.261),
            (90.0, 0.9, 1.595),
            (90.0, 1.0, 1.0),
            (45.0, 1.0, 1.0),
        ] {
            let alpha = Inclination::from_degrees(alpha);
            let load = u * 0.5 * (1.0 + alpha.cot);
            let cot = strut_cot(load, alpha).unwrap();
            close(cot, expected, 5e-4);
            close(strut_use(load, cot, alpha), 1.0, 1e-9);
            assert!(strut_use(load, cot + 1e-3, alpha) > 1.0);
            assert_eq!(strut_cot(load * 1.001 / u, alpha), None);
        }
    }

    #[test]
    fn geneigte_buegel_und_mindestwert() {
        let code = german();
        let (steep, slope) = (Inclination::from_degrees(90.0), Inclination::from_degrees(45.0));
        assert!(steep.vertical() && !slope.vertical());
        // Bei cot θ = 1: senkrecht V/(z·f), unter 45° V/(z·f·2·sin 45°).
        let ratio = code.stirrups(1e5, 400.0, 1.0, slope) / code.stirrups(1e5, 400.0, 1.0, steep);
        close(ratio, 0.5f64.sqrt(), 1e-12);
        let [vertical, inclined] = [steep, slope].map(|alpha| code.least_stirrups(300.0, alpha)[0]);
        close(vertical, 0.2784, 1e-9);
        close(inclined, 0.2784 * 0.5f64.sqrt(), 1e-9);
    }
}
