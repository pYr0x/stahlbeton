//! Baut Eingaben aus einem Querschnitt in `tests/fixtures` und Angaben im Test.
#![allow(dead_code)]

use serde_json::Value;
use stahlbeton::{Beam, Input, Station, Status};

pub const INF: f64 = f64::INFINITY;
/// Lagen je Stab, Einheiten der Tests: kN, kNm, cm².
pub const KN: f64 = 1e3;
pub const KNM: f64 = 1e6;
pub const CM2: f64 = 100.0;

/// Eine Eingabe mit eigenen Puffern, damit Tests sie verändern können.
#[derive(Debug, Clone, Default)]
pub struct Case {
    pub xi_lim: f64,
    pub eps: [f64; 3],
    pub ref_point: [f64; 2],
    pub displaced_concrete: Option<f64>,
    pub fibers: [Vec<f64>; 3],
    pub outline: Vec<f64>,
    pub bars_y: Vec<f64>,
    pub bars_z: Vec<f64>,
    pub bars_as0: Vec<f64>,
    pub bars_as_max: Vec<f64>,
    pub bars_as_min: Option<Vec<f64>>,
    pub bars_layer: Vec<u8>,
    pub layers_group: Option<Vec<u8>>,
    pub layers_order: Option<Vec<u8>>,
    pub layers_law: Option<Vec<u8>>,
    pub laws_n_seg: Vec<u8>,
    pub laws: [Vec<f64>; 4],
    /// N, My, Mz, Vy, Vz, Mt.
    pub forces: [Vec<f64>; 6],
    pub halves_t_unit: Vec<f64>,
    pub halves_coeff_b: Vec<f64>,
    pub shear: ShearInput,
}

/// Beiwerte, Stege und Angaben je Station für die Querkraft.
#[derive(Debug, Clone, Default)]
pub struct ShearInput {
    /// fck, fcd, fywd, ac, nu1, alpha_cw.
    pub material: [f64; 6],
    /// Höchstwert, a, b und c der Formel für cot θ.
    pub cot: [f64; 4],
    /// crd_c und k1.
    pub resistance: [f64; 2],
    pub vmin_coeff: [f64; 2],
    pub vmin_d: [f64; 2],
    /// z_max_ratio und z_offset.
    pub lever: [f64; 2],
    pub rho_w_min: [f64; 2],
    pub axis: Vec<u8>,
    pub bw: Vec<f64>,
    pub bw_tension: Vec<f64>,
    pub cover: Vec<f64>,
    pub alpha: Option<Vec<f64>>,
    pub lay: Option<Vec<u8>>,
    pub asw: Option<Vec<f64>>,
    pub asl: Option<Vec<f64>>,
    pub cot_fixed: Option<Vec<f64>>,
}

impl Case {
    /// Liest einen Querschnitt als Stütze ohne Abzug des verdrängten Betons.
    pub fn new(name: &str) -> Self {
        let path = format!("{}/tests/fixtures/{name}.json", env!("CARGO_MANIFEST_DIR"));
        let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
        let json: Value = serde_json::from_str(&text).unwrap();
        let number = |v: &Value| match v.as_str() {
            Some("inf") => INF,
            Some(other) => panic!("{other} ist keine Zahl"),
            None => v.as_f64().unwrap_or_else(|| panic!("{v} ist keine Zahl")),
        };
        let scalar = |name: &str| number(&json["scalars"][name]);
        let floats = |name: &str| -> Vec<f64> {
            let values = json["buffers"][name].as_array().unwrap_or_else(|| panic!("{name} fehlt"));
            values.iter().map(number).collect()
        };
        let bytes = |name: &str| -> Vec<u8> { floats(name).iter().map(|&v| v as u8).collect() };
        Self {
            xi_lim: INF,
            eps: ["eps_c2", "eps_cu2", "eps_ud"].map(scalar),
            ref_point: ["ref_point_y", "ref_point_z"].map(scalar),
            displaced_concrete: Some(0.0),
            fibers: ["fibers_y", "fibers_z", "fibers_area"].map(floats),
            outline: floats("outline_pts"),
            bars_y: floats("bars_y"),
            bars_z: floats("bars_z"),
            bars_as0: floats("bars_as0"),
            bars_as_max: floats("bars_as_max"),
            bars_layer: bytes("bars_layer"),
            laws_n_seg: bytes("laws_n_seg"),
            laws: ["laws_eps_break", "laws_coeff", "laws_eps_min", "laws_eps_max"].map(floats),
            forces: ["ned", "med_y", "med_z", "ved_y", "ved_z", "mt_ed"].map(|f| floats(&format!("forces_{f}"))),
            halves_t_unit: floats("halves_t_unit"),
            halves_coeff_b: floats("halves_coeff_b"),
            ..Self::default()
        }
    }

    pub fn beam(mut self, xi_lim: f64) -> Self {
        self.xi_lim = xi_lim;
        self
    }

    /// Abzug wie in der Voreinstellung.
    pub fn with_displaced(mut self) -> Self {
        self.displaced_concrete = None;
        self
    }

    pub fn grouped(mut self, groups: &[u8]) -> Self {
        self.layers_group = Some(groups.to_vec());
        self
    }

    pub fn ordered(mut self, order: &[u8]) -> Self {
        self.layers_order = Some(order.to_vec());
        self
    }

    /// Neue Lage aus gleichen Stäben mit `as0 = 1 mm²`, gesucht bis `as_max` je Stab.
    pub fn layer_up_to(mut self, points: &[(f64, f64)], as_max: f64) -> Self {
        let layer = self.bars_layer.last().map_or(0, |l| l + 1);
        for &(y, z) in points {
            self.bars_y.push(y);
            self.bars_z.push(z);
            self.bars_as0.push(1.0);
            self.bars_as_max.push(as_max);
            self.bars_layer.push(layer);
        }
        self
    }

    pub fn layer(self, points: &[(f64, f64)]) -> Self {
        self.layer_up_to(points, INF)
    }

    /// Vorhandene Lage mit fester Fläche je Stab in mm².
    pub fn fixed(self, points: &[(f64, f64)], area: f64) -> Self {
        let first = self.bars_y.len();
        let mut case = self.layer_up_to(points, area);
        case.bars_as0[first..].fill(area);
        case
    }

    /// Beton aus Rechtecken (y und z der Mitte, Breite, Höhe) statt aus der Datei, die
    /// Arbeitslinien bleiben. `hull` ist die konvexe Hülle.
    pub fn concrete(mut self, parts: &[[f64; 4]], hull: &[[f64; 2]]) -> Self {
        const STEP: f64 = 10.0;
        self.fibers = Default::default();
        for &[y, z, b, h] in parts {
            let (ny, nz) = ((b / STEP).ceil(), (h / STEP).ceil());
            for i in 0..nz as usize {
                for j in 0..ny as usize {
                    self.fibers[0].push(y + ((j as f64 + 0.5) / ny - 0.5) * b);
                    self.fibers[1].push(z + ((i as f64 + 0.5) / nz - 0.5) * h);
                    self.fibers[2].push(b * h / (ny * nz));
                }
            }
        }
        self.outline = hull.concat();
        let area: f64 = parts.iter().map(|[_, _, b, h]| b * h).sum();
        self.ref_point = [0, 1].map(|k| parts.iter().map(|p| p[k] * p[2] * p[3]).sum::<f64>() / area);
        self
    }

    /// Beiwerte mit deutschem Nationalen Anhang, B500 und γc = 1,5, bis C50/60.
    pub fn german(mut self, fck: f64, fctm: f64) -> Self {
        self.shear.material = [fck, 0.85 * fck / 1.5, 500.0 / 1.15, self.area(), 0.75, 1.0];
        self.shear.cot = [3.0, 1.2, 1.4, 0.24];
        self.shear.resistance = [0.15 / 1.5, 0.12];
        self.shear.vmin_coeff = [0.0525 / 1.5, 0.0375 / 1.5];
        self.shear.vmin_d = [600.0, 800.0];
        self.shear.lever = [1.0, 30.0];
        self.shear.rho_w_min = [0.16 * fctm / 500.0; 2];
        self
    }

    /// Empfohlene Werte der EN ohne Nationalen Anhang, B500 und γc = 1,5.
    pub fn recommended(mut self, fck: f64) -> Self {
        self.shear.material = [fck, fck / 1.5, 500.0 / 1.15, self.area(), 0.6 * (1.0 - fck / 250.0), 1.0];
        self.shear.cot = [2.5, 2.5, 0.0, 0.0];
        self.shear.resistance = [0.18 / 1.5, 0.15];
        self.shear.vmin_coeff = [0.035; 2];
        self.shear.vmin_d = [600.0, 800.0];
        self.shear.lever = [0.9, 0.0];
        self.shear.rho_w_min = [0.08 * fck.sqrt() / 500.0; 2];
        self
    }

    /// Steg für V_y (1) oder V_z (2) mit gleichem Verlegemaß auf beiden Seiten.
    pub fn web(mut self, axis: u8, bw: f64, cover: f64) -> Self {
        self.shear.axis.push(axis);
        self.shear.bw.push(bw);
        self.shear.bw_tension.push(bw);
        self.shear.cover.extend([cover; 2]);
        self
    }

    /// Bügel unter `alpha` Grad mit der Verlegerichtung vorhandener Bügel.
    pub fn inclined(mut self, alpha: f64, lay: u8) -> Self {
        let webs = self.shear.axis.len();
        (self.shear.alpha, self.shear.lay) = (Some(vec![alpha; webs]), Some(vec![lay; webs]));
        self
    }

    /// Station mit N, Vz in kN und My in kNm.
    pub fn shear(self, n: f64, my: f64, vz: f64) -> Self {
        self.actions([n, my, 0.0, 0.0, vz, 0.0])
    }

    /// Station mit N, My, Mz, Vy, Vz, Mt in kN und kNm.
    pub fn actions(mut self, values: [f64; 6]) -> Self {
        let units = [KN, KNM, KNM, KN, KN, KNM];
        for ((buffer, value), unit) in self.forces.iter_mut().zip(values).zip(units) {
            buffer.push(value * unit);
        }
        self
    }

    pub fn area(&self) -> f64 {
        self.fibers[2].iter().sum()
    }

    /// Station mit N in kN, My und Mz in kNm.
    pub fn load(mut self, n: f64, my: f64, mz: f64) -> Self {
        for (buffer, value) in self.forces.iter_mut().zip([n * KN, my * KNM, mz * KNM, 0.0, 0.0, 0.0]) {
            buffer.push(value);
        }
        self
    }

    pub fn without_loads(mut self) -> Self {
        self.forces = Default::default();
        self
    }

    pub fn input(&self) -> Input<'_> {
        let [ned, med_y, med_z, ved_y, ved_z, mt_ed] = &self.forces;
        let s = &self.shear;
        Input {
            count: ned.len(),
            xi_lim: self.xi_lim,
            eps_c2: self.eps[0],
            eps_cu2: self.eps[1],
            eps_ud: self.eps[2],
            ref_point_y: self.ref_point[0],
            ref_point_z: self.ref_point[1],
            displaced_concrete: self.displaced_concrete,
            fibers_y: &self.fibers[0],
            fibers_z: &self.fibers[1],
            fibers_area: &self.fibers[2],
            outline_pts: &self.outline,
            bars_y: &self.bars_y,
            bars_z: &self.bars_z,
            bars_as0: &self.bars_as0,
            bars_as_max: &self.bars_as_max,
            bars_as_min: self.bars_as_min.as_deref(),
            bars_layer: &self.bars_layer,
            layers_group: self.layers_group.as_deref(),
            layers_order: self.layers_order.as_deref(),
            layers_law: self.layers_law.as_deref(),
            laws_n_seg: &self.laws_n_seg,
            laws_eps_break: &self.laws[0],
            laws_coeff: &self.laws[1],
            laws_eps_min: &self.laws[2],
            laws_eps_max: &self.laws[3],
            forces_ned: ned,
            forces_med_y: med_y,
            forces_med_z: med_z,
            forces_ved_y: ved_y,
            forces_ved_z: ved_z,
            forces_mt_ed: mt_ed,
            halves_t_unit: &self.halves_t_unit,
            halves_coeff_b: &self.halves_coeff_b,
            fck: s.material[0],
            fcd: s.material[1],
            fywd: s.material[2],
            ac: s.material[3],
            nu1: s.material[4],
            alpha_cw: s.material[5],
            cot_theta_max: s.cot[0],
            cot_theta_a: s.cot[1],
            cot_theta_b: s.cot[2],
            cot_theta_c: s.cot[3],
            crd_c: s.resistance[0],
            k1: s.resistance[1],
            vmin_coeff: s.vmin_coeff,
            vmin_d: s.vmin_d,
            z_max_ratio: s.lever[0],
            z_offset: s.lever[1],
            rho_w_min: s.rho_w_min,
            webs_axis: &s.axis,
            webs_bw: &s.bw,
            webs_bw_tension: &s.bw_tension,
            webs_cover: &s.cover,
            webs_alpha: s.alpha.as_deref(),
            webs_lay: s.lay.as_deref(),
            webs_asw: s.asw.as_deref(),
            station_asl: s.asl.as_deref(),
            station_cot_fixed: s.cot_fixed.as_deref(),
        }
    }

    pub fn run(&self) -> Vec<Station> {
        Beam::new(&self.input()).unwrap().stations().collect()
    }

    /// Einzige Station.
    pub fn one(&self) -> Station {
        let mut all = self.run();
        assert_eq!(all.len(), 1);
        all.pop().unwrap()
    }

    /// Bewehrung je Lage in cm².
    pub fn layers(&self, station: &Station) -> Vec<f64> {
        let mut sums = vec![0.0; usize::from(self.bars_layer.iter().max().map_or(0, |l| l + 1))];
        for (bar, &layer) in station.bars.iter().zip(&self.bars_layer) {
            sums[usize::from(layer)] += bar.area / CM2;
        }
        sums
    }
}

/// Gesamtbewehrung in cm².
pub fn total(station: &Station) -> f64 {
    assert_eq!(station.status, Status::Ok, "{station:?}");
    station.bars.iter().map(|b| b.area).sum::<f64>() / CM2
}

#[track_caller]
pub fn close(found: f64, expected: f64, relative: f64) {
    assert!((found - expected).abs() <= relative * expected.abs(), "{found} statt {expected}");
}

/// Reproduzierbare Zufallszahlen.
pub struct Random(pub u64);

impl Random {
    pub fn next(&mut self, lo: f64, hi: f64) -> f64 {
        self.0 = self.0.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
        lo + (hi - lo) * (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}
