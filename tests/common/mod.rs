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
