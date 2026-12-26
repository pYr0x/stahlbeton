//! Eingangsprüfung und Pufferausgabe nach dem Kernprotokoll.

mod common;

use common::{CM2, Case, INF, ShearInput, close};
use stahlbeton::{Beam, Output, Status, design_beam};

const BOTTOM: [(f64, f64); 2] = [(-100.0, 450.0), (100.0, 450.0)];
const TOP: [(f64, f64); 2] = [(-100.0, 50.0), (100.0, 50.0)];

fn valid() -> Case {
    Case::new("rechteck-300x500-c30").layer(&BOTTOM).layer(&TOP).load(-100.0, 200.0, 0.0)
}

/// Fläche, Schwerpunkt und Bemessungswerte von Hand gerechnet.
#[test]
fn testeingaben_stimmen_mit_der_handrechnung_ueberein() {
    // Name, Fläche, Schwerpunkt y und z, fcd. Teilflächen (b·h, Hebel).
    let angle = [(150.0 * 600.0, 75.0, 300.0), (250.0 * 150.0, 275.0, 75.0)];
    let tee = |b: f64, bw: f64, h: f64, hf: f64| {
        [(b * hf, 0.0, 0.5 * hf), (bw * (h - hf), 0.0, 0.5 * (hf + h))]
    };
    let one = |b: f64, h: f64| [(b * h, 0.0, 0.5 * h), (0.0, 0.0, 0.0)];
    let cases = [
        ("platte-1000x200-c25", one(1000.0, 200.0), 0.85 * 25.0 / 1.5),
        ("rechteck-250x400-c20", one(250.0, 400.0), 0.85 * 20.0 / 1.5),
        ("rechteck-300x500-c30", one(300.0, 500.0), 0.85 * 30.0 / 1.5),
        ("rechteck-300x500-c55", one(300.0, 500.0), 0.85 * 55.0 / 1.5),
        ("rechteck-300x500-c90", one(300.0, 500.0), 0.85 * 90.0 / 1.5),
        ("rechteck-400x450-c30", one(400.0, 450.0), 0.85 * 30.0 / 1.5),
        ("rechteck-400x500-c35", one(400.0, 500.0), 0.85 * 35.0 / 1.5),
        ("plattenbalken-2580x650-c20", tee(2580.0, 300.0, 650.0, 180.0), 0.85 * 20.0 / 1.5),
        ("plattenbalken-2400x720-c35-ohne-verfestigung", tee(2400.0, 260.0, 720.0, 120.0), 0.85 * 35.0 / 1.5),
        ("winkel-400x600x150-c30", angle, 0.85 * 30.0 / 1.5),
        ("hohlkasten-600x800x120-c30", [(600.0 * 800.0, 0.0, 400.0), (-360.0 * 560.0, 0.0, 400.0)], 0.85 * 30.0 / 1.5),
    ];
    for (name, parts, fcd) in cases {
        let case = Case::new(name);
        let area: f64 = parts.iter().map(|p| p.0).sum();
        let [y, z, a] = &case.fibers;
        let found: f64 = a.iter().sum();
        close(found, area, 1e-6);
        let centre = |hand: fn(&(f64, f64, f64)) -> f64, of: &[f64]| {
            let hand = parts.iter().map(|p| p.0 * hand(p)).sum::<f64>() / area;
            let found = of.iter().zip(a).map(|(v, a)| v * a).sum::<f64>() / found;
            assert!((found - hand).abs() < 1e-3, "{name}: Schwerpunkt {found} statt {hand}");
            hand
        };
        let (ys, zs) = (centre(|p| p.1, y), centre(|p| p.2, z));
        assert!((case.ref_point[0] - ys).abs() < 1e-3 && (case.ref_point[1] - zs).abs() < 1e-3, "{name}");
        // Der erste Abschnitt des Betons ist die Höchstspannung, Stahl beginnt bei fyd.
        close(-case.laws[1][0], fcd, 1e-9);
        let fyd = 500.0 / 1.15;
        close(case.laws[0][5], fyd / 200_000.0, 1e-9);
    }
}

#[test]
fn falsche_eingaben_werden_mit_grund_abgelehnt() {
    type Change = fn(&mut Case);
    let cases: Vec<(&str, Change)> = vec![
        ("fibers_y", |c| c.fibers[0].truncate(5)),
        ("bars_z", |c| c.bars_z.truncate(1)),
        ("bars_as0", |c| c.bars_as0.push(1.0)),
        ("bars_as_max", |c| c.bars_as_max.truncate(1)),
        ("bars_as_min", |c| c.bars_as_min = Some(vec![0.0])),
        ("bars_layer", |c| c.bars_layer.truncate(1)),
        ("forces_med_y", |c| c.forces[1].push(0.0)),
        ("laws_coeff", |c| c.laws[1].truncate(20)),
        ("laws_eps_min", |c| c.laws[2].truncate(1)),
        ("halves_coeff_b", |c| c.halves_coeff_b.push(0.0)),
        ("bars_layer[2]", |c| c.layers_order = Some(vec![0])),
        ("layers_order", |c| (c.layers_group, c.layers_order) = (Some(vec![0, 1]), Some(vec![0]))),
        ("fibers_z[3]", |c| c.fibers[1][3] = f64::NAN),
        ("forces_ned[0]", |c| c.forces[0][0] = INF),
        ("bars_y[1]", |c| c.bars_y[1] = f64::NAN),
        ("bars_as_max[0]", |c| c.bars_as_max[0] = f64::NAN),
        ("ref_point", |c| c.ref_point[0] = f64::NAN),
        ("outline_pts", |c| c.outline[2] = f64::NAN),
        ("keine Fasern", |c| c.fibers = Default::default()),
        ("fibers_area[7]", |c| c.fibers[2][7] = 0.0),
        ("bars_as0[0]", |c| c.bars_as0[0] = -1.0),
        ("as0 = 0", |c| c.bars_as0[0] = 0.0),
        ("as_min", |c| (c.bars_as_min, c.bars_as_max) = (Some(vec![500.0; 4]), vec![400.0; 4])),
        ("mischt feste und wachsende", |c| c.bars_as_max[0] = 1.0),
        ("mischt feste und wachsende", |c| {
            c.layers_group = Some(vec![0, 0]);
            c.bars_as_max[2..].fill(1.0);
        }),
        ("bars_layer[3]", |c| (c.bars_layer[3], c.layers_group) = (9, Some(vec![0, 1]))),
        ("layers_group[1]", |c| c.layers_group = Some(vec![0, 7])),
        ("layers_law[0]", |c| c.layers_law = Some(vec![0, 1])),
        ("layers_law[1]", |c| c.layers_law = Some(vec![1, 2])),
        ("andere Reihenfolge", |c| (c.layers_group, c.layers_order) = (Some(vec![0, 0]), Some(vec![0, 1]))),
        ("xi_lim", |c| c.xi_lim = 0.0),
        ("xi_lim", |c| c.xi_lim = 1.0),
        ("xi_lim", |c| c.xi_lim = f64::NAN),
        ("displaced_concrete", |c| c.displaced_concrete = Some(1.5)),
        ("Betondehnungen", |c| c.eps[0] = 0.004),
        ("widerspricht laws_eps_min[0]", |c| c.eps[1] = 0.003),
        ("widerspricht laws_eps_max[1]", |c| c.eps[2] = 0.02),
        ("Gesetz 1", |c| c.laws[0][5] = -0.01),
        ("Gesetz 1", |c| c.laws[1][4 * 5] += 5.0),
        ("Gesetz 1", |c| c.laws[1][4 * 6 + 1] = -1000.0),
        ("Gesetz 0", |c| {
            c.laws[1][4 * 2 + 1] = 30_000.0;
        }),
        ("Abschnitte", |c| c.laws_n_seg[0] = 0),
        ("laws_n_seg", |c| c.laws_n_seg.truncate(1)),
        ("konvexe Hülle", |c| c.outline.splice(2..2, [0.0, 100.0]).for_each(drop)),
        // Fünfzackiger Stern, dessen Inneres alle Fasern enthält.
        ("konvexe Hülle", |c| {
            let corner = |i: u32| (f64::from(2 * i) * std::f64::consts::TAU / 5.0).sin_cos();
            c.outline = (0..5).map(corner).flat_map(|(sin, cos)| [2000.0 * cos, 250.0 + 2000.0 * sin]).collect();
        }),
        ("Vorspannung", |c| (4..7).for_each(|segment| c.laws[1][4 * segment] += 5.0)),
        ("Faser", |c| c.outline.iter_mut().for_each(|v| *v *= 0.5)),
        ("Stab 0 liegt außerhalb", |c| c.bars_z[0] = 510.0),
    ];
    assert!(Beam::new(&valid().input()).is_ok());
    for (i, (expected, change)) in cases.iter().enumerate() {
        let mut case = valid();
        change(&mut case);
        match Beam::new(&case.input()) {
            Ok(_) => panic!("Fall {i} ({expected}) wurde angenommen"),
            Err(message) => assert!(message.contains(expected), "Fall {i}: „{message}“ nennt nicht „{expected}“"),
        }
    }
}

/// Der Schubblock wird nur mit Stegen geprüft, dann aber vollständig.
#[test]
fn falsche_eingaben_zur_querkraft_werden_abgelehnt() {
    type Change = fn(&mut ShearInput);
    let cases: Vec<(&str, Change)> = vec![
        ("fck", |s| s.material[0] = 0.0),
        ("fcd", |s| s.material[1] = f64::NAN),
        ("fywd", |s| s.material[2] = -1.0),
        ("ac", |s| s.material[3] = 0.0),
        ("nu1", |s| s.material[4] = 0.0),
        ("alpha_cw", |s| s.material[5] = INF),
        ("cot_theta_max", |s| s.cot[0] = 0.9),
        ("cot_theta_a", |s| s.cot[1] = 0.0),
        ("cot_theta_b", |s| s.cot[2] = -1.0),
        ("cot_theta_c", |s| s.cot[3] = f64::NAN),
        ("crd_c", |s| s.resistance[0] = -0.1),
        ("k1", |s| s.resistance[1] = INF),
        ("vmin_coeff[1]", |s| s.vmin_coeff[1] = -1.0),
        ("vmin_d", |s| s.vmin_d = [800.0, 600.0]),
        ("z_max_ratio", |s| s.lever[0] = 1.1),
        ("z_max_ratio", |s| s.lever[0] = 0.0),
        ("z_offset", |s| s.lever[1] = -30.0),
        ("rho_w_min[0]", |s| s.rho_w_min[0] = f64::NAN),
        ("webs_axis[0]", |s| s.axis[0] = 0),
        ("webs_axis[0]", |s| s.axis[0] = 3),
        ("webs_bw[0]", |s| s.bw[0] = 0.0),
        ("webs_bw", |s| s.bw.push(300.0)),
        ("webs_bw_tension[0]", |s| s.bw_tension[0] = f64::NAN),
        ("webs_bw_tension", |s| s.bw_tension.clear()),
        ("webs_cover[1]", |s| s.cover[1] = -1.0),
        ("webs_cover", |s| s.cover.truncate(1)),
        ("webs_alpha[0]", |s| s.alpha = Some(vec![44.9])),
        ("webs_alpha[0]", |s| s.alpha = Some(vec![135.0])),
        ("webs_alpha[0]", |s| s.alpha = Some(vec![f64::NAN])),
        ("webs_alpha", |s| s.alpha = Some(vec![])),
        ("webs_lay[0]", |s| s.lay = Some(vec![3])),
        ("webs_lay", |s| s.lay = Some(vec![0, 0])),
        ("webs_asw[0]", |s| s.asw = Some(vec![-1.0])),
        ("webs_asw", |s| s.asw = Some(vec![1.0, 1.0])),
        ("station_asl[1]", |s| s.asl = Some(vec![0.0, f64::NAN])),
        ("station_asl", |s| s.asl = Some(vec![0.0])),
        ("station_cot_fixed[0]", |s| s.cot_fixed = Some(vec![INF])),
        ("station_cot_fixed", |s| s.cot_fixed = Some(vec![])),
        ("webs_bw", |s| s.axis.clear()),
    ];
    let valid = || valid().german(30.0, 2.9).web(2, 300.0, 36.0);
    assert!(Beam::new(&valid().input()).is_ok());
    for (i, (expected, change)) in cases.iter().enumerate() {
        let mut case = valid();
        change(&mut case.shear);
        match Beam::new(&case.input()) {
            Ok(_) => panic!("Fall {i} ({expected}) wurde angenommen"),
            Err(message) => assert!(message.contains(expected), "Fall {i}: „{message}“ nennt nicht „{expected}“"),
        }
    }
    // Ohne Stege sind die Beiwerte gleichgültig.
    let mut without = valid();
    without.shear = ShearInput { material: [f64::NAN; 6], ..ShearInput::default() };
    assert!(Beam::new(&without.input()).is_ok());
}

/// Eine vollständige Eingabe nach dem Protokoll: Biegung wird bemessen, der Rest gemeldet.
#[test]
fn vollstaendiges_protokoll_mit_querkraft_und_torsion() {
    let case = Case::new("balken-300x500-vollstaendig").beam(0.45);
    let input = case.input();
    let (n, bars, halves) = (3, 5, 4);

    let mut as_l = vec![-1.0; n];
    let error = design_beam(&input, Output { out_as_l: Some(&mut as_l), ..Output::default() }).unwrap_err();
    assert!(error.contains("out_unverified"), "{error}");
    assert_eq!(as_l, vec![-1.0; n]);

    let [mut cov, mut as_c, mut tors, mut z_arm, mut capacity] = std::array::from_fn(|_| vec![-1.0; n]);
    let [mut status, mut unverified, mut governing] = std::array::from_fn(|_| vec![9u8; n]);
    let (mut asw, mut asw_gov) = (vec![-1.0; n * halves], vec![9u8; n * halves]);
    let (mut factor, mut plane) = (vec![-1.0; n * 2], vec![-1.0; n * 3]);
    let (mut eps, mut sigma) = (vec![-1.0; n * bars], vec![-1.0; n * bars]);
    design_beam(
        &input,
        Output {
            out_as_l: Some(&mut as_l),
            out_as_l_cov: Some(&mut cov),
            out_as_c: Some(&mut as_c),
            out_as_l_tors: Some(&mut tors),
            out_asw: Some(&mut asw),
            out_asw_gov: Some(&mut asw_gov),
            out_z_arm: Some(&mut z_arm),
            out_status: Some(&mut status),
            out_layer_factor: Some(&mut factor),
            out_plane: Some(&mut plane),
            out_bars_eps: Some(&mut eps),
            out_bars_sigma: Some(&mut sigma),
            out_governing: Some(&mut governing),
            out_capacity: Some(&mut capacity),
            out_unverified: Some(&mut unverified),
            ..Output::default()
        },
    )
    .unwrap();

    assert_eq!(status, [Status::Ok as u8; 3]);
    assert_eq!(unverified, [3, 3, 0]);
    // Was nicht nachgewiesen ist, steht als NaN da, nie als 0.
    assert!(cov[..2].iter().chain(&tors[..2]).chain(&asw[..2 * halves]).all(|v| v.is_nan()));
    assert!(cov[2] == as_l[2] && tors[2] == 0.0 && asw[2 * halves..].iter().all(|v| *v == 0.0));
    assert!(capacity.iter().all(|v| v.is_nan()));

    // Dieselben Werte wie über das Ergebnis je Station.
    for (i, s) in case.run().iter().enumerate() {
        assert_eq!((as_l[i], as_c[i], governing[i]), (s.as_l, s.as_c, s.governing as u8));
        assert_eq!(factor[2 * i..2 * i + 2], s.layer_factor);
        assert_eq!(plane[3 * i..3 * i + 3], [s.plane.eps0, s.plane.kappa_y, s.plane.kappa_z]);
        assert!(s.bars.iter().enumerate().all(|(k, b)| (eps[5 * i + k], sigma[5 * i + k]) == (b.eps, b.sigma)));
        close(factor[2 * i] * 3.0 * 452.0, s.bars[..3].iter().map(|b| b.area).sum(), 1e-12);
    }
    // Handrechnung in Feldmitte: M_s = 150 + 50·0,20 = 160 kNm. Die obere Lage trägt
    // bei x = 82 mm mit ε = 1,35 ‰ 108 kN, der Beton den Rest mit z = 416 mm.
    // Der Stahl steht bei 15,8 ‰ unter 448 MPa.
    let hand = ((160e6 - 108e3 * 400.0) / 416.0 + 108e3 - 50e3) / 448.0;
    close(as_l[2] / CM2, hand / CM2, 0.01);
}

#[test]
fn falsche_ausgabelaenge_wird_abgelehnt() {
    let case = valid();
    let mut factor = [0.0; 3];
    let out = Output { out_layer_factor: Some(&mut factor), ..Output::default() };
    let error = design_beam(&case.input(), out).unwrap_err();
    assert!(error.contains("out_layer_factor"), "{error}");
}
