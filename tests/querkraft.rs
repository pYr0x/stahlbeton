//! Querkraft: Vergleich mit Handrechnungen, Gegenfälle und nicht geführte Nachweise.

mod common;

use common::{Case, close};
use stahlbeton::{Beam, CotSource, LeverSource, Output, Shear, ShearCase, Station, Status, design_beam};

const BOTTOM: [(f64, f64); 2] = [(-100.0, 450.0), (100.0, 450.0)];
const TOP: [(f64, f64); 2] = [(-100.0, 50.0), (100.0, 50.0)];
/// mm²/mm je cm²/m.
const CM2_M: f64 = 0.1;

/// Rechteck 300/500, C30/37, Lagen 50 mm vom Rand mit fester Fläche je Seite in cm².
fn rectangle(area: f64) -> Case {
    let case = Case::new("rechteck-300x500-c30").fixed(&BOTTOM, 50.0 * area).fixed(&TOP, 50.0 * area);
    case.web(2, 300.0, 36.0)
}

/// Wie [`rectangle`] mit Nationalem Anhang und voll verankerter Längsbewehrung.
fn german(area: f64) -> Case {
    rectangle(area).german(30.0, 2.9)
}

/// Verankerte Längsbewehrung in cm², auf beiden Seiten gleich.
fn anchored(mut case: Case, area: f64) -> Case {
    case.shear.asl = Some(vec![100.0 * area; 2 * case.forces[0].len()]);
    case
}

fn given(mut case: Case, cot: f64) -> Case {
    case.shear.cot_fixed = Some(vec![cot; case.forces[0].len()]);
    case
}

/// Vorhandene Bügel in cm²/m an jeder Station.
fn existing(mut case: Case, area: f64) -> Case {
    case.shear.asw = Some(vec![area * CM2_M; case.forces[0].len() * case.shear.axis.len()]);
    case
}

/// Plattenbalken 1800/300/600, Gurt 150, C30/37, EN ohne Nationalen Anhang, d = 530 mm auf
/// beiden Seiten. Die Lagen sind gesucht und an dieser Stelle noch leer.
fn tee() -> Case {
    let hull = [[-900.0, 0.0], [900.0, 0.0], [900.0, 150.0], [150.0, 600.0], [-150.0, 600.0], [-900.0, 150.0]];
    Case::new("rechteck-300x500-c30")
        .concrete(&[[0.0, 75.0, 1800.0, 150.0], [0.0, 375.0, 300.0, 450.0]], &hull)
        .layer(&[(-100.0, 530.0), (100.0, 530.0)])
        .layer(&[(-100.0, 70.0), (100.0, 70.0)])
        .web(2, 300.0, 0.0)
        .recommended(30.0)
}

/// Rechnerischer Bedarf und endgültige Bewehrung in cm²/m bei senkrechten Bügeln.
fn stirrups(station: &Station) -> (f64, f64) {
    let web = station.shear.webs[0];
    assert!(web.required[0] == web.required[1] && web.total[0] == web.total[1], "{web:?}");
    (web.required[0] / CM2_M, web.total[0] / CM2_M)
}

/// Nicht geführt heißt: Grund genannt, keine Zahl.
#[track_caller]
fn assert_open(station: &Station, case: ShearCase) {
    let Shear { z, d, cot_theta, v_rd_c, strut, webs, .. } = &station.shear;
    assert_eq!(station.shear.case, case);
    assert!(!case.is_checked());
    let stirrups = webs.iter().flat_map(|w| w.required.into_iter().chain(w.total));
    assert!([*z, *d, *cot_theta, *v_rd_c, *strut].into_iter().chain(stirrups).all(f64::is_nan), "{:?}", station.shear);
}

/// Prüft und zeigt Soll und Ist: `cargo test --test querkraft -- --nocapture`
#[track_caller]
fn compare(what: &str, found: f64, expected: f64) {
    println!("{what}: Soll {expected}, Ist {found:.4} ({:+.2} %)", 100.0 * (found / expected - 1.0));
    close(found, expected, 0.01);
}

// Vergleich mit Handrechnungen ------------------------------------------------------------

#[test]
fn rechteck_mit_nationalem_anhang() {
    let station = german(18.472).shear(0.0, 0.0, 343.25).one();
    let shear = &station.shear;
    assert_eq!((station.status, shear.case), (Status::Ok, ShearCase::Truss));
    assert_eq!((shear.z_source, shear.cot_source), (LeverSource::Substitute, CotSource::Concrete));
    compare("Rechteck NA, a_sw", stirrups(&station).0, 12.84);
    compare("Rechteck NA, cot θ", shear.cot_theta, 1.60);
    compare("Rechteck NA, z", shear.z, 384.0);
    compare("Rechteck NA, V_Rd,max bei diesem Winkel", 343.25 / shear.strut, 660.03);
}

/// V_Rd,c mit ρl = 2 %. Der Vergleichswert rechnet mit dem Exponenten 0,333 statt 1/3,
/// daher 0,14 % Unterschied.
#[test]
fn rechteck_mit_hoechstem_laengsbewehrungsgrad() {
    let station = anchored(german(18.472).shear(0.0, 0.0, 343.25), 36.944).one();
    compare("Rechteck NA, V_Rd,c bei ρl = 2 %", station.shear.v_rd_c / 1e3, 87.96);
}

#[test]
fn rechteck_ohne_nationalen_anhang_mit_vorgegebenem_winkel() {
    let mut case = rectangle(18.472).recommended(30.0).shear(0.0, 0.0, 343.25);
    case.shear.cover.fill(0.0);
    let station = given(case, 1.6).one();
    assert_eq!(station.shear.cot_source, CotSource::Given);
    compare("Rechteck EN, a_sw", stirrups(&station).0, 12.18);
    compare("Rechteck EN, z", station.shear.z, 405.0);
}

#[test]
fn plattenbalken_ohne_nationalen_anhang() {
    let station = tee().shear(0.0, 0.0, 450.0).one();
    assert_eq!(station.shear.cot_source, CotSource::Maximum);
    compare("Plattenbalken EN, a_sw", stirrups(&station).0, 8.68);
    compare("Plattenbalken EN, z", station.shear.z, 477.0);
    assert_eq!(station.shear.cot_theta, 2.5);
}

/// Knapp unter und über V_Rd,c = 62,517 kN wechselt der Bedarf, die Mindestbewehrung bleibt.
#[test]
fn plattenbalken_an_der_grenze_ohne_buegel() {
    let stations = tee().shear(0.0, 0.0, 62.51).shear(0.0, 0.0, 62.53).run();
    let [below, above] = &stations[..] else { panic!() };
    assert_eq!((below.shear.case, above.shear.case), (ShearCase::Concrete, ShearCase::Truss));
    compare("Plattenbalken EN, V_Rd,c", below.shear.v_rd_c / 1e3, 62.52);
    assert!((below.shear.v_rd_c / 1e3 - 62.517).abs() < 1e-3);
    let ((none, least), (need, total)) = (stirrups(below), stirrups(above));
    assert_eq!(none, 0.0);
    assert!(below.shear.cot_theta.is_nan() && below.shear.cot_source == CotSource::None);
    compare("Plattenbalken EN, a_sw bei 62,53 kN", need, 1.21);
    compare("Plattenbalken EN, Mindestbewehrung bei 62,51 kN", least, 2.63);
    compare("Plattenbalken EN, Mindestbewehrung bei 62,53 kN", total, 2.63);
}

/// V_Rd,max = 521,081 kN bei cot θ = 2,5: Darüber wird die Druckstrebe steiler.
#[test]
fn plattenbalken_an_der_grenze_der_flachen_druckstrebe() {
    let stations = tee().shear(0.0, 0.0, 521.07).shear(0.0, 0.0, 521.09).run();
    let [below, above] = [&stations[0].shear, &stations[1].shear];
    assert_eq!((below.cot_theta, below.cot_source), (2.5, CotSource::Maximum));
    assert_eq!(above.cot_source, CotSource::Strut);
    assert!(above.cot_theta < 2.5 && above.cot_theta > 2.499, "{}", above.cot_theta);
    assert!((521.07 / below.strut - 521.081).abs() < 1e-3);
    close(above.strut, 1.0, 1e-9);
    compare("Plattenbalken EN, V_Rd,max bei cot θ = 2,5", 521.07 / below.strut, 521.08);
}

/// V_Rd,max = 734,4 kN unter 45°. cot θ = 1,017 aus eigener Rechnung.
#[test]
fn rechteck_an_der_grenze_der_steilen_druckstrebe() {
    let stations = german(18.472).shear(0.0, 0.0, 734.3).shear(0.0, 0.0, 734.5).run();
    let [below, above] = &stations[..] else { panic!() };
    assert_eq!((below.status, below.shear.cot_source), (Status::Ok, CotSource::Strut));
    let u = 734.3 / 734.4;
    let expected = 1.0 / u + (1.0 / (u * u) - 1.0f64).sqrt();
    close(below.shear.cot_theta, expected, 1e-6);
    compare("Rechteck NA, cot θ bei 734,3 kN", below.shear.cot_theta, 1.0166);
    assert_eq!((above.status, above.shear.case), (Status::Strut, ShearCase::StrutFails));
    compare("Rechteck NA, V_Rd,max unter 45°", 734.5 / above.shear.strut, 734.4);
    assert!((734.5 / above.shear.strut - 734.4).abs() < 1e-3 && above.shear.strut > 1.0);
    // Ohne Lösung keine Bügelmenge, die Biegung bleibt gültig.
    assert!(above.shear.webs[0].required[0].is_nan() && above.shear.webs[0].total[0].is_nan());
    assert!(above.as_l.is_finite());
}

/// Ein vorgegebener Winkel wird nicht verändert. V_Rd,max = 755,568 kN.
#[test]
fn plattenbalken_mit_festen_45_grad() {
    let stations = given(tee().shear(0.0, 0.0, 755.56).shear(0.0, 0.0, 755.58), 1.0).run();
    assert_eq!((stations[0].status, stations[0].shear.cot_source), (Status::Ok, CotSource::Given));
    assert_eq!((stations[1].status, stations[1].shear.cot_theta), (Status::Strut, 1.0));
    compare("Plattenbalken EN, V_Rd,max unter 45°", 755.58 / stations[1].shear.strut, 755.57);
    // Flacher vorgegeben versagt die Strebe schon früher; der Kern steilt sie nicht auf.
    let flat = given(tee().shear(0.0, 0.0, 600.0), 2.5).one();
    assert_eq!((flat.status, flat.shear.cot_theta), (Status::Strut, 2.5));
    assert_eq!(tee().shear(0.0, 0.0, 600.0).one().status, Status::Ok);
}

/// Der Vergleichswert für V_Rd,c rechnet mit dem Exponenten 0,333 statt 1/3, daher 0,07 %
/// Unterschied.
#[test]
fn rechteck_mit_laengsdruck() {
    let station = anchored(german(19.335).shear(-500.0, 0.0, 343.25), 19.335).one();
    let shear = &station.shear;
    assert_eq!(shear.z_source, LeverSource::Substitute);
    compare("Rechteck NA mit Druck, a_sw", stirrups(&station).0, 11.27);
    compare("Rechteck NA mit Druck, cot θ", shear.cot_theta, 1.82);
    compare("Rechteck NA mit Druck, z", shear.z, 384.0);
    compare("Rechteck NA mit Druck, V_Rd,c", shear.v_rd_c / 1e3, 132.71);
    compare("Rechteck NA mit Druck, V_Rd,max bei diesem Winkel", 343.25 / shear.strut, 619.25);
}

// Gegenfälle aus eigener Rechnung ---------------------------------------------------------

/// Beim Aufreißen springt z vom Ersatzwert auf den kleineren Biegehebelarm.
#[test]
fn sprung_beim_aufreissen() {
    let stations = german(19.34).shear(-500.0, 60.0, 343.25).shear(-500.0, 65.0, 343.25).run();
    let [closed, cracked] = &stations[..] else { panic!() };
    assert_eq!(closed.shear.z_source, LeverSource::Substitute);
    close(closed.shear.z, 384.0, 1e-9);
    close(stirrups(closed).0, 11.27, 0.001);
    assert_eq!(cracked.shear.z_source, LeverSource::Bending);
    close(cracked.shear.z, 327.0, 0.003);
    close(stirrups(cracked).0, 13.72, 0.003);
}

/// α = 45°, Druckstrebe unter 45° zu 90 % ausgenutzt: Sie hält bis cot θ = 1,203. Die
/// Formel für senkrechte Bügel ergäbe 1,595.
#[test]
fn geneigte_buegel_steilen_nach_ihrer_eigenen_formel_auf() {
    let full = 300.0 * 384.0 * 0.75 * 17.0 / 1e3; // V_Rd,max bei cot θ = cot α = 1
    let station = german(19.0).inclined(45.0, 0).shear(0.0, 0.0, 0.9 * full).one();
    assert_eq!(station.shear.cot_source, CotSource::Strut);
    close(station.shear.cot_theta, 1.203, 5e-4);
    close(station.shear.strut, 1.0, 1e-9);
    // a_sw = V/(z·fywd·(cot θ + 1)·sin 45°), nur für das wirkende Vorzeichen.
    let need = 0.9 * full * 1e3 / (384.0 * 500.0 / 1.15 * 2.2034 * 0.5f64.sqrt());
    close(station.shear.webs[0].required[0], need, 1e-4);
    assert_eq!(station.shear.webs[0].required[1], 0.0);
    let over = german(19.0).inclined(45.0, 0).shear(0.0, 0.0, 1.0001 * full).one();
    assert_eq!(over.status, Status::Strut);
}

/// Bei fester Verlegerichtung ist nur ein Vorzeichen von V anrechenbar.
#[test]
fn geneigte_buegel_zaehlen_nur_fuer_ein_vorzeichen() {
    let both = |case: Case| case.shear(0.0, 0.0, 300.0).shear(0.0, 0.0, -300.0);
    let design = both(german(19.0).inclined(60.0, 0)).run();
    let [right, left] = [design[0].shear.webs[0], design[1].shear.webs[0]];
    assert_eq!((right.required[0], right.total[0]), (left.required[1], left.total[1]));
    assert_eq!((right.required[1], left.required[0]), (0.0, 0.0));
    let area = right.required[0] / CM2_M;

    for (lay, expected) in [(1, [Status::Ok, Status::Stirrups]), (2, [Status::Stirrups, Status::Ok])] {
        let check = existing(both(german(19.0).inclined(60.0, lay)), 1.01 * area).run();
        assert_eq!([check[0].status, check[1].status], expected, "Verlegerichtung {lay}");
    }
    // Ohne Verlegerichtung bleibt der Nachweis offen, senkrecht spielt sie keine Rolle.
    let unknown = existing(both(german(19.0).inclined(60.0, 0)), 5.0 * area).run();
    unknown.iter().for_each(|s| assert_open(s, ShearCase::UnknownLay));
    let vertical = existing(both(german(19.0)), 5.0 * area).run();
    assert!(vertical.iter().all(|s| s.status == Status::Ok));
    // Reicht der Beton, zählt nur die Mindestmenge, gleich in welcher Richtung.
    let small = existing(german(19.0).inclined(60.0, 0).shear(0.0, 0.0, 40.0), 2.5).one();
    assert_eq!((small.status, small.shear.case), (Status::Ok, ShearCase::Concrete));
}

#[test]
fn vorhandene_buegel_werden_nachgewiesen() {
    let check = |v: f64, area: f64| existing(german(18.472).shear(0.0, 0.0, v), area).one();
    // Erforderlich sind 12,845 cm²/m, mindestens 2,784 cm²/m.
    assert_eq!(check(343.25, 12.85).status, Status::Ok);
    let few = check(343.25, 12.83);
    assert_eq!((few.status, few.shear.case), (Status::Stirrups, ShearCase::TooFewStirrups));
    close(stirrups(&few).0, 12.845, 1e-4);
    assert!(few.as_l.is_finite());
    for v in [0.0, 40.0] {
        assert_eq!(check(v, 2.79).status, Status::Ok, "V = {v}");
        assert_eq!(check(v, 2.77).status, Status::Stirrups, "V = {v}");
    }
}

/// Platte mit b/h > 5: keine Mindestbewehrung unter V_Rd,c, darüber das 0,6-Fache.
#[test]
fn zwei_werte_der_mindestbewehrung() {
    let mut case = german(5.0);
    case.shear.rho_w_min = [0.0, 0.6 * 0.16 * 2.9 / 500.0];
    let stations = case.shear(0.0, 0.0, 55.0).shear(0.0, 0.0, 56.0).shear(0.0, 0.0, 0.0).run();
    assert_eq!((stations[2].shear.case, stirrups(&stations[2])), (ShearCase::Unloaded, (0.0, 0.0)));
    assert_eq!(stirrups(&stations[0]), (0.0, 0.0));
    let (need, total) = stirrups(&stations[1]);
    close(total, 0.6 * 2.784, 1e-9);
    assert!(need > 0.0 && need < total);
}

/// Eine gebogene Station: z aus der Biegung, begrenzt durch d − c_v,l − 30 mm.
#[test]
fn hebelarm_aus_der_biegung() {
    let case = || Case::new("rechteck-300x500-c30").layer(&BOTTOM).german(30.0, 2.9);
    let large = case().web(2, 300.0, 20.0).shear(0.0, 300.0, 200.0).one();
    assert_eq!(large.shear.z_source, LeverSource::Bending);
    close(large.shear.z, large.z_arm, 1e-6);
    assert!(large.shear.phi < 0.1);
    close(large.shear.d, 450.0, 1e-9);
    let limited = case().web(2, 300.0, 36.0).shear(0.0, 100.0, 200.0).one();
    assert_eq!(limited.shear.z_source, LeverSource::Limit);
    close(limited.shear.z, 384.0, 1e-9);
    assert!(limited.z_arm > 384.0);
}

/// Maßgebend ist die Richtung der Resultierenden, nicht die der Nulllinie.
#[test]
fn winkelquerschnitt_mit_gekippter_nulllinie() {
    let angle = || {
        let hull = [[0.0, 0.0], [750.0, 0.0], [750.0, 150.0], [250.0, 600.0], [0.0, 600.0]];
        Case::new("rechteck-300x500-c30")
            .concrete(&[[125.0, 300.0, 250.0, 600.0], [500.0, 75.0, 500.0, 150.0]], &hull)
            .fixed(&[(50.0, 550.0), (200.0, 550.0)], 900.0)
            .german(30.0, 2.9)
            .web(2, 250.0, 20.0)
    };
    let station = angle().shear(0.0, 200.0, 150.0).one();
    // Ohne N und Mz liegt das Kräftepaar in Richtung V_z, und es gilt z = My/T.
    let tension: f64 = station.bars.iter().map(|b| b.area * b.sigma.max(0.0)).sum();
    close(station.shear.z, 200e6 / tension, 1e-6);
    assert!(station.shear.phi < 1e-3, "φ = {}", station.shear.phi);
    let tilt = station.plane.kappa_z.atan2(station.plane.kappa_y).to_degrees().abs();
    assert!((tilt - 30.0).abs() < 0.5, "Nulllinie um {tilt}° gekippt");
    close(station.shear.z, 472.0, 0.003);
    close(station.z_arm, 410.0, 0.003);
    close(station.z_arm, station.shear.z * tilt.to_radians().cos(), 1e-4);
    // Mit Druck liegt es schräg, bleibt aber unter 10°.
    let skew = angle().shear(-400.0, 250.0, 150.0).one();
    assert_eq!((skew.shear.case, skew.shear.z_source), (ShearCase::Truss, LeverSource::Bending));
    assert!((skew.shear.phi - 6.9).abs() < 0.1, "φ = {}", skew.shear.phi);
}

/// Um 90° gedreht trägt V_y mit My statt Mz dasselbe.
#[test]
fn gedrehter_querschnitt_liefert_dasselbe() {
    let hull = [[-250.0, 0.0], [250.0, 0.0], [250.0, 300.0], [-250.0, 300.0]];
    let turned = |n: f64, mz: f64, vy: f64| {
        let mut case = Case::new("rechteck-300x500-c30")
            .concrete(&[[0.0, 150.0, 500.0, 300.0]], &hull)
            .fixed(&[(200.0, 50.0), (200.0, 250.0)], 900.0)
            .fixed(&[(-200.0, 50.0), (-200.0, 250.0)], 500.0)
            .german(30.0, 2.9)
            .web(1, 300.0, 0.0)
            .actions([n, 0.0, mz, vy, 0.0, 0.0]);
        case.shear.cover = vec![40.0, 25.0];
        case.shear.asl = Some(vec![1000.0, 1800.0]);
        case.one()
    };
    let upright = |n: f64, my: f64, vz: f64| {
        let mut case = Case::new("rechteck-300x500-c30")
            .fixed(&BOTTOM, 900.0)
            .fixed(&TOP, 500.0)
            .german(30.0, 2.9)
            .web(2, 300.0, 0.0)
            .actions([n, my, 0.0, 0.0, vz, 0.0]);
        case.shear.cover = vec![40.0, 25.0];
        case.shear.asl = Some(vec![1000.0, 1800.0]);
        case.one()
    };
    // Mz > 0 drückt die Seite mit positivem y, My > 0 zieht die mit positivem z.
    for (n, moment, v) in [
        (-100.0, 150.0, 200.0),
        (-100.0, -100.0, -200.0),
        (-100.0, 0.0, 250.0),
        (-100.0, 0.0, 30.0),
        (-900.0, 20.0, 250.0),
        (-900.0, -20.0, 250.0),
    ] {
        let (a, b) = (turned(n, -moment, v).shear, upright(n, moment, v).shear);
        assert_eq!((a.case, a.z_source, a.cot_source), (b.case, b.z_source, b.cot_source), "N = {n}, M = {moment}");
        for (a, b) in [(a.z, b.z), (a.d, b.d), (a.v_rd_c, b.v_rd_c), (a.strut, b.strut)] {
            close(a, b, 2e-3);
        }
        close(a.webs[0].total[0], b.webs[0].total[0], 2e-3);
    }
}

/// Die Obergrenze zieht das Verlegemaß der gedrückten Seite ab. My > 0 drückt oben.
#[test]
fn verlegemass_zaehlt_an_der_druckseite() {
    let (top, bottom) = (450.0 - 40.0 - 30.0, 450.0 - 2.0 * 25.0);
    for (n, my, expected) in [(-800.0, 10.0, top), (-800.0, -10.0, bottom), (-800.0, 0.0, top)] {
        let mut case = german(19.0).shear(n, my, 200.0);
        case.shear.cover = vec![40.0, 25.0];
        close(case.one().shear.z, expected, 1e-9);
    }
    // Dasselbe mit Biegehebelarm, der über der Obergrenze liegt.
    for (my, expected) in [(60.0, top), (-60.0, bottom)] {
        let mut case = Case::new("rechteck-300x500-c30").layer(&BOTTOM).layer(&TOP).german(30.0, 2.9);
        case = case.web(2, 300.0, 0.0).shear(0.0, my, 200.0);
        case.shear.cover = vec![40.0, 25.0];
        let shear = case.one().shear;
        assert_eq!(shear.z_source, LeverSource::Limit);
        close(shear.z, expected, 1e-9);
    }
}

/// V_Rd,c rechnet mit der Breite der Zugzone, das Fachwerk mit der kleinsten Breite zwischen
/// den Gurten, die Mindestbewehrung mit der größeren von beiden.
#[test]
fn zwei_stegbreiten() {
    let act = |bw: f64, tension: f64| {
        let mut case = german(19.0).shear(0.0, 0.0, 200.0);
        (case.shear.bw, case.shear.bw_tension) = (vec![bw], vec![tension]);
        case.one().shear
    };
    let (base, narrow, wide) = (act(300.0, 300.0), act(300.0, 250.0), act(300.0, 400.0));
    close(narrow.v_rd_c, base.v_rd_c * 250.0 / 300.0, 1e-9);
    assert_eq!((narrow.z, narrow.cot_theta, narrow.strut), (base.z, base.cot_theta, base.strut));
    assert_eq!(narrow.webs, base.webs);
    assert_eq!(wide.webs[0].required, base.webs[0].required);
    let small = act(250.0, 300.0);
    close(small.v_rd_c, base.v_rd_c, 1e-9);
    assert!(small.strut * small.cot_theta.recip() > base.strut * base.cot_theta.recip());
    let mut quiet = german(19.0).shear(0.0, 0.0, 10.0);
    (quiet.shear.bw, quiet.shear.bw_tension) = (vec![250.0], vec![400.0]);
    close(quiet.one().shear.webs[0].total[0], 0.16 * 2.9 / 500.0 * 400.0, 1e-9);
}

/// Was das Netz nicht auflöst, gilt als M = 0. Ein Rundungsrest im Moment darf weder die
/// Zugseite festlegen noch die Druckstrebe versagen lassen.
#[test]
fn verschwindende_biegung_zaehlt_wie_keine() {
    let act = |n: f64, my: f64| {
        let case = Case::new("rechteck-300x500-c30").layer(&BOTTOM).layer(&[(-100.0, 90.0), (100.0, 90.0)]);
        case.german(30.0, 2.9).web(2, 300.0, 20.0).shear(n, my, 200.0).one()
    };
    let none = act(0.0, 0.0);
    close(none.shear.z, 0.9 * 410.0, 1e-9);
    for my in [1e-12, -1e-12, 1e-9, 1e-6, 1e-3, -1e-3, 0.1] {
        for n in [0.0, -1e-3, 1e-3] {
            let station = act(n, my);
            assert_eq!(
                (station.status, station.shear.z_source),
                (Status::Ok, LeverSource::Substitute),
                "N = {n}, M = {my}"
            );
            close(station.shear.z, none.shear.z, 1e-9);
            close(station.shear.webs[0].required[0], none.shear.webs[0].required[0], 1e-4);
        }
    }
    assert_ne!(act(0.0, 5.0).shear.z_source, LeverSource::Substitute);
}

/// Oben liegen die Stäbe tiefer als unten: Bei M = 0 gilt die ungünstigere Seite, sonst
/// die gezogene.
#[test]
fn ohne_moment_gilt_die_unguenstigere_seite() {
    let case = |top: bool, my: f64| {
        let mut case = Case::new("rechteck-300x500-c30").fixed(&BOTTOM, 900.0);
        if top {
            case = case.fixed(&[(-100.0, 100.0), (100.0, 100.0)], 900.0);
        }
        let mut case = case.german(30.0, 2.9).web(2, 300.0, 20.0).shear(-800.0, my, 250.0);
        case.shear.asl = Some(vec![0.0, 1800.0]);
        case.one().shear
    };
    // d = 450 mm unten und 400 mm oben gezogen.
    let both = case(true, 0.0);
    close(both.z, 0.9 * 400.0, 1e-9);
    let (bottom, top) = (case(true, 10.0), case(true, -10.0));
    close(bottom.z, 0.9 * 450.0, 1e-9);
    close(top.z, 0.9 * 400.0, 1e-9);
    assert!(top.v_rd_c < bottom.v_rd_c && both.v_rd_c == top.v_rd_c);
    // Eine Seite ohne Bewehrung kann nicht der Zuggurt sein.
    close(case(false, 0.0).z, 0.9 * 450.0, 1e-9);
    assert_eq!(case(false, -10.0).case, ShearCase::NoChord);
}

/// Bei reinem Zug liegt der Hebelarm höchstens zwischen den Lagen.
#[test]
fn reiner_zug() {
    let inner = [[(-100.0, 350.0), (100.0, 350.0)], [(-100.0, 150.0), (100.0, 150.0)]];
    let case = |layers: &[[(f64, f64); 2]], my: f64| {
        let case = layers.iter().fold(Case::new("rechteck-300x500-c30"), |case, layer| case.layer(layer));
        case.german(30.0, 2.9).web(2, 300.0, 36.0).shear(300.0, my, 100.0).one()
    };
    let station = case(&inner, 0.0);
    assert_eq!((station.shear.case, station.shear.z_source), (ShearCase::Truss, LeverSource::Substitute));
    close(station.shear.z, 200.0, 1e-9);
    // Zug genau in der einzigen Lage: M = 300 kN · 0,20 m.
    assert_open(&case(&[BOTTOM], 60.0), ShearCase::NoLever);
}

/// V_Rd,c sinkt bei Längszug, cot θ endet bei 1,0.
#[test]
fn laengszug_mindert_den_betonanteil() {
    let [none, pulled] = [0.0, 300.0].map(|n| german(19.0).shear(n, 0.0, 200.0).one().shear);
    close(none.v_rd_c - pulled.v_rd_c, 0.12 * 2.0 * 300.0 * 450.0, 1e-9);
    let strong = german(60.0).shear(1500.0, 0.0, 700.0).one().shear;
    assert_eq!((strong.cot_theta, strong.cot_source, strong.v_rd_c), (1.0, CotSource::Minimum, 0.0));
}

// Nicht geführte Fälle --------------------------------------------------------------------

#[test]
fn nicht_gefuehrte_faelle_nennen_den_grund() {
    let two = || german(19.0).web(1, 500.0, 36.0);
    let act = |case: Case, my: f64, mz: f64, vy: f64, vz: f64, mt: f64| case.actions([0.0, my, mz, vy, vz, mt]).one();
    assert_open(&act(two(), 50.0, 0.0, 10.0, 100.0, 0.0), ShearCase::BothDirections);
    assert_open(&act(two(), 50.0, 0.0, 0.0, 100.0, 5.0), ShearCase::Torsion);
    assert_open(&act(two(), 50.0, 0.0, 0.0, 0.0, 5.0), ShearCase::Torsion);
    assert_open(&act(german(19.0), 50.0, 0.0, 10.0, 0.0, 0.0), ShearCase::NoWeb);
    assert_open(&act(german(19.0).web(2, 300.0, 36.0), 50.0, 0.0, 0.0, 10.0, 0.0), ShearCase::SeveralWebs);
    assert_open(&act(Case::new("rechteck-300x500-c30"), 0.0, 0.0, 0.0, 10.0, 0.0), ShearCase::NoWeb);
    // Ohne Bewehrung gibt es keinen Zuggurt.
    let plain = Case::new("rechteck-300x500-c30").german(30.0, 2.9).web(2, 300.0, 36.0);
    assert_open(&plain.shear(-500.0, 0.0, 10.0).one(), ShearCase::NoChord);
    // Die Biegung versagt: Ihr Status bleibt.
    let weak = act(german(5.0), 500.0, 0.0, 0.0, 10.0, 0.0);
    assert_eq!(weak.status, Status::NoEquilibrium);
    assert_open(&weak, ShearCase::NoBending);
    // cot θ ≤ 1,60 bei V = 343,25 kN.
    for cot in [0.99, 1.61, 3.5] {
        let station = given(german(19.0).shear(0.0, 0.0, 343.25), cot).one();
        assert_open(&station, ShearCase::GivenAngle);
        assert_eq!(station.status, Status::Ok);
    }
    assert_eq!(given(german(19.0).shear(0.0, 0.0, 343.25), 1.2).one().shear.cot_theta, 1.2);
}

/// V ≤ V_Rd,c genügt nur ohne Torsion.
#[test]
fn kleine_querkraft_mit_und_ohne_torsion() {
    let act = |mt: f64| german(19.0).actions([0.0, 0.0, 0.0, 0.0, 40.0, mt]).one();
    assert_eq!(act(0.0).shear.case, ShearCase::Concrete);
    assert_open(&act(1.0), ShearCase::Torsion);
}

/// Bis 10° zählt der Anteil von z in Richtung der Querkraft, darüber ist nichts geführt.
#[test]
fn schraeger_hebelarm() {
    let act = |mz: f64| {
        let mut case = german(19.0).actions([0.0, 150.0, mz, 0.0, 150.0, 0.0]);
        case.shear.cover.fill(0.0);
        case.one()
    };
    let (mut below, mut above) = (0, 0);
    for mz in 0..60 {
        let station = act(f64::from(mz));
        // Ohne Normalkraft liegt das Kräftepaar in Richtung des Moments.
        let phi = (f64::from(mz) / 150.0).atan().to_degrees();
        assert!((station.shear.phi - phi).abs() < 0.01, "φ = {} statt {phi}", station.shear.phi);
        if phi < 10.0 {
            assert_eq!((station.shear.case, station.shear.z_source), (ShearCase::Truss, LeverSource::Bending));
            let tension: f64 = station.bars.iter().map(|b| b.area * b.sigma.max(0.0)).sum();
            close(station.shear.z, 150e6 / tension, 1e-5);
            below += 1;
        } else {
            assert_open(&station, ShearCase::SkewLever);
            above += 1;
        }
    }
    assert!(below > 20 && above > 20);
}

// Ausgabe ---------------------------------------------------------------------------------

#[test]
fn ausgabepuffer_melden_was_offen_ist() {
    let case = german(19.0)
        .shear(0.0, 0.0, 0.0)
        .shear(0.0, 50.0, 40.0)
        .shear(0.0, 50.0, -343.25)
        .actions([0.0, 50.0, 0.0, 0.0, 100.0, 5.0])
        .shear(0.0, 50.0, 900.0);
    let n = 5;
    let [mut cov, mut as_l, mut z, mut d, mut phi] = std::array::from_fn(|_| vec![-1.0; n]);
    let [mut cot, mut vrd_c, mut strut, mut old] = std::array::from_fn(|_| vec![-1.0; n]);
    let [mut required, mut total] = std::array::from_fn(|_| vec![-1.0; 2 * n]);
    let [mut status, mut open, mut kind, mut z_source, mut cot_source] = std::array::from_fn(|_| vec![99u8; n]);
    old.clear();
    let out = Output {
        out_as_l: Some(&mut as_l),
        out_as_l_cov: Some(&mut cov),
        out_asw: Some(&mut old),
        out_status: Some(&mut status),
        out_unverified: Some(&mut open),
        out_shear_case: Some(&mut kind),
        out_shear_z: Some(&mut z),
        out_shear_d: Some(&mut d),
        out_shear_z_source: Some(&mut z_source),
        out_shear_phi: Some(&mut phi),
        out_cot_theta: Some(&mut cot),
        out_cot_theta_source: Some(&mut cot_source),
        out_vrd_c: Some(&mut vrd_c),
        out_strut: Some(&mut strut),
        out_webs_asw_req: Some(&mut required),
        out_webs_asw: Some(&mut total),
        ..Output::default()
    };
    design_beam(&case.input(), out).unwrap();
    assert_eq!(kind, [0, 1, 2, 13, 3]);
    assert_eq!(status, [0, 0, 0, 0, 2]);
    // 4: Querkraft geprüft, die zusätzliche Längszugkraft fehlt.
    assert_eq!(open, [0, 4, 4, 3, 4]);
    assert_eq!(cov[0], as_l[0]);
    assert!(cov[1..].iter().all(|v| v.is_nan()) && as_l.iter().all(|v| v.is_finite()));
    let same = |a: f64, b: f64| a == b || (a.is_nan() && b.is_nan());
    for (i, s) in case.run().iter().enumerate() {
        let shear = &s.shear;
        let pairs = [
            (z[i], shear.z),
            (d[i], shear.d),
            (phi[i], shear.phi),
            (cot[i], shear.cot_theta),
            (vrd_c[i], shear.v_rd_c),
            (strut[i], shear.strut),
            (required[2 * i], shear.webs[0].required[0]),
            (required[2 * i + 1], shear.webs[0].required[1]),
            (total[2 * i], shear.webs[0].total[0]),
            (total[2 * i + 1], shear.webs[0].total[1]),
        ];
        assert!(pairs.iter().all(|&(a, b)| same(a, b)), "Station {i}: {pairs:?}");
        assert_eq!((z_source[i], cot_source[i]), (shear.z_source as u8, shear.cot_source as u8));
    }
}

/// Die Querkraft ändert an der Biegebemessung nichts.
#[test]
fn biegung_bleibt_unveraendert() {
    let loads = [(0.0, 150.0), (-400.0, 200.0), (300.0, 40.0)];
    let design = |webs: bool| {
        let case = Case::new("rechteck-300x500-c30").layer(&BOTTOM).layer(&TOP);
        let case = if webs { case.german(30.0, 2.9).web(2, 300.0, 36.0) } else { case };
        loads.iter().fold(case, |case, &(n, m)| case.shear(n, m, 100.0)).run()
    };
    for (with, without) in design(true).iter().zip(design(false)) {
        assert!(with.shear.case.is_checked() && !without.shear.case.is_checked());
        assert_eq!((&with.bars, with.plane), (&without.bars, without.plane));
        assert_eq!(with.z_arm.to_bits(), without.z_arm.to_bits());
    }
}

#[test]
fn bericht_zur_querkraft() {
    let text = |case: &Case| {
        let input = case.input();
        let beam = Beam::new(&input).unwrap();
        beam.report(&beam.stations().collect::<Vec<_>>())
    };
    let contains = |text: &str, parts: &[&str]| {
        for part in parts {
            assert!(text.contains(part), "„{part}“ fehlt:\n{text}");
        }
    };
    let beam = text(&german(19.0).shear(0.0, 0.0, 343.25).shear(0.0, 0.0, 40.0).shear(0.0, 0.0, 735.0));
    contains(
        &beam,
        &[
            "Vz = 343,2 kN",
            "Keine Biegung, keine Normalkraft.",
            "Bügel 12,84 cm²/m erforderlich",
            "z = 384 mm (Ersatzwert",
            "cot θ = 1,60 (begrenzt durch den Betontraganteil)",
            "V ≤ V_Rd,c, rechnerisch keine Bügel, Mindestbewehrung 2,78 cm²/m",
            "Druckstrebe versagt, V = 735,00 kN > V_Rd,max = 734,40 kN bei cot θ = 1,00",
            "Die zusätzliche Längszugkraft aus Querkraft fehlt",
            "nach 8.5 verankert",
        ],
    );
    assert!(!beam.contains("nicht nachgewiesen"), "{beam}");
    let open =
        text(&german(19.0).actions([0.0, 150.0, 40.0, 0.0, 100.0, 0.0]).actions([0.0, 50.0, 0.0, 0.0, 50.0, 5.0]));
    contains(&open, &["mehr als 10° schräg zur Querkraft (φ = 14,9°)", "Torsion wirkt", "nicht nachgewiesen"]);
    let skew = text(&german(19.0).actions([0.0, 150.0, 15.0, 0.0, 100.0, 0.0]));
    contains(&skew, &["Hebelarm φ = 5,7° schräg"]);
    let wrong = text(&existing(german(19.0).inclined(45.0, 2).shear(0.0, 0.0, 300.0), 30.0));
    contains(&wrong, &["oberes Ende näher am Stabanfang", "falsch geneigt und nicht angerechnet"]);
}
