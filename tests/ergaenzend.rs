//! Eigene Vergleichsrechnungen am Rechteck 300/500, Lagen 50 mm vom Rand.

mod common;

use common::{CM2, Case, INF, close, total};
use stahlbeton::{Beam, Governing, Station, Status};

const BOTTOM: [(f64, f64); 2] = [(-100.0, 450.0), (100.0, 450.0)];
const TOP: [(f64, f64); 2] = [(-100.0, 50.0), (100.0, 50.0)];

/// Unten und oben je eine gesuchte Lage, mit Abzug des verdrängten Betons.
fn rectangle(name: &str) -> Case {
    Case::new(name).with_displaced().layer(&BOTTOM).layer(&TOP)
}

fn c30() -> Case {
    rectangle("rechteck-300x500-c30")
}

#[test]
fn zentrischer_druck() {
    let station = c30().load(-3500.0, 0.0, 0.0).one();
    close(total(&station), 24.80, 0.001);
    close(station.plane.eps0, -0.002, 1e-6);
    assert!(station.plane.kappa_y.abs() * 500.0 < 1e-6);
    assert_eq!(station.governing, Governing::FullCompression);
}

#[test]
fn zentrischer_zug() {
    let case = c30().load(500.0, 0.0, 0.0);
    let station = case.one();
    close(total(&station), 10.95, 0.001);
    let layers = case.layers(&station);
    close(layers[0], layers[1], 1e-3);
    assert_eq!(station.governing, Governing::SteelStrain);
}

#[test]
fn zug_mit_kleiner_ausmitte() {
    let case = c30().load(500.0, 30.0, 0.0);
    let layers = case.layers(&case.one());
    close(layers[0], 7.12, 0.002);
    close(layers[1], 3.83, 0.002);
}

/// Auch unter der Kraft einer einzelnen Betonfaser (hier 0,9 kN) zählt die wirkliche Last.
#[test]
fn kleine_zugkraft_wird_nicht_aufgerundet() {
    let case = |n: f64| c30().load(n, 0.0, 0.0);
    close(total(&case(0.05).one()), total(&case(500.0).one()) * 1e-4, 1e-4);
    let mut limited = case(0.05);
    limited.bars_as_max.fill(0.05);
    assert_eq!(limited.one().status, Status::Ok);
}

/// Ohne Druckzone gibt es keinen Hebelarm, auch keinen aus Rundungsresten.
#[test]
fn zug_ohne_druckzone_hat_keinen_hebelarm() {
    let fixed = Case::new("rechteck-300x500-c30").fixed(&BOTTOM, 700.0).fixed(&TOP, 700.0);
    for case in [c30(), fixed] {
        let case = (0..90).fold(case, |case, m| case.load(500.0, f64::from(m), 0.0));
        for (m, Station { status, x, z_arm, .. }) in case.run().iter().enumerate() {
            assert_eq!(*status, Status::Ok);
            let plausible = if *x > 0.0 { !(*z_arm < 400.0 || *z_arm > 450.0) } else { z_arm.is_nan() };
            assert!(plausible, "M = {m}: z = {z_arm} mm, x = {x} mm");
        }
    }
}

#[test]
fn ohne_last_keine_bewehrung() {
    let station = c30().load(0.0, 0.0, 0.0).one();
    assert_eq!((total(&station), station.governing), (0.0, Governing::Unloaded));
}

#[test]
fn beton_traegt_allein() {
    for case in [c30(), c30().beam(0.45)] {
        let station = case.load(-1000.0, 100.0, 0.0).one();
        assert_eq!((total(&station), station.governing), (0.0, Governing::Sufficient));
    }
}

/// Fehlt `displaced_concrete`, wird der verdrängte Beton abgezogen.
#[test]
fn abzug_des_verdraengten_betons_ist_voreinstellung() {
    let load = |case: Case| case.grouped(&[0, 0]).load(-1785.0, 382.0, 0.0);
    let case = load(rectangle("rechteck-300x500-c30-ohne-verfestigung"));
    close(total(&case.one()), 36.30, 0.001);
    let full = Case { displaced_concrete: Some(1.0), ..case };
    close(total(&full.one()), 36.30, 0.001);
}

/// Ohne Grenzdehnung und Verfestigung steht der Stahl immer bei fyd: M = T·(d − 0,416·x).
#[test]
fn waagerechter_stahlast_ohne_grenzdehnung() {
    let mut case = Case::new("rechteck-300x500-c30-ohne-verfestigung").layer(&BOTTOM);
    (case.eps[2], case.laws[3][1]) = (INF, INF);
    for moment in [2.0, 20.0, 200.0] {
        let case = case.clone().load(0.0, moment, 0.0);
        let block = 0.8095 * 300.0 * 17.0;
        let mut x = 0.0;
        for _ in 0..50 {
            x = moment * 1e6 / (block * (450.0 - 0.416 * x));
        }
        // Bei kleinen Momenten begrenzen erst die rechnerischen 100 ‰ die Dehnung.
        close(total(&case.one()), block * x / (500.0 / 1.15) / 100.0, 3e-3);
        let input = case.input();
        let beam = Beam::new(&input).unwrap();
        let text = beam.report(&beam.stations().collect::<Vec<_>>());
        assert!(!text.contains("Grenzdehnung"), "{text}");
    }
}

/// C90/105: Der Stahl fließt im Druck, bevor der Beton εc2 = 2,6 ‰ erreicht.
#[test]
fn hoechstfester_beton() {
    let case = Case::new("rechteck-300x500-c90").layer(&BOTTOM).layer(&TOP);
    // Eigene Rechnung mit der Potenzkurve. Die kubische Näherung der Testeingabe ergibt 48,45.
    close(total(&case.clone().grouped(&[0, 0]).load(-3500.0, 700.0, 0.0).one()), 48.72, 0.01);
    let mut case = case.with_displaced();
    for i in 0..60 {
        let i = f64::from(i);
        case = case.load(-8000.0 + 140.0 * i, 12.0 * i, 5.0 * (i % 7.0));
    }
    assert!(case.run().iter().all(|s| s.status == Status::Ok));
}

/// Verfestigung im Zug wie in der Norm, im Druck nicht.
#[test]
fn hochfester_beton() {
    let case = rectangle("rechteck-300x500-c55").grouped(&[0, 0]).load(-2500.0, 500.0, 0.0);
    close(total(&case.one()), 34.33, 0.002);
    let without = Case { displaced_concrete: Some(0.0), ..case };
    close(total(&without.one()), 32.36, 0.002);
}

#[test]
fn freie_lagen_sparen_gegenueber_gekoppelten() {
    let case = rectangle("rechteck-300x500-c30-ohne-verfestigung").load(-1785.0, 382.0, 0.0);
    let column = Case { displaced_concrete: Some(0.0), ..case };
    let layers = column.layers(&column.one());
    close(layers[0], 5.75, 0.005);
    close(layers[1], 20.45, 0.005);
    let beam = column.beam(0.45);
    let layers = beam.layers(&beam.one());
    close(layers[0], 3.08, 0.005);
    close(layers[1], 24.91, 0.005);
}

#[test]
fn nachweis_liefert_den_tragfaehigkeitsfaktor() {
    let check = |area| {
        Case::new("rechteck-300x500-c30-ohne-verfestigung")
            .fixed(&BOTTOM, area)
            .fixed(&TOP, area)
            .load(-1785.0, 382.0, 0.0)
            .one()
    };
    let exact = check(1751.5 / 2.0);
    close(exact.capacity, 1.0, 1e-3);
    let more = check(1000.0);
    assert!(more.status == Status::Ok && more.capacity > 1.05, "{more:?}");
    let less = check(700.0);
    assert!(less.status == Status::NoEquilibrium && less.capacity < 0.95, "{less:?}");
    assert!(less.as_l.is_nan());
}

#[test]
fn nachweis_ohne_last_ist_unbegrenzt() {
    let station = Case::new("rechteck-300x500-c30").fixed(&BOTTOM, 500.0).load(0.0, 0.0, 0.0).one();
    assert_eq!((station.status, station.capacity), (Status::Ok, f64::INFINITY));
}

#[test]
fn hoechstwert_reicht_nicht() {
    let case = Case::new("rechteck-300x500-c30").layer_up_to(&BOTTOM, 300.0).load(0.0, 200.0, 0.0);
    let station = case.one();
    assert_eq!((station.status, station.governing), (Status::MaxArea, Governing::MaxArea));
    assert!(station.as_l.is_nan() && station.layer_factor[0].is_nan());
}

/// Die lineare x/d-Bedingung allein ließe 1,78 cm² nur oben zu, bei x/d = 0,50.
#[test]
fn stark_gedrueckter_balken_scheitert_an_der_xd_grenze() {
    let case = c30().load(-1000.0, 160.0, 0.0);
    close(total(&case.one()), 1.01, 0.01);
    let station = case.beam(0.45).one();
    assert_eq!((station.status, station.governing), (Status::NoEquilibrium, Governing::DepthLimit));
}

/// Reicht das Vorhandene, ist ein zu großes x/d nur ein Hinweis. Jede Zulage hält die
/// Grenze im Grenzzustand ein, nötigenfalls mit Reserve.
///
/// Von Hand bei x = 0,45 · 450 mm: Beton 836 kN, unten 3000 mm² · 436,8 MPa = 1310 kN.
/// Oben fehlen 474 kN / (435,2 − 17) MPa = 11,34 cm².
#[test]
fn xd_grenze_mit_grundbewehrung() {
    let case = Case::new("rechteck-300x500-c30").with_displaced().beam(0.45).fixed(&BOTTOM, 1500.0).layer(&TOP);
    let case = (0..50).fold(case, |case, i| case.load(0.0, 300.0 + 5.0 * f64::from(i), 0.0));
    let (mut hints, mut reserves, mut designed) = (0, 0, 0);
    for (i, station) in case.run().iter().enumerate() {
        let top = case.layers(station)[1];
        if top == 0.0 {
            assert_eq!((station.status, station.governing), (Status::Ok, Governing::DepthLimit));
            hints += 1;
        } else if station.capacity.is_finite() {
            close(top, 11.34, 0.003);
            // Dieselbe Bewehrung als vorhandene nachgewiesen.
            let check = Case::new("rechteck-300x500-c30").with_displaced().beam(0.45).fixed(&BOTTOM, 1500.0);
            let check = check.fixed(&TOP, top * CM2 / 2.0).load(0.0, 300.0 + 5.0 * i as f64, 0.0).one();
            assert_eq!((check.status, check.governing), (Status::Ok, Governing::Sufficient));
            assert!(check.capacity > 1.0);
            close(station.capacity, check.capacity, 1e-3);
            reserves += 1;
        } else {
            assert!(top >= 11.3 && station.x <= 0.45 * station.d * (1.0 + 1e-5), "x/d = {}", station.x / station.d);
            designed += 1;
        }
    }
    assert!(hints > 5 && reserves > 5 && designed > 5, "{hints} Hinweise, {reserves} mit Reserve, {designed} genau");
}

/// Gleichmäßiger Druck hat keine Nulllinie, die Zugseite fehlt aber erst recht.
#[test]
fn zentrisch_gedrueckter_balken_bekommt_den_xd_hinweis() {
    let case = Case::new("rechteck-300x500-c30").fixed(&BOTTOM, 500.0).fixed(&TOP, 500.0).load(-1000.0, 0.0, 0.0);
    assert_eq!(case.one().governing, Governing::Sufficient);
    assert_eq!(case.beam(0.45).one().governing, Governing::DepthLimit);
}

/// Je weniger Stäbe außen in den Ecken liegen, desto mehr Bewehrung ist nötig.
#[test]
fn stabanordnung_bei_zweiachsiger_biegung() {
    let column = |bars: &[(f64, f64)]| {
        total(&Case::new("rechteck-400x500-c35").layer(bars).load(-1600.0, 500.0, 450.0).one())
    };
    let corners = [(-150.0, 50.0), (150.0, 50.0), (-150.0, 450.0), (150.0, 450.0)];
    let sides = [(0.0, 50.0), (0.0, 450.0), (-150.0, 250.0), (150.0, 250.0)];
    close(column(&corners), 91.17, 0.005);
    close(column(&[corners, sides].concat()), 114.05, 0.005);
}

/// Die innere Lage zuerst: Sie füllt sich ganz, erst dann wächst die äußere.
#[test]
fn reihenfolge_fuellt_die_erste_lage_zuerst() {
    let inner = [(-100.0, 400.0), (100.0, 400.0)];
    let design = |order: &[u8], moment: f64| {
        let case = Case::new("rechteck-300x500-c30").layer_up_to(&BOTTOM, 1000.0).layer_up_to(&inner, 300.0);
        let case = case.ordered(order).load(0.0, moment, 0.0);
        case.layers(&case.one())
    };
    let free = design(&[0, 0], 150.0);
    assert!(free[0] > 7.0 && free[1] == 0.0, "{free:?}");
    let small = design(&[1, 0], 60.0);
    assert!(small[0] == 0.0 && small[1] > 3.0, "{small:?}");
    let large = design(&[1, 0], 150.0);
    close(large[1], 6.0, 1e-9);
    assert!(large[0] > 1.0 && large[0] < free[0], "{large:?}");
}

/// Halb so fester Stahl in beiden Lagen verdoppelt die Bewehrung unter reinem Zug.
#[test]
fn jede_lage_hat_ihre_eigene_stahlsorte() {
    let mut case = c30().load(500.0, 0.0, 0.0);
    let usual = total(&case.one());
    let soft: Vec<f64> = case.laws[1][16..].iter().map(|c| 0.5 * c).collect();
    case.laws[1].extend(soft);
    for (law, n) in [(0, 4), (2, 1), (3, 1)] {
        let values = case.laws[law].clone();
        case.laws[law].extend(&values[values.len() - n..]);
    }
    case.laws_n_seg.push(3);
    case.layers_law = Some(vec![2, 2]);
    close(total(&case.one()), 2.0 * usual, 1e-6);
}

/// Ohne Normalkraft ist M = As·σs·z, und x folgt aus der Dehnungsebene.
#[test]
fn hebelarm_druckzone_und_nutzhoehe() {
    let station = Case::new("rechteck-300x500-c30").layer(&BOTTOM).load(0.0, 200.0, 0.0).one();
    close(station.as_l * station.bars[0].sigma * station.z_arm, 200e6, 1e-5);
    close(station.d, 450.0, 1e-9);
    let edge = station.plane.strain(0.0, -250.0);
    close(station.x, -edge / station.plane.kappa_y, 1e-6);
    // Spannungsblock: 0,81·x·b·fcd = Fs, Schwerpunkt bei 0,416·x.
    close(0.8095 * station.x * 300.0 * 17.0, station.as_l * station.bars[0].sigma, 1e-3);
    close(station.z_arm, 450.0 - 0.416 * station.x, 1e-3);
}

/// Der Bericht nennt Ergebnis, Grund und was nicht geprüft ist.
#[test]
fn bericht_trennt_die_faelle() {
    let text = |case: Case| {
        let input = case.input();
        let beam = Beam::new(&input).unwrap();
        beam.report(&beam.stations().collect::<Vec<_>>())
    };
    let column = c30().load(0.0, 0.0, 0.0).load(-1000.0, 100.0, 0.0).load(-1785.0, 382.0, 0.0);
    let column = text(column);
    for part in ["Keine Beanspruchung", "Beton trägt allein", "Zulage erforderlich", "Mindestbewehrung", "II. Ordnung"] {
        assert!(column.contains(part), "„{part}“ fehlt:\n{column}");
    }
    let beam = text(c30().beam(0.45).load(-1000.0, 160.0, 0.0));
    assert!(beam.contains("Keine Lösung mit x/d ≤ 0,45") && beam.contains("Stütze"), "{beam}");
    let reserve = text(Case::new("rechteck-300x500-c30").beam(0.45).fixed(&BOTTOM, 1500.0).layer(&TOP).load(0.0, 450.0, 0.0));
    assert!(reserve.contains("Zulage erforderlich") && reserve.contains("-fachen der Last, dort ist x/d ≤ 0,45"), "{reserve}");
    let check = text(Case::new("rechteck-300x500-c30").fixed(&BOTTOM, 500.0).load(0.0, 500.0, 0.0));
    assert!(check.contains("Nicht tragfähig"), "{check}");
}
