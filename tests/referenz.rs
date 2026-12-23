//! Vergleich mit Handrechnungen und Bemessungstafeln.
//!
//! Alle Erwartungswerte sind ohne Abzug des verdrängten Betons ermittelt, deshalb
//! rechnen diese Fälle mit `displaced_concrete = 0`.

mod common;

use common::{Case, close, total};
use stahlbeton::Status;

/// Zwei Eckstäbe in Tiefe `z`.
fn pair(y: f64, z: f64) -> [(f64, f64); 2] {
    [(-y, z), (y, z)]
}

#[test]
fn platte_einfach_bewehrt() {
    let case = Case::new("platte-1000x200-c25").beam(0.45).layer(&[(0.0, 170.0)]).load(0.0, 25.0, 0.0);
    close(total(&case.one()), 3.33, 0.01);
}

#[test]
fn rechteck_mit_druckbewehrung() {
    let case = Case::new("rechteck-250x400-c20")
        .beam(0.45)
        .layer(&pair(75.0, 350.0))
        .layer(&pair(75.0, 50.0))
        .load(0.0, 135.0, 0.0);
    let station = case.one();
    let [bottom, top] = case.layers(&station)[..] else { panic!() };
    close(bottom, 10.73, 0.01);
    close(top, 2.47, 0.01);
    close(station.as_l / 100.0, bottom, 1e-12);
    close(station.as_c / 100.0, top, 1e-12);
}

#[test]
fn plattenbalken_mit_nulllinie_im_gurt() {
    let case =
        Case::new("plattenbalken-2580x650-c20").beam(0.45).layer(&pair(100.0, 600.0)).load(0.0, 425.0, 0.0);
    close(total(&case.one()), 15.90, 0.01);
}

#[test]
fn stuetze_einachsig_symmetrisch_bewehrt() {
    let case = Case::new("rechteck-300x500-c30-ohne-verfestigung")
        .layer(&pair(100.0, 450.0))
        .layer(&pair(100.0, 50.0))
        .grouped(&[0, 0])
        .load(-1785.0, 382.0, 0.0);
    close(total(&case.one()), 35.03, 0.01);
}

/// Die Stabzahl gehört zum Fall: Acht Stäbe ergeben 114,04 cm², zwölf 117,06 cm².
#[test]
fn stuetze_zweiachsig_mit_zehn_staeben() {
    let (a, b) = (50.0, 450.0);
    let (p, q) = (a + 400.0 / 3.0, b - 400.0 / 3.0);
    let bars = [
        (-150.0, a), (0.0, a), (150.0, a),
        (-150.0, p), (150.0, p), (-150.0, q), (150.0, q),
        (-150.0, b), (0.0, b), (150.0, b),
    ];
    let case = Case::new("rechteck-400x500-c35").layer(&bars).load(-1600.0, 500.0, 450.0);
    close(total(&case.one()), 115.9, 0.01);
}

/// 3 %: Der Erwartungswert ist aus einer Tafel abgelesen.
#[test]
fn plattenbalken_nach_tafel() {
    let case = Case::new("plattenbalken-2400x720-c35-ohne-verfestigung")
        .beam(0.45)
        .layer(&pair(80.0, 620.0))
        .load(0.0, 1086.0, 0.0);
    close(total(&case.one()), 41.34, 0.03);
}

/// 3 %: Die Erwartungswerte sind aus einer Tafel abgelesen. Die Momente enthalten
/// bereits Imperfektion und Theorie II. Ordnung.
#[test]
fn stuetze_mit_drei_lastfaellen_nach_tafel() {
    let column = Case::new("rechteck-400x450-c30");
    let (bottom, top) = (pair(155.0, 405.0), pair(155.0, 45.0));
    let loads = [(-684.0, 225.0), (-431.0, 185.0), (-633.0, 239.0)];
    let design = loads.iter().fold(
        column.clone().layer(&bottom).layer(&top).grouped(&[0, 0]),
        |case, &(n, m)| case.load(n, m, 0.0),
    );
    let areas: Vec<f64> = design.run().iter().map(total).collect();
    for (found, expected) in areas.iter().zip([13.40, 12.70, 16.20]) {
        close(*found, expected, 0.03);
    }

    // Umhüllende über alle Lastfälle, danach Nachweis gegen jeden einzelnen.
    let envelope = areas.iter().fold(0.0, |a: f64, b| a.max(*b)) * 100.0 / 4.0;
    let check = loads.iter().fold(
        column.fixed(&bottom, envelope).fixed(&top, envelope),
        |case, &(n, m)| case.load(n, m, 0.0),
    );
    let capacity: Vec<f64> = check.run().iter().map(|s| s.capacity).collect();
    assert!(check.run().iter().all(|s| s.status == Status::Ok));
    close(capacity[2], 1.0, 1e-3);
    assert!(capacity[0] > 1.0 && capacity[1] > 1.0, "{capacity:?}");
}
