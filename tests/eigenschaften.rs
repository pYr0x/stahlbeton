//! Eigenschaften, die jede Bemessung unabhängig von Vergleichswerten haben muss.

mod common;

use common::{Case, INF, Random, close, total};
use stahlbeton::{Governing, Station, Status};

const CORNERS: [(f64, f64); 4] = [(-100.0, 450.0), (100.0, 450.0), (-100.0, 50.0), (100.0, 50.0)];

/// Rechteck 300/500 mit vier einzelnen Eckstäben.
fn corners() -> Case {
    CORNERS.iter().fold(Case::new("rechteck-300x500-c30").with_displaced(), |case, p| case.layer(&[*p]))
}

fn two_layers() -> Case {
    Case::new("rechteck-300x500-c30").with_displaced().layer(&CORNERS[..2]).layer(&CORNERS[2..])
}

fn angle() -> Case {
    let bars = [(50.0, 550.0), (100.0, 550.0), (200.0, 50.0), (50.0, 50.0), (350.0, 100.0)];
    bars.iter().fold(Case::new("winkel-400x600x150-c30").with_displaced(), |case, p| case.layer(&[*p]))
}

fn hollow() -> Case {
    let bars = [(-240.0, 740.0), (240.0, 740.0), (-240.0, 60.0), (240.0, 60.0)];
    bars.iter().fold(Case::new("hohlkasten-600x800x120-c30").with_displaced(), |case, p| case.layer(&[*p]))
}

/// Zufallslasten bis zu den angegebenen Beträgen in kN und kNm.
fn random_loads(case: Case, seed: u64, count: usize, n: (f64, f64), my: f64, mz: f64) -> Case {
    let mut random = Random(seed);
    (0..count).fold(case, |case, _| {
        case.load(random.next(n.0, n.1), random.next(-my, my), random.next(-mz, mz))
    })
}

/// Dreht Querschnitt und Momente um den Ursprung und verschiebt alles.
fn moved(case: &Case, angle: f64, dy: f64, dz: f64) -> Case {
    let (sin, cos) = angle.sin_cos();
    let mut out = case.clone();
    let turn = |y: f64, z: f64| (y * cos - z * sin + dy, y * sin + z * cos + dz);
    let all = |ys: &mut Vec<f64>, zs: &mut Vec<f64>| {
        for (y, z) in ys.iter_mut().zip(zs) {
            (*y, *z) = turn(*y, *z);
        }
    };
    let [y, z, _] = &mut out.fibers;
    all(y, z);
    all(&mut out.bars_y, &mut out.bars_z);
    for p in out.outline.chunks_mut(2) {
        (p[0], p[1]) = turn(p[0], p[1]);
    }
    (out.ref_point[0], out.ref_point[1]) = turn(case.ref_point[0], case.ref_point[1]);
    // (−Mz, My) dreht sich wie der Hebel (y, z).
    let [_, my, mz, ..] = &mut out.forces;
    for (my, mz) in my.iter_mut().zip(mz) {
        (*mz, *my) = (-(-*mz * cos - *my * sin), -*mz * sin + *my * cos);
    }
    out
}

#[test]
fn gedrehter_und_verschobener_querschnitt_braucht_dieselbe_bewehrung() {
    for case in [
        random_loads(corners(), 1, 40, (-3500.0, 600.0), 350.0, 200.0),
        random_loads(corners().beam(0.45), 2, 40, (-600.0, 400.0), 300.0, 180.0),
        random_loads(angle(), 3, 40, (-2500.0, 600.0), 400.0, 250.0),
    ] {
        let turned = moved(&case, 0.65, 1234.0, -777.0);
        for (i, (a, b)) in case.run().iter().zip(&turned.run()).enumerate() {
            assert_eq!(a.status, b.status, "Last {i}");
            if a.status == Status::Ok {
                let (a, b) = (total(a), total(b));
                assert!((a - b).abs() <= 1e-3 * a + 1e-6, "Last {i}: {a} und {b} cm²");
            }
        }
    }
}

/// Platte und Plattenbalken haben kein symmetrisches Netz. Sein Rauschen darf weder
/// Lasten unlösbar machen noch die Bewehrung bestimmen.
#[test]
fn unsymmetrisches_netz_stoert_einachsige_biegung_nicht() {
    let sections = [
        ("plattenbalken-2580x650-c20", 100.0, [600.0, 50.0], 900.0),
        ("plattenbalken-2400x720-c35-ohne-verfestigung", 90.0, [660.0, 50.0], 1200.0),
        ("platte-1000x200-c25", 300.0, [170.0, 30.0], 80.0),
    ];
    for (name, y, [bottom, top], my) in sections {
        let empty = Case::new(name).with_displaced().beam(0.45);
        let case = empty.layer(&[(-y, bottom), (y, bottom)]).layer(&[(-y, top), (y, top)]);
        let case = random_loads(case, 11, 200, (-300.0, 100.0), my, 0.0);
        let mut nudged = case.clone();
        nudged.forces.iter_mut().flatten().for_each(|v| *v *= 1.0 + 1e-9);
        for (i, (a, b)) in case.run().iter().zip(&nudged.run()).enumerate() {
            let (a, b) = (total(a), total(b));
            assert!((a - b).abs() <= 1e-5 * a + 1e-6, "{name}, Last {i}: {a} und {b} cm²");
        }
    }
}

/// Umgekehrtes Moment tauscht oben und unten.
#[test]
fn gespiegeltes_moment_spiegelt_die_bewehrung() {
    let uniaxial = |sign: f64| {
        (0..60).fold(two_layers(), |case, i| case.load(-3000.0 + 60.0 * f64::from(i), sign * 7.0 * f64::from(i), 0.0))
    };
    let (up, down) = (uniaxial(1.0), uniaxial(-1.0));
    for (a, b) in up.run().iter().zip(&down.run()) {
        let (a, b) = (up.layers(a), down.layers(b));
        assert!((a[0] - b[1]).abs() < 0.01 && (a[1] - b[0]).abs() < 0.01, "{a:?} und {b:?}");
    }
    let biaxial = |sign: f64| {
        let mut case = random_loads(corners(), 5, 40, (-3000.0, 500.0), 300.0, 180.0);
        case.forces[1].iter_mut().for_each(|m| *m *= sign);
        case
    };
    for (a, b) in biaxial(1.0).run().iter().zip(&biaxial(-1.0).run()) {
        let (a, b) = (total(a), total(b));
        assert!((a - b).abs() <= 1e-3 * a + 1e-6, "{a} und {b} cm²");
    }
}

#[test]
fn symmetrische_last_wird_symmetrisch_bewehrt() {
    let loads = [(-3500.0, 0.0), (500.0, 0.0), (0.0, 250.0), (-1500.0, 400.0), (-300.0, -280.0)];
    for case in [corners(), corners().beam(0.45)] {
        let case = loads.iter().fold(case, |case, &(n, m)| case.load(n, m, 0.0));
        for station in case.run().iter().filter(|s| s.status == Status::Ok) {
            let a = case.layers(station);
            assert!((a[0] - a[1]).abs() < 1e-6 && (a[2] - a[3]).abs() < 1e-6, "{a:?}");
        }
    }
    // Zentrisch belastet ist jede Verteilung mit gleichem Schwerpunkt gleich gut.
    for n in [-3500.0, 500.0] {
        let case = corners().load(n, 0.0, 0.0);
        let a = case.layers(&case.one());
        assert!(a.iter().all(|v| (v - a[0]).abs() < 1e-3 * a[0]), "N = {n}: {a:?}");
    }
}

/// Eine Lage, aufgeteilt in zwei gekoppelte, ändert nichts.
#[test]
fn geteilte_gekoppelte_lage_aendert_nichts() {
    let whole = random_loads(two_layers(), 7, 40, (-3000.0, 500.0), 300.0, 0.0);
    let split = random_loads(corners().grouped(&[0, 0, 2, 2]), 7, 40, (-3000.0, 500.0), 300.0, 0.0);
    for (a, b) in whole.run().iter().zip(&split.run()) {
        let (a, b) = (total(a), total(b));
        assert!((a - b).abs() <= 1e-9 * a + 1e-9, "{a} und {b} cm²");
    }
}

/// `bars_as0` verteilt nur innerhalb der Lage. Wie groß die Werte sind, ist gleichgültig.
#[test]
fn groesse_von_as0_aendert_nichts() {
    for case in [corners(), corners().beam(0.45)] {
        let case = random_loads(case, 8, 40, (-3000.0, 500.0), 300.0, 180.0);
        for factor in [1e-8, 1e3, 1e8] {
            let mut scaled = case.clone();
            scaled.bars_as0[0] *= factor;
            for (i, (a, b)) in case.run().iter().zip(&scaled.run()).enumerate() {
                assert_eq!(a.status, b.status, "Faktor {factor}, Last {i}");
                for (a, b) in a.bars.iter().zip(&b.bars).filter(|_| a.status == Status::Ok) {
                    assert!((a.area - b.area).abs() < 0.1, "Faktor {factor}, Last {i}: {a:?} und {b:?}");
                }
            }
        }
    }
}

/// Der Bedarf liegt genau beim Höchstwert einer der beiden Ecklagen. Eine volle und eine
/// leere Ecke hätten dieselbe Fläche, aber Mz wäre 18 kNm statt null.
#[test]
fn reihenfolge_bleibt_unter_symmetrischer_last_symmetrisch() {
    let rectangle = || Case::new("rechteck-300x500-c30").with_displaced();
    let (mut lo, mut hi) = (20.0, 200.0);
    for _ in 0..50 {
        let m = 0.5 * (lo + hi);
        let area = total(&rectangle().layer(&CORNERS[..2]).load(0.0, m, 0.0).one());
        if area < 4.0 { lo = m } else { hi = m }
    }
    let [left, right] = [[CORNERS[0]], [CORNERS[1]]];
    let limited = rectangle().layer_up_to(&left, 400.0).layer_up_to(&right, 400.0).layer(&[(0.0, 450.0)]);
    let case = (-5..=5).fold(limited.ordered(&[0, 0, 1]), |case, ppm| case.load(0.0, lo * (1.0 + 1e-6 * f64::from(ppm)), 0.0));
    for station in case.run() {
        let a = case.layers(&station);
        assert!((a[0] - a[1]).abs() < 1e-6, "{a:?}");
    }
}

/// Links liegen zwei Stäbe auf einem Punkt, rechts nur einer. Das ist nicht symmetrisch.
#[test]
fn doppelter_stab_hebt_die_symmetrie_auf() {
    let capacity = |mz: f64| {
        let case = Case::new("rechteck-300x500-c30").with_displaced().fixed(&[CORNERS[0], CORNERS[0]], 500.0);
        case.fixed(&[CORNERS[1]], 500.0).load(0.0, 150.0, mz).one().capacity
    };
    close(capacity(0.0), capacity(1e-4), 1e-5);
}

/// Die bemessene Bewehrung hält im Nachweis genau die Last, für die sie bemessen ist.
#[test]
fn nachweis_bestaetigt_die_bemessung() {
    for case in [
        random_loads(corners(), 11, 40, (-3500.0, 600.0), 350.0, 200.0),
        random_loads(two_layers(), 12, 40, (-3500.0, 600.0), 350.0, 60.0),
        random_loads(angle(), 13, 40, (-2500.0, 600.0), 400.0, 250.0),
        random_loads(hollow(), 14, 40, (-6000.0, 1500.0), 1500.0, 1200.0),
    ] {
        for (i, station) in case.run().iter().enumerate() {
            if station.status != Status::Ok || station.governing == Governing::Sufficient {
                continue;
            }
            let mut check = case.clone().without_loads();
            check.bars_as0 = station.bars.iter().map(|b| b.area).collect();
            check.bars_as_max.clone_from(&check.bars_as0);
            for (to, from) in check.forces.iter_mut().zip(&case.forces) {
                to.push(from[i]);
            }
            let result = check.one();
            assert_eq!(result.status, Status::Ok, "Last {i}: η = {}", result.capacity);
            assert!((1.0 - 1e-6..1.001).contains(&result.capacity), "Last {i}: η = {}", result.capacity);
        }
    }
}

/// Kleine Laständerung, kleine Änderung der Bewehrung, auch von Mz = 0 aus.
#[test]
fn bewehrung_aendert_sich_stetig() {
    for case in [corners(), two_layers()] {
        for (n, my) in [(-1785.0, 382.0), (0.0, 250.0), (400.0, 60.0), (-3000.0, 250.0)] {
            let steps = 60;
            let case = (0..=steps).fold(case.clone(), |case, i| case.load(n, my, 0.5 * f64::from(i) / f64::from(steps)));
            let areas: Vec<Vec<f64>> = case.run().iter().map(|s| case.layers(s)).collect();
            for (i, pair) in areas.windows(2).enumerate() {
                for (a, b) in pair[0].iter().zip(&pair[1]) {
                    assert!((a - b).abs() < 0.15, "N = {n}, My = {my}, Schritt {i}: {:?} → {:?}", pair[0], pair[1]);
                }
            }
        }
    }
}

/// Mit Reihenfolge liegt die kleinste Bewehrung oft genau dort, wo eine Lage spannungslos
/// ist. Dort springt der Bedarf, und das Ergebnis darf nicht an der Rundung der Last hängen.
#[test]
fn reihenfolge_haengt_nicht_an_der_rundung() {
    let rectangle = || Case::new("rechteck-300x500-c30").with_displaced();
    let row = |z: f64| [(-100.0, z), (0.0, z), (100.0, z)];
    let limits = CORNERS.iter().zip([500.0, 1500.0, 500.0, 1500.0]);
    let limited = limits.fold(rectangle(), |case, (p, max)| case.layer_up_to(&[*p], max));
    let three = rectangle().layer_up_to(&row(450.0), 314.0).layer(&row(400.0)).layer(&row(50.0));
    let cases = [
        (corners().ordered(&[0, 1, 1, 0]), [-1368.0, 298.0, -25.0], 44.603),
        (corners().ordered(&[0, 1, 1, 0]), [-664.0, 252.0, -96.0], 22.331),
        (corners().ordered(&[0, 1, 0, 1]).beam(0.45), [-72.0, 206.0, 84.0], 17.943),
        (limited.ordered(&[0, 1, 0, 1]), [-926.0, 207.0, -86.0], 12.739),
        (three.ordered(&[0, 1, 0]), [158.0, 141.0, -133.0], 51.884),
        (angle().ordered(&[0, 1, 0, 1, 0]), [-743.0, 213.0, -43.0], 34.406),
    ];
    for (case, [n, my, mz], expected) in cases {
        for factor in [1.0, 1.0 + 1e-9, 1.0 - 1e-9, 1.0 + 1e-8, 1.0 - 1e-7] {
            close(total(&case.clone().load(factor * n, factor * my, factor * mz).one()), expected, 1e-3);
        }
    }
}

/// Raster über alle Lasten, auch weit jenseits des Sinnvollen: immer eine Aussage.
#[test]
fn jede_last_bekommt_eine_aussage() {
    let mut cases = vec![corners(), two_layers(), two_layers().grouped(&[0, 0]), angle(), hollow()];
    cases.extend(cases.clone().into_iter().map(|c| c.beam(0.45)));
    cases.push(Case::new("rechteck-300x500-c30").fixed(&CORNERS, 500.0));
    cases.push(Case::new("rechteck-300x500-c30"));
    std::thread::scope(|scope| {
        for (k, case) in cases.iter().enumerate() {
            scope.spawn(move || {
                let mut random = Random(100 + k as u64);
                let mut case = case.clone();
                for exponent in -6..=3 {
                    let scale = 10f64.powi(exponent);
                    for i in 0..12 {
                        let axis = [(1.0, 1.0), (1.0, 0.0), (0.0, 1.0), (0.0, 0.0)][i % 4];
                        let (my, mz) = (random.next(-300.0, 300.0) * axis.0, random.next(-200.0, 200.0) * axis.1);
                        case = case.load(scale * random.next(-3000.0, 1000.0), scale * my, scale * mz);
                    }
                }
                for (i, station) in case.run().iter().enumerate() {
                    let load = [0, 1, 2].map(|k| case.forces[k][i]);
                    assert_ne!(station.status, Status::NotConverged, "Fall {k}: {load:?}");
                    if case.xi_lim == INF && case.bars_as_max.contains(&INF) && k != 2 {
                        assert_eq!(station.status, Status::Ok, "Fall {k}: {load:?} {:?}", station.governing);
                    }
                    let values = [station.as_l, station.as_c, station.plane.eps0];
                    assert!(values.iter().all(|v| v.is_finite() == (station.status == Status::Ok)), "Fall {k}: {station:?}");
                }
            });
        }
    });
}

/// Das Ergebnis hängt nicht davon ab, welche Lasten vorher gerechnet wurden.
#[test]
fn reihenfolge_der_stationen_ist_egal() {
    let case = random_loads(corners(), 21, 20, (-3000.0, 500.0), 300.0, 180.0);
    let mut reversed = case.clone();
    reversed.forces.iter_mut().for_each(|f| f.reverse());
    let mut back = reversed.run();
    back.reverse();
    // Als Text, weil NaN sich selbst nicht gleicht.
    assert_eq!(format!("{:?}", case.run()), format!("{back:?}"));
}

#[test]
fn mindest_und_hoechstwerte_werden_eingehalten() {
    let mut case = random_loads(corners(), 31, 60, (-2500.0, 500.0), 250.0, 150.0);
    case.bars_as_min = Some(vec![200.0, 100.0, 0.0, 50.0]);
    case.bars_as_max = vec![2000.0, 3000.0, 1500.0, INF];
    let mut solved = 0;
    for station in case.run().iter().filter(|s| s.status == Status::Ok) {
        solved += 1;
        for (i, bar) in station.bars.iter().enumerate() {
            let min = case.bars_as_min.as_ref().unwrap()[i];
            assert!(bar.area >= min && bar.area <= case.bars_as_max[i] * (1.0 + 1e-12), "Stab {i}: {bar:?}");
            close(bar.area, min + station.layer_factor[i], 1e-12);
        }
    }
    assert!(solved > 30);
}

/// Schnittgrößen in kN und kNm aus einer Dehnungsebene, ohne den Kern gerechnet:
/// feines Raster, Parabel-Rechteck-Linie und bilinearer Stahl nach Formel.
fn resultants(shape: &dyn Fn(f64, f64) -> bool, size: (f64, f64), case: &Case, station: &Station) -> [f64; 3] {
    let (fcd, fyd, k) = (17.0, 500.0 / 1.15, 1.05);
    let plane = station.plane;
    let [y_ref, z_ref] = case.ref_point;
    let strain = |y: f64, z: f64| plane.eps0 + plane.kappa_y * (z - z_ref) - plane.kappa_z * (y - y_ref);
    let concrete = |eps: f64| {
        let part = (-eps / 0.002).clamp(0.0, 1.0);
        -fcd * (1.0 - (1.0 - part).powi(2))
    };
    let mut sum = [0.0; 3];
    let mut add = |y: f64, z: f64, force: f64| {
        sum[0] += force / 1e3;
        sum[1] += force * (z - z_ref) / 1e6;
        sum[2] -= force * (y - y_ref) / 1e6;
    };
    let step = 1.0;
    let first = if case.outline.iter().step_by(2).any(|y| *y < 0.0) { -0.5 * size.0 } else { 0.0 };
    for i in 0..(size.0 / step) as usize {
        for j in 0..(size.1 / step) as usize {
            let (y, z) = (first + (i as f64 + 0.5) * step, (j as f64 + 0.5) * step);
            if shape(y, z) {
                add(y, z, concrete(strain(y, z)) * step * step);
            }
        }
    }
    for (i, bar) in station.bars.iter().enumerate() {
        let (y, z) = (case.bars_y[i], case.bars_z[i]);
        let eps = strain(y, z);
        let yield_strain = fyd / 200_000.0;
        // Verfestigung nur im Zug.
        let over = (eps - yield_strain).max(0.0) / (0.025 - yield_strain);
        let steel = (200_000.0 * eps).clamp(-fyd, fyd) + over * (k - 1.0) * fyd;
        add(y, z, bar.area * (steel - concrete(eps)));
    }
    sum
}

/// Die gelieferte Dehnungsebene und Bewehrung tragen die Last. Toleranz 0,05 % der
/// Druckkraft des Querschnitts.
#[test]
fn unabhaengige_integration_bestaetigt_das_gleichgewicht() {
    let rectangle = |_: f64, _: f64| true;
    let ell = |y: f64, z: f64| y < 150.0 || z < 150.0;
    let boxed = |y: f64, z: f64| y.abs() > 180.0 || (z - 400.0).abs() > 280.0;
    type Shape<'a> = &'a dyn Fn(f64, f64) -> bool;
    let cases: [(Case, Shape, (f64, f64)); 3] = [
        (random_loads(corners(), 41, 25, (-3500.0, 500.0), 350.0, 200.0), &rectangle, (300.0, 500.0)),
        (random_loads(angle(), 42, 25, (-2000.0, 500.0), 400.0, 250.0), &ell, (400.0, 600.0)),
        (random_loads(hollow(), 43, 25, (-5000.0, 1000.0), 1500.0, 1200.0), &boxed, (600.0, 800.0)),
    ];
    for (case, shape, size) in &cases {
        let capacity = 17.0 * case.fibers[2].iter().sum::<f64>() / 1e3;
        for (i, station) in case.run().iter().enumerate() {
            assert_eq!(station.status, Status::Ok);
            let inner = resultants(shape, *size, case, station);
            let outer = [case.forces[0][i] / 1e3, case.forces[1][i] / 1e6, case.forces[2][i] / 1e6];
            let lever = size.1 / 1e3;
            for (k, scale) in [capacity, capacity * lever, capacity * lever].into_iter().enumerate() {
                assert!((inner[k] - outer[k]).abs() < 5e-4 * scale, "Last {i}: {inner:?} statt {outer:?}");
            }
        }
    }
}

/// η aus der Grenzsuche gegen die wirkliche Dehnungsebene bei fester Bewehrung: Knapp
/// unter η·Last reicht das Vorhandene, knapp darüber nicht mehr.
#[test]
fn tragfaehigkeitsfaktor_passt_zum_wirklichen_gleichgewicht() {
    let mut random = Random(51);
    for (name, points) in [
        ("rechteck-300x500-c30", CORNERS.to_vec()),
        ("winkel-400x600x150-c30", vec![(50.0, 550.0), (100.0, 550.0), (200.0, 50.0), (50.0, 50.0)]),
        ("hohlkasten-600x800x120-c30", vec![(-240.0, 740.0), (240.0, 740.0), (-240.0, 60.0), (240.0, 60.0)]),
    ] {
        for i in 0..30 {
            let mut fixed = Case::new(name).with_displaced();
            for p in &points {
                fixed = fixed.fixed(&[*p], random.next(200.0, 3000.0));
            }
            let load = [random.next(-1500.0, 300.0), random.next(-200.0, 200.0), random.next(-150.0, 150.0)];
            let [n, my, mz] = load;
            let eta = fixed.clone().load(n, my, mz).one().capacity;
            assert!(eta.is_finite() && eta > 0.0);
            let growing = fixed.layer(&points[..1]);
            let at = |f: f64| growing.clone().load(f * eta * n, f * eta * my, f * eta * mz).one();
            assert_eq!(at(0.999).governing, Governing::Sufficient, "{name} {i}: {load:?}, η = {eta}");
            assert_ne!(at(1.001).governing, Governing::Sufficient, "{name} {i}: {load:?}, η = {eta}");
        }
    }
}

/// Gültige, aber ungewöhnliche Eingaben: ein einzelner Stab, Stäbe auf einem Punkt, sehr
/// verschiedene Verteilungen, winzige oder riesige x/d-Grenzen, Reihenfolge und
/// Höchstwerte. Der Kern darf nie abbrechen und nie „nicht konvergiert“ melden.
#[test]
fn ungewoehnliche_eingaben_brechen_nicht_ab() {
    std::thread::scope(|scope| {
        for seed in 0..12 {
            scope.spawn(move || {
                let mut random = Random(1000 + seed);
                for round in 0..15 {
                    let (name, y, z) = [
                        ("rechteck-300x500-c30", (-150.0, 150.0), (0.0, 500.0)),
                        ("plattenbalken-2580x650-c20", (-150.0, 150.0), (0.0, 650.0)),
                        ("hohlkasten-600x800x120-c30", (-300.0, 300.0), (0.0, 800.0)),
                    ][round % 3];
                    let mut case = Case::new(name);
                    case.displaced_concrete = Some(random.next(0.0, 1.0));
                    if round % 2 == 0 {
                        case.xi_lim = 10f64.powf(random.next(-4.0, -0.001));
                    }
                    let layers = random.next(1.0, 6.0) as usize;
                    let one_point = random.next(0.0, 1.0) < 0.2;
                    let mut place = (random.next(y.0, y.1), random.next(z.0, z.1));
                    for _ in 0..layers {
                        if !one_point {
                            place = (random.next(y.0, y.1), random.next(z.0, z.1));
                        }
                        let first = case.bars_y.len();
                        case = match random.next(0.0, 3.0) as usize {
                            0 => case.fixed(&[place], random.next(1.0, 3000.0)),
                            1 => case.layer_up_to(&[place, place], random.next(10.0, 5000.0)),
                            _ => case.layer(&[place]),
                        };
                        if case.bars_as_max[first] != case.bars_as0[first] {
                            case.bars_as0[first..].fill(10f64.powf(random.next(-6.0, 6.0)));
                        }
                    }
                    if round % 5 == 0 {
                        case.layers_order = Some((0..layers).map(|_| random.next(0.0, 3.0) as u8).collect());
                    }
                    for i in 0..12 {
                        let size = 10f64.powf(random.next(-3.0, 1.0));
                        let mz = if i % 3 == 0 { 0.0 } else { random.next(-200.0, 200.0) };
                        case = case.load(size * random.next(-2000.0, 500.0), size * random.next(-400.0, 400.0), size * mz);
                    }
                    for (i, station) in case.run().iter().enumerate() {
                        let load = [0, 1, 2].map(|k| case.forces[k][i]);
                        assert_ne!(station.status, Status::NotConverged, "{seed}/{round}: {load:?} {case:?}");
                    }
                }
            });
        }
    });
}
