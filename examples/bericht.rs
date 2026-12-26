//! Zeigt den Bericht für zwei Balken und eine Stütze: `cargo run --example bericht`

#[path = "../tests/common/mod.rs"]
mod common;

use common::{Case, total};
use stahlbeton::{Beam, Input, Status};

fn main() {
    let bottom = [(-100.0, 450.0), (100.0, 450.0)];
    let top = [(-100.0, 50.0), (100.0, 50.0)];
    let rectangle = || Case::new("rechteck-300x500-c30").with_displaced();

    let beam = rectangle().beam(0.45).fixed(&bottom, 500.0).layer(&bottom).layer(&top);
    show("Balken 300/500", &beam.load(0.0, 80.0, 0.0).load(0.0, 450.0, 0.0).load(-1000.0, 160.0, 0.0));

    let sheared = rectangle().beam(0.45).layer(&bottom).layer(&top).german(30.0, 2.9).web(2, 300.0, 36.0);
    show(
        "Balken 300/500 mit Querkraft",
        &sheared.shear(0.0, 0.0, 300.0).shear(0.0, 250.0, 45.0).shear(0.0, 450.0, -300.0).shear(0.0, 0.0, 800.0),
    );

    let column = rectangle().layer(&bottom).layer(&top).grouped(&[0, 0]);
    show("Stütze 300/500, beide Lagen gekoppelt", &column.load(-1785.0, 382.0, 0.0).load(-900.0, 60.0, 0.0));
}

fn show(title: &str, case: &Case) {
    let input = case.input();
    let beam = Beam::new(&input).expect("gültige Eingabe");
    let stations: Vec<_> = beam.stations().collect();
    println!("{title}\n{}\n{}", "=".repeat(title.chars().count()), beam.report(&stations));

    // Vergleichslauf ohne Kopplung und Reihenfolge. Er ändert die Bemessung nicht.
    if case.layers_group.is_some() {
        let free = Beam::new(&Input { layers_group: None, layers_order: None, ..input }).expect("gültige Eingabe");
        for (i, (chosen, free)) in stations.iter().zip(free.stations()).enumerate() {
            if chosen.status == Status::Ok && free.status == Status::Ok {
                let more = format!("{:.2}", total(chosen) - total(&free)).replace('.', ",");
                println!("Station {}: {more} cm² mehr als bei freier Verteilung", i + 1);
            }
        }
    }
    println!();
}
