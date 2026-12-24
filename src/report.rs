//! Auswertung als Text: Ergebnis je Lage mit Wirkung und Grund, danach die Annahmen.

use std::fmt::Write;

use crate::beam::{Beam, Governing, Station, Status};

/// Unter diesem Anteil der Höchstspannung gilt eine Lage als kaum wirksam.
const HARDLY_USED: f64 = 0.2;
/// Unter diesem Verhältnis von Beton- zu Hüllfläche gilt der Querschnitt als gegliedert.
const COMPACT: f64 = 0.98;
/// Hinweis „stark gedrückter Balken“ unter e/h und über |N|/(Ac·fcd).
const SMALL_ECCENTRICITY: f64 = 3.5;
const HIGH_COMPRESSION: f64 = 0.1;

const CM2: f64 = 100.0;

/// Zahl mit Dezimalkomma.
fn number(value: f64, digits: usize) -> String {
    format!("{value:.digits$}").replace('.', ",")
}

impl Beam<'_> {
    /// Lesbarer Bericht zu den Ergebnissen aus [`Beam::stations`].
    pub fn report(&self, stations: &[Station]) -> String {
        let mut text = String::new();
        for (i, station) in stations.iter().enumerate() {
            self.station_report(&mut text, i, station);
        }
        text.push_str("Annahmen und Grenzen\n");
        for note in self.notes(stations) {
            let _ = writeln!(text, "  - {note}");
        }
        text
    }

    fn station_report(&self, text: &mut String, i: usize, s: &Station) {
        let input = &self.input;
        let [n, my, mz] = [input.forces_ned[i] / 1e3, input.forces_med_y[i] / 1e6, input.forces_med_z[i] / 1e6];
        let [n, my, mz] = [n, my, mz].map(|v| number(v, 1));
        let _ = writeln!(text, "Station {}: N = {n} kN, My = {my} kNm, Mz = {mz} kNm", i + 1);
        let _ = writeln!(text, "  {}", self.verdict(s));
        if s.status == Status::Ok {
            for layer in 0..self.layers() {
                self.layer_report(text, layer, s);
            }
            if s.d.is_finite() && s.x > 0.0 {
                let [x, d, ratio] = [number(s.x, 0), number(s.d, 0), number(s.x / s.d, 2)];
                let _ = writeln!(text, "  Druckzone x = {x} mm, Nutzhöhe d = {d} mm, x/d = {ratio}");
            }
        }
        if self.strongly_compressed(i) {
            text.push_str("  Hinweis: Für einen Balken ist der Druck hoch. Prüfen, ob das Bauteil eine Stütze ist.\n");
        }
        text.push('\n');
    }

    fn verdict(&self, s: &Station) -> String {
        let added = self.added_area(s);
        let existing = self.data.base.iter().any(|&area| area > 0.0);
        let limit = number(self.input.xi_lim, 2);
        let unlimited = self.input.laws_eps_max[1..].iter().all(|eps| eps.is_infinite());
        match (s.status, s.governing) {
            (Status::Ok, Governing::Unloaded) => "Keine Beanspruchung.".into(),
            (Status::Ok, _) if self.is_check() => {
                let depth = if s.governing == Governing::DepthLimit {
                    format!(" Hinweis: Im Grenzzustand ist x/d größer als {limit}.")
                } else {
                    String::new()
                };
                format!("Tragfähigkeit nachgewiesen, Lastfaktor η = {}.{depth}", number(s.capacity, 2))
            }
            (Status::Ok, Governing::DepthLimit) if added == 0.0 => {
                format!("Vorhandene Bewehrung reicht. Hinweis: Im Grenzzustand ist x/d größer als {limit}.")
            }
            (Status::Ok, Governing::Sufficient) if existing => "Vorhandene Bewehrung reicht, keine Zulage.".into(),
            (Status::Ok, Governing::Sufficient) => "Der Beton trägt allein, rechnerisch keine Bewehrung.".into(),
            (Status::Ok, governing) => {
                let reason = match governing {
                    Governing::ConcreteStrain => "Bruchstauchung am Betonrand",
                    Governing::FullCompression => "Stauchung des ganz gedrückten Querschnitts",
                    Governing::SteelStrain if unlimited => "Fließen des Stahls",
                    Governing::SteelStrain => "Grenzdehnung des Stahls",
                    _ => "x/d-Grenze",
                };
                let reserve = if s.capacity.is_finite() {
                    let factor = number(s.capacity, 2);
                    format!(" Grenzzustand beim {factor}-fachen der Last, dort ist x/d ≤ {limit}. Werte unten unter der Last.")
                } else {
                    String::new()
                };
                format!("Zulage erforderlich: {} cm². Maßgebend: {reason}.{reserve}", number(added / CM2, 2))
            }
            (Status::MaxArea, _) => "Keine Lösung: Der Höchstwert der Bewehrung reicht nicht.".into(),
            (Status::NotConverged, _) => "Keine Aussage: Das Verfahren ist nicht konvergiert.".into(),
            (Status::NoEquilibrium, _) if s.capacity.is_finite() => {
                format!("Nicht tragfähig, Lastfaktor η = {} < 1.", number(s.capacity, 2))
            }
            (Status::NoEquilibrium, Governing::DepthLimit) => format!(
                "Keine Lösung mit x/d ≤ {limit}. Größerer Querschnitt, höhere Betongüte oder andere \
                 Lage der Bewehrung nötig."
            ),
            (Status::NoEquilibrium, _) => {
                "Keine Lösung: Mit den freigegebenen Lagen gibt es kein Gleichgewicht.".into()
            }
        }
    }

    fn added_area(&self, s: &Station) -> f64 {
        s.bars.iter().zip(&self.data.base).map(|(bar, base)| bar.area - base).sum()
    }

    fn layer_report(&self, text: &mut String, layer: usize, s: &Station) {
        let section = &self.data.section;
        let members = || (0..s.bars.len()).filter(|&i| usize::from(self.input.bars_layer[i]) == layer);
        let total: f64 = members().map(|i| s.bars[i].area).sum();
        let base: f64 = members().map(|i| self.data.base[i]).sum();
        let share = match (base > 0.0, total > base) {
            (true, true) => format!(" (davon {} vorhanden)", number(base / CM2, 2)),
            (true, false) => " (vorhanden)".into(),
            _ => String::new(),
        };
        let _ = write!(text, "  Lage {}: {} cm²{share}", layer + 1, number(total / CM2, 2));
        if total > 0.0 {
            // Ausnutzung des am stärksten gezogenen und gedrückten Stabes.
            let (mut lo, mut hi, mut used) = (0.0f64, 0.0f64, 0.0f64);
            for i in members().filter(|&i| s.bars[i].area > 0.0) {
                let (sigma, law) = (s.bars[i].sigma, &section.steels[section.bars[i].law]);
                (lo, hi) = (lo.min(sigma), hi.max(sigma));
                used = used.max(sigma.abs() / law.eval(law.eps_max).0);
            }
            let (low, high) = (number(lo, 0), number(hi, 0));
            let effect = match (lo < 0.0, hi > 0.0) {
                _ if used < HARDLY_USED => format!("kaum wirksam, σs = {} MPa", if hi > -lo { high } else { low }),
                (true, true) => format!("teils Druck, teils Zug, σs = {low} bis {high} MPa"),
                (true, false) => format!("Druck, σs = {low} MPa"),
                _ => format!("Zug, σs = {high} MPa"),
            };
            let _ = write!(text, ", {effect}");
        }
        text.push('\n');
    }

    /// Balken, dessen Beanspruchung eher zu einer Stütze passt.
    fn strongly_compressed(&self, i: usize) -> bool {
        let section = &self.data.section;
        let (n, my, mz) = (self.input.forces_ned[i], self.input.forces_med_y[i], self.input.forces_med_z[i]);
        let moment = my.hypot(mz);
        let (cos, sin) = if moment > 0.0 { (my / moment, -mz / moment) } else { (1.0, 0.0) };
        let (lo, hi) = section.extent(sin, cos);
        self.input.xi_lim.is_finite()
            && -n > HIGH_COMPRESSION * section.crushing_force()
            && moment < SMALL_ECCENTRICITY * (hi - lo) * -n
    }

    fn notes(&self, stations: &[Station]) -> Vec<String> {
        let (input, section) = (&self.input, &self.data.section);
        let mut notes = vec![
            "Nur Biegung mit Normalkraft im Grenzzustand der Tragfähigkeit. Mindestbewehrung, Rissbreite \
             und alle anderen Nachweise sind nicht enthalten."
                .to_string(),
        ];
        let shear = input.forces_ved_y.iter().chain(input.forces_ved_z).any(|v| *v != 0.0);
        let torsion = input.forces_mt_ed.iter().any(|v| *v != 0.0);
        if shear || torsion {
            let what = match (shear, torsion) {
                (true, true) => "Querkraft und Torsion wirken, sind",
                (true, false) => "Querkraft wirkt, ist",
                _ => "Torsion wirkt, ist",
            };
            notes.push(format!("{what} aber nicht nachgewiesen."));
        }
        if input.forces_ned.iter().any(|n| *n < 0.0) {
            notes.push(
                "Imperfektionen, Theorie II. Ordnung und Mindestausmitte müssen in den Schnittgrößen \
                 enthalten sein."
                    .into(),
            );
        }
        if !section.bars.is_empty() {
            notes.push(match section.displaced {
                0.0 => "Der vom Stahl verdrängte Beton ist nicht abgezogen.".into(),
                1.0 => "Der vom Stahl verdrängte Beton ist abgezogen.".into(),
                part => format!("Der vom Stahl verdrängte Beton ist zu {} % abgezogen.", number(100.0 * part, 0)),
            });
        }
        if stations.iter().any(|s| s.d.is_finite()) {
            notes.push(
                "x und d gelten senkrecht zur Nulllinie, d reicht bis zur Resultierenden der \
                 Zugkräfte im Stahl."
                    .into(),
            );
        }
        let area: f64 = section.fibers.area.iter().sum();
        if area < COMPACT * hull_area(&section.hull) {
            notes.push(
                "Gegliederter Querschnitt: Die Begrenzung der mittleren Stauchung gedrückter Gurte \
                 (6.1 (5)) ist nicht geprüft, ebenso, ob jeder Stab im Beton liegt."
                    .into(),
            );
        }
        notes
    }
}

fn hull_area(hull: &[[f64; 2]]) -> f64 {
    let next = hull.iter().cycle().skip(1);
    0.5 * hull.iter().zip(next).map(|(a, b)| a[0] * b[1] - a[1] * b[0]).sum::<f64>().abs()
}
