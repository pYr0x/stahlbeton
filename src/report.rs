//! Auswertung als Text: Ergebnis je Lage mit Wirkung und Grund, danach die Annahmen.

use std::fmt::Write;

use crate::beam::{Beam, Governing, Station, Status};
use crate::code::ec2::CotSource;
use crate::shear::{LeverSource, ShearCase};

/// Unter diesem Anteil der Höchstspannung gilt eine Lage als kaum wirksam.
const HARDLY_USED: f64 = 0.2;
/// Unter diesem Verhältnis von Beton- zu Hüllfläche gilt der Querschnitt als gegliedert.
const COMPACT: f64 = 0.98;
/// Hinweis „stark gedrückter Balken“ unter e/h und über |N|/(Ac·fcd).
const SMALL_ECCENTRICITY: f64 = 3.5;
const HIGH_COMPRESSION: f64 = 0.1;

const CM2: f64 = 100.0;
/// mm²/mm in cm²/m.
const CM2_PER_M: f64 = 10.0;
/// Kleinere Schrägen des Hebelarms in Grad nennt der Bericht nicht.
const VISIBLE_SKEW: f64 = 0.05;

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
        let _ = write!(text, "Station {}: N = {n} kN, My = {my} kNm, Mz = {mz} kNm", i + 1);
        let shear = [("Vy", input.forces_ved_y[i] / 1e3, "kN"), ("Vz", input.forces_ved_z[i] / 1e3, "kN")];
        let torsion = ("Mt", input.forces_mt_ed[i] / 1e6, "kNm");
        let acting: Vec<_> = shear.into_iter().chain([torsion]).filter(|force| force.1 != 0.0).collect();
        for (name, value, unit) in &acting {
            let _ = write!(text, ", {name} = {} {unit}", number(*value, 1));
        }
        text.push('\n');
        let verdict = match s.governing {
            Governing::Unloaded if !acting.is_empty() => "Keine Biegung, keine Normalkraft.".into(),
            _ => self.verdict(s),
        };
        let _ = writeln!(text, "  {verdict}");
        if s.status.bending_solved() {
            for layer in 0..self.layers() {
                self.layer_report(text, layer, s);
            }
            if s.d.is_finite() && s.x > 0.0 {
                let [x, d, ratio] = [number(s.x, 0), number(s.d, 0), number(s.x / s.d, 2)];
                let _ = writeln!(text, "  Druckzone x = {x} mm, Nutzhöhe d = {d} mm, x/d = {ratio}");
            }
        }
        if !acting.is_empty() || !self.data.webs.is_empty() {
            self.shear_report(text, i, s);
        }
        if self.strongly_compressed(i) {
            text.push_str("  Hinweis: Für einen Balken ist der Druck hoch. Prüfen, ob das Bauteil eine Stütze ist.\n");
        }
        text.push('\n');
    }

    fn shear_report(&self, text: &mut String, i: usize, s: &Station) {
        let shear = &s.shear;
        let reason = match shear.case {
            ShearCase::NoWeb => "kein Steg für diese Richtung angegeben",
            ShearCase::SeveralWebs => "mehrere Stege tragen dieselbe Richtung",
            ShearCase::BothDirections => "Vy und Vz wirken zugleich",
            ShearCase::Torsion => "Torsion wirkt, sie ist noch nicht enthalten",
            ShearCase::NoBending => "die Biegebemessung hat keine Lösung",
            ShearCase::ScaledPlane => "der Dehnungszustand gehört zu einer hochgerechneten Last",
            ShearCase::SkewLever => "der Hebelarm liegt mehr als 10° schräg zur Querkraft",
            ShearCase::NoChord => "auf der gezogenen Seite liegt keine Bewehrung",
            ShearCase::NoLever => "kein nutzbarer Hebelarm",
            ShearCase::GivenAngle => "das vorgegebene cot θ liegt außerhalb der zulässigen Grenzen",
            ShearCase::UnknownLay => "die Verlegerichtung der geneigten Bügel fehlt",
            _ => "",
        };
        if !shear.case.is_checked() {
            let skew =
                if shear.phi.is_finite() { format!(" (φ = {}°)", number(shear.phi, 1)) } else { String::new() };
            let _ = writeln!(text, "  Querkraft nicht nachgewiesen: {reason}{skew}.");
            return;
        }
        let (input, webs) = (&self.input, &self.data.webs);
        for (w, (web, stirrups)) in webs.iter().zip(&shear.webs).enumerate() {
            let (v, name) = [(input.forces_ved_y[i], "Vy"), (input.forces_ved_z[i], "Vz")][web.axis];
            let _ = write!(text, "  Querkraft {name}: ");
            if v != 0.0 && shear.case == ShearCase::StrutFails {
                let [v, max, cot] = [v.abs() / 1e3, v.abs() / shear.strut / 1e3, shear.cot_theta];
                let [v, max, cot] = [number(v, 2), number(max, 2), number(cot, 2)];
                let _ = writeln!(text, "Druckstrebe versagt, V = {v} kN > V_Rd,max = {max} kN bei cot θ = {cot}.");
                continue;
            }
            let side = usize::from(v < 0.0);
            let [need, total] = [stirrups.required[side], stirrups.total[side]];
            let [need_text, total_text] = [need, total].map(|a| number(a * CM2_PER_M, 2));
            if need == 0.0 {
                if v != 0.0 {
                    text.push_str("V ≤ V_Rd,c, ");
                }
                let _ = write!(text, "rechnerisch keine Bügel, Mindestbewehrung {total_text} cm²/m");
            } else if total > need {
                let _ = write!(text, "Mindestbewehrung {total_text} cm²/m maßgebend, rechnerisch {need_text} cm²/m");
            } else {
                let _ = write!(text, "Bügel {total_text} cm²/m erforderlich");
            }
            if !web.alpha.vertical() {
                let end = match v {
                    0.0 => "Richtung beliebig",
                    v if v > 0.0 => "oberes Ende näher am Stabanfang",
                    _ => "oberes Ende näher am Stabende",
                };
                let _ = write!(text, " (geneigt, {end})");
            }
            text.push('.');
            if let Some(existing) = input.webs_asw {
                let present = existing[i * webs.len() + w];
                let present_text = number(present * CM2_PER_M, 2);
                let _ = write!(text, " Vorhanden {present_text} cm²/m");
                text.push_str(if need > 0.0 && !web.favourable(v) {
                    ", für dieses Vorzeichen von V falsch geneigt und nicht angerechnet."
                } else if shear.case == ShearCase::TooFewStirrups && present < total {
                    ", reicht nicht."
                } else {
                    "."
                });
            }
            text.push('\n');
        }
        if shear.z.is_nan() {
            return;
        }
        let source = match shear.z_source {
            LeverSource::Bending => "aus der Biegung",
            LeverSource::Limit => "Obergrenze der Norm",
            _ => "Ersatzwert, die Biegung liefert keinen Hebelarm",
        };
        let [z, d, v_rd_c] = [number(shear.z, 0), number(shear.d, 0), number(shear.v_rd_c / 1e3, 1)];
        let _ = write!(text, "    z = {z} mm ({source}), d = {d} mm");
        if shear.phi > VISIBLE_SKEW {
            let _ = write!(text, ", Hebelarm φ = {}° schräg", number(shear.phi, 1));
        }
        let _ = writeln!(text, ", V_Rd,c = {v_rd_c} kN");
        let used = number(100.0 * shear.strut, 0);
        let limit = match shear.cot_source {
            CotSource::None => {
                let _ = writeln!(text, "    kein Fachwerk nötig, Druckstrebe unter 45° zu {used} % ausgenutzt");
                return;
            }
            CotSource::Maximum => "Höchstwert",
            CotSource::Concrete => "begrenzt durch den Betontraganteil",
            CotSource::Strut => "begrenzt durch die Druckstrebe",
            CotSource::Given => "vorgegeben",
            CotSource::Minimum => "Untergrenze",
        };
        let cot = number(shear.cot_theta, 2);
        let _ = writeln!(text, "    cot θ = {cot} ({limit}), Druckstrebe zu {used} % ausgenutzt");
    }

    fn verdict(&self, s: &Station) -> String {
        let added = self.added_area(s);
        let existing = self.data.base.iter().any(|&area| area > 0.0);
        let limit = number(self.input.xi_lim, 2);
        let unlimited = self.input.laws_eps_max[1..].iter().all(|eps| eps.is_infinite());
        // Ein Mangel bei der Querkraft ändert nichts an der Aussage zur Biegung.
        let status = if s.status.bending_solved() { Status::Ok } else { s.status };
        match (status, s.governing) {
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
            _ => {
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
        let flags = stations.iter().enumerate().fold(0, |all, (i, s)| all | self.unverified(i, s));
        let (shear, torsion, checked) = (flags & 1 != 0, flags & 2 != 0, flags & 4 != 0);
        let mut notes = vec![if checked {
            "Biegung mit Normalkraft und Querkraft im Grenzzustand der Tragfähigkeit. Mindestbewehrung in \
             Längsrichtung, Rissbreite und alle anderen Nachweise sind nicht enthalten."
                .to_string()
        } else {
            "Nur Biegung mit Normalkraft im Grenzzustand der Tragfähigkeit. Mindestbewehrung, Rissbreite \
             und alle anderen Nachweise sind nicht enthalten."
                .to_string()
        }];
        if checked {
            notes.push(
                "Die zusätzliche Längszugkraft aus Querkraft fehlt. Die Längsbewehrung gilt nur für Biegung mit \
                 Normalkraft und ist noch zu vergrößern oder über das Versatzmaß zu decken."
                    .into(),
            );
            notes.push(
                "Querkraft: gleichbleibende Bauteilhöhe, Bügel in der Druckzone nach 8.5 verankert. Bügelabstände \
                 und der Anschluss von Gurten sind nicht geprüft."
                    .into(),
            );
            if stations.iter().any(|s| s.shear.z_source == LeverSource::Substitute) {
                notes.push(
                    "Ersatzwert für z: 0,9·d oder die Obergrenze der Norm, d bis zum Schwerpunkt der Bewehrung auf \
                     der gezogenen Seite. Mit Normalkraft ist das eine Annahme. Ohne Moment gilt die ungünstigere \
                     der bewehrten Seiten."
                        .into(),
                );
            }
        }
        if shear || torsion {
            let what = match (shear, torsion) {
                (true, true) => "Querkraft und Torsion wirken, sind",
                (true, false) => "Querkraft wirkt, ist",
                _ => "Torsion wirkt, ist",
            };
            let places = if checked { " Betroffen sind die oben genannten Stationen." } else { "" };
            notes.push(format!("{what} aber nicht nachgewiesen.{places}"));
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
