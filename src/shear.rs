//! Querkraft an einem Steg: Hebelarm, Druckstrebe, Bügel und Mindestbewehrung.
//!
//! Die Normformeln stehen in `code::ec2`. Hier steht, was dafür aus der Biegung kommt
//! und wann der Nachweis nicht geführt ist.

use crate::beam::{Beam, Station, Status};
use crate::code::ec2::{COT_MIN, CotSource, Inclination, ROUNDING, ShearCode, strut_cot, strut_use};
use crate::core::fiber::Vec3;
use crate::section::Couple;

/// Größte Schräge des Hebelarms gegen die Querkraft in Grad. Softwaregrenze, kein Normwert.
const MAX_SKEW: f64 = 10.0;
/// Bis zu dieser Ausmitte, bezogen auf die Querschnittsgröße, gilt eine Normalkraft als
/// mittig. Rundung im Bezugspunkt darf die Zugseite nicht festlegen.
const CENTRIC: f64 = 1e-4;

/// Ergebnis des Querkraftnachweises. Ab 10 ist er nicht geführt.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum ShearCase {
    /// Weder Querkraft noch Torsion.
    Unloaded = 0,
    /// V ≤ V_Rd,c, rechnerisch keine Bügel.
    Concrete = 1,
    /// Das Fachwerk trägt.
    Truss = 2,
    /// Die Druckstrebe versagt.
    StrutFails = 3,
    /// Die vorhandenen Bügel sind weniger als Bedarf oder Mindestbewehrung.
    TooFewStirrups = 4,

    /// Kein Steg für diese Richtung angegeben.
    NoWeb = 10,
    SeveralWebs = 11,
    /// V_y und V_z zugleich.
    BothDirections = 12,
    Torsion = 13,
    /// Die Biegebemessung hat keine Lösung.
    NoBending = 14,
    /// Die Dehnungsebene gehört zu einer hochgerechneten Last.
    ScaledPlane = 15,
    /// Hebelarm mehr als 10° schräg zur Querkraft.
    SkewLever = 16,
    /// Keine Bewehrung auf der gezogenen Seite.
    NoChord = 17,
    /// Kein nutzbarer Hebelarm, z. B. reiner Zug ohne zweite Lage.
    NoLever = 18,
    /// Vorgegebenes cot θ außerhalb der Grenzen.
    GivenAngle = 19,
    /// Geneigte vorhandene Bügel ohne Verlegerichtung.
    UnknownLay = 20,
}

impl ShearCase {
    /// Ist der Nachweis geführt, auch mit negativem Ergebnis?
    pub fn is_checked(self) -> bool {
        (self as u8) < Self::NoWeb as u8
    }
}

/// Woher der Hebelarm kommt.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum LeverSource {
    None = 0,
    /// Abstand von Zug- und Druckresultierender.
    Bending = 1,
    /// Obergrenze der Norm.
    Limit = 2,
    /// Ersatzwert ohne Biegehebelarm.
    Substitute = 3,
}

/// Bügel eines Steges in mm²/mm: richtig verlegt für V > 0 und für V < 0.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Stirrups {
    /// Rechnerischer Bedarf.
    pub required: [f64; 2],
    /// Endgültig, mit Mindestbewehrung.
    pub total: [f64; 2],
}

/// Querkraftnachweis einer Station. Was nicht bestimmt ist, ist `NaN`.
#[derive(Debug, Clone, PartialEq)]
pub struct Shear {
    pub case: ShearCase,
    /// Hebelarm und Nutzhöhe in Richtung der Querkraft.
    pub z: f64,
    pub d: f64,
    pub z_source: LeverSource,
    /// Schräge des Hebelarms gegen die Querkraft in Grad.
    pub phi: f64,
    pub cot_theta: f64,
    pub cot_source: CotSource,
    pub v_rd_c: f64,
    /// Ausnutzung der Druckstrebe beim Winkel `cot_theta`, ohne Fachwerk unter 45°.
    pub strut: f64,
    pub webs: Vec<Stirrups>,
}

/// Ein Steg trägt die Querkraft einer Richtung.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Web {
    /// 0 = y, 1 = z.
    pub(crate) axis: usize,
    pub(crate) bw: f64,
    pub(crate) bw_tension: f64,
    /// Verlegemaß an der Seite mit kleiner und mit großer Koordinate.
    pub(crate) cover: [f64; 2],
    pub(crate) alpha: Inclination,
    pub(crate) lay: u8,
}

impl Web {
    /// Endgültige Bügel: Bedarf für das Vorzeichen von V, mindestens der Mindestwert.
    fn stirrups(&self, v: f64, need: f64, least: f64) -> Stirrups {
        let acts = |positive: bool| self.alpha.vertical() || v == 0.0 || (v > 0.0) == positive;
        let place = |value: f64| [true, false].map(|side| if acts(side) { value } else { 0.0 });
        Stirrups { required: place(need), total: place(need.max(least)) }
    }

    /// Liegen vorhandene Bügel günstig für dieses Vorzeichen von V?
    pub(crate) fn favourable(&self, v: f64) -> bool {
        self.alpha.vertical() || self.lay == if v > 0.0 { 1 } else { 2 }
    }

    fn least(&self, code: &ShearCode) -> [f64; 2] {
        code.least_stirrups(self.bw.max(self.bw_tension), self.alpha)
    }
}

/// Hebelarm und V_Rd,c für die gezogene Seite.
#[derive(Debug, Clone, Copy)]
struct Lever {
    z: f64,
    d: f64,
    source: LeverSource,
    phi: f64,
    v_rd_c: f64,
}

impl Beam<'_> {
    /// Führt den Querkraftnachweis zu einem Biegeergebnis und passt den Status an.
    pub(crate) fn add_shear(&self, i: usize, station: &mut Station) {
        let shear = self.shear(i, station).unwrap_or_else(|(case, phi)| self.open(case, phi));
        if station.status == Status::Ok {
            station.status = match shear.case {
                ShearCase::StrutFails => Status::Strut,
                ShearCase::TooFewStirrups => Status::Stirrups,
                _ => Status::Ok,
            };
        }
        station.shear = shear;
    }

    /// Nicht geführt: nur der Grund und, wenn bekannt, die Schräge.
    pub(crate) fn open(&self, case: ShearCase, phi: f64) -> Shear {
        const NAN: f64 = f64::NAN;
        Shear {
            case,
            z: NAN,
            d: NAN,
            z_source: LeverSource::None,
            phi,
            cot_theta: NAN,
            cot_source: CotSource::None,
            v_rd_c: NAN,
            strut: NAN,
            webs: vec![Stirrups { required: [NAN; 2], total: [NAN; 2] }; self.data.webs.len()],
        }
    }

    fn shear(&self, i: usize, station: &Station) -> Result<Shear, (ShearCase, f64)> {
        let (input, webs, code) = (&self.input, &self.data.webs, &self.data.shear_code);
        let open = |case| (case, f64::NAN);
        let force = [input.forces_ved_y[i], input.forces_ved_z[i]];
        if input.forces_mt_ed[i] != 0.0 {
            return Err(open(ShearCase::Torsion));
        }
        let axis = match force.map(|v| v != 0.0) {
            [true, true] => return Err(open(ShearCase::BothDirections)),
            [false, false] => None,
            [y, _] => Some(usize::from(!y)),
        };

        // Stege ohne Querkraft bekommen den Mindestwert.
        let mut shear = self.open(ShearCase::Unloaded, f64::NAN);
        for (web, stirrups) in webs.iter().zip(&mut shear.webs) {
            *stirrups = web.stirrups(0.0, 0.0, web.least(code)[0]);
        }
        if let Some(axis) = axis {
            let mut of_axis = (0..webs.len()).filter(|&w| webs[w].axis == axis);
            let index = of_axis.next().ok_or(open(ShearCase::NoWeb))?;
            if of_axis.next().is_some() {
                return Err(open(ShearCase::SeveralWebs));
            }
            if station.status != Status::Ok {
                return Err(open(ShearCase::NoBending));
            }
            self.loaded_web(i, station, index, force[axis], &mut shear)?;
        }
        self.check_existing(i, force, &mut shear)?;
        Ok(shear)
    }

    /// Der Steg, der die Querkraft trägt.
    fn loaded_web(
        &self,
        i: usize,
        station: &Station,
        index: usize,
        force: f64,
        shear: &mut Shear,
    ) -> Result<(), (ShearCase, f64)> {
        let (web, code, v) = (&self.data.webs[index], &self.data.shear_code, force.abs());
        let sigma_cp = -self.input.forces_ned[i] / self.input.ac;
        let lever = self.lever(i, station, web, sigma_cp)?;
        (shear.z, shear.d, shear.z_source, shear.phi) = (lever.z, lever.d, lever.source, lever.phi);
        shear.v_rd_c = lever.v_rd_c;

        let given = self.input.station_cot_fixed.map_or(f64::NAN, |fixed| fixed[i]);
        let load = code.strut_load(v, web.bw, lever.z);
        let least = web.least(code);
        let fails = Stirrups { required: [f64::NAN; 2], total: [f64::NAN; 2] };
        shear.strut = strut_use(load, COT_MIN, web.alpha);
        // Mehr als die Druckstrebe unter 45° trägt der Steg nie, auch nicht ohne Bügel.
        let Some(flattest) = strut_cot(load, web.alpha) else {
            let source = if given == COT_MIN { CotSource::Given } else { CotSource::Strut };
            (shear.cot_theta, shear.cot_source) = (COT_MIN, source);
            (shear.case, shear.webs[index]) = (ShearCase::StrutFails, fails);
            return Ok(());
        };
        if v <= lever.v_rd_c {
            (shear.case, shear.webs[index]) = (ShearCase::Concrete, web.stirrups(force, 0.0, least[0]));
            return Ok(());
        }

        let (limit, source) = code.cot_limit(v, web.bw, lever.z, sigma_cp);
        let (cot, source) = if given.is_nan() {
            if flattest < limit { (flattest, CotSource::Strut) } else { (limit, source) }
        } else if (COT_MIN..=limit * (1.0 + ROUNDING)).contains(&given) {
            (given, CotSource::Given)
        } else {
            return Err((ShearCase::GivenAngle, lever.phi));
        };
        (shear.cot_theta, shear.cot_source) = (cot, source);
        shear.strut = strut_use(load, cot, web.alpha);
        (shear.case, shear.webs[index]) = if shear.strut > 1.0 + ROUNDING {
            (ShearCase::StrutFails, fails)
        } else {
            let need = code.stirrups(v, lever.z, cot, web.alpha);
            (ShearCase::Truss, web.stirrups(force, need, least[1]))
        };
        Ok(())
    }

    /// Vergleicht vorhandene Bügel mit Bedarf und Mindestwert.
    fn check_existing(&self, i: usize, force: [f64; 2], shear: &mut Shear) -> Result<(), (ShearCase, f64)> {
        let Some(existing) = self.input.webs_asw else { return Ok(()) };
        if shear.case == ShearCase::StrutFails {
            return Ok(());
        }
        let webs = &self.data.webs;
        for (w, (web, stirrups)) in webs.iter().zip(&shear.webs).enumerate() {
            let (v, present) = (force[web.axis], existing[i * webs.len() + w]);
            let side = usize::from(v < 0.0);
            let (required, total) = (stirrups.required[side], stirrups.total[side]);
            // Für die Mindestbewehrung ist die Verlegerichtung gleichgültig.
            let counted = if required > 0.0 {
                if web.lay == 0 && !web.alpha.vertical() {
                    return Err((ShearCase::UnknownLay, shear.phi));
                }
                if web.favourable(v) { present } else { 0.0 }
            } else {
                present
            };
            if counted < total * (1.0 - ROUNDING) {
                shear.case = ShearCase::TooFewStirrups;
            }
        }
        Ok(())
    }

    /// Hebelarm in Richtung der Querkraft, aus der Biegung oder als Ersatzwert.
    fn lever(&self, i: usize, station: &Station, web: &Web, sigma_cp: f64) -> Result<Lever, (ShearCase, f64)> {
        let (section, code) = (&self.data.section, &self.data.shear_code);
        // Unter der Auflösung des Netzes sagt der Dehnungszustand nichts über den Hebelarm.
        let load = self.load(i);
        let couple = if self.raise(&load) > 1.0 {
            Couple::default()
        } else {
            station.couple.ok_or((ShearCase::ScaledPlane, f64::NAN))?
        };
        let (lo, hi) = if web.axis == 0 { section.extent(1.0, 0.0) } else { section.extent(0.0, 1.0) };
        let asl = |side: usize| self.input.station_asl.map_or(0.0, |asl| asl[2 * i + side]);
        // Seite 0 liegt bei kleiner, Seite 1 bei großer Koordinate.
        let resistance = |side: usize, d: f64| code.concrete_resistance(web.bw_tension, d, asl(side), sigma_cp);

        if couple.tension > 0.0 && couple.has_compression() {
            let (t, c) = (couple.tension_at, couple.compression_at);
            let (along, across) = (t[web.axis] - c[web.axis], t[1 - web.axis] - c[1 - web.axis]);
            let phi = across.abs().atan2(along.abs()).to_degrees();
            if phi > MAX_SKEW {
                return Err((ShearCase::SkewLever, phi));
            }
            let side = usize::from(along > 0.0);
            let d = if side == 1 { t[web.axis] - lo } else { hi - t[web.axis] };
            let limit = code.lever_limit(d, web.cover[1 - side]);
            let (z, source) =
                if along.abs() <= limit { (along.abs(), LeverSource::Bending) } else { (limit, LeverSource::Limit) };
            if z <= 0.0 {
                return Err((ShearCase::NoLever, phi));
            }
            return Ok(Lever { z, d, source, phi, v_rd_c: resistance(side, d) });
        }

        let chords = [0, 1].map(|side| self.chord(station, web.axis, side));
        let only_tension = couple.tension > 0.0;
        let mut worst: Option<Lever> = None;
        for side in self.tension_sides(&load, web.axis) {
            let Some(chord) = chords[side] else { continue };
            let d = if side == 1 { chord - lo } else { hi - chord };
            let mut z = code.substitute_lever(d, web.cover[1 - side]);
            if only_tension {
                let other = chords[1 - side].ok_or((ShearCase::NoLever, f64::NAN))?;
                z = z.min((chord - other).abs());
            }
            if z <= 0.0 {
                return Err((ShearCase::NoLever, f64::NAN));
            }
            let mut lever = Lever { z, d, source: LeverSource::Substitute, phi: f64::NAN, v_rd_c: resistance(side, d) };
            if let Some(other) = worst {
                lever.v_rd_c = lever.v_rd_c.min(other.v_rd_c);
                if other.z <= z {
                    lever = Lever { v_rd_c: lever.v_rd_c, ..other };
                }
            }
            worst = Some(lever);
        }
        worst.ok_or((ShearCase::NoChord, f64::NAN))
    }

    /// Mögliche Zugseiten ohne Biegehebelarm: die vom Moment gezogene, bei mittiger
    /// Normalkraft und ohne nennenswerte Last beide.
    fn tension_sides(&self, load: &Vec3, axis: usize) -> std::ops::RangeInclusive<usize> {
        let &[n, my, mz] = load;
        // My > 0 zieht die Seite mit großem z, Mz > 0 die mit kleinem y.
        let moment = [-mz, my][axis];
        if moment.abs() <= CENTRIC * n.abs() * self.data.section.size || self.raise(load) > 1.0 {
            0..=1
        } else {
            let side = usize::from(moment > 0.0);
            side..=side
        }
    }

    /// Lage des Zuggurts auf einer Seite des Schwerpunkts: Schwerpunkt der Bewehrung dort.
    /// Liegt noch keine, zählt die Verteilung der Stäbe, die wachsen dürfen.
    fn chord(&self, station: &Station, axis: usize, side: usize) -> Option<f64> {
        let section = &self.data.section;
        let position = |k: usize| [section.bars[k].y, section.bars[k].z][axis];
        let beyond = |k: &usize| {
            let s = position(*k);
            s.abs() > 1e-6 * section.size && (s > 0.0) == (side == 1)
        };
        let centre = |weight: &dyn Fn(usize) -> f64| {
            let (mut sum, mut moment) = (0.0, 0.0);
            for k in (0..section.bars.len()).filter(beyond) {
                sum += weight(k);
                moment += weight(k) * position(k);
            }
            (sum > 0.0).then(|| moment / sum)
        };
        let grows = |k: usize| self.data.group_of[usize::from(self.input.bars_layer[k])].is_some();
        centre(&|k| station.bars[k].area).or_else(|| centre(&|k| if grows(k) { self.input.bars_as0[k] } else { 0.0 }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::beam::Governing;
    use crate::code::ec2::tests::german;
    use crate::input::{Input, Prepared};
    use crate::section::NoPlane;
    use crate::section::tests::rectangle;

    /// Ohne eigene Dehnungsebene steht die des Grenzzustands im Ergebnis. Sie taugt nicht
    /// für den Hebelarm; die Biegewerte bleiben.
    #[test]
    fn hochgerechnete_dehnungsebene_ist_nicht_gefuehrt() {
        let (n, my, vz, zero) = ([-500e3], [150e6], [200e3], [0.0]);
        let input = Input {
            count: 1,
            forces_ned: &n,
            forces_med_y: &my,
            forces_med_z: &zero,
            forces_ved_y: &zero,
            forces_ved_z: &vz,
            forces_mt_ed: &zero,
            bars_as0: &[900.0; 4],
            bars_layer: &[0, 0, 1, 1],
            ac: 150e3,
            ..Input::default()
        };
        let web = Web {
            axis: 1,
            bw: 300.0,
            bw_tension: 300.0,
            cover: [36.0; 2],
            alpha: Inclination::from_degrees(90.0),
            lay: 0,
        };
        let data = Prepared {
            section: rectangle(),
            groups: Vec::new(),
            base: vec![900.0; 4],
            layers: 2,
            group_of: vec![None; 2],
            origin: (0.0, 0.0),
            webs: vec![web],
            shear_code: german(),
        };
        let beam = Beam { input, data };
        let load = beam.load(0);
        let plane = beam.data.section.equilibrium(&[900.0; 4], &load, None).unwrap();
        let state = |own| {
            let mut station = beam.state(own, &load, &[], &plane, 1.0, Governing::Sufficient);
            beam.add_shear(0, &mut station);
            station
        };
        let (own, scaled) = (state(Ok(plane)), state(Err(NoPlane::Stalled)));
        assert_eq!((own.shear.case, own.shear.z_source), (ShearCase::Truss, LeverSource::Bending));
        assert_eq!((scaled.shear.case, scaled.status), (ShearCase::ScaledPlane, Status::Ok));
        assert!(scaled.shear.z.is_nan() && scaled.shear.webs[0].total[0].is_nan());
        assert_eq!((own.plane, own.z_arm), (scaled.plane, scaled.z_arm));
    }

    /// Das Kräftepaar trägt die Last: Kräfte und Momente sind im Gleichgewicht.
    #[test]
    fn kraeftepaar_ist_im_gleichgewicht() {
        let section = rectangle();
        let areas = [900.0, 500.0, 900.0, 700.0];
        let load = [-300e3, 160e6, 25e6];
        let plane = section.equilibrium(&areas, &load, None).unwrap();
        let couple = section.couple(&plane, &areas, &load);
        let ([yt, zt], [yc, zc]) = (couple.tension_at, couple.compression_at);
        let (t, c) = (couple.tension, couple.compression);
        assert!(t > 0.0 && c > t);
        for (found, expected) in [(t - c, load[0]), (t * zt - c * zc, load[1]), (c * yc - t * yt, load[2])] {
            assert!((found - expected).abs() < 1e-6 * expected.abs(), "{found} statt {expected}");
        }
        // Die Druckkraft liegt bei den gedrückten Fasern und Stäben, nicht nur rechnerisch dort.
        let concrete = section.resultants(&plane, &[0.0; 4]);
        let steel = section.bars.iter().zip(areas).map(|(bar, area)| {
            let stress = section.bar_stress(bar, plane.strain(bar.y, bar.z));
            let force = if stress.steel < 0.0 { area * stress.net } else { 0.0 };
            [force, force * bar.z]
        });
        let [force, moment] =
            steel.fold([concrete.f[0], concrete.f[1]], |sum, part| [sum[0] + part[0], sum[1] + part[1]]);
        assert!((force + c).abs() < 1e-4 * c && (moment / force - zc).abs() < 0.1, "{moment} / {force} statt {zc}");
    }
}
