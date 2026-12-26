//! Bemessungslauf über alle Stationen.

use crate::core::fiber::{Plane, Vec3};
use crate::input::{Input, Prepared};
use crate::search::{BALANCE_TOL, Boundary, Found, Search, areas};
use crate::section::{Couple, NoPlane};
use crate::shear::{Shear, ShearCase};

/// Statuscodes des Protokolls. 3 (Dehnungsgrenze) entsteht hier nicht: Zustände jenseits
/// der Grenzdehnungen gehören nicht zum Suchbereich, das Ergebnis ist dann
/// `NoEquilibrium`. Bei `Strut` und `Stirrups` gelten die Biegewerte trotzdem.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum Status {
    Ok = 0,
    /// Kein Gleichgewicht im zulässigen Bereich, im Nachweis η < 1.
    NoEquilibrium = 1,
    /// Die Druckstrebe versagt.
    Strut = 2,
    /// Mit größerem `as_max` gäbe es eine Lösung.
    MaxArea = 4,
    /// Verfahren nicht konvergiert, keine Aussage über die Tragfähigkeit.
    NotConverged = 5,
    /// Die vorhandene Querkraftbewehrung reicht nicht.
    Stirrups = 6,
}

impl Status {
    /// Hat die Biegung eine Lösung?
    pub fn bending_solved(self) -> bool {
        matches!(self, Self::Ok | Self::Strut | Self::Stirrups)
    }
}

/// Was das Ergebnis bestimmt.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum Governing {
    /// Keine Schnittgrößen.
    Unloaded = 0,
    /// Beton und vorhandene Bewehrung reichen, keine Zulage nötig.
    Sufficient = 1,
    /// Bruchstauchung am gedrückten Rand.
    ConcreteStrain = 2,
    /// Querschnitt ganz überdrückt, Stauchung εc2 maßgebend.
    FullCompression = 3,
    /// Grenzdehnung des Stahls. Nennt das Gesetz keine, gelten rechnerisch 100 ‰.
    SteelStrain = 4,
    /// x/d-Grenze. Bei Status 0 ohne Zulage ein Hinweis: Sie ist überschritten.
    DepthLimit = 5,
    /// Höchstwert der Bewehrung.
    MaxArea = 6,
    /// Die freigegebenen Lagen können die Last nicht aufnehmen.
    NoEquilibrium = 7,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BarResult {
    pub area: f64,
    pub eps: f64,
    pub sigma: f64,
}

/// Ergebnis einer Station. Ohne Lösung sind alle Zahlen `NaN`, nie 0.
#[derive(Debug, Clone, PartialEq)]
pub struct Station {
    pub status: Status,
    pub governing: Governing,
    /// Tragfähigkeitsfaktor η auf N, My und Mz gemeinsam. Im Nachweis, sonst nur, wenn die
    /// x/d-Grenze eine Bemessung mit Reserve (η > 1) verlangt.
    pub capacity: f64,
    /// Zulagefaktor je Lage.
    pub layer_factor: Vec<f64>,
    /// Dehnungsebene, ε0 im Bezugspunkt.
    pub plane: Plane,
    pub bars: Vec<BarResult>,
    /// Fläche aller gezogenen Stäbe einschließlich vorhandener.
    pub as_l: f64,
    /// Fläche aller gedrückten Stäbe einschließlich vorhandener.
    pub as_c: f64,
    /// Abstand der Zug- und Druckresultierenden, senkrecht zur Nulllinie.
    pub z_arm: f64,
    /// Druckzonenhöhe und Nutzhöhe bis zur Resultierenden der Zugkräfte im Stahl.
    pub x: f64,
    pub d: f64,
    pub shear: Shear,
    /// Kräftepaar der Biegung. Fehlt, wenn die Dehnungsebene zu einer hochgerechneten
    /// Last gehört.
    pub(crate) couple: Option<Couple>,
}

/// Ein geprüfter Querschnitt, bereit für beliebig viele Lasten.
#[derive(Debug)]
pub struct Beam<'a> {
    pub(crate) input: Input<'a>,
    pub(crate) data: Prepared,
}

impl<'a> Beam<'a> {
    /// Prüft die Eingabe. Der Fehlertext nennt Puffer, Stelle und Grund.
    pub fn new(input: &Input<'a>) -> Result<Self, String> {
        Ok(Self { input: *input, data: input.prepare()? })
    }

    pub fn layers(&self) -> usize {
        self.data.layers
    }

    /// Keine Lage darf wachsen: Es wird nur die Tragfähigkeit nachgewiesen.
    pub fn is_check(&self) -> bool {
        self.data.groups.is_empty()
    }

    /// Bemisst alle Stationen der Reihe nach. Das Ergebnis einer Station hängt nicht
    /// von den anderen ab.
    pub fn stations(&self) -> impl Iterator<Item = Station> + '_ {
        let data = &self.data;
        let mut search = Search::new(&data.section, &data.groups, &data.base);
        (0..self.input.count).map(move |i| {
            let mut station = self.station(&mut search, i);
            self.add_shear(i, &mut station);
            station
        })
    }

    /// Schnittgrößen, bezogen auf den Ursprung des Querschnitts.
    pub(crate) fn load(&self, i: usize) -> Vec3 {
        let Input { forces_ned, forces_med_y, forces_med_z, ref_point_y, ref_point_z, .. } = self.input;
        let (y0, z0) = self.data.origin;
        let n = forces_ned[i];
        [n, forces_med_y[i] - n * (z0 - ref_point_z), forces_med_z[i] + n * (y0 - ref_point_y)]
    }

    /// Faktor, der die Last mindestens auf die Kraft einer Betonfaser hebt. Weniger löst das
    /// Netz nicht sicher auf.
    pub(crate) fn raise(&self, load: &Vec3) -> f64 {
        let section = &self.data.section;
        let finest = section.crushing_force() / section.fibers.area.len() as f64;
        (finest / section.load_scale(load)).max(1.0)
    }

    fn station(&self, search: &mut Search, i: usize) -> Station {
        let Prepared { section, groups, base, .. } = &self.data;
        let load = self.load(i);
        let none = vec![0.0; groups.len()];
        if load == [0.0; 3] {
            let mut station = self.solved(&load, &none, &Plane::default(), Governing::Unloaded);
            if self.is_check() {
                station.capacity = f64::INFINITY;
            }
            return station;
        }
        // Tragen Beton und Grundbewehrung allein?
        let has_base = base.iter().any(|&area| area > 0.0);
        let mut plane = Err(NoPlane::Unbounded);
        if has_base || section.thrust_inside(&load) {
            plane = section.equilibrium(base, &load, search.axis_view(&load));
        }
        let sufficient = plane.is_ok_and(|plane| section.admissible(&plane, base));
        if sufficient && !self.is_check() && !(has_base && self.input.xi_lim.is_finite()) {
            let plane = plane.expect("eben geprüft");
            return self.solved(&load, &none, &plane, Governing::Sufficient);
        }

        // Kleinere Lasten anzuheben liegt auf der sicheren Seite. Beim Lastfaktor hebt es
        // sich heraus.
        let raise = self.raise(&load);
        let raised = load.map(|v| v * raise);

        if self.is_check() || sufficient || plane == Err(NoPlane::Stalled) {
            let found = search.capacity(&raised);
            let eta = found.factors[0] * raise;
            if !found.balanced() || !eta.is_finite() {
                return self.failed(Status::NotConverged, Governing::NoEquilibrium);
            }
            if eta >= 1.0 - BALANCE_TOL || sufficient {
                let xi_lim = self.input.xi_lim;
                let exceeded = match section.bending(&found.plane, base) {
                    Some(b) => b.x > xi_lim * b.d * (1.0 + 1e-6),
                    None => xi_lim.is_finite() && found.plane.eps0 < 0.0, // gleichmäßig gedrückt
                };
                let governing = if exceeded { Governing::DepthLimit } else { Governing::Sufficient };
                let mut station = self.state(plane, &load, &none, &found.plane, eta, governing);
                if self.is_check() {
                    station.capacity = eta;
                }
                return station;
            }
            if self.is_check() {
                let mut station = self.failed(Status::NoEquilibrium, governing(&found));
                station.capacity = eta;
                return station;
            }
        }

        let xi_lim = self.input.xi_lim;
        let mut design = |load: Vec3| {
            let found = search.reinforce(&load, xi_lim);
            let limit = load.map(|v| v * found.load_factor);
            let verified = found.balanced() && search.verified(&limit, &found, xi_lim);
            (load, found, verified)
        };
        let (mut load, mut found, mut verified) = design(load);
        if raise > 1.0 && !verified {
            (load, found, verified) = design(raised);
        }
        if !found.balanced() {
            return self.explain(search, &load);
        }
        if !verified {
            return self.failed(Status::NotConverged, governing(&found));
        }
        if found.load_factor <= 1.0 + BALANCE_TOL {
            return self.solved(&load, &found.factors, &found.plane, governing(&found));
        }
        // Mit Reserve ist der Grenzzustand nicht erreicht: Ebene unter der wirklichen Last.
        let plane = section.equilibrium(&areas(base, groups, &found.factors), &load, search.axis_view(&load));
        let factor = found.load_factor;
        let mut station = self.state(plane, &load, &found.factors, &found.plane, factor, governing(&found));
        station.capacity = found.load_factor;
        station
    }

    /// Sucht den Grund, warum keine Bewehrung reicht: Grenzen einzeln lösen.
    fn explain(&self, search: &mut Search, load: &Vec3) -> Station {
        let xi_lim = self.input.xi_lim;
        if search.reinforce_unbounded(load, xi_lim).balanced() {
            return self.failed(Status::MaxArea, Governing::MaxArea);
        }
        if xi_lim.is_finite() && search.reinforce_unbounded(load, f64::INFINITY).balanced() {
            return self.failed(Status::NoEquilibrium, Governing::DepthLimit);
        }
        self.failed(Status::NoEquilibrium, Governing::NoEquilibrium)
    }

    /// Zustand unter der wirklichen Last. Ohne eigene Ebene gilt die des Grenzzustands bei
    /// `factor`·Last. Ihre Kräfte passen nicht zur Querkraft, deshalb fehlt dann `couple`.
    pub(crate) fn state(
        &self,
        plane: Result<Plane, NoPlane>,
        load: &Vec3,
        factors: &[f64],
        limit: &Plane,
        factor: f64,
        governing: Governing,
    ) -> Station {
        match plane {
            Ok(plane) => self.solved(load, factors, &plane, governing),
            Err(_) => {
                let station = self.solved(&load.map(|v| v * factor), factors, limit, governing);
                Station { couple: None, ..station }
            }
        }
    }

    fn solved(&self, load: &Vec3, factors: &[f64], plane: &Plane, governing: Governing) -> Station {
        let Prepared { section, groups, base, group_of, origin, .. } = &self.data;
        let areas = areas(base, groups, factors);
        let results = section.bars.iter().zip(&areas).map(|(bar, &area)| {
            let eps = plane.strain(bar.y, bar.z);
            BarResult { area, eps, sigma: section.bar_stress(bar, eps).steel }
        });
        let bars: Vec<_> = results.collect();
        let sum = |tension: bool| bars.iter().filter(|b| (b.eps >= 0.0) == tension).map(|b| b.area).sum();

        let (mut x, mut d, mut z_arm) = (f64::NAN, f64::NAN, f64::NAN);
        if let Some(bending) = section.bending(plane, &areas) {
            x = bending.x.max(0.0);
            // Druckresultierende aus dem Gleichgewicht: Beton und gedrückter Stahl.
            let compression = load[0] - bending.tension;
            if bending.tension > 0.0 {
                d = bending.d;
                let moment = bending.cos * load[1] - bending.sin * load[2];
                let lever = bending.edge + d;
                // Ohne Druckzone bleibt nur Rundung übrig, dann gibt es keinen Hebelarm.
                if -compression > 1e-4 * bending.tension {
                    z_arm = lever - (moment - bending.tension * lever) / compression;
                }
            }
        }
        let (ref_y, ref_z) = (self.input.ref_point_y - origin.0, self.input.ref_point_z - origin.1);
        Station {
            status: Status::Ok,
            governing,
            capacity: f64::NAN,
            layer_factor: group_of.iter().map(|g| g.map_or(0.0, |g| factors[g])).collect(),
            plane: Plane { eps0: plane.strain(ref_y, ref_z), ..*plane },
            as_l: sum(true),
            as_c: sum(false),
            bars,
            z_arm,
            x,
            d,
            shear: self.open(ShearCase::NoBending, f64::NAN),
            couple: Some(section.couple(plane, &areas, load)),
        }
    }

    fn failed(&self, status: Status, governing: Governing) -> Station {
        const NAN: f64 = f64::NAN;
        Station {
            status,
            governing,
            capacity: NAN,
            layer_factor: vec![NAN; self.data.layers],
            plane: Plane { eps0: NAN, kappa_y: NAN, kappa_z: NAN },
            bars: vec![BarResult { area: NAN, eps: NAN, sigma: NAN }; self.data.section.bars.len()],
            as_l: NAN,
            as_c: NAN,
            z_arm: NAN,
            x: NAN,
            d: NAN,
            shear: self.open(ShearCase::NoBending, NAN),
            couple: None,
        }
    }
}

fn governing(found: &Found) -> Governing {
    match found.boundary {
        Boundary::DepthLimit => Governing::DepthLimit,
        Boundary::Steel => Governing::SteelStrain,
        Boundary::Concrete => Governing::ConcreteStrain,
        Boundary::FullCompression => Governing::FullCompression,
    }
}
