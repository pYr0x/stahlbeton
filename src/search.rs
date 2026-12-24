//! Bewehrungssuche: kleinste Zulage, mit der der Querschnitt die Last trägt.
//!
//! Drei ineinanderliegende Schritte:
//!
//! 1. **Innen** steht die Dehnungsebene fest. Alle Spannungen sind bekannt, und
//!    Gleichgewicht, Höchstwerte und x/d-Grenze sind linear in den Zulagen. Das
//!    kleine Programm in [`qp`](crate::core::qp) liefert die kleinste Zulage und ihre Empfindlichkeit
//!    gegenüber der Ebene.
//! 2. **Mitte:** Für eine Richtung θ läuft t über alle Grenzdehnungszustände
//!    ([`Limits`](crate::section::Limits)).
//! 3. **Außen** wird θ gesucht ([`Turn`]). Sind Querschnitt und Last symmetrisch,
//!    steht θ fest.
//!
//! Der Bedarf hat über (θ, t) meist mehrere Täler. Beide Suchen tasten deshalb erst
//! ab und engen dann jedes aussichtsreiche Tal ein. Der Schlupf im inneren Programm macht den Zielwert überall endlich und führt die
//! Suche auch dann zur Lösung, wenn es nur einen einzigen passenden Zustand gibt.
//!
//! Dieselbe Suche liefert den Tragfähigkeitsfaktor: Statt der Zulagen ist dann der
//! Lastfaktor die Unbekannte.

mod model;
mod ray;
mod turn;

use std::f64::consts::{FRAC_PI_2, PI};

use crate::core::fiber::{Fibers, Plane, Vec3, View};
use crate::search::model::{Model, T, THETA, Task, Workspace};
use crate::search::ray::{Concrete, Ray};
use crate::search::turn::{Effort, Turn};
use crate::section::{Bar, Section};

/// Ab diesem bezogenen Fehler gilt das Gleichgewicht als verfehlt.
pub(crate) const BALANCE_TOL: f64 = 1e-6;

/// Bewehrungsgrad, bis zu dem eine Bemessung mit Reserve zählt: Höchstwert für Balken nach
/// NA zu 9.2.1.1 (3). Bei hohem Druck gäbe es sonst Lösungen mit mehr Stahl als Beton.
const MAX_RATIO: f64 = 0.08;

/// Lagen mit gemeinsamem Zulagefaktor.
#[derive(Debug, Clone)]
pub(crate) struct Group {
    /// Stab und Fläche bei Zulagefaktor 1.
    pub(crate) bars: Vec<(usize, f64)>,
    pub(crate) as0: f64,
    /// Größter Zulagefaktor.
    pub(crate) limit: f64,
    /// Platz in der Reihenfolge, ab 0.
    pub(crate) rank: usize,
}

/// Freigegebene Stufe der Reihenfolge, getrennt für gezogene und gedrückte Lagen.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Stage {
    pub(crate) tension: usize,
    pub(crate) compression: usize,
}

impl Stage {
    fn open(&self, side: Side) -> usize {
        match side {
            Side::Tension => self.tension,
            Side::Compression => self.compression,
        }
    }

    /// Lagen dieses Platzes müssen auf beiden Seiten voll sein.
    fn fills(&self, rank: usize) -> bool {
        rank < self.tension.min(self.compression)
    }
}

/// Wirkung einer Lage nach dem Vorzeichen ihrer Kraft.
///
/// An der Spannung null wechselt eine Lage die Seite, und mit ihr springt, was die
/// Reihenfolge verlangt. Über diesen Sprung hinweg kann die Suche nicht führen. Wo er
/// zählt, wird die Seite deshalb vorgeschrieben, und jede Möglichkeit ist eine eigene Suche.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Side {
    Tension,
    Compression,
}

impl Side {
    fn other(self) -> Self {
        match self {
            Self::Tension => Self::Compression,
            Self::Compression => Self::Tension,
        }
    }

    fn of(force: f64) -> Self {
        if force > 0.0 { Self::Tension } else { Self::Compression }
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Goal {
    /// Kleinste Zulage. `bounded`: Höchstwerte gelten. `reserve`: Der Grenzzustand darf
    /// auch bei einem Vielfachen der Last liegen.
    Reinforce { stage: Stage, bounded: bool, xi_lim: f64, reserve: bool },
    /// Größter Lastfaktor bei vorhandener Bewehrung.
    Capacity,
}

/// Das beste gefundene Ergebnis.
#[derive(Debug, Clone)]
pub(crate) struct Found {
    pub(crate) plane: Plane,
    /// Zulagefaktor je Gruppe, bei [`Goal::Capacity`] nur der Lastfaktor.
    pub(crate) factors: Vec<f64>,
    /// Vielfaches der Last, bei dem der Grenzzustand liegt. Ohne `reserve` 1.
    pub(crate) load_factor: f64,
    /// Zielwert, vergleichbar zwischen Stufen derselben Last.
    pub(crate) value: f64,
    /// Bezogener Gleichgewichtsfehler im Suchmodell.
    pub(crate) imbalance: f64,
    pub(crate) boundary: Boundary,
    /// Seite je Gruppe, vorgeschrieben oder gefunden. Leer bei [`Goal::Capacity`].
    sides: Vec<Side>,
}

/// Grenze, an der das Ergebnis liegt.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Boundary {
    Steel,
    Concrete,
    FullCompression,
    DepthLimit,
}

/// Alle Richtungen für eine Auswahl mitwirkender Stäbe. Sie hängen nicht von der
/// Last ab und werden für alle Stationen wiederverwendet.
#[derive(Debug)]
struct Rays {
    active: Vec<bool>,
    xi_lim: f64,
    axis: Option<usize>,
    /// Feines Raster über den vollen Kreis, mit Symmetrie nur die beiden
    /// Achsrichtungen. Berechnet wird eine Richtung erst, wenn sie gebraucht wird.
    rays: Vec<Option<Ray>>,
    /// Winkel des Rasters, aufsteigend. Der letzte schließt den Kreis.
    thetas: Vec<f64>,
}

#[derive(Debug)]
pub(crate) struct Search<'a> {
    model: Model<'a>,
    /// Sicht und Spiegelgruppe je Gruppe für jede Symmetrieachse: [0] senkrecht
    /// (Last My), [1] waagerecht (Last Mz).
    axes: [Option<(View, Vec<usize>)>; 2],
    cache: Vec<Rays>,
    view: View,
    work: Workspace,
    effort: Effort,
}

impl<'a> Search<'a> {
    pub(crate) fn new(section: &'a Section, groups: &'a [Group], base: &'a [f64]) -> Self {
        let strongest = section.bars.iter().map(|bar| {
            let law = &section.steels[bar.law];
            law.eval(law.eps_max.min(0.1)).0
        });
        let stress = strongest.fold(1.0, f64::max);
        let axes = [0.0, FRAC_PI_2].map(|theta| {
            let mut view = View::default();
            view.rebuild(&section.fibers, theta);
            mirror(section, groups, base, theta).map(|mirror| (view, mirror))
        });
        Self {
            model: Model { section, groups, base, stress },
            axes,
            cache: Vec::new(),
            view: View::default(),
            work: Workspace::default(),
            effort: Effort::default(),
        }
    }

    /// Symmetrieachse, in deren Ebene die Last wirkt.
    fn axis(&self, load: &Vec3) -> Option<usize> {
        let negligible = 1e-9 * self.model.section.load_scale(load) * self.model.section.size;
        (0..2).find(|&i| self.axes[i].is_some() && load[2 - i].abs() <= negligible)
    }

    /// Sicht der Symmetrieachse, falls die Last in ihrer Ebene wirkt.
    pub(crate) fn axis_view(&self, load: &Vec3) -> Option<&View> {
        self.axis(load).and_then(|i| self.axes[i].as_ref()).map(|(view, _)| view)
    }

    /// Kleinste Zulage.
    pub(crate) fn reinforce(&mut self, load: &Vec3, xi_lim: f64) -> Found {
        self.with_reserve(xi_lim, |search, reserve| search.reinforce_in_stages(load, xi_lim, reserve))
    }

    /// Mit x/d-Grenze darf der Grenzzustand über der Last liegen. Vorhandene Bewehrung lässt
    /// sich nicht wegnehmen, und oft hält erst mehr Druckbewehrung, als die Last braucht,
    /// die Grenze ein.
    fn with_reserve(&mut self, xi_lim: f64, design: impl Fn(&mut Self, bool) -> Found) -> Found {
        if xi_lim.is_finite() {
            let found = design(self, true);
            let Model { section, groups, base, .. } = self.model;
            let steel: f64 = areas(base, groups, &found.factors).iter().sum();
            let buildable = steel <= MAX_RATIO * section.fibers.area.iter().sum::<f64>();
            if found.balanced() && (found.load_factor == 1.0 || buildable) {
                return found;
            }
        }
        design(self, false)
    }

    /// Kleinste Zulage über alle Stufen der Reihenfolge.
    ///
    /// Jede Stufe wird zuerst ohne die Bedingung gelöst, dass frühere Lagen voll sind. Das
    /// Ergebnis ist eine untere Schranke. Verletzt es die Bedingung bei einer Lage, folgen
    /// zwei Suchen: Entweder ist sie voll, oder sie liegt auf der anderen Seite.
    fn reinforce_in_stages(&mut self, load: &Vec3, xi_lim: f64, reserve: bool) -> Found {
        let groups = self.model.groups;
        let mirror = self.axis(load).and_then(|i| self.axes[i].as_ref()).map(|(_, mirror)| mirror.clone());
        let ranks = groups.iter().map(|g| g.rank + 1).max().unwrap_or(1);
        let mut best: Option<Found> = None;
        for tension in 0..ranks {
            for compression in 0..ranks {
                let stage = Stage { tension, compression };
                // Eine Lage ohne Höchstwert wird nie voll.
                let endless = |g: &&Group| g.limit == f64::INFINITY;
                if groups.iter().filter(endless).any(|g| stage.fills(g.rank)) {
                    continue;
                }
                let side = |g: &Group| match g.limit == f64::INFINITY {
                    true if g.rank < tension => Some(Side::Compression),
                    true if g.rank < compression => Some(Side::Tension),
                    _ => None,
                };
                let mut open = vec![groups.iter().map(side).collect::<Vec<_>>()];
                while let Some(sides) = open.pop() {
                    let found = self.solve(load, Goal::Reinforce { stage, bounded: true, xi_lim, reserve }, &sides);
                    if best.as_ref().is_some_and(|b| !found.beats(b)) {
                        continue;
                    }
                    let Some(g) = found.balanced().then(|| self.unfilled(&found, &sides)).flatten() else {
                        best = Some(found);
                        continue;
                    };
                    // Zuletzt abgelegt, zuerst gelöst: Eine Lage ohne Aufgabe ist billiger.
                    for side in [found.sides[g], found.sides[g].other()] {
                        let mut sides = sides.clone();
                        sides[g] = Some(side);
                        // Die Suche in der Symmetrieebene gilt nur, wenn auch die Vorgaben
                        // symmetrisch sind.
                        if let Some(mirror) = &mirror {
                            sides[mirror[g]] = Some(side);
                        }
                        open.push(sides);
                    }
                }
            }
        }
        best.expect("mindestens eine Stufe")
    }

    /// Lage, die nicht voll ist, obwohl auf ihrer Seite schon eine spätere trägt.
    fn unfilled(&self, found: &Found, sides: &[Option<Side>]) -> Option<usize> {
        let groups = self.model.groups;
        let total: f64 = groups.iter().zip(&found.factors).map(|(g, f)| g.as0 * f).sum();
        let used = |h: usize| found.factors[h] * groups[h].as0 > 1e-6 * total;
        (0..groups.len()).find(|&g| {
            let later = |&h: &usize| groups[h].rank > groups[g].rank && found.sides[h] == found.sides[g];
            sides[g].is_none()
                && found.factors[g] < groups[g].limit * (1.0 - 1e-6)
                && (0..groups.len()).filter(later).any(used)
        })
    }

    /// Wie `reinforce`, aber ohne Höchstwerte und Reihenfolge.
    pub(crate) fn reinforce_unbounded(&mut self, load: &Vec3, xi_lim: f64) -> Found {
        let last = self.model.groups.len();
        let stage = Stage { tension: last, compression: last };
        self.with_reserve(xi_lim, |search, reserve| {
            search.solve(load, Goal::Reinforce { stage, bounded: false, xi_lim, reserve }, &vec![None; last])
        })
    }

    /// Größter Faktor auf die Last bei Bewehrung ohne Zulage.
    pub(crate) fn capacity(&mut self, load: &Vec3) -> Found {
        let found = self.solve(load, Goal::Capacity, &[]);
        if found.balanced() && found.factors[0].is_finite() {
            return found;
        }
        self.capacity_by_bisection(load).unwrap_or(found)
    }

    /// Lastfaktor ohne Suchmodell: So weit hält die wirkliche Dehnungsebene alle Grenzen
    /// ein. Langsamer, aber unabhängig davon, wie schmal das gesuchte Tal ist.
    fn capacity_by_bisection(&self, load: &Vec3) -> Option<Found> {
        let Model { section, base, .. } = self.model;
        let view = self.axis_view(load);
        let steel: f64 = base.iter().sum::<f64>() * self.model.stress;
        let (mut lo, mut best) = (0.0, None);
        // Mehr als die Summe aller Kräfte am größten Hebel trägt kein Querschnitt.
        let mut hi = 4.0 * (section.crushing_force() + steel) / section.load_scale(load);
        for _ in 0..60 {
            let eta = 0.5 * (lo + hi);
            let plane = section.equilibrium(base, &load.map(|v| eta * v), view);
            match plane.ok().filter(|plane| section.admissible(plane, base)) {
                Some(plane) => (lo, best) = (eta, Some(plane)),
                None => hi = eta,
            }
            if hi - lo <= 0.1 * BALANCE_TOL * hi {
                break;
            }
        }
        let plane = best?;
        let edges = section.hull.iter().map(|&[y, z]| plane.strain(y, z));
        let (low, high) = edges.fold((0.0f64, f64::NEG_INFINITY), |(lo, hi), e| (lo.min(e), hi.max(e)));
        let used = section.bars.iter().zip(base).filter(|(_, area)| **area > 0.0);
        let steel = used.map(|(bar, _)| plane.strain(bar.y, bar.z) / section.steels[bar.law].eps_max);
        let boundary = if steel.fold(0.0, f64::max) > -low / section.eps_cu2 {
            Boundary::Steel
        } else if high < 0.0 {
            Boundary::FullCompression
        } else {
            Boundary::Concrete
        };
        Some(Found { plane, factors: vec![lo], load_factor: 1.0, value: -lo, imbalance: 0.0, boundary, sides: Vec::new() })
    }

    /// Kontrolle ohne Suchmodell: Summe über alle Fasern, Grenzdehnungen und x/d.
    pub(crate) fn verified(&self, load: &Vec3, found: &Found, xi_lim: f64) -> bool {
        let section = self.model.section;
        let areas = areas(self.model.base, self.model.groups, &found.factors);
        let mut inner = section.resultants(&found.plane, &areas).f;
        let tol = BALANCE_TOL * section.load_scale(load);
        let tols = [tol, tol * section.size, tol * section.size];
        // Quer zur Symmetrieachse trägt der Beton nur das Rauschen des Netzes bei. Dort
        // zählen allein die Stäbe.
        if let Some(axis) = self.axis(load) {
            let across = |(bar, area): (&Bar, &f64)| {
                let lever = if axis == 0 { -bar.y } else { bar.z };
                section.bar_stress(bar, found.plane.strain(bar.y, bar.z)).net * area * lever
            };
            inner[2 - axis] = section.bars.iter().zip(&areas).map(across).sum();
        }
        // x ≤ ξ·d, wie in der Suche mit der Zugkraft gewichtet.
        let bending = section.bending(&found.plane, &areas);
        let shallow = bending.is_none_or(|b| b.tension == 0.0 || b.tension * (b.x - xi_lim * b.d) <= tol * section.size);
        (0..3).all(|i| (inner[i] - load[i]).abs() <= tols[i])
            && shallow
            && section.admissible(&found.plane, &areas)
    }

    fn solve(&mut self, load: &Vec3, goal: Goal, sides: &[Option<Side>]) -> Found {
        let model = self.model;
        let axis = self.axis(load);
        let size = model.section.size;
        let scale = model.section.load_scale(load);
        let mut target = [load[0] / scale, load[1] / (scale * size), load[2] / (scale * size), 0.0];
        let skip = axis.map(|i| 2 - i);
        if let Some(k) = skip {
            target[k] = 0.0;
        }
        // Der Lastfaktor wird auf die Tragfähigkeit bezogen, damit er um 1 liegt.
        let force = match goal {
            Goal::Reinforce { .. } => scale,
            Goal::Capacity => model.section.crushing_force() + model.base.iter().sum::<f64>() * model.stress,
        };
        let task = Task { goal, target, force, skip, sides: sides.to_vec() };
        let rays = self.rays(&goal, axis);
        let rays = &mut self.cache[rays];
        let work = &mut self.work;

        let lowest = if let Some((view, _)) = axis.and_then(|i| self.axes[i].as_ref()) {
            let both = rays.rays.iter().flatten();
            both.flat_map(|ray| model.valleys(&task, ray, Some(view), true, work))
                .min_by(|a, b| a.value.total_cmp(&b.value))
                .expect("jede Kurve hat ein Tal")
        } else {
            Turn { model: &model, task: &task, rays, view: &mut self.view, work }.search(self.effort)
        };

        // Mengen aus den Multiplikatoren zurückrechnen; der Beton geht hier nicht ein.
        let Rays { active, xi_lim, .. } = rays;
        let t = lowest.at[T];
        let ray = Ray::bare(model.section, lowest.at[THETA], active, *xi_lim);
        model.assemble(&task, &ray, t, &Concrete::default(), work);
        let factors = match goal {
            Goal::Capacity => vec![work.columns[0].amount(&lowest.mu) * force / scale],
            Goal::Reinforce { .. } => {
                let amount = |slot: &Result<usize, f64>| match slot {
                    Ok(k) => work.columns[*k].amount(&lowest.mu),
                    Err(fixed) => *fixed,
                };
                let area = force / model.stress;
                work.slots.iter().zip(model.groups).map(|(slot, g)| amount(slot) * area / g.as0).collect()
            }
        };
        let load_factor = match (goal, work.columns.last()) {
            (Goal::Reinforce { reserve: true, .. }, Some(column)) => 1.0 + column.amount(&lowest.mu),
            _ => 1.0,
        };
        let end = ray.limits[0].end;
        let boundary = if lowest.mu[3] > 1e-6 || (end < 4.0 && t >= end - 1e-9) {
            Boundary::DepthLimit
        } else if t <= 2.0 {
            Boundary::Steel
        } else if t <= 3.0 {
            Boundary::Concrete
        } else {
            Boundary::FullCompression
        };
        Found {
            plane: ray.plane(t),
            factors,
            load_factor,
            value: lowest.value,
            imbalance: lowest.imbalance().max(model.misplaced(&task, work)),
            boundary,
            sides: model.sides(&task, work),
        }
    }

    /// Richtungen für dieses Ziel, beim ersten Mal berechnet.
    fn rays(&mut self, goal: &Goal, axis: Option<usize>) -> usize {
        let model = self.model;
        let mut active: Vec<bool> = model.base.iter().map(|&area| area > 0.0).collect();
        let mut limit = f64::INFINITY;
        if let Goal::Reinforce { stage, bounded, xi_lim, .. } = *goal {
            limit = xi_lim;
            for group in model.groups.iter().filter(|g| !bounded || g.rank <= stage.tension) {
                for &(i, _) in &group.bars {
                    active[i] = true;
                }
            }
        }
        let known = |r: &Rays| r.active == active && r.xi_lim == limit && r.axis == axis;
        if let Some(i) = self.cache.iter().position(known) {
            return i;
        }
        let rays: Vec<_> = if let Some((view, _)) = axis.and_then(|i| self.axes[i].as_ref()) {
            let first = FRAC_PI_2 * axis.unwrap_or(0) as f64;
            [first, first + PI].map(|theta| Some(Ray::new(model.section, view, theta, &active, limit))).into()
        } else {
            (0..self.effort.directions * self.effort.split).map(|_| None).collect()
        };
        let thetas = turn::directions(model.section, rays.len());
        self.cache.push(Rays { active, xi_lim: limit, axis, rays, thetas });
        self.cache.len() - 1
    }
}

impl Found {
    pub(crate) fn balanced(&self) -> bool {
        self.imbalance <= BALANCE_TOL
    }

    /// Gleichgewicht geht vor: Ein kleiner Zielwert zählt nur, wenn die Last getragen wird.
    fn beats(&self, other: &Self) -> bool {
        (!self.balanced(), self.value) < (!other.balanced(), other.value)
    }
}

/// Stabflächen aus Grundbewehrung und Zulagefaktor je Gruppe.
pub(crate) fn areas(base: &[f64], groups: &[Group], factors: &[f64]) -> Vec<f64> {
    let mut areas = base.to_vec();
    for (group, factor) in groups.iter().zip(factors) {
        for &(i, as0) in &group.bars {
            areas[i] += factor * as0;
        }
    }
    areas
}

/// Spiegelsymmetrie von Beton, Umriss und Stäben zur Richtung θ. Das Netz selbst ist nie
/// genau symmetrisch. Beim Beton zählen deshalb die Flächenmomente, die bei Symmetrie
/// verschwinden: Die Fasern bilden sie unabhängig von der Lage der Elemente genau ab.
///
/// Liefert zu jeder Gruppe ihr Spiegelbild, `None` ohne Symmetrie.
fn mirror(section: &Section, groups: &[Group], base: &[f64], theta: f64) -> Option<Vec<usize>> {
    let (sin, cos) = theta.sin_cos();
    let split = |y: f64, z: f64| (z * cos + y * sin, y * cos - z * sin);
    let tol = 1e-6 * section.size;
    let mirrored = |a: (f64, f64), b: (f64, f64)| (a.0 - b.0).abs() <= tol && (a.1 + b.1).abs() <= tol;

    let hull = section.hull.iter().map(|&[y, z]| split(y, z));
    let hull_ok = hull.clone().all(|p| hull.clone().any(|q| mirrored(p, q)));
    if !hull_ok {
        return None;
    }

    // Das Moment ersten Grades fehlt: Es ist null, weil der Ursprung im Schwerpunkt liegt.
    let Fibers { y, z, area } = &section.fibers;
    let mut odd = [0.0; 5];
    for ((y, z), a) in y.iter().zip(z).zip(area) {
        let (s, r) = split(y / section.size, z / section.size);
        for (sum, term) in odd.iter_mut().zip([s, s * s, s * s * s, r * r, r * r * s]) {
            *sum += a * r * term;
        }
    }
    if odd.iter().any(|sum| sum.abs() > 1e-6 * area.iter().sum::<f64>()) {
        return None;
    }

    // Jeder Stab braucht einen eigenen gleichen Partner, und Gruppen müssen auf Gruppen fallen.
    let mut member = vec![None; section.bars.len()];
    for (g, group) in groups.iter().enumerate() {
        for &(i, as0) in &group.bars {
            member[i] = Some((g, as0));
        }
    }
    let mut image = vec![None; groups.len()];
    let mut taken = vec![false; section.bars.len()];
    for (i, bar) in section.bars.iter().enumerate() {
        let partner = section.bars.iter().enumerate().position(|(j, other)| {
            let same_group = match (member[i], member[j]) {
                (Some((g, a)), Some((h, b))) => {
                    (a - b).abs() <= 1e-9 * a
                        && groups[g].limit == groups[h].limit
                        && groups[g].rank == groups[h].rank
                        && image[g].is_none_or(|m| m == h)
                }
                (None, None) => true,
                _ => false,
            };
            !taken[j]
                && bar.law == other.law
                && (base[i] - base[j]).abs() <= 1e-9 * base[i]
                && mirrored(split(bar.y, bar.z), split(other.y, other.z))
                && same_group
        })?;
        taken[partner] = true;
        if let Some((g, _)) = member[i] {
            image[g] = member[partner].map(|(h, _)| h);
        }
    }
    image.into_iter().collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::fiber::tests::grid;
    use crate::section::Bar;
    use crate::section::tests::{concrete, steel};

    /// Rechteck 300/500 mit vier Eckstäben.
    fn rectangle() -> Section {
        let corners = [(-100.0, 200.0), (100.0, 200.0), (-100.0, -200.0), (100.0, -200.0)];
        Section {
            fibers: grid(300.0, 500.0, 24, 40),
            concrete: concrete(17.0),
            hull: vec![[-150.0, -250.0], [150.0, -250.0], [150.0, 250.0], [-150.0, 250.0]],
            eps_c2: 0.002,
            eps_cu2: 0.0035,
            bars: corners.iter().map(|&(y, z)| Bar { y, z, law: 0 }).collect(),
            steels: vec![steel(435.0)],
            displaced: 1.0,
            size: 0.5 * 500f64.hypot(300.0),
        }
    }

    /// Gleichmäßig gestreute Lasten ohne Zufallszahlen.
    fn scattered(i: i32) -> Vec3 {
        let part = |step: f64| (f64::from(i) * step).fract();
        [
            1000e3 * (0.4 - 2.5 * part(0.618_034)),
            350e6 * (2.0 * part(0.754_878) - 1.0),
            200e6 * (2.0 * part(0.569_840) - 1.0),
        ]
    }

    /// Umriss, Stäbe und Schwerpunkt sind symmetrisch, der Beton ist es nicht: Je eine
    /// Aussparung oben links und unten rechts.
    #[test]
    fn punktsymmetrie_ist_keine_achsensymmetrie() {
        let mut section = rectangle();
        let symmetric = |section: &Section| [0.0, FRAC_PI_2].map(|theta| mirror(section, &[], &[0.0; 4], theta).is_some());
        assert_eq!(symmetric(&section), [true; 2]);
        let Fibers { y, z, area } = &mut section.fibers;
        for ((y, z), area) in y.iter().zip(z).zip(area) {
            if (30.0..60.0).contains(&y.abs()) && (100.0..150.0).contains(&z.abs()) && *y * *z > 0.0 {
                *area = 0.0;
            }
        }
        assert_eq!(symmetric(&section), [false; 2]);
    }

    /// Zwei Verfahren ohne gemeinsamen Ansatz liefern denselben Lastfaktor.
    #[test]
    fn suche_und_bisektion_liefern_denselben_lastfaktor() {
        let section = rectangle();
        let base = [900.0, 1500.0, 400.0, 2200.0];
        let mut search = Search::new(&section, &[], &base);
        for i in 0..40 {
            let load = scattered(i);
            let (a, b) = (search.capacity(&load), search.capacity_by_bisection(&load).expect("tragfähig"));
            let (a, b) = (a.factors[0], b.factors[0]);
            assert!((a - b).abs() <= 1e-4 * b, "{load:?}: {a} und {b}");
        }
    }

    /// Die Reserve ist in der Suche eine eigene Unbekannte. Zum Vergleich wird die Last
    /// schrittweise gesteigert und jedes Mal genau bemessen.
    #[test]
    fn reserve_findet_die_kleinste_bewehrung_ueber_alle_lastfaktoren() {
        let mut section = rectangle();
        section.bars.extend_from_within(..);
        let groups: Vec<Group> =
            (0..4).map(|i| Group { bars: vec![(i, 1.0)], as0: 1.0, limit: f64::INFINITY, rank: 0 }).collect();
        let (mut unlocked, mut cheaper) = (0, 0);
        for i in 0..80 {
            // Unten liegen schon zwei kräftige Stäbe.
            let bottom = 500.0 + 30.0 * f64::from(i);
            let base = [0.0, 0.0, 0.0, 0.0, bottom, bottom, 0.0, 0.0];
            let mut search = Search::new(&section, &groups, &base);
            let mut load = scattered(i);
            load[0] *= f64::from(i % 2) * 0.2;
            let with = search.reinforce_in_stages(&load, 0.45, true);
            let mut exact = |factor: f64| {
                let found = search.reinforce_in_stages(&load.map(|v| v * factor), 0.45, false);
                if found.balanced() { found.factors.iter().sum() } else { f64::INFINITY }
            };
            let area: f64 = if with.balanced() { with.factors.iter().sum() } else { f64::INFINITY };
            let scanned = (0..25).map(|k| exact(1.1f64.powi(k))).fold(f64::INFINITY, f64::min);
            assert!(area <= scanned * 1.001 + 0.1, "{load:?}: {area} statt {scanned}");
            if area.is_finite() {
                let same = exact(with.load_factor);
                assert!((area - same).abs() <= 2e-3 * area + 0.1, "{load:?}, λ = {}: {area} und {same}", with.load_factor);
                unlocked += i32::from(exact(1.0) == f64::INFINITY);
                cheaper += i32::from(with.load_factor > 1.001 && exact(1.0).is_finite());
            }
        }
        assert!(unlocked > 5 && cheaper > 0, "{unlocked} nur mit Reserve, {cheaper} günstiger");
    }

    /// Achtmal so viele Startrichtungen finden nirgends eine kleinere Bewehrung.
    #[test]
    fn feineres_raster_findet_nichts_besseres() {
        let section = rectangle();
        let layouts: [&[&[usize]]; 3] = [&[&[0], &[1], &[2], &[3]], &[&[0, 1], &[2, 3]], &[&[0, 1, 2, 3]]];
        let mut solved = 0;
        for layout in layouts {
            for xi in [f64::INFINITY, 0.45] {
                let groups: Vec<Group> = layout
                    .iter()
                    .map(|bars| Group {
                        bars: bars.iter().map(|&i| (i, 1.0)).collect(),
                        as0: bars.len() as f64,
                        limit: f64::INFINITY,
                        rank: 0,
                    })
                    .collect();
                let mut usual = Search::new(&section, &groups, &[0.0; 4]);
                let mut fine = Search::new(&section, &groups, &[0.0; 4]);
                fine.effort = Effort { directions: 288, split: 8 };
                for i in 0..25 {
                    let load = scattered(i);
                    let (a, b) = (usual.reinforce(&load, xi), fine.reinforce(&load, xi));
                    assert_eq!(a.balanced(), b.balanced(), "{layout:?} ξ {xi} {load:?}");
                    if b.balanced() {
                        solved += 1;
                        assert!(a.value <= b.value * 1.001, "{layout:?} ξ {xi} {load:?}: {} statt {}", a.value, b.value);
                    }
                }
            }
        }
        assert!(solved > 80, "nur {solved} Lasten lösbar");
    }
}
