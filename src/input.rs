//! Eingabe nach dem Kernprotokoll: flache Puffer, Einheiten N, mm und MPa.
//!
//! Der Kern prüft alles, bevor er rechnet. Eine falsche Eingabe beendet den ganzen
//! Lauf mit einer Meldung, statt eine falsche Bewehrung zu liefern.

use crate::core::fiber::Fibers;
use crate::core::law::{Law, MAX_SEGMENTS, Segment};
use crate::search::Group;
use crate::section::{Bar, Section};

/// Dehnung, die für „unbegrenzt“ angesetzt wird.
const UNLIMITED_STRAIN: f64 = 0.1;

/// Eingabe eines Laufs. Die Feldnamen sind die Puffernamen des Protokolls. Es fehlen
/// nur die Werte, die erst Querkraft und Torsion brauchen.
///
/// Koordinaten stehen im Netzursprung mit z nach unten. Druck ist negativ. Die
/// Schnittgrößen wirken im Bezugspunkt: My = Σσ·A·(z − z_ref), Mz = −Σσ·A·(y − y_ref).
#[derive(Debug, Clone, Copy, Default)]
pub struct Input<'a> {
    /// Anzahl der Stationen.
    pub count: usize,

    /// Grenzwert x/d eines Balkens; `INFINITY` für Stützen.
    pub xi_lim: f64,
    pub eps_c2: f64,
    pub eps_cu2: f64,
    pub eps_ud: f64,
    pub ref_point_y: f64,
    pub ref_point_z: f64,
    /// Anteil des vom Stahl verdrängten Betons, der abgezogen wird. Fehlt er, gilt 1.
    pub displaced_concrete: Option<f64>,

    pub fibers_y: &'a [f64],
    pub fibers_z: &'a [f64],
    pub fibers_area: &'a [f64],
    /// Konvexe Hülle, flach `[y0, z0, y1, z1, …]`. Ob ein Stab in einem Hohlraum oder
    /// neben dem Steg liegt, ist daran nicht zu erkennen und bleibt ungeprüft.
    pub outline_pts: &'a [f64],

    pub bars_y: &'a [f64],
    pub bars_z: &'a [f64],
    /// Verteilung der Zulage innerhalb der Lage.
    pub bars_as0: &'a [f64],
    pub bars_as_max: &'a [f64],
    pub bars_layer: &'a [u8],
    /// Fläche, die immer vorhanden ist. Fehlt der Puffer: `as0` bei festen Stäben
    /// (`as_max == as0`), sonst 0.
    pub bars_as_min: Option<&'a [f64]>,

    /// Lagen mit gleichem Wert haben denselben Zulagefaktor.
    pub layers_group: Option<&'a [u8]>,
    /// Lagen mit kleinerer Zahl werden zuerst gefüllt, getrennt für Zug und Druck.
    pub layers_order: Option<&'a [u8]>,
    /// Arbeitslinie der Lage; fehlt der Puffer, gilt 1.
    pub layers_law: Option<&'a [u8]>,

    /// Arbeitslinien: 0 = Beton, ab 1 Stahl. Alle gehen durch den Nullpunkt, eine
    /// Vordehnung (Spannstahl) wird abgelehnt.
    pub laws_n_seg: &'a [u8],
    pub laws_eps_break: &'a [f64],
    pub laws_coeff: &'a [f64],
    pub laws_eps_min: &'a [f64],
    pub laws_eps_max: &'a [f64],

    pub forces_ned: &'a [f64],
    pub forces_med_y: &'a [f64],
    pub forces_med_z: &'a [f64],
    pub forces_ved_y: &'a [f64],
    pub forces_ved_z: &'a [f64],
    pub forces_mt_ed: &'a [f64],

    /// Nur ihre Anzahl und ob eine Fuge belegt ist, zählt in dieser Stufe.
    pub halves_t_unit: &'a [f64],
    pub halves_coeff_b: &'a [f64],
}

/// Geprüfte Eingabe in der Form, mit der gerechnet wird.
#[derive(Debug)]
pub(crate) struct Prepared {
    pub(crate) section: Section,
    pub(crate) groups: Vec<Group>,
    /// Fläche ohne Zulage je Stab.
    pub(crate) base: Vec<f64>,
    pub(crate) layers: usize,
    /// Gruppe je Lage, `None` für feste und leere Lagen.
    pub(crate) group_of: Vec<Option<usize>>,
    /// Ursprung des Querschnitts im Netz: Schwerpunkt der Fasern.
    pub(crate) origin: (f64, f64),
}

macro_rules! ensure {
    ($ok:expr, $($message:tt)+) => {
        if !$ok {
            return Err(format!($($message)+));
        }
    };
}

fn length(name: &str, found: usize, expected: usize) -> Result<(), String> {
    ensure!(found == expected, "{name}: Länge {found} statt {expected}");
    Ok(())
}

/// Prüft jeden Wert eines Puffers und nennt den ersten falschen.
fn each(name: &str, values: &[f64], rule: &str, ok: impl Fn(f64) -> bool) -> Result<(), String> {
    match values.iter().position(|&v| !ok(v)) {
        Some(i) => Err(format!("{name}[{i}] = {} ist nicht {rule}", values[i])),
        None => Ok(()),
    }
}

fn finite(name: &str, values: &[f64]) -> Result<(), String> {
    each(name, values, "endlich", f64::is_finite)
}

impl Input<'_> {
    pub(crate) fn halves(&self) -> usize {
        self.halves_t_unit.len() / 3
    }

    pub(crate) fn prepare(&self) -> Result<Prepared, String> {
        self.check_scalars()?;
        self.check_forces()?;
        let laws = self.laws()?;
        let (fibers, origin) = self.fibers()?;
        let hull = self.hull(origin)?;

        let (z, y) = (spread(hull.iter().map(|p| p[1])), spread(hull.iter().map(|p| p[0])));
        let size = 0.5 * z.hypot(y);
        ensure!(size > 0.0, "outline_pts: Der Umriss hat keine Ausdehnung");
        let inside = |y: f64, z: f64| contains(&hull, y, z, 1e-6 * size);
        // Ein Sternpolygon dreht sich auch immer zur selben Seite.
        ensure!(hull.iter().all(|p| inside(p[0], p[1])), "outline_pts ist keine konvexe Hülle");
        if let Some(i) = (0..fibers.y.len()).find(|&i| !inside(fibers.y[i], fibers.z[i])) {
            return Err(format!("Faser {i} liegt außerhalb von outline_pts"));
        }

        let bars = self.bars(origin, laws.len())?;
        if let Some(i) = bars.iter().position(|bar| !inside(bar.y, bar.z)) {
            return Err(format!("Stab {i} liegt außerhalb von outline_pts"));
        }
        let layers = self.layer_count();
        let (base, groups, group_of) = self.layers(layers)?;

        let mut laws = laws.into_iter();
        let concrete = laws.next().expect("geprüft: mindestens das Betongesetz");
        let section = Section {
            fibers,
            concrete,
            hull,
            eps_c2: self.eps_c2,
            eps_cu2: self.eps_cu2,
            bars,
            steels: laws.collect(),
            displaced: self.displaced_concrete.unwrap_or(1.0),
            size,
        };
        Ok(Prepared { section, groups, base, layers, group_of, origin })
    }

    fn check_scalars(&self) -> Result<(), String> {
        let xi = self.xi_lim;
        ensure!(xi > 0.0 && (xi < 1.0 || xi == f64::INFINITY), "xi_lim = {xi} liegt nicht zwischen 0 und 1");
        ensure!(
            0.0 < self.eps_c2 && self.eps_c2 <= self.eps_cu2 && self.eps_cu2 < UNLIMITED_STRAIN,
            "Betondehnungen eps_c2 = {}, eps_cu2 = {}: erwartet 0 < eps_c2 ≤ eps_cu2",
            self.eps_c2,
            self.eps_cu2
        );
        finite("ref_point", &[self.ref_point_y, self.ref_point_z])?;
        let displaced = self.displaced_concrete.unwrap_or(1.0);
        ensure!((0.0..=1.0).contains(&displaced), "displaced_concrete = {displaced} liegt nicht zwischen 0 und 1");
        Ok(())
    }

    fn check_forces(&self) -> Result<(), String> {
        for (name, values) in [
            ("forces_ned", self.forces_ned),
            ("forces_med_y", self.forces_med_y),
            ("forces_med_z", self.forces_med_z),
            ("forces_ved_y", self.forces_ved_y),
            ("forces_ved_z", self.forces_ved_z),
            ("forces_mt_ed", self.forces_mt_ed),
        ] {
            length(name, values.len(), self.count)?;
            finite(name, values)?;
        }
        length("halves_t_unit", self.halves_t_unit.len(), 3 * self.halves())?;
        length("halves_coeff_b", self.halves_coeff_b.len(), 4 * self.halves())
    }

    fn laws(&self) -> Result<Vec<Law>, String> {
        let count = self.laws_n_seg.len();
        ensure!(count >= 2, "laws_n_seg: {count} Gesetze, gebraucht werden Beton und Betonstahl");
        length("laws_eps_break", self.laws_eps_break.len(), count * MAX_SEGMENTS)?;
        length("laws_coeff", self.laws_coeff.len(), count * MAX_SEGMENTS * 4)?;
        length("laws_eps_min", self.laws_eps_min.len(), count)?;
        length("laws_eps_max", self.laws_eps_max.len(), count)?;
        let mut laws = Vec::with_capacity(count);
        for (i, &used) in self.laws_n_seg.iter().enumerate() {
            let used = usize::from(used);
            ensure!((1..=MAX_SEGMENTS).contains(&used), "Gesetz {i}: {used} Abschnitte, erlaubt sind 1 bis {MAX_SEGMENTS}");
            let segments = (0..used)
                .map(|s| {
                    let at = i * MAX_SEGMENTS + s;
                    let c = std::array::from_fn(|k| self.laws_coeff[4 * at + k]);
                    Segment { eps_break: self.laws_eps_break[at], c }
                })
                .collect();
            let mut law = Law::new(segments, self.laws_eps_min[i], self.laws_eps_max[i])
                .map_err(|e| format!("Gesetz {i}: {e}"))?;
            let zero = law.eval(0.0).0;
            ensure!(zero.abs() <= 1e-6, "Gesetz {i}: {zero} MPa bei ε = 0, Vorspannung wird nicht unterstützt");
            if i > 0 {
                ensure!(law.eps_max > 0.0, "Gesetz {i}: eps_max = {} ist nicht positiv", law.eps_max);
                // Die Suche begrenzt den Druck nur über den Beton.
                ensure!(
                    law.eps_min <= -self.eps_cu2,
                    "Gesetz {i}: eps_min = {} ist strenger als die Bruchstauchung des Betons",
                    law.eps_min
                );
                law.eps_max = law.eps_max.min(UNLIMITED_STRAIN);
                ensure!(law.eval(law.eps_max).0 > 0.0, "Gesetz {i}: keine Zugspannung bei eps_max");
            }
            laws.push(law);
        }
        // Die Linie fällt nirgends; aus Null bei großer Dehnung folgt Null überall.
        let tension = laws[0].eval(UNLIMITED_STRAIN).0;
        ensure!(tension <= 1e-6, "Gesetz 0: Beton mit Zugspannung wird nicht unterstützt");
        ensure!(laws[0].eval(-self.eps_cu2).0 < 0.0, "Gesetz 0: Beton ohne Druckspannung");
        // Zwei Quellen für dieselbe Grenze dürfen sich nicht widersprechen.
        let same = |a: f64, b: f64| (a - b).abs() <= 1e-9 || a == b;
        ensure!(
            same(self.laws_eps_min[0], -self.eps_cu2),
            "eps_cu2 = {} widerspricht laws_eps_min[0] = {}",
            self.eps_cu2,
            self.laws_eps_min[0]
        );
        ensure!(
            same(self.laws_eps_max[1], self.eps_ud),
            "eps_ud = {} widerspricht laws_eps_max[1] = {}",
            self.eps_ud,
            self.laws_eps_max[1]
        );
        Ok(laws)
    }

    /// Fasern, bezogen auf ihren Schwerpunkt.
    fn fibers(&self) -> Result<(Fibers, (f64, f64)), String> {
        let count = self.fibers_area.len();
        ensure!(count > 0, "Der Querschnitt hat keine Fasern");
        length("fibers_y", self.fibers_y.len(), count)?;
        length("fibers_z", self.fibers_z.len(), count)?;
        finite("fibers_y", self.fibers_y)?;
        finite("fibers_z", self.fibers_z)?;
        each("fibers_area", self.fibers_area, "positiv und endlich", |a| a > 0.0 && a.is_finite())?;
        let mut fibers = Fibers {
            y: self.fibers_y.to_vec(),
            z: self.fibers_z.to_vec(),
            area: self.fibers_area.to_vec(),
        };
        let (_, y0, z0) = fibers.centroid();
        fibers.y.iter_mut().for_each(|y| *y -= y0);
        fibers.z.iter_mut().for_each(|z| *z -= z0);
        Ok((fibers, (y0, z0)))
    }

    fn hull(&self, (y0, z0): (f64, f64)) -> Result<Vec<[f64; 2]>, String> {
        let flat = self.outline_pts;
        ensure!(flat.len() >= 6 && flat.len().is_multiple_of(2), "outline_pts: mindestens drei Punkte nötig");
        finite("outline_pts", flat)?;
        let hull: Vec<_> = flat.chunks_exact(2).map(|p| [p[0] - y0, p[1] - z0]).collect();
        let n = hull.len();
        let turn = |i: usize| {
            let ([ay, az], [by, bz], [cy, cz]) = (hull[i], hull[(i + 1) % n], hull[(i + 2) % n]);
            let (u, v) = ([by - ay, bz - az], [cy - by, cz - bz]);
            let sin = (u[0] * v[1] - u[1] * v[0]) / (u[0].hypot(u[1]) * v[0].hypot(v[1])).max(f64::MIN_POSITIVE);
            if sin.abs() < 1e-9 { 0.0 } else { sin }
        };
        let (left, right) = ((0..n).any(|i| turn(i) > 0.0), (0..n).any(|i| turn(i) < 0.0));
        ensure!(left != right, "outline_pts ist keine konvexe Hülle");
        Ok(hull)
    }

    fn layer_count(&self) -> usize {
        let named = [self.layers_group, self.layers_order, self.layers_law];
        named.into_iter().flatten().map(<[u8]>::len).next().unwrap_or_else(|| {
            self.bars_layer.iter().map(|&layer| usize::from(layer) + 1).max().unwrap_or(0)
        })
    }

    fn bars(&self, (y0, z0): (f64, f64), laws: usize) -> Result<Vec<Bar>, String> {
        let count = self.bars_y.len();
        length("bars_z", self.bars_z.len(), count)?;
        length("bars_layer", self.bars_layer.len(), count)?;
        finite("bars_y", self.bars_y)?;
        finite("bars_z", self.bars_z)?;
        let layers = self.layer_count();
        for (name, values) in [
            ("layers_group", self.layers_group),
            ("layers_order", self.layers_order),
            ("layers_law", self.layers_law),
        ] {
            length(name, values.map_or(layers, <[u8]>::len), layers)?;
        }
        (0..count)
            .map(|i| {
                let layer = usize::from(self.bars_layer[i]);
                ensure!(layer < layers, "bars_layer[{i}] = {layer}, es gibt nur {layers} Lagen");
                let law = usize::from(self.layers_law.map_or(1, |laws| laws[layer]));
                ensure!((1..laws).contains(&law), "layers_law[{layer}] = {law} ist kein Stahlgesetz");
                Ok(Bar { y: self.bars_y[i] - y0, z: self.bars_z[i] - z0, law: law - 1 })
            })
            .collect()
    }

    /// Trennt Grundbewehrung und Zulage: As = as_min + f·as0.
    #[allow(clippy::type_complexity)]
    fn layers(&self, layers: usize) -> Result<(Vec<f64>, Vec<Group>, Vec<Option<usize>>), String> {
        let count = self.bars_y.len();
        length("bars_as0", self.bars_as0.len(), count)?;
        length("bars_as_max", self.bars_as_max.len(), count)?;
        each("bars_as0", self.bars_as0, "endlich und ≥ 0", |a| a >= 0.0 && a.is_finite())?;
        each("bars_as_max", self.bars_as_max, "≥ 0", |a| a >= 0.0)?;
        let base: Vec<f64> = match self.bars_as_min {
            Some(min) => min.to_vec(),
            None => {
                let fixed = |(&as0, &max): (&f64, &f64)| if as0 == max { as0 } else { 0.0 };
                self.bars_as0.iter().zip(self.bars_as_max).map(fixed).collect()
            }
        };
        length("bars_as_min", base.len(), count)?;
        each("bars_as_min", &base, "endlich und ≥ 0", |a| a >= 0.0 && a.is_finite())?;

        let label = |layer: usize| self.layers_group.map_or(layer, |g| usize::from(g[layer]));
        let order = |layer: usize| self.layers_order.map_or(0, |o| o[layer]);
        let mut groups: Vec<Group> = Vec::new();
        // Je Gruppennummer: wachsend? Reihenfolge? Index in `groups`?
        let mut seen: Vec<Option<(bool, u8, usize)>> = vec![None; layers];
        let mut group_of = vec![None; layers];
        for (i, &min) in base.iter().enumerate() {
            let (as0, max) = (self.bars_as0[i], self.bars_as_max[i]);
            let layer = usize::from(self.bars_layer[i]);
            let label = label(layer);
            ensure!(label < layers, "layers_group[{layer}] = {label}, es gibt nur {layers} Lagen");
            ensure!(min <= max, "Stab {i}: as_min = {min} ist größer als as_max = {max}");
            let grows = min < max;
            ensure!(!grows || as0 > 0.0, "Stab {i} darf wachsen, hat aber as0 = 0");
            let (all_grow, rank, group) = *seen[label].get_or_insert_with(|| {
                if grows {
                    let limit = f64::INFINITY;
                    groups.push(Group { bars: Vec::new(), as0: 0.0, limit, rank: usize::from(order(layer)) });
                }
                (grows, order(layer), groups.len().wrapping_sub(1))
            });
            ensure!(all_grow == grows, "Stab {i}: Lage {layer} oder ihre Gruppe mischt feste und wachsende Stäbe");
            ensure!(rank == order(layer), "layers_order: Lage {layer} ist gekoppelt, hat aber eine andere Reihenfolge");
            if grows {
                let g = &mut groups[group];
                g.bars.push((i, as0));
                g.as0 += as0;
                g.limit = g.limit.min((max - min) / as0);
                group_of[layer] = Some(group);
            }
        }
        // Reihenfolge lückenlos ab 0 zählen.
        let mut used = [false; 256];
        for g in &groups {
            used[g.rank] = true;
        }
        for g in &mut groups {
            g.rank = used[..g.rank].iter().filter(|used| **used).count();
        }
        Ok((base, groups, group_of))
    }
}

fn spread(values: impl Iterator<Item = f64>) -> f64 {
    let (lo, hi) = values.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| (lo.min(v), hi.max(v)));
    hi - lo
}

/// Liegt der Punkt im konvexen Vieleck? `tol` ist der erlaubte Abstand nach außen.
fn contains(hull: &[[f64; 2]], y: f64, z: f64, tol: f64) -> bool {
    let n = hull.len();
    let (mut left, mut right) = (false, false);
    for i in 0..n {
        let ([y0, z0], [y1, z1]) = (hull[i], hull[(i + 1) % n]);
        let (dy, dz) = (y1 - y0, z1 - z0);
        let distance = (dy * (z - z0) - dz * (y - y0)) / dy.hypot(dz).max(f64::MIN_POSITIVE);
        left |= distance > tol;
        right |= distance < -tol;
    }
    !(left && right)
}
