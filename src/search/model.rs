//! Kleinste Zulage in einem festen Dehnungszustand und die Täler längs einer Richtung.

use crate::core::fiber::View;
use crate::core::line::{Sample, has_valley, is_flat, minimize};
use crate::core::qp::{self, Column, ROWS, Row};
use crate::search::ray::{Concrete, Ray};
use crate::search::{Goal, Group, Side};
use crate::section::Section;

/// Gewicht der gleichmäßigen Verteilung. Erhöht die Gesamtfläche um höchstens etwa 0,01 %.
const EVENNESS: f64 = 1e-4;
/// Kosten je Einheit bezogener Spannung, mit der eine Lage auf der falschen Seite liegt.
const WALL: f64 = 1e6;
/// Genauigkeit des Zielwerts bei der Suche über t.
pub(super) const TOL_T: f64 = 1e-9;

/// Achsen der Suche.
pub(super) const THETA: usize = 0;
pub(super) const T: usize = 1;

/// Ein untersuchter Zustand (θ, t).
#[derive(Debug, Clone, Copy)]
pub(super) struct Point {
    pub(super) at: [f64; 2],
    pub(super) value: f64,
    pub(super) grad: [f64; 2],
    /// In einer Talsohle: Verschiebung der Sohle je Einheit der anderen Achse.
    pub(super) drift: f64,
    pub(super) mu: Row,
}

impl Point {
    /// Bezogener Gleichgewichtsfehler.
    pub(super) fn imbalance(&self) -> f64 {
        self.mu.iter().fold(0.0, |m: f64, v| m.max(qp::SLACK * v.abs()))
    }

    /// Schnitt längs einer Achse.
    pub(super) fn along(self, axis: usize) -> Sample<Self> {
        Sample { x: self.at[axis], value: self.value, slope: self.grad[axis], data: self }
    }

    /// Tiefster Punkt eines Tals, das längs `axis` zwischen `a` und `b` eingeengt ist.
    ///
    /// Im Knick zählt für die andere Achse die Ableitung längs des Tals: die Mischung
    /// beider Seiten, bei der sich die Steigung längs `axis` aufhebt. Das Tal selbst
    /// folgt der Linie, auf der beide Seiten gleich hoch sind.
    pub(super) fn bottom(a: &Sample<Self>, b: &Sample<Self>, axis: usize) -> Self {
        let mut low = if a.value < b.value { a.data } else { b.data };
        if a.slope < 0.0 && b.slope > 0.0 {
            let other = 1 - axis;
            let (p, q) = (a.data.grad[other], b.data.grad[other]);
            let w = b.slope / (b.slope - a.slope);
            low.grad[other] = w * p + (1.0 - w) * q;
            low.drift = (p - q) / (b.slope - a.slope);
        }
        low
    }
}

/// Bezogene Schnittgrößen (N, My, Mz, x/d-Bedingung) und ihre Ableitungen.
#[derive(Debug, Clone, Copy, Default)]
pub(super) struct Action {
    f: Row,
    dt: Row,
    dtheta: Row,
}

impl Action {
    fn add(&mut self, other: &Self, factor: f64) {
        for i in 0..ROWS {
            self.f[i] += factor * other.f[i];
            self.dt[i] += factor * other.dt[i];
            self.dtheta[i] += factor * other.dtheta[i];
        }
    }
}

/// Wiederverwendeter Speicher des inneren Programms.
#[derive(Debug, Default)]
pub(super) struct Workspace {
    /// Je Gruppe die Wirkung der bezogenen Flächeneinheit.
    actions: Vec<Action>,
    pub(super) columns: Vec<Column>,
    /// Spalte der Gruppe; `Err` trägt die feste Menge ganz voller oder gesperrter Gruppen.
    pub(super) slots: Vec<Result<usize, f64>>,
}

/// Eine Last mit ihren Bezugsgrößen.
#[derive(Debug)]
pub(super) struct Task {
    pub(super) goal: Goal,
    pub(super) target: Row,
    /// Kraft, auf die alles bezogen wird.
    pub(super) force: f64,
    /// Gleichung, die durch Symmetrie von selbst erfüllt ist.
    pub(super) skip: Option<usize>,
    /// Vorgeschriebene Seite je Gruppe, siehe [`Side`].
    pub(super) sides: Vec<Option<Side>>,
}

/// Zielwert neben dem inneren Programm: feste Mengen und Wände.
#[derive(Debug, Clone, Copy, Default)]
pub(super) struct Extra {
    value: f64,
    grad: [f64; 2],
}

/// Was während eines Laufs fest bleibt.
#[derive(Debug, Clone, Copy)]
pub(super) struct Model<'a> {
    pub(super) section: &'a Section,
    pub(super) groups: &'a [Group],
    /// Fläche ohne Zulage je Stab.
    pub(super) base: &'a [f64],
    /// Bezugsspannung des Stahls.
    pub(super) stress: f64,
}

impl Model<'_> {
    /// Stellt das innere Programm für den Zustand t auf. Liefert die Wirkung von
    /// Beton, fester Bewehrung und vollen Gruppen sowie deren Kosten.
    pub(super) fn assemble(&self, task: &Task, ray: &Ray, t: f64, concrete: &Concrete, work: &mut Workspace) -> (Action, Extra) {
        let Workspace { actions, columns, slots, .. } = work;
        let size = self.section.size;
        let xi_lim = match task.goal {
            Goal::Reinforce { xi_lim, .. } => xi_lim,
            Goal::Capacity => f64::INFINITY,
        };
        let profile = ray.limits[0].profile(t);
        let turning = ray.turning(t);
        let x = profile.x();
        let dx = if x > 0.0 { -(profile.d_eps + x * profile.d_kappa) / profile.kappa } else { 0.0 };
        // Wirkung eines Stabes je Flächeneinheit, bezogen auf `stress`.
        let unit = |i: usize| {
            let (bar, at) = (&self.section.bars[i], &ray.bars[i]);
            let stress = self.section.bar_stress(bar, profile.eps + profile.kappa * at.depth);
            let rate_t = profile.d_eps + profile.d_kappa * at.depth;
            let rate_theta = turning.eps + turning.kappa * at.depth + profile.kappa * at.d_depth;
            let scale = 1.0 / self.stress;
            let lever = [1.0, bar.z / size, -bar.y / size];
            let mut action = Action::default();
            for k in 0..3 {
                action.f[k] = scale * lever[k] * stress.net;
                action.dt[k] = scale * lever[k] * stress.net_tangent * rate_t;
                action.dtheta[k] = scale * lever[k] * stress.net_tangent * rate_theta;
            }
            // x ≤ ξ·d mit d bis zur Resultierenden der Zugkräfte: Σ A·σ·(ξ·dᵢ − x) ≥ 0
            if xi_lim.is_finite() && stress.steel > 0.0 {
                let scale = scale / size;
                let reach = xi_lim * at.depth - x;
                action.f[3] = scale * stress.steel * reach;
                action.dt[3] = scale * (stress.steel_tangent * rate_t * reach - stress.steel * dx);
                action.dtheta[3] = scale
                    * (stress.steel_tangent * rate_theta * reach
                        + stress.steel * (xi_lim * at.d_depth - turning.x));
            }
            if let Some(k) = task.skip {
                (action.f[k], action.dt[k], action.dtheta[k]) = (0.0, 0.0, 0.0);
            }
            action
        };

        let mut fixed = Action::default();
        for k in (0..3).filter(|k| Some(*k) != task.skip) {
            let scale = if k == 0 { 1.0 / task.force } else { 1.0 / (task.force * size) };
            fixed.f[k] = scale * concrete.f[k];
            fixed.dt[k] = scale * concrete.dt[k];
            fixed.dtheta[k] = scale * concrete.dtheta[k];
        }
        let amount = self.stress / task.force;
        for (i, &area) in self.base.iter().enumerate().filter(|(_, area)| **area > 0.0) {
            fixed.add(&unit(i), area * amount);
        }

        columns.clear();
        actions.clear();
        slots.clear();
        let mut extra = Extra::default();
        let Goal::Reinforce { stage, bounded, reserve, .. } = task.goal else {
            columns.push(Column { col: task.target, cost: -1.0, rho: EVENNESS, upper: f64::INFINITY });
            return (fixed, extra);
        };
        let bars: usize = self.groups.iter().map(|g| g.bars.len()).sum();
        for (group, required) in self.groups.iter().zip(&task.sides) {
            let mut action = Action::default();
            for &(i, as0) in &group.bars {
                action.add(&unit(i), as0 / group.as0);
            }
            let found = Side::of(action.f[0]);
            let side = required.unwrap_or(found);
            if side != found {
                // Stetige Wand: Die Suche läuft bis genau an die Spannung null.
                let slope = if side == Side::Tension { -WALL } else { WALL };
                extra.value += slope * action.f[0];
                extra.grad[THETA] += slope * action.dtheta[0];
                extra.grad[T] += slope * action.dt[0];
            }
            let upper = group.limit * group.as0 * amount;
            // Je Stab, nicht je `as0`: Dessen Größe darf das Ergebnis nicht ändern.
            let rho = EVENNESS * bars as f64 / group.bars.len() as f64;
            // Ohne vorgeschriebene Seite darf auch eine frühere Lage beliebig weit wachsen.
            // Ob sie voll sein müsste, prüft [`Search::reinforce`](super::Search).
            let full = group.rank < stage.open(side) && (required.is_some() || stage.fills(group.rank));
            slots.push(if !bounded || group.rank <= stage.open(side) && !full {
                columns.push(Column {
                    col: action.f,
                    cost: 1.0,
                    rho,
                    upper: if bounded { upper } else { f64::INFINITY },
                });
                Ok(columns.len() - 1)
            } else if full {
                fixed.add(&action, upper);
                // Dieselben Kosten wie als Spalte, sonst wäre eine volle Lage billiger.
                extra.value += upper * (1.0 + 0.5 * rho * upper);
                Err(upper)
            } else {
                Err(0.0)
            });
            actions.push(action);
        }
        if xi_lim.is_finite() {
            // Reserve gegenüber der x/d-Grenze.
            columns.push(Column { col: [0.0, 0.0, 0.0, -1.0], cost: 0.0, rho: EVENNESS, upper: f64::INFINITY });
        }
        if reserve {
            // Mehr Last kostet nichts. Die Spalte steht immer am Ende.
            columns.push(Column { col: task.target.map(|v| -v), cost: 0.0, rho: EVENNESS, upper: f64::INFINITY });
        }
        (fixed, extra)
    }

    /// Seite je Gruppe nach [`Model::assemble`], vorgeschrieben oder gefunden.
    pub(super) fn sides(&self, task: &Task, work: &Workspace) -> Vec<Side> {
        let sides = work.actions.iter().zip(&task.sides);
        sides.map(|(action, required)| required.unwrap_or(Side::of(action.f[0]))).collect()
    }

    /// Größte bezogene Spannung, mit der eine Gruppe nach [`Model::assemble`] auf der
    /// falschen Seite liegt.
    pub(super) fn misplaced(&self, task: &Task, work: &Workspace) -> f64 {
        let wrong = |(action, required): (&Action, &Option<Side>)| {
            required.filter(|side| *side != Side::of(action.f[0])).map_or(0.0, |_| action.f[0].abs())
        };
        work.actions.iter().zip(&task.sides).map(wrong).fold(0.0, f64::max)
    }

    /// Kleinster Zielwert im Zustand t mit Ableitung nach t und θ. `mu` ist Startwert
    /// und Ergebnis.
    pub(super) fn evaluate(
        &self,
        task: &Task,
        ray: &Ray,
        t: f64,
        concrete: &Concrete,
        mu: &mut Row,
        work: &mut Workspace,
    ) -> Point {
        let (fixed, extra) = self.assemble(task, ray, t, concrete, work);
        // Bewehrung ergänzt, was zur Last fehlt; beim Lastfaktor ist es umgekehrt.
        let (sign, target) = match task.goal {
            Goal::Reinforce { .. } => (-1.0, task.target),
            Goal::Capacity => (1.0, [0.0; ROWS]),
        };
        let b: Row = std::array::from_fn(|i| target[i] + sign * fixed.f[i]);
        let value = extra.value + qp::solve(&work.columns, &b, mu);
        // Am Optimum ändern Mengen und Multiplikatoren den Zielwert nicht (Einhüllende).
        let mut grad = [
            extra.grad[THETA] + sign * qp::dot(mu, &fixed.dtheta),
            extra.grad[T] + sign * qp::dot(mu, &fixed.dt),
        ];
        for (action, slot) in work.actions.iter().zip(&work.slots) {
            if let Ok(k) = slot {
                let x = work.columns[*k].amount(mu);
                grad[THETA] -= x * qp::dot(mu, &action.dtheta);
                grad[T] -= x * qp::dot(mu, &action.dt);
            }
        }
        Point { at: [ray.theta, t], value, grad, drift: 0.0, mu: *mu }
    }

    /// Alle Täler einer Richtung, nach t geordnet. Ohne `view` wird der Betonanteil
    /// zwischen den Stützstellen interpoliert; das genügt für das Raster über θ.
    /// `careful` sucht auch hinter Stücken, auf denen der Zielwert eben ist.
    pub(super) fn valleys(
        &self,
        task: &Task,
        ray: &Ray,
        view: Option<&View>,
        careful: bool,
        work: &mut Workspace,
    ) -> Vec<Point> {
        let (tol, max_steps) = match (view, careful) {
            (Some(_), _) => (TOL_T, 60),
            (None, true) => (1e-2, 20),
            (None, false) => (1e-2, 8),
        };
        let mut mu = [0.0; ROWS];
        let mut found = Vec::new();
        let mut last: Option<Sample<Point>> = None;
        for (i, (t, concrete)) in ray.nodes.iter().enumerate() {
            let b = self.evaluate(task, ray, *t, concrete, &mut mu, work).along(T);
            match last {
                Some(a) if has_valley(&a, &b) || careful && is_flat(&a, &b) && b.value > a.value => {
                    let mut mu = a.data.mu;
                    let (a, b) = minimize(a, b, tol, max_steps, |t| {
                        let concrete = match view {
                            Some(view) => ray.concrete(self.section, view, t),
                            None => ray.interpolate(i - 1, t),
                        };
                        self.evaluate(task, ray, t, &concrete, &mut mu, work).along(T)
                    });
                    found.push(Point::bottom(&a, &b, T));
                }
                None if b.slope >= 0.0 => found.push(b.data),
                _ => {}
            }
            last = Some(b);
        }
        found.extend(last.filter(|last| last.slope < 0.0).map(|last| last.data));
        found
    }
}
