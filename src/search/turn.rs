//! Suche über die Richtung θ.

use std::f64::consts::TAU;

use crate::core::fiber::View;
use crate::core::line::{minimize, sort_by_key};
use crate::core::qp::{ROWS, Row};
use crate::search::{BALANCE_TOL, Rays};
use crate::search::model::{Model, Point, T, THETA, TOL_T, Task, Workspace};
use crate::search::ray::{Concrete, Ray};
use crate::section::Section;

/// Genauigkeit des Zielwerts beim Verfolgen eines Tals, erst mit interpoliertem, dann
/// mit genauem Betonanteil.
const TOL_ROUGH: f64 = 1e-5;
const TOL_EXACT: f64 = 1e-7;
/// Über diesem Zielwert ist das Gleichgewicht deutlich verfehlt.
const HOPELESS: f64 = 1e4;
/// So viele Täler werden dann noch mit genauem Betonanteil verfolgt.
const SECOND_CHANCES: usize = 4;

/// Raster der Suche über θ.
#[derive(Debug, Clone, Copy)]
pub(super) struct Effort {
    /// Richtungen über den vollen Kreis, mit denen jede Suche beginnt.
    pub(super) directions: usize,
    /// In so viele Teile wird der Abstand zweier Richtungen höchstens zerlegt.
    pub(super) split: usize,
}

impl Default for Effort {
    fn default() -> Self {
        Self { directions: 36, split: 8 }
    }
}

pub(super) struct Turn<'a> {
    pub(super) model: &'a Model<'a>,
    pub(super) task: &'a Task,
    pub(super) rays: &'a mut Rays,
    pub(super) view: &'a mut View,
    pub(super) work: &'a mut Workspace,
}

/// Bereich zwischen zwei Richtungen des feinen Rasters.
#[derive(Debug, Clone, Copy)]
struct Sector {
    from: usize,
    to: usize,
    /// Optimistische Schätzung des kleinsten Zielwerts darin.
    promise: f64,
}

impl Turn<'_> {
    pub(super) fn search(mut self, effort: Effort) -> Point {
        let low = self.pass(effort, false);
        if low.value <= HOPELESS {
            return low;
        }
        // Kleine Lasten haben manchmal so schmale Täler, dass sie dem Raster entgehen.
        let careful = self.pass(effort, true);
        if careful.value < low.value { careful } else { low }
    }

    /// Beginnt mit wenigen Richtungen und teilt immer den aussichtsreichsten Sektor.
    /// Ist er schmal genug, werden seine Täler bis zum Grund verfolgt. Fertig ist die
    /// Suche, wenn kein Sektor mehr etwas Besseres verspricht. Erst das beste Tal wird
    /// mit dem genauen Betonanteil zu Ende gerechnet.
    fn pass(&mut self, effort: Effort, careful: bool) -> Point {
        let n = self.rays.rays.len();
        let mut valleys: Vec<Vec<Point>> = vec![Vec::new(); n + 1];
        for i in (0..n).step_by(effort.split) {
            valleys[i] = self.valleys(i, careful);
        }
        valleys[n] = valleys[0].clone();
        let sectors = (0..n).step_by(effort.split);
        let mut sectors: Vec<_> = sectors.map(|i| self.sector(i, i + effort.split, &valleys)).collect();

        let mut explored: Vec<Valley> = Vec::new();
        let mut best = f64::INFINITY;
        while let Some(k) = (0..sectors.len()).min_by(|&a, &b| sectors[a].promise.total_cmp(&sectors[b].promise)) {
            let Sector { from, to, promise } = sectors.swap_remove(k);
            // Für weniger als 0,01 % lohnt sich keine weitere Teilung.
            if promise == f64::INFINITY || promise >= best - 1e-4 * best.abs() {
                break;
            }
            if to - from > 1 {
                let middle = usize::midpoint(from, to);
                valleys[middle] = self.valleys(middle, careful);
                sectors.push(self.sector(from, middle, &valleys));
                sectors.push(self.sector(middle, to, &valleys));
                continue;
            }
            let width = self.theta(to) - self.theta(from);
            for (i, width) in [(from, width), (to, -width)] {
                for v in &valleys[i] {
                    if promise_of(v, width) < best {
                        let found = self.explore(v, 0.5 * width, false);
                        best = best.min(found.low.value);
                        explored.push(found);
                    }
                }
            }
        }
        // Ohne aussichtsreichen Sektor bleibt das tiefste Tal des Rasters.
        if explored.is_empty() {
            let low = valleys.iter().flatten().min_by(|a, b| a.value.total_cmp(&b.value));
            explored.push(Valley { low: *low.expect("jede Kurve hat ein Tal"), axis: THETA });
        }

        sort_by_key(&mut explored, |valley| valley.low.value);
        if careful && explored[0].low.value > HOPELESS {
            // Die Interpolation kann für ein schmales Tal zu grob sein.
            let width = TAU / n as f64;
            for valley in explored.iter_mut().take(SECOND_CHANCES) {
                *valley = self.explore(&valley.low, 0.5 * width, true);
                if valley.low.value <= HOPELESS {
                    break;
                }
            }
            sort_by_key(&mut explored, |valley| valley.low.value);
        }
        let mut result = explored[0].low;
        if result.value > HOPELESS {
            return result;
        }
        // Meist genügt das erste Tal. Die anderen zählen nur, wenn das genaue Ergebnis
        // schlechter ausfällt als ihre Schätzung.
        let close = |value: f64, low: &Point, tol: f64| value <= low.value + tol * low.value.abs();
        result.value = f64::INFINITY;
        for Valley { low, axis } in explored {
            if close(result.value, &low, 1e-3) {
                break;
            }
            // Bleibt der Abstieg vorher in einem Knick hängen oder knapp neben dem
            // Gleichgewicht, hilft die andere Achse weiter.
            let mut exact = low;
            for axis in [axis, 1 - axis, axis] {
                exact = self.walk(true).follow(&exact, axis, 1e-3);
                if exact.value < result.value {
                    result = exact;
                }
                if close(result.value, &low, 1e-3) && result.imbalance() <= BALANCE_TOL {
                    break;
                }
            }
        }
        result
    }

    /// Verfolgt ein Tal bis zum Grund.
    ///
    /// Bei wenigen Lagen liegen die Lösungen auf einer Kurve, die in θ umkehren kann.
    /// Am Umkehrpunkt findet erst die Suche längs t den tiefsten Punkt.
    fn explore(&mut self, start: &Point, step: f64, exact: bool) -> Valley {
        let mut walk = self.walk(exact);
        let low = walk.follow(start, THETA, step);
        if low.value < HOPELESS {
            let turned = walk.follow(&low, T, 0.01);
            if turned.value < low.value - TOL_ROUGH * low.value.abs() {
                return Valley { low: turned, axis: T };
            }
        }
        Valley { low, axis: THETA }
    }

    fn theta(&self, i: usize) -> f64 {
        self.rays.thetas[i]
    }

    fn valleys(&mut self, i: usize, careful: bool) -> Vec<Point> {
        let ray = self.rays.ray(self.model.section, self.view, i);
        self.model.valleys(self.task, ray, None, careful, self.work)
    }

    fn sector(&self, from: usize, to: usize, valleys: &[Vec<Point>]) -> Sector {
        let width = self.theta(to) - self.theta(from);
        let promises = [(from, width), (to, -width)]
            .map(|(i, width)| valleys[i].iter().map(|v| promise_of(v, width)).fold(f64::INFINITY, f64::min));
        Sector { from, to, promise: promises[0].min(promises[1]) }
    }

    fn walk(&mut self, exact: bool) -> Walk<'_> {
        Walk {
            model: self.model,
            task: self.task,
            rays: self.rays,
            view: self.view,
            work: self.work,
            exact,
            ray: None,
            mu: [0.0; ROWS],
        }
    }
}

/// Grund eines Tals und die Achse, längs der er gefunden wurde.
#[derive(Debug, Clone, Copy)]
struct Valley {
    low: Point,
    axis: usize,
}

impl Rays {
    fn ray(&mut self, section: &Section, view: &mut View, i: usize) -> &Ray {
        let Self { active, xi_lim, rays, thetas, .. } = self;
        let theta = thetas[i];
        rays[i].get_or_insert_with(|| {
            view.rebuild(&section.fibers, theta);
            Ray::new(section, view, theta, active, *xi_lim)
        })
    }

    /// Betonanteil zwischen zwei Richtungen des Rasters, kubisch über θ.
    fn estimate(&mut self, section: &Section, view: &mut View, theta: f64, t: f64) -> Concrete {
        let n = self.rays.len();
        let theta = theta.rem_euclid(TAU);
        let i = self.thetas.partition_point(|&t| t <= theta).clamp(1, n) - 1;
        let h = self.thetas[i + 1] - self.thetas[i];
        let u = (theta - self.thetas[i]) / h;
        let p = self.ray(section, view, i).estimate(t);
        let q = self.ray(section, view, (i + 1) % n).estimate(t);
        let mut out = Concrete::default();
        for k in 0..3 {
            let (c, d) = (h * p.dtheta[k], h * q.dtheta[k]);
            let jump = q.f[k] - p.f[k];
            let (c2, c3) = (3.0 * jump - 2.0 * c - d, c + d - 2.0 * jump);
            out.f[k] = p.f[k] + u * (c + u * (c2 + u * c3));
            out.dtheta[k] = (c + u * (2.0 * c2 + u * 3.0 * c3)) / h;
            out.dt[k] = p.dt[k] + u * (q.dt[k] - p.dt[k]);
        }
        out
    }
}

/// `n` Richtungen und der volle Kreis, gleichmäßig über den Umfang eines auf 1:1
/// verzerrten Querschnitts.
pub(super) fn directions(section: &Section, n: usize) -> Vec<f64> {
    let ((z0, z1), (y0, y1)) = (section.extent(0.0, 1.0), section.extent(1.0, 0.0));
    let direction = |i: usize| {
        let turn = TAU * i as f64 / n as f64;
        let (sin, cos) = turn.sin_cos();
        let theta = ((z1 - z0) * sin).atan2((y1 - y0) * cos);
        // Ohne Sprung bei ±π: Die Verzerrung dreht um weniger als 90°.
        theta + TAU * ((turn - theta) / TAU).round()
    };
    (0..=n).map(direction).collect()
}

/// So tief könnte ein Tal liegen, wenn man θ um bis zu `width` weiterdreht.
fn promise_of(v: &Point, width: f64) -> f64 {
    let fall = -v.grad[THETA] * width.signum();
    if fall <= 0.0 {
        return f64::INFINITY;
    }
    if v.value < 100.0 {
        return v.value - fall * width.abs();
    }
    // Gleichgewicht verfehlt: Der Zielwert wächst quadratisch mit dem Abstand. Aus
    // Wert und Steigung folgt, wo er null wird.
    let distance = 2.0 * v.value / fall;
    if distance < 1.5 * width.abs() { f64::NEG_INFINITY } else { f64::INFINITY }
}

/// Abstieg in der Ebene (θ, t).
struct Walk<'a> {
    model: &'a Model<'a>,
    task: &'a Task,
    rays: &'a mut Rays,
    view: &'a mut View,
    work: &'a mut Workspace,
    /// Betonanteil aus den Fasern statt aus dem Raster.
    exact: bool,
    ray: Option<Ray>,
    mu: Row,
}

impl Walk<'_> {
    fn turn_to(&mut self, theta: f64) -> &Ray {
        let section = self.model.section;
        if self.ray.as_ref().is_none_or(|ray| ray.theta != theta) {
            if self.exact {
                self.view.rebuild(&section.fibers, theta);
            }
            self.ray = Some(Ray::bare(section, theta, &self.rays.active, self.rays.xi_lim));
        }
        self.ray.as_ref().expect("eben gesetzt")
    }

    fn at(&mut self, [theta, t]: [f64; 2]) -> Point {
        self.turn_to(theta);
        let section = self.model.section;
        let ray = self.ray.as_ref().expect("eben gesetzt");
        let concrete = if self.exact {
            ray.concrete(section, self.view, t)
        } else {
            self.rays.estimate(section, self.view, theta, t)
        };
        self.model.evaluate(self.task, ray, t, &concrete, &mut self.mu, self.work)
    }

    fn range(&mut self, theta: f64, axis: usize) -> (f64, f64) {
        if axis == T { self.turn_to(theta).range() } else { (f64::NEG_INFINITY, f64::INFINITY) }
    }

    /// Das Tal, in das man von `start` aus längs `axis` bergab läuft.
    fn settle(&mut self, start: [f64; 2], axis: usize, step: f64) -> Point {
        let (lo, hi) = self.range(start[THETA], axis);
        let exact = self.exact;
        let mut at = |x: f64| {
            let mut place = start;
            place[axis] = x;
            self.at(place).along(axis)
        };
        let mut a = at(start[axis].clamp(lo, hi));
        // Ohne Druckzone ist der Zielwert über t eben. Das Tal liegt dann rechts davon.
        let flat = axis == T && a.slope.abs() <= 1e-9 * a.value.abs();
        let mut step = if a.slope < 0.0 || flat { step } else { -step };
        for _ in 0..30 {
            let x = (a.x + step).clamp(lo, hi);
            if x == a.x {
                break; // Rand der Kurve
            }
            let c = at(x);
            let still_flat = flat && (c.value - a.value).abs() <= 1e-9 * a.value.abs();
            if !still_flat && (c.slope * step >= 0.0 || c.value > a.value) {
                let (a, b) = if step > 0.0 { (a, c) } else { (c, a) };
                let tol = if exact { TOL_T } else { 0.01 * TOL_ROUGH };
                let (a, b) = minimize(a, b, tol, 60, at);
                return Point::bottom(&a, &b, axis);
            }
            a = c;
            step *= 2.0;
        }
        a.data
    }

    /// Verfolgt ein Tal längs `axis` bis zum Grund. Quer dazu wird es in jedem Schritt
    /// neu aufgesucht, ausgehend von der nächsten bekannten Stelle der Sohle.
    fn follow(&mut self, start: &Point, axis: usize, step: f64) -> Point {
        let across = 1 - axis;
        let tol = if self.exact { TOL_EXACT } else { TOL_ROUGH };
        let (lo, hi) = self.range(start.at[THETA], axis);
        let mut known = vec![*start];
        let mut reach = 1e-3;
        let mut at = |x: f64| {
            let near = known.iter().min_by(|a, b| (a.at[axis] - x).abs().total_cmp(&(b.at[axis] - x).abs()));
            let near = near.expect("Startwert");
            let mut place = near.at;
            place[axis] = x;
            place[across] += near.drift * (x - near.at[axis]);
            let low = self.settle(place, across, reach);
            // So weit lag die Vorhersage daneben; das ist der nächste erste Schritt.
            reach = (2.0 * (low.at[across] - place[across]).abs()).clamp(1e-6, 0.01);
            known.push(low);
            low.along(axis)
        };
        let mut a = at(start.at[axis]);
        let mut step = if a.slope < 0.0 { step.abs() } else { -step.abs() };
        for _ in 0..20 {
            let x = (a.x + step).clamp(lo, hi);
            if x == a.x {
                break; // Rand der Kurve
            }
            let c = at(x);
            if c.slope * step >= 0.0 || c.value > a.value {
                let (a, b) = if step > 0.0 { (a, c) } else { (c, a) };
                let (a, b) = minimize(a, b, tol, 40, at);
                return if a.value < b.value { a.data } else { b.data };
            }
            a = c;
            step *= 1.5;
        }
        a.data
    }
}
