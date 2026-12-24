//! Minimum einer stückweise glatten Funktion einer Veränderlichen.

/// Funktionswert, Steigung und beliebige Begleitdaten an der Stelle `x`.
#[derive(Debug, Clone, Copy)]
pub struct Sample<T> {
    pub x: f64,
    pub value: f64,
    pub slope: f64,
    pub data: T,
}

/// Sortiert durch Einfügen. Die Listen sind kurz und fast geordnet; `sort` der
/// Standardbibliothek macht das WASM rund 8 KB größer.
pub fn sort_by_key<T>(items: &mut [T], key: impl Fn(&T) -> f64) {
    for end in 1..items.len() {
        let mut i = end;
        while i > 0 && key(&items[i]) < key(&items[i - 1]) {
            items.swap(i, i - 1);
            i -= 1;
        }
    }
}

/// Liegt zwischen zwei benachbarten Stellen ein Tal?
pub fn has_valley<T>(a: &Sample<T>, b: &Sample<T>) -> bool {
    (a.slope < 0.0 || a.value > b.value) && (b.slope >= 0.0 || b.value > a.value)
}

/// Ist die Funktion bei `a` auf der Länge bis `b` praktisch eben?
pub fn is_flat<T>(a: &Sample<T>, b: &Sample<T>) -> bool {
    a.slope.abs() * (b.x - a.x).abs() <= 1e-9 * a.value.abs()
}

/// Schnitt der beiden Tangenten: Stelle und Wert. Der Wert ist eine untere Schranke
/// für das Intervall, wenn die Funktion dort konvex ist. Widersprechen schon die
/// Endpunkte der Konvexität, gibt es keine Schranke.
pub fn tangent_bound<T>(a: &Sample<T>, b: &Sample<T>) -> Option<(f64, f64)> {
    let width = b.x - a.x;
    let convex = a.value >= b.value - b.slope * width && b.value >= a.value + a.slope * width;
    let x = a.x + (b.value - a.value - b.slope * width) / (a.slope - b.slope);
    (convex && a.x <= x && x <= b.x).then_some((x, a.value + a.slope * (x - a.x)))
}

/// Engt ein Minimum zwischen `a` und `b` ein. Zu Beginn fällt die Funktion bei `a` nach
/// innen oder liegt bei `a` höher als bei `b`, für `b` gilt das Entsprechende. Links
/// darf auch ein ebenes Stück liegen, hinter dem es erst bergab geht.
///
/// Diese Eigenschaft bleibt erhalten, und kein verworfener Punkt liegt tiefer als das
/// Ergebnis. Die Suche endet deshalb auch bei mehreren Tälern in einem lokalen
/// Minimum. In einer Kuppe trifft die Sekante der Steigung schnell, in einem Knick der
/// Schnitt der Tangenten. Gewählt wird danach, ob die letzten beiden Punkte zu einer
/// Parabel passen. Bleibt der Fortschritt aus, wird halbiert.
///
/// `tol` ist der Abstand zur unteren Schranke, ab dem das Ergebnis genügt.
pub fn minimize<T: Copy>(
    mut a: Sample<T>,
    mut b: Sample<T>,
    tol: f64,
    max_steps: usize,
    mut f: impl FnMut(f64) -> Sample<T>,
) -> (Sample<T>, Sample<T>) {
    let probe = 1e-3 * (b.x - a.x);
    let mut flat = is_flat(&a, &b);
    let (mut p, mut q) = (a, b);
    let mut bisect = false;
    for _ in 0..max_steps {
        let width = b.x - a.x;
        if width <= 1e-14 * (1.0 + a.x.abs()) {
            break;
        }
        let kink = tangent_bound(&a, &b);
        let best = a.value.min(b.value);
        let small = tol * (1.0 + best.abs());
        let done = !flat && kink.is_some_and(|(_, bound)| best - bound <= small);
        let chord = (q.value - p.value) / (q.x - p.x);
        let turn = q.slope - p.slope;
        let parabola = (chord - 0.5 * (p.slope + q.slope)).abs() < 0.05 * turn.abs();
        let mut x = if done {
            // Die Schranke gilt nur bei Konvexität. Ein kleiner Schritt nach innen
            // zeigt, ob es dort doch weiter bergab geht und ob sie auch danach noch gilt.
            if width <= probe {
                break;
            }
            if a.value < b.value { a.x + probe } else { b.x - probe }
        } else if parabola {
            q.x - q.slope * (q.x - p.x) / turn
        } else {
            kink.map_or(f64::NAN, |(x, _)| x)
        };
        if !done && (bisect || flat) || !(a.x < x && x < b.x) {
            x = 0.5 * (a.x + b.x);
        }
        let c = f(x);
        // Liegt der Punkt höher als der Rand auf seiner Seite, ist das Tal dazwischen.
        let still_flat = flat && (c.value - a.value).abs() <= 1e-9 * a.value.abs();
        let left = still_flat || if c.slope < 0.0 { c.value <= a.value } else { c.value > b.value };
        if left {
            a = c;
            flat = still_flat;
        } else {
            b = c;
        }
        let tight = |(_, bound): (f64, f64)| a.value.min(b.value) - bound <= small;
        if done && c.value >= best - small && tangent_bound(&a, &b).is_some_and(tight) {
            break;
        }
        bisect = done || (b.x - a.x > 0.5 * width && c.slope.abs() > 0.1 * q.slope.abs());
        (p, q) = (q, c);
    }
    (a, b)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn run(f: impl Fn(f64) -> (f64, f64), a: f64, b: f64) -> (f64, usize) {
        let mut calls = 0;
        let mut sample = |x| {
            calls += 1;
            let (value, slope) = f(x);
            Sample { x, value, slope, data: () }
        };
        let (p, q) = (sample(a), sample(b));
        let (p, q) = minimize(p, q, 1e-12, 80, &mut sample);
        (if p.value < q.value { p.x } else { q.x }, calls)
    }

    #[test]
    fn findet_kuppe_knick_und_steiles_tal() {
        type Curve = Box<dyn Fn(f64) -> (f64, f64)>;
        let cases: [(&str, Curve, f64); 7] = [
            ("Kuppe", Box::new(|x: f64| (x.cosh() - x, x.sinh() - 1.0)), 1f64.asinh()),
            ("Knick", Box::new(|x: f64| if x < 0.3 { (0.3 - x, -1.0) } else { (9.0 * (x - 0.3), 9.0) }), 0.3),
            ("schiefer Knick", Box::new(|x: f64| if x < 0.3 { ((0.3 - x) * 1e-3, -1e-3) } else { (x.exp() - 0.3f64.exp(), x.exp()) }), 0.3),
            // Die Tangente der hohlen Flanke schneidet den Abhang ganz knapp vor dem Knick.
            ("hohle Flanke", Box::new(|x: f64| if x < 0.3 { (10.0 * (0.3 - x), -10.0) } else { (2.0 * (x - 0.3) - 4e-4 * (x - 0.3).powi(2), 2.0 - 8e-4 * (x - 0.3)) }), 0.3),
            // Die Tangente der Wand täuscht dicht neben dem linken Rand ein Minimum vor.
            ("Wand", Box::new(|x: f64| if x < 1.9 { ((x - 0.8).powi(2), 2.0 * (x - 0.8)) } else { (1e8 * x, 1e9) }), 0.8),
            ("Ebene", Box::new(|x: f64| if x < 0.6 { (4.0, 0.0) } else { (4.0 + (x - 0.8).powi(2) * 1e3 - 40.0, 2e3 * (x - 0.8)) }), 0.8),
            ("Tal", Box::new(|x: f64| (1e8 * (x * x - 0.5).powi(2) + x, 4e8 * x * (x * x - 0.5) + 1.0)), 0.5f64.sqrt()),
        ];
        for (name, f, expected) in cases {
            let (x, calls) = run(f, 0.1, 2.0);
            assert!((x - expected).abs() < 1e-5, "{name}: {x} statt {expected}");
            assert!(calls < 25, "{name}: {calls} Auswertungen");
        }
    }
}
