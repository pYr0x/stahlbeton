//! Integration einer Linie über Punktflächen: N = Σσ·A, My = Σσ·A·z, Mz = −Σσ·A·y.
//!
//! Zwei Wege mit demselben Ergebnis:
//! - [`Fibers::integrate`] summiert alle Fasern, O(n) je Dehnungsebene.
//! - [`View`] verteilt die Fasern je Richtung auf Fächer gleicher Tiefe und bildet
//!   Präfixsummen der Flächenmomente. Danach ist jede Dehnungsebene dieser Richtung
//!   billig: In jedem Abschnitt der Linie ist σ ein Polynom in s, das Integral also
//!   eine Kombination von Summen über A·sᵏ. Nur Fächer, durch die eine Bruchstelle
//!   läuft, werden Faser für Faser summiert.

use super::law::{Law, Segment};

pub type Vec3 = [f64; 3];
pub type Mat3 = [[f64; 3]; 3];

/// ε = ε0 + κy·z − κz·y
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Plane {
    pub eps0: f64,
    pub kappa_y: f64,
    pub kappa_z: f64,
}

impl Plane {
    #[inline]
    pub fn strain(&self, y: f64, z: f64) -> f64 {
        self.eps0 + self.kappa_y * z - self.kappa_z * y
    }
}

/// Schnittgrößen und ihre Ableitung nach der Dehnungsebene.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Resultants {
    pub f: Vec3,
    pub k: Mat3,
}

impl Resultants {
    /// Punktkraft mit den Hebeln `d`; `d` ist zugleich ∂ε/∂Ebene.
    #[inline]
    pub fn add(&mut self, force: f64, stiffness: f64, d: Vec3) {
        for i in 0..3 {
            self.f[i] += force * d[i];
            for j in 0..3 {
                self.k[i][j] += stiffness * d[i] * d[j];
            }
        }
    }
}

/// Punktflächen, spaltenweise gespeichert.
#[derive(Debug, Clone, Default)]
pub struct Fibers {
    pub y: Vec<f64>,
    pub z: Vec<f64>,
    pub area: Vec<f64>,
}

impl Fibers {
    fn iter(&self) -> impl Iterator<Item = (f64, f64, f64)> + '_ {
        let yz = self.y.iter().zip(&self.z);
        yz.zip(&self.area).map(|((&y, &z), &a)| (y, z, a))
    }

    /// Fläche und Schwerpunkt.
    pub fn centroid(&self) -> (f64, f64, f64) {
        let (mut area, mut sy, mut sz) = (0.0, 0.0, 0.0);
        for (y, z, a) in self.iter() {
            area += a;
            sy += a * y;
            sz += a * z;
        }
        (area, sy / area, sz / area)
    }

    pub fn integrate(&self, law: &Law, plane: &Plane) -> Resultants {
        let mut r = Resultants::default();
        for (y, z, a) in self.iter() {
            let (sigma, tangent) = law.eval(plane.strain(y, z));
            if sigma != 0.0 || tangent != 0.0 {
                r.add(sigma * a, tangent * a, [1.0, z, -y]);
            }
        }
        r
    }
}

/// Summen über A·sᵏ (k = 0..4), A·r·sᵏ (k = 0..3) und A·r²·sᵏ (k = 0..2).
const SUMS: usize = 12;
const S: usize = 0;
const RS: usize = 5;
const RRS: usize = 9;

/// Fasern je Fach im Mittel.
const PER_BIN: usize = 8;

/// Die Fasern aus Sicht einer Richtung: s = z·cos θ + y·sin θ, r = y·cos θ − z·sin θ.
#[derive(Debug, Clone, Default)]
pub struct View {
    cos: f64,
    sin: f64,
    lo: f64,
    /// Fächer je Längeneinheit.
    density: f64,
    /// Erste Faser je Fach, am Ende die Anzahl der Fasern.
    start: Vec<u32>,
    /// s, r und Fläche, nach Fächern geordnet.
    fibers: Vec<[f64; 3]>,
    /// `sums[i]` umfasst die Fächer `0..i`.
    sums: Vec<[f64; SUMS]>,
    depth: Vec<f64>,
}

impl View {
    /// Baut die Sicht neu auf; vorhandener Speicher wird wiederverwendet.
    pub fn rebuild(&mut self, fibers: &Fibers, theta: f64) {
        let (sin, cos) = theta.sin_cos();
        (self.sin, self.cos) = (sin, cos);
        self.depth.clear();
        self.depth.extend(fibers.y.iter().zip(&fibers.z).map(|(y, z)| z * cos + y * sin));
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for &s in &self.depth {
            lo = if s < lo { s } else { lo };
            hi = if s > hi { s } else { hi };
        }
        let n = self.depth.len();
        let bins = (n / PER_BIN).max(1);
        self.lo = lo;
        self.density = bins as f64 / (hi - lo).max(f64::MIN_POSITIVE);

        // Zählsortierung: erst zählen, dann an die richtige Stelle schreiben.
        self.start.clear();
        self.start.resize(bins + 1, 0);
        for &s in &self.depth {
            let bin = bin(s, self.lo, self.density, bins);
            self.start[bin + 1] += 1;
        }
        for i in 0..bins {
            self.start[i + 1] += self.start[i];
        }
        self.sums.clear();
        self.sums.resize(bins + 1, [0.0; SUMS]);
        self.fibers.resize(n, [0.0; 3]); // wird ganz überschrieben
        for (i, &s) in self.depth.iter().enumerate() {
            let bin = bin(s, self.lo, self.density, bins);
            let (r, a) = (fibers.y[i] * cos - fibers.z[i] * sin, fibers.area[i]);
            // `start[bin]` wandert beim Füllen bis zum Anfang des nächsten Fachs.
            let at = &mut self.start[bin];
            self.fibers[*at as usize] = [s, r, a];
            *at += 1;
            let (a1, a2) = (a * s, a * s * s);
            let (a3, a4) = (a2 * s, a2 * s * s);
            let (b0, b1) = (a * r, a1 * r);
            let terms = [a, a1, a2, a3, a4, b0, b1, a2 * r, a3 * r, b0 * r, b1 * r, a2 * r * r];
            for (sum, term) in self.sums[bin + 1].iter_mut().zip(terms) {
                *sum += term;
            }
        }
        self.start.copy_within(0..bins, 1);
        self.start[0] = 0;
        for i in 0..bins {
            for k in 0..SUMS {
                self.sums[i + 1][k] += self.sums[i][k];
            }
        }
    }

    /// Integriert ε = a + b·s. Schnittgrößen und Ableitungen stehen in den Achsen
    /// der Sicht, Hebel `[1, s, r]`; [`View::to_global`] dreht sie zurück.
    pub fn integrate(&self, law: &Law, a: f64, b: f64) -> Resultants {
        let bins = self.start.len() - 1;
        let mut out = Resultants::default();
        let segments = law.segments();
        let last = segments.len() - 1;
        if b == 0.0 {
            let whole = segments[..last].iter().find(|s| a <= s.eps_break).unwrap_or(&segments[last]);
            self.add_bins(&mut out, whole, a, b, 0, bins);
        } else {
            // Bei b < 0 läuft die Dehnung rückwärts durch s, also auch die Abschnitte.
            let mut next = 0;
            for i in 0..=last {
                let (segment, limit) = if b > 0.0 {
                    (&segments[i], segments[i].eps_break)
                } else {
                    (&segments[last - i], if i < last { segments[last - i - 1].eps_break } else { f64::INFINITY })
                };
                if i == last {
                    self.add_bins(&mut out, segment, a, b, next, bins);
                    break;
                }
                let s = (limit - a) / b;
                if s < self.lo {
                    continue;
                }
                let cut = ((s - self.lo) * self.density) as usize;
                if cut < next {
                    continue; // schon faserweise summiert
                }
                self.add_bins(&mut out, segment, a, b, next, cut.min(bins));
                if cut >= bins {
                    break;
                }
                for &[s, r, area] in &self.fibers[self.start[cut] as usize..self.start[cut + 1] as usize] {
                    let (sigma, tangent) = law.eval(a + b * s);
                    out.add(sigma * area, tangent * area, [1.0, s, r]);
                }
                next = cut + 1;
            }
        }
        out.k[1][0] = out.k[0][1];
        out.k[2][0] = out.k[0][2];
        out.k[2][1] = out.k[1][2];
        out
    }

    /// Beitrag der Fächer `from..to`, die ganz im Abschnitt liegen. Nur das obere
    /// Dreieck der Ableitung wird gefüllt.
    fn add_bins(&self, out: &mut Resultants, segment: &Segment, a: f64, b: f64, from: usize, to: usize) {
        if from >= to || segment.c == [0.0; 4] {
            return;
        }
        let (from, to) = (&self.sums[from], &self.sums[to]);
        let m: [f64; SUMS] = std::array::from_fn(|k| to[k] - from[k]);
        // σ und dσ/dε als Polynome in s.
        let [c0, c1, c2, c3] = segment.c;
        let d = [
            c0 + a * (c1 + a * (c2 + a * c3)),
            b * (c1 + a * (2.0 * c2 + 3.0 * a * c3)),
            b * b * (c2 + 3.0 * a * c3),
            b * b * b * c3,
        ];
        let g = [
            c1 + a * (2.0 * c2 + 3.0 * a * c3),
            b * (2.0 * c2 + 6.0 * a * c3),
            3.0 * b * b * c3,
        ];
        for k in 0..4 {
            out.f[0] += d[k] * m[S + k];
            out.f[1] += d[k] * m[S + k + 1];
            out.f[2] += d[k] * m[RS + k];
        }
        for k in 0..3 {
            out.k[0][0] += g[k] * m[S + k];
            out.k[0][1] += g[k] * m[S + k + 1];
            out.k[1][1] += g[k] * m[S + k + 2];
            out.k[0][2] += g[k] * m[RS + k];
            out.k[1][2] += g[k] * m[RS + k + 1];
            out.k[2][2] += g[k] * m[RRS + k];
        }
    }

    /// +1, wenn die Sicht in Richtung θ steht, −1 bei θ ± π.
    #[inline]
    pub fn side(&self, theta: f64) -> f64 {
        (self.cos * theta.cos() + self.sin * theta.sin()).signum()
    }

    /// (N, Ms, Mr) → (N, My, Mz). Die Drehung ist ihre eigene Umkehrung.
    #[inline]
    pub fn to_global(&self, v: Vec3) -> Vec3 {
        rotate(self.cos, self.sin, v)
    }
}

/// Fach der Tiefe s. Steigt mit s, deshalb trennt das Fach einer Bruchstelle die
/// Fasern davor und dahinter sauber.
#[inline]
fn bin(s: f64, lo: f64, density: f64, bins: usize) -> usize {
    (((s - lo) * density) as usize).min(bins - 1)
}

/// Dreht zwischen den Hebeln `[1, s, r]` und `[1, z, −y]`, in beide Richtungen gleich.
#[inline]
pub fn rotate(cos: f64, sin: f64, v: Vec3) -> Vec3 {
    [v[0], cos * v[1] - sin * v[2], -sin * v[1] - cos * v[2]]
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// Rechteck b × h um den Ursprung als Raster aus Mittelpunkten.
    pub(crate) fn grid(b: f64, h: f64, ny: usize, nz: usize) -> Fibers {
        let mut fibers = Fibers::default();
        for i in 0..nz {
            for j in 0..ny {
                fibers.y.push(((j as f64 + 0.5) / ny as f64 - 0.5) * b);
                fibers.z.push(((i as f64 + 0.5) / nz as f64 - 0.5) * h);
                fibers.area.push(b * h / (ny * nz) as f64);
            }
        }
        fibers
    }

    fn cubic_law() -> Law {
        let seg = |eps_break, c| Segment { eps_break, c };
        // Zwei kubische Stücke mit stetigem Übergang, danach null.
        Law::new(
            vec![
                seg(-0.002, [-20.0, 0.0, 0.0, 0.0]),
                seg(-0.001, [-12.0, 12e3, 6e6, 1e9]),
                seg(0.0, [0.0, 19e3, 0.0, 0.0]),
                seg(f64::INFINITY, [0.0; 4]),
            ],
            -0.0035,
            f64::INFINITY,
        )
        .unwrap()
    }

    fn close(a: f64, b: f64, scale: f64) {
        assert!((a - b).abs() <= 1e-9 * scale, "{a} statt {b}");
    }

    #[test]
    fn sicht_und_direkte_summe_stimmen_ueberein() {
        let fibers = grid(300.0, 500.0, 13, 21);
        let law = cubic_law();
        let mut view = View::default();
        for theta in [0.0, 0.4, 1.7, -2.6] {
            view.rebuild(&fibers, theta);
            for (a, b) in [
                (-1e-3, 0.0),
                (1e-3, 0.0),
                (0.0, 1.2e-5),
                (-1e-3, 1.2e-5),
                (-1e-3, -0.9e-5),
                (4e-3, -5e-5),
                (-3e-3, 1e-7),
            ] {
                let (sin, cos) = f64::sin_cos(theta);
                let local = view.integrate(&law, a, b);
                let [eps0, kappa_y, kappa_z] = rotate(cos, sin, [a, b, 0.0]);
                let plane = Plane { eps0, kappa_y, kappa_z };
                let direct = fibers.integrate(&law, &plane);
                let f = view.to_global(local.f);
                close(f[0], direct.f[0], 3e6);
                close(f[1], direct.f[1], 3e8);
                close(f[2], direct.f[2], 3e8);
                // Ableitung: K·v in beiden Achsen.
                let v = [1e-3, 1e-5, -2e-5];
                let w = rotate(cos, sin, v);
                let mul = |k: &Mat3, v: Vec3| k.map(|row| row[0] * v[0] + row[1] * v[1] + row[2] * v[2]);
                let (p, q) = (view.to_global(mul(&local.k, w)), mul(&direct.k, v));
                close(p[0], q[0], 3e7);
                close(p[1], q[1], 3e9);
                close(p[2], q[2], 3e9);
            }
        }
    }

    #[test]
    fn elastisches_rechteck_hat_ea_und_ei() {
        let (b, h, e, n) = (300.0, 500.0, 3e4, 50);
        let fibers = grid(b, h, 10, n);
        let elastic = Segment { eps_break: f64::INFINITY, c: [0.0, e, 0.0, 0.0] };
        let law = Law::new(vec![elastic], -1.0, 1.0).unwrap();
        let r = fibers.integrate(&law, &Plane::default());
        close(r.k[0][0], e * b * h, e * b * h);
        // Mittelpunktsregel: es fehlt genau das Eigenträgheitsmoment der Streifen.
        let i = b * h.powi(3) / 12.0 * (1.0 - 1.0 / (n * n) as f64);
        close(r.k[1][1], e * i, e * i);
    }
}
