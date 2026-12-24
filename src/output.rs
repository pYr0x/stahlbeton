//! Flache Ausgabepuffer des Kernprotokolls.

use crate::beam::Beam;
use crate::input::Input;

/// Vom Aufrufer bereitgestellte Puffer. Jeder darf fehlen. Nur `out_unverified` ist
/// Pflicht, sobald eine Station Querkraft oder Torsion hat.
#[derive(Debug, Default)]
pub struct Output<'a> {
    pub out_as_l: Option<&'a mut [f64]>,
    pub out_as_l_cov: Option<&'a mut [f64]>,
    pub out_as_c: Option<&'a mut [f64]>,
    pub out_as_l_tors: Option<&'a mut [f64]>,
    pub out_asw: Option<&'a mut [f64]>,
    pub out_asw_gov: Option<&'a mut [u8]>,
    pub out_z_arm: Option<&'a mut [f64]>,
    pub out_status: Option<&'a mut [u8]>,

    /// Zulagefaktor je Station und Lage.
    pub out_layer_factor: Option<&'a mut [f64]>,
    /// ε0 im Bezugspunkt, κy, κz je Station.
    pub out_plane: Option<&'a mut [f64]>,
    /// Dehnung und Stahlspannung je Station und Stab.
    pub out_bars_eps: Option<&'a mut [f64]>,
    pub out_bars_sigma: Option<&'a mut [f64]>,
    /// Siehe [`Governing`](crate::Governing).
    pub out_governing: Option<&'a mut [u8]>,
    /// Tragfähigkeitsfaktor im Nachweis und bei einer Bemessung mit Reserve, sonst `NaN`.
    pub out_capacity: Option<&'a mut [f64]>,
    /// Einwirkend, aber nicht nachgewiesen: 1 = Querkraft, 2 = Torsion, 3 = beides.
    pub out_unverified: Option<&'a mut [u8]>,
}

/// Prüft die Länge und schreibt je Station `width` Werte.
struct Buffer<'a, T> {
    values: Option<&'a mut [T]>,
    width: usize,
}

impl<'a, T: Copy> Buffer<'a, T> {
    fn new(name: &str, values: Option<&'a mut [T]>, count: usize, width: usize) -> Result<Self, String> {
        match &values {
            Some(v) if v.len() != count * width => {
                Err(format!("{name}: Länge {} statt {}", v.len(), count * width))
            }
            _ => Ok(Self { values, width }),
        }
    }

    fn put(&mut self, station: usize, values: impl IntoIterator<Item = T>) {
        if let Some(all) = &mut self.values {
            let row = &mut all[station * self.width..][..self.width];
            row.iter_mut().zip(values).for_each(|(to, from)| *to = from);
        }
    }
}

/// Bemisst alle Stationen und schreibt in die vorhandenen Puffer.
///
/// # Errors
/// Bei ungültiger Eingabe. Dann ist kein Puffer beschrieben.
pub fn design_beam(input: &Input, out: Output) -> Result<(), String> {
    let beam = Beam::new(input)?;
    let (n, bars, halves) = (input.count, input.bars_y.len(), input.halves());
    let unverified = |i: usize| {
        let shear = input.forces_ved_y[i] != 0.0 || input.forces_ved_z[i] != 0.0;
        u8::from(shear) + 2 * u8::from(input.forces_mt_ed[i] != 0.0)
    };
    if out.out_unverified.is_none()
        && let Some(i) = (0..n).find(|&i| unverified(i) != 0)
    {
        return Err(format!(
            "Station {i} hat Querkraft oder Torsion. Beides wird nicht nachgewiesen; \
             der Aufrufer muss dafür out_unverified auswerten"
        ));
    }

    let mut as_l = Buffer::new("out_as_l", out.out_as_l, n, 1)?;
    let mut as_l_cov = Buffer::new("out_as_l_cov", out.out_as_l_cov, n, 1)?;
    let mut as_c = Buffer::new("out_as_c", out.out_as_c, n, 1)?;
    let mut as_l_tors = Buffer::new("out_as_l_tors", out.out_as_l_tors, n, 1)?;
    let mut asw = Buffer::new("out_asw", out.out_asw, n, halves)?;
    let mut asw_gov = Buffer::new("out_asw_gov", out.out_asw_gov, n, halves)?;
    let mut z_arm = Buffer::new("out_z_arm", out.out_z_arm, n, 1)?;
    let mut status = Buffer::new("out_status", out.out_status, n, 1)?;
    let mut layer_factor = Buffer::new("out_layer_factor", out.out_layer_factor, n, beam.layers())?;
    let mut plane = Buffer::new("out_plane", out.out_plane, n, 3)?;
    let mut bars_eps = Buffer::new("out_bars_eps", out.out_bars_eps, n, bars)?;
    let mut bars_sigma = Buffer::new("out_bars_sigma", out.out_bars_sigma, n, bars)?;
    let mut governing = Buffer::new("out_governing", out.out_governing, n, 1)?;
    let mut capacity = Buffer::new("out_capacity", out.out_capacity, n, 1)?;
    let mut open = Buffer::new("out_unverified", out.out_unverified, n, 1)?;

    // Ohne Querkraft und Torsion sind die Mengen daraus wirklich 0. Eine Fuge kann
    // schon durch Normalkraft Bewehrung brauchen.
    let joint = input.halves_coeff_b.iter().any(|&k| k != 0.0);
    for (i, s) in beam.stations().enumerate() {
        let flags = unverified(i);
        let or_nan = |known: bool, value: f64| if known { value } else { f64::NAN };
        as_l.put(i, [s.as_l]);
        as_c.put(i, [s.as_c]);
        as_l_cov.put(i, [or_nan(flags == 0, s.as_l)]);
        as_l_tors.put(i, [or_nan(flags & 2 == 0, 0.0)]);
        asw.put(i, std::iter::repeat_n(or_nan(flags == 0 && !joint, 0.0), halves));
        asw_gov.put(i, std::iter::repeat_n(0, halves));
        z_arm.put(i, [s.z_arm]);
        status.put(i, [s.status as u8]);
        layer_factor.put(i, s.layer_factor);
        plane.put(i, [s.plane.eps0, s.plane.kappa_y, s.plane.kappa_z]);
        bars_eps.put(i, s.bars.iter().map(|b| b.eps));
        bars_sigma.put(i, s.bars.iter().map(|b| b.sigma));
        governing.put(i, [s.governing as u8]);
        capacity.put(i, [s.capacity]);
        open.put(i, [flags]);
    }
    Ok(())
}
