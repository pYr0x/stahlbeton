//! Flache Ausgabepuffer des Kernprotokolls.

use crate::beam::{Beam, Station};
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
    /// Einwirkend, aber nicht nachgewiesen, als Summe: 1 = Querkraft, 2 = Torsion,
    /// 4 = zusätzliche Längszugkraft bei geführtem Querkraftnachweis.
    pub out_unverified: Option<&'a mut [u8]>,

    /// Querkraft, siehe [`Shear`](crate::Shear). Kräfte in N, Längen in mm, φ in Grad.
    pub out_shear_case: Option<&'a mut [u8]>,
    pub out_shear_z: Option<&'a mut [f64]>,
    pub out_shear_d: Option<&'a mut [f64]>,
    pub out_shear_z_source: Option<&'a mut [u8]>,
    pub out_shear_phi: Option<&'a mut [f64]>,
    pub out_cot_theta: Option<&'a mut [f64]>,
    pub out_cot_theta_source: Option<&'a mut [u8]>,
    pub out_vrd_c: Option<&'a mut [f64]>,
    pub out_strut: Option<&'a mut [f64]>,
    /// Bügel in mm²/mm je Station und Steg, erst für V > 0, dann für V < 0: rechnerischer
    /// Bedarf und endgültige Bewehrung mit Mindestwert.
    pub out_webs_asw_req: Option<&'a mut [f64]>,
    pub out_webs_asw: Option<&'a mut [f64]>,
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

impl Beam<'_> {
    /// Was an der Station wirkt, aber nicht nachgewiesen ist, siehe `out_unverified`.
    pub(crate) fn unverified(&self, i: usize, station: &Station) -> u8 {
        let input = &self.input;
        let shear = match input.forces_ved_y[i] != 0.0 || input.forces_ved_z[i] != 0.0 {
            false => 0,
            true if station.shear.case.is_checked() => 4,
            true => 1,
        };
        shear + 2 * u8::from(input.forces_mt_ed[i] != 0.0)
    }
}

/// Bemisst alle Stationen und schreibt in die vorhandenen Puffer.
///
/// # Errors
/// Bei ungültiger Eingabe. Dann ist kein Puffer beschrieben.
pub fn design_beam(input: &Input, out: Output) -> Result<(), String> {
    let beam = Beam::new(input)?;
    let (n, bars, halves) = (input.count, input.bars_y.len(), input.halves());
    let acting =
        |i: &usize| [input.forces_ved_y, input.forces_ved_z, input.forces_mt_ed].iter().any(|force| force[*i] != 0.0);
    if out.out_unverified.is_none()
        && let Some(i) = (0..n).find(acting)
    {
        return Err(format!(
            "Station {i} hat Querkraft oder Torsion. Beides wird nicht oder nicht vollständig \
             nachgewiesen; der Aufrufer muss dafür out_unverified auswerten"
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
    let webs = input.webs_axis.len();
    let mut shear_case = Buffer::new("out_shear_case", out.out_shear_case, n, 1)?;
    let mut shear_z = Buffer::new("out_shear_z", out.out_shear_z, n, 1)?;
    let mut shear_d = Buffer::new("out_shear_d", out.out_shear_d, n, 1)?;
    let mut shear_z_source = Buffer::new("out_shear_z_source", out.out_shear_z_source, n, 1)?;
    let mut shear_phi = Buffer::new("out_shear_phi", out.out_shear_phi, n, 1)?;
    let mut cot_theta = Buffer::new("out_cot_theta", out.out_cot_theta, n, 1)?;
    let mut cot_source = Buffer::new("out_cot_theta_source", out.out_cot_theta_source, n, 1)?;
    let mut vrd_c = Buffer::new("out_vrd_c", out.out_vrd_c, n, 1)?;
    let mut strut = Buffer::new("out_strut", out.out_strut, n, 1)?;
    let mut webs_req = Buffer::new("out_webs_asw_req", out.out_webs_asw_req, n, 2 * webs)?;
    let mut webs_asw = Buffer::new("out_webs_asw", out.out_webs_asw, n, 2 * webs)?;

    // Ohne Querkraft und Torsion sind die Mengen daraus wirklich 0. Eine Fuge kann
    // schon durch Normalkraft Bewehrung brauchen.
    let joint = input.halves_coeff_b.iter().any(|&k| k != 0.0);
    for (i, s) in beam.stations().enumerate() {
        let flags = beam.unverified(i, &s);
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
        shear_case.put(i, [s.shear.case as u8]);
        shear_z.put(i, [s.shear.z]);
        shear_d.put(i, [s.shear.d]);
        shear_z_source.put(i, [s.shear.z_source as u8]);
        shear_phi.put(i, [s.shear.phi]);
        cot_theta.put(i, [s.shear.cot_theta]);
        cot_source.put(i, [s.shear.cot_source as u8]);
        vrd_c.put(i, [s.shear.v_rd_c]);
        strut.put(i, [s.shear.strut]);
        webs_req.put(i, s.shear.webs.iter().flat_map(|web| web.required));
        webs_asw.put(i, s.shear.webs.iter().flat_map(|web| web.total));
    }
    Ok(())
}
