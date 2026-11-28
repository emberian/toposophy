//! Fundamental physical bounds on computation, storage, radiation bandwidth, and gravity.
//! Every function checks exact rational SI + `[bit, op]` dimensions via `Qty`.

use crate::units::{consts::*, Dim, Qty};
use std::f64::consts::PI;

/// Landauer minimum energy per erased bit at temperature `t`: $k_B T \ln 2$ `[J bit^-1]`.
pub fn landauer_energy_per_bit(t: Qty) -> Qty {
    let _ = t.in_dim(Dim::KELVIN);
    let e = KB * t * ln2_per_bit();
    let _ = e.in_dim(Dim::ENERGY_PER_BIT);
    e
}

/// Isothermal Landauer bit-erasure rate at power `p` and sink temperature `t`:
/// $\dot{B} \le \frac{P}{k_B T \ln 2}$ `[bit s^-1]`.
pub fn landauer_isothermal_bit_rate(p: Qty, t: Qty) -> Qty {
    let rate = p / landauer_energy_per_bit(t);
    let _ = rate.in_dim(Dim::BIT_RATE);
    rate
}

/// Stefan-Boltzmann radiative power from surface area `area` at temperature `t`:
/// $P = \sigma_{SB} A T^4$ `[W]`.
pub fn blackbody_power(area: Qty, t: Qty) -> Qty {
    let _ = area.in_dim(Dim::AREA);
    let _ = t.in_dim(Dim::KELVIN);
    let p = sigma_sb() * area * t.powi(4);
    let _ = p.in_dim(Dim::POWER);
    p
}

/// Equilibrium blackbody radiator temperature for power `p` across `area`:
/// $T = (P / (\sigma_{SB} A))^{1/4}$ `[K]`.
pub fn blackbody_equilibrium_temp(area: Qty, p: Qty) -> Qty {
    let _ = area.in_dim(Dim::AREA);
    let _ = p.in_dim(Dim::POWER);
    let t = (p / (sigma_sb() * area)).pow_frac(1, 4);
    let _ = t.in_dim(Dim::KELVIN);
    t
}

/// Warren D. Smith (1995) Answer 4D, Eq. (58) radiative Landauer erasure bound:
/// $\dot{B}_{\text{rad}} \le \frac{\sigma_{SB}^{1/4}}{k_B \ln 2} A^{1/4} P^{3/4}$ `[bit s^-1]`.
/// Exercises exact quarter-integer `[kg^(1/4), m^(1/2), s^(-3/4)]` cancellation!
pub fn smith_radiative_bit_rate(area: Qty, p: Qty) -> Qty {
    let _ = area.in_dim(Dim::AREA);
    let _ = p.in_dim(Dim::POWER);
    let num = sigma_sb().pow_frac(1, 4) * area.pow_frac(1, 4) * p.pow_frac(3, 4);
    let den = KB * ln2_per_bit();
    let rate = num / den;
    let _ = rate.in_dim(Dim::BIT_RATE);
    rate
}

/// Warren D. Smith (1995) Answer 1B, Eq. (7) electromagnetic vacuum bandwidth bound:
/// $\dot{I}_{\text{photon}} \le \frac{4}{3 k_B \ln 2} (\sigma_{SB} A)^{1/4} P^{3/4}$ `[bit s^-1]`.
pub fn smith_photon_bandwidth(area: Qty, p: Qty) -> Qty {
    let rate = Qty::scalar(4.0 / 3.0) * smith_radiative_bit_rate(area, p);
    let _ = rate.in_dim(Dim::BIT_RATE);
    rate
}

/// Minimum outgoing photon wave power required to carry `bit_rate` across `area`:
/// $P_{\text{wave}} \ge \left(\frac{3 k_B \ln 2}{4}\right)^{4/3} \sigma_{SB}^{-1/3} A^{-1/3} \dot{Z}^{4/3}$ `[W]`.
pub fn min_photon_power_for_bit_rate(area: Qty, bit_rate: Qty) -> Qty {
    let _ = area.in_dim(Dim::AREA);
    let _ = bit_rate.in_dim(Dim::BIT_RATE);
    let factor = (Qty::scalar(0.75) * KB * ln2_per_bit()).pow_frac(4, 3);
    let p = factor * sigma_sb().pow_frac(-1, 3) * area.pow_frac(-1, 3) * bit_rate.pow_frac(4, 3);
    let _ = p.in_dim(Dim::POWER);
    p
}

/// Continuum acoustic-phonon bandwidth bound (Smith 1995 Eqs. 7-8; valid ONLY inside a solid
/// for $T_{\text{ph}} \ll \Theta_D$, never across vacuum) together with the implied phonon bath
/// temperature $T_{\text{ph}}$ `[K]`.
pub fn smith_phonon_bandwidth_and_temp(
    area: Qty,
    p: Qty,
    sound_speed: Qty,
    polarizations_q: f64,
) -> (Qty, Qty) {
    let _ = area.in_dim(Dim::AREA);
    let _ = p.in_dim(Dim::POWER);
    let _ = sound_speed.in_dim(Dim::VELOCITY);
    let sigma_ph = sigma_sb() * Qty::scalar(0.5 * polarizations_q) * (C / sound_speed).powi(2);
    let rate = Qty::scalar(4.0 / 3.0)
        * (sigma_ph * area).pow_frac(1, 4)
        * p.pow_frac(3, 4)
        / (KB * ln2_per_bit());
    let t_ph = (p / (sigma_ph * area)).pow_frac(1, 4);
    let _ = rate.in_dim(Dim::BIT_RATE);
    let _ = t_ph.in_dim(Dim::KELVIN);
    (rate, t_ph)
}

/// Margolus-Levitin (1998) / Lloyd (2000) orthogonal state-transition bound:
/// $\dot{O}_{ML} \le \frac{2 E}{h}$ `[op s^-1]` (with `1 op` per orthogonal transition).
pub fn margolus_levitin_op_rate(energy: Qty) -> Qty {
    let _ = energy.in_dim(Dim::ENERGY);
    let one_op = Qty::new(1.0, Dim::OP);
    let rate = Qty::scalar(2.0) * energy * one_op / H;
    let _ = rate.in_dim(Dim::OP_RATE);
    rate
}

/// Rest-mass Margolus-Levitin bound $\dot{O}_{ML}(M c^2) = \frac{2 M c^2}{h}$ `[op s^-1]`.
pub fn margolus_levitin_mass_op_rate(mass: Qty) -> Qty {
    let _ = mass.in_dim(Dim::KILOGRAM);
    margolus_levitin_op_rate(mass * C.powi(2))
}

/// Bekenstein entropy/information bound for radius `r` and mass `mass`:
/// $I_{\text{Bek}} = \frac{2 \pi R M c}{\hbar \ln 2}$ `[bit]`.
pub fn bekenstein_bits(r: Qty, mass: Qty) -> Qty {
    let _ = r.in_dim(Dim::METER);
    let _ = mass.in_dim(Dim::KILOGRAM);
    let bits = Qty::scalar(2.0 * PI) * r * mass * C / (HBAR * ln2_per_bit());
    let _ = bits.in_dim(Dim::BIT);
    bits
}

/// Schwarzschild gravitational radius $R_s = \frac{2 G M}{c^2}$ `[m]`.
pub fn schwarzschild_radius(mass: Qty) -> Qty {
    let _ = mass.in_dim(Dim::KILOGRAM);
    let rs = Qty::scalar(2.0) * G * mass / C.powi(2);
    let _ = rs.in_dim(Dim::METER);
    rs
}

/// Central hydrostatic pressure of a uniform self-gravitating sphere:
/// $P_c = \frac{2\pi}{3} G \rho^2 R^2$ `[Pa]`.
pub fn uniform_sphere_central_pressure(rho: Qty, r: Qty) -> Qty {
    let _ = rho.in_dim(Dim::DENSITY);
    let _ = r.in_dim(Dim::METER);
    let p = Qty::scalar(2.0 * PI / 3.0) * G * rho.powi(2) * r.powi(2);
    let _ = p.in_dim(Dim::PRESSURE);
    p
}
