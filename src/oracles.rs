//! Quantitative limits of transapient prediction & chaos steering (Find 37),
//! closed-Friedmann Tipler Oracle exchange rates (Find 81 & Find 75),
//! and Matrioshka Hypernode stellar-mass fuel husbandry (Find 7).

use crate::bounds::smith_photon_bandwidth;
use crate::diversification::Rng64;
use crate::units::{consts::*, Dim, Qty};
use rayon::prelude::*;
use std::f64::consts::PI;
use std::ops::{Add, Div, Mul, Sub};

/// Chaotic prediction horizon $T_{\text{horiz}} = \frac{1}{\lambda_{\max}} \ln(\delta_{\text{tol}} / \delta_0)$ `[s]` (Find 37).
pub fn chaotic_lyapunov_horizon(
    lambda_max_per_s: f64,
    initial_uncertainty: f64,
    error_tolerance: f64,
) -> Qty {
    assert!(
        lambda_max_per_s > 0.0
            && initial_uncertainty > 0.0
            && error_tolerance > initial_uncertainty
    );
    let t = (error_tolerance / initial_uncertainty).ln() / lambda_max_per_s;
    Qty::new(t, Dim::SECOND)
}

/// Extra prediction time $\Delta T = \frac{\ln \kappa}{d_{\text{eff}} \lambda_{\max}}$ `[s]` bought by
/// multiplying compute/sensor resolution budget by factor `compute_multiplier` ($\kappa \ge 1$)
/// in an effective $d_{\text{eff}}$-dimensional phase-space / spatial discretization.
pub fn extra_horizon_from_compute_multiplier(
    lambda_max_per_s: f64,
    compute_multiplier: f64,
    effective_dim: f64,
) -> Qty {
    assert!(lambda_max_per_s > 0.0 && compute_multiplier >= 1.0 && effective_dim > 0.0);
    let dt = compute_multiplier.ln() / (effective_dim * lambda_max_per_s);
    Qty::new(dt, Dim::SECOND)
}

/// Nair-Evans / Pesin data-rate theorem for the "Chaos Wand" (Find 37):
/// Minimum sensor-to-actuator feedback information rate required to stabilize a trajectory with
/// positive Lyapunov exponents $\{\lambda_i > 0\}$ `[s^-1]`:
/// $\dot{I}_{\text{ctrl}} \ge \frac{1}{\ln 2} \sum_{\lambda_i > 0} \lambda_i$ `[bit s^-1]`,
/// together with the minimum Landauer control-loop dissipation $P_{\text{ctrl}} \ge k_B T_{\text{act}} \sum_{\lambda_i > 0} \lambda_i$ `[W]`.
pub fn chaos_wand_feedback_bounds(
    positive_lyapunov_per_s: &[f64],
    actuator_temp: Qty,
) -> (Qty, Qty) {
    let _ = actuator_temp.in_dim(Dim::KELVIN);
    let ks_entropy_nats_s: f64 = positive_lyapunov_per_s
        .iter()
        .copied()
        .filter(|&l| l > 0.0)
        .sum();
    let rate_inv_s = Qty::new(ks_entropy_nats_s, Dim::int(0, 0, -1, 0, 0, 0));
    let min_bit_rate = rate_inv_s / ln2_per_bit();
    let _ = min_bit_rate.in_dim(Dim::BIT_RATE);
    let min_power = KB * actuator_temp * rate_inv_s;
    let _ = min_power.in_dim(Dim::POWER);
    (min_bit_rate, min_power)
}

/// Resource-bounded diagonal self-prediction barrier (Find 37, item 4):
/// Models any deterministic predictor bounded to `predictor_budget_steps` steps trying to forecast
/// the binary output of an equal-level agent with `agent_budget_steps >= predictor_budget_steps + 2`.
/// The agent simulates `predictor(agent_seed)` for `predictor_budget_steps` steps and outputs `!pred`
/// whenever simulation halts in budget, proving no predictor of budget $\le B$ can accurately predict
/// all agents of budget $B + O(1)$.
pub fn diagonal_self_prediction_refutation<F>(
    predictor: F,
    predictor_budget_steps: usize,
    agent_extra_steps: usize,
) -> (bool, bool)
where
    F: Fn(u64) -> (bool, usize),
{
    let instance_tag = 0xA170_5E1F_u64;
    let (predicted_action, steps_used) = predictor(instance_tag);
    assert!(
        steps_used <= predictor_budget_steps,
        "predictor exceeded its step budget"
    );
    let agent_budget = predictor_budget_steps + agent_extra_steps;
    let agent_actual_action = if steps_used + 1 <= agent_budget {
        !predicted_action
    } else {
        false
    };
    (predicted_action, agent_actual_action)
}

/// Closed $k = +1$ Friedmann baby-universe Tipler Oracle analysis (Find 81 & Find 75).
#[derive(Clone, Debug)]
pub struct TiplerOracleMetrics {
    pub max_antipodal_diameter_m: Qty,
    pub turnaround_scale_a_max_m: Qty,
    pub dust_mass_kg: Qty,
    pub dust_proper_lifetime_s: Qty,
    pub rad_proper_lifetime_s: Qty,
    /// Analytic conformal Margolus-Levitin bound $N_{\text{ops}} = \frac{3\pi^2 c^3}{2 G h} a_{\max}^2$ `[op]`
    /// (identical for pure dust and pure radiation!).
    pub interior_ops_analytic: Qty,
    /// Numerical Simpson quadrature cross-check of $\int \frac{2 E(\eta)}{h} \frac{a(\eta)}{c} d\eta$ `[op]`.
    pub interior_ops_quadrature_rad: Qty,
    /// Bousso / Bekenstein-Hawking one-shot compact packet throat bound $I_{\text{pkt}} = \frac{\pi r_0^2 c^3}{G \hbar \ln 2}$ `[bit]`.
    pub throat_holographic_bits: Qty,
    /// Full-lifetime holographic streaming bound $I_{\text{hol,stream}} = \frac{\pi^2 r_0 a_{\max} c^3}{G \hbar \ln 2}$ `[bit]`.
    pub throat_holographic_stream_bits: Qty,
    /// Active photon readout bits over `dust_proper_lifetime_s` at `throat_power_w` via Smith Eq. (7).
    pub throat_photon_bits: Qty,
    /// Causal-diamond usable interior fraction from a single stationary comoving mouth (`0.77019` dust, `0.14868` rad).
    pub causal_diamond_fraction_dust: f64,
    pub causal_diamond_fraction_rad: f64,
    /// Planck-constant-free geometric exchange rate $\mathcal{X} = \frac{N_{\text{ops}}}{I_{\text{pkt}}} = \frac{3 \ln 2}{4} (a_{\max}/r_0)^2$ `[op bit^-1]`.
    pub ops_per_holographic_bit: Qty,
    /// Streaming holographic exchange rate $\frac{3 \ln 2}{4\pi} (a_{\max}/r_0)$ `[op bit^-1]`.
    pub ops_per_holographic_stream_bit: Qty,
    pub ops_per_photon_bit: Qty,
}

pub fn analyze_tipler_oracle(
    max_diameter: Qty,
    throat_radius: Qty,
    throat_power: Qty,
) -> TiplerOracleMetrics {
    let _ = max_diameter.in_dim(Dim::METER);
    let _ = throat_radius.in_dim(Dim::METER);
    let _ = throat_power.in_dim(Dim::POWER);

    let a_max = max_diameter / Qty::scalar(PI);
    let dust_mass_kg = Qty::scalar(0.75 * PI) * C.powi(2) * a_max / G;
    let _ = dust_mass_kg.in_dim(Dim::KILOGRAM);

    let dust_proper_lifetime_s = Qty::scalar(PI) * a_max / C;
    let rad_proper_lifetime_s = Qty::scalar(2.0) * a_max / C;
    let _ = dust_proper_lifetime_s.in_dim(Dim::SECOND);

    let one_op = Qty::new(1.0, Dim::OP);
    let interior_ops_analytic =
        Qty::scalar(1.5 * PI.powi(2)) * C.powi(3) * a_max.powi(2) * one_op / (G * H);
    let _ = interior_ops_analytic.in_dim(Dim::OP);

    // Numerical quadrature over conformal time eta in [eps, pi - eps] for radiation-dominated S^3:
    // a(eta) = a_max * sin(eta), E_rad(a) = (3 * pi * c^4 / (4 * G)) * (a_max^2 / a), dt = (a / c) d_eta!
    let n_steps = 2000usize;
    let eps = 1e-7_f64;
    let h_step = (PI - 2.0 * eps) / (n_steps as f64);
    let a_m = a_max.val;
    let integrand = |eta: f64| -> f64 {
        let a_eta = a_m * eta.sin();
        let e_rad_j = (0.75 * PI * C.val.powi(4) / G.val) * (a_m * a_m / a_eta);
        let dt_d_eta = a_eta / C.val;
        (2.0 * e_rad_j / H.val) * dt_d_eta
    };
    let mut simpson_sum = integrand(eps) + integrand(PI - eps);
    for i in 1..n_steps {
        let eta = eps + (i as f64) * h_step;
        let coeff = if i % 2 == 1 { 4.0 } else { 2.0 };
        simpson_sum += coeff * integrand(eta);
    }
    let interior_ops_quadrature_rad = Qty::new(simpson_sum * h_step / 3.0, Dim::OP);

    let throat_holographic_bits =
        Qty::scalar(PI) * throat_radius.powi(2) * C.powi(3) / (G * HBAR * ln2_per_bit());
    let _ = throat_holographic_bits.in_dim(Dim::BIT);

    let throat_holographic_stream_bits =
        Qty::scalar(PI.powi(2)) * throat_radius * a_max * C.powi(3) / (G * HBAR * ln2_per_bit());
    let _ = throat_holographic_stream_bits.in_dim(Dim::BIT);

    let throat_area = Qty::scalar(4.0 * PI) * throat_radius.powi(2);
    let photon_rate = smith_photon_bandwidth(throat_area, throat_power);
    let throat_photon_bits = photon_rate * dust_proper_lifetime_s;
    let _ = throat_photon_bits.in_dim(Dim::BIT);

    let causal_diamond_fraction_dust = 0.5 + 8.0 / (3.0 * PI.powi(2));
    let causal_diamond_fraction_rad = 0.25 - 1.0 / PI.powi(2);

    let ops_per_holographic_bit = interior_ops_analytic / throat_holographic_bits;
    let ops_per_holographic_stream_bit = interior_ops_analytic / throat_holographic_stream_bits;
    let ops_per_photon_bit = interior_ops_analytic / throat_photon_bits;
    let _ = ops_per_holographic_bit.in_dim(Dim::int(0, 0, 0, 0, -1, 1));
    let _ = ops_per_holographic_stream_bit.in_dim(Dim::int(0, 0, 0, 0, -1, 1));

    TiplerOracleMetrics {
        max_antipodal_diameter_m: max_diameter,
        turnaround_scale_a_max_m: a_max,
        dust_mass_kg,
        dust_proper_lifetime_s,
        rad_proper_lifetime_s,
        interior_ops_analytic,
        interior_ops_quadrature_rad,
        throat_holographic_bits,
        throat_holographic_stream_bits,
        throat_photon_bits,
        causal_diamond_fraction_dust,
        causal_diamond_fraction_rad,
        ops_per_holographic_bit,
        ops_per_holographic_stream_bit,
        ops_per_photon_bit,
    }
}

/// Matrioshka Hypernode $10^{13}$-year stellar fuel swarm stability audit (Find 7).
#[derive(Clone, Debug)]
pub struct FuelSwarmDesign {
    pub body_mass_kg: f64,
    pub num_bodies: usize,
    pub rings_needed: usize,
    pub r_min_m: f64,
    pub r_max_m: f64,
    pub log10_radial_span: f64,
    pub below_zero_metallicity_fusion_limit: bool,
    pub jeans_escape_parameter: f64,
    pub passively_fits_within_one_light_year: bool,
}

/// Evaluates a balanced $2^{\text{levels}}$ Mardling-Aarseth hierarchical binary tree of purified
/// zero-metallicity brown dwarfs (`m_b = total_fuel_kg / 2^levels`), returning
/// `(below_fusion_limit, outer_semi_major_axis_m, gw_inspiral_lifetime_yr, jeans_lambda)`.
pub fn evaluate_hierarchical_binary_fuel_tree(
    total_fuel_kg: f64,
    levels: u32,
    inner_pair_sep_m: f64,
    level_scale_ratio: f64,
    temp_k: f64,
) -> (bool, f64, f64, f64) {
    assert!(levels > 0 && levels < usize::BITS && total_fuel_kg > 0.0 && temp_k > 0.0);
    let n_bodies = 1usize << levels;
    let m_b = total_fuel_kg / (n_bodies as f64);
    let below_fusion = m_b < 0.085 * M_SUN.val;
    let r_b = 7.0e7_f64; // degenerate brown-dwarf radius [m]
    assert!(
        inner_pair_sep_m > 3.0 * r_b && level_scale_ratio >= 5.0,
        "design requires separation above three body radii and a tier ratio of at least five"
    );
    let outer_a_m = inner_pair_sep_m * level_scale_ratio.powi((levels - 1) as i32);
    // Peters (1964) circular equal-mass binary GW inspiral time: tau_GW = 5 * c^5 * a^4 / (512 * G^3 * m^3)
    let tau_gw_s =
        (5.0 * C.val.powi(5) * inner_pair_sep_m.powi(4)) / (512.0 * G.val.powi(3) * m_b.powi(3));
    let tau_gw_yr = tau_gw_s / (365.25 * 86_400.0);
    let m_h2 = 2.016 * ATOMIC_MASS_UNIT.val;
    let jeans_lambda = (G.val * m_b * m_h2) / (r_b * KB.val * temp_k);
    (below_fusion, outer_a_m, tau_gw_yr, jeans_lambda)
}

/// Evaluates coplanar non-intersecting mutual-Hill-separated rings (`spacing >= hill_k * r_H`)
/// storing `total_fuel_kg` around `core_mass_kg`.
/// Demonstrates why small solid-$\text{H}_2$ comets ($m_b \le 10^{25}$ kg) require an unphysical
/// radial ratio in this discrete packing prescription. For the continuum cap
/// and an explicit inner edge see `balanced_fuel_constraints`.
pub fn evaluate_hypernode_fuel_swarm(
    total_fuel_kg: f64,
    core_mass_kg: f64,
    body_mass_kg: f64,
    r_min_m: f64,
    hill_k: f64,
    temp_k: f64,
) -> FuelSwarmDesign {
    // Zero-metallicity hydrogen-burning minimum mass ~ 0.085 M_sun = 1.69e29 kg
    let m_hbmm_z0 = 0.085 * M_SUN.val;
    let below_zero_metallicity_fusion_limit = body_mass_kg < m_hbmm_z0;
    let num_bodies = (total_fuel_kg / body_mass_kg).ceil() as usize;

    // Estimate radius: low-mass solid H2 (~88 kg/m^3) transitioning to degenerate brown-dwarf radius (~7e7 m)
    let r_solid = (3.0 * body_mass_kg / (4.0 * PI * 88.0)).cbrt();
    let r_body = if body_mass_kg > 1.0e26 {
        r_solid.min(7.2e7)
    } else {
        r_solid
    };
    let m_h2 = 2.016 * ATOMIC_MASS_UNIT.val;
    let jeans_escape_parameter = (G.val * body_mass_kg * m_h2) / (r_body * KB.val * temp_k);

    let mut m_enc = core_mass_kg;
    let mut log_r_ratio = 0.0_f64;
    let mut remaining = num_bodies;
    let mut rings_needed = 0usize;

    while remaining > 0 && rings_needed < 5_000_000 {
        // Mutual/single Hill ratio x = (body_mass / (3 * m_enc))^(1/3)
        // Note: N >= 7 equal-mass co-orbital bodies in a single ring suffer long-term secular
        // instability over 10^13 yr unless tiny mass or active stationkeeping, so cap passive
        // co-orbital count at min(6, floor(2*pi / (hill_k * x))) (1 for massive brown dwarfs)!
        let x = (body_mass_kg / (3.0 * (m_enc + body_mass_kg))).cbrt();
        let azim_cap = ((2.0 * PI) / (hill_k * x)).floor() as usize;
        let n_in_ring = remaining.min(azim_cap.clamp(1, 6));
        remaining -= n_in_ring;
        rings_needed += 1;

        let m_next_enc = m_enc + (n_in_ring as f64) * body_mass_kg;
        let x_mut = ((2.0 * body_mass_kg) / (3.0 * m_next_enc)).cbrt();
        let half_kx = (0.5 * hill_k * x_mut).min(0.85);
        let step_ratio = (1.0 + half_kx) / (1.0 - half_kx);
        log_r_ratio += step_ratio.ln();
        m_enc = m_next_enc;
    }
    if remaining > 0 {
        log_r_ratio += (remaining as f64) * 0.05;
    }

    let log10_radial_span = log_r_ratio / 10.0_f64.ln();
    let r_max_m = if log_r_ratio < 650.0 {
        r_min_m * log_r_ratio.exp()
    } else {
        f64::INFINITY
    };
    let passively_fits_within_one_light_year = r_max_m <= LIGHT_YEAR.val;

    FuelSwarmDesign {
        body_mass_kg,
        num_bodies,
        rings_needed,
        r_min_m,
        r_max_m,
        log10_radial_span,
        below_zero_metallicity_fusion_limit,
        jeans_escape_parameter,
        passively_fits_within_one_light_year,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tipler_oracle_dust_and_radiation_integrals_coincide_and_cancel_planck_length() {
        let d_max = Qty::scalar(30.0) * LIGHT_YEAR;
        let r0 = Qty::new(1.0e-9, Dim::METER);
        let p_throat = Qty::new(1.0e6, Dim::POWER);
        let m = analyze_tipler_oracle(d_max, r0, p_throat);

        let a = m.interior_ops_analytic.in_dim(Dim::OP);
        let q = m.interior_ops_quadrature_rad.in_dim(Dim::OP);
        assert!((a - q).abs() / a < 1e-6, "analytic={a:e} vs quad={q:e}");
        assert!((a - 7.3618e103).abs() / 7.3618e103 < 1e-3);

        // Verify Planck-free geometric formula: (3 * ln 2 / 4) * (a_max / r0)^2
        let geom_ratio =
            0.75 * std::f64::consts::LN_2 * (m.turnaround_scale_a_max_m.val / r0.val).powi(2);
        let calc_ratio = m.ops_per_holographic_bit.val;
        assert!((geom_ratio - calc_ratio).abs() / geom_ratio < 1e-9);
    }

    #[test]
    fn chaos_bounds_self_prediction_and_hypernode_swarm_behave_as_proved() {
        // 1e20x compute (S0 -> S3) on 3D weather with lambda = 1/day adds only ~15.35 days!
        let lambda_day = 1.0 / 86_400.0;
        let extra_s =
            extra_horizon_from_compute_multiplier(lambda_day, 1.0e20, 3.0).in_dim(Dim::SECOND);
        let extra_days = extra_s / 86_400.0;
        assert!((extra_days - 15.35).abs() < 0.1, "got {extra_days}");

        let (bits_s, _) =
            chaos_wand_feedback_bounds(&[1.0, 0.5, -2.0], Qty::new(300.0, Dim::KELVIN));
        assert!((bits_s.in_dim(Dim::BIT_RATE) - 1.5 / std::f64::consts::LN_2).abs() < 1e-12);

        let (pred, actual) = diagonal_self_prediction_refutation(|tag| (tag & 1 == 1, 100), 100, 2);
        assert_ne!(pred, actual);

        // Static geometry and circular inspiral only. Encounter survival is measured separately.
        let comets = evaluate_hypernode_fuel_swarm(1.9e30, 2.76e28, 1.0e22, 1.0e11, 8.0, 10.0);
        assert!(!comets.passively_fits_within_one_light_year);

        let (below_fus, outer_a_m, tau_gw_yr, jeans_l) =
            evaluate_hierarchical_binary_fuel_tree(1.9e30, 4, 3.0e9, 8.0, 50.0);
        assert!(below_fus);
        assert!(outer_a_m < 12.0 * AU.val);
        assert!(tau_gw_yr > 1.0e14, "tau_gw_yr={tau_gw_yr:e}");
        assert!(jeans_l > 1.0e5);
    }
}

const YEAR_S: f64 = 365.25 * 86400.0;
const PC_M: f64 = 3.085_677_581_491_367e16;
const FUEL_KG: f64 = 1.90e30;

#[derive(Debug, Clone, Copy, Default)]
struct V(f64, f64, f64);

impl Add for V {
    type Output = V;
    fn add(self, b: V) -> V {
        V(self.0 + b.0, self.1 + b.1, self.2 + b.2)
    }
}
impl Sub for V {
    type Output = V;
    fn sub(self, b: V) -> V {
        V(self.0 - b.0, self.1 - b.1, self.2 - b.2)
    }
}
impl Mul<f64> for V {
    type Output = V;
    fn mul(self, b: f64) -> V {
        V(self.0 * b, self.1 * b, self.2 * b)
    }
}
impl Div<f64> for V {
    type Output = V;
    fn div(self, b: f64) -> V {
        self * (1.0 / b)
    }
}
impl V {
    fn dot(self, b: V) -> f64 {
        self.0 * b.0 + self.1 * b.1 + self.2 * b.2
    }
    fn cross(self, b: V) -> V {
        V(
            self.1 * b.2 - self.2 * b.1,
            self.2 * b.0 - self.0 * b.2,
            self.0 * b.1 - self.1 * b.0,
        )
    }
    fn norm(self) -> f64 {
        self.dot(self).sqrt()
    }
    fn unit(self) -> V {
        self / self.norm()
    }
}

#[derive(Clone, Copy, Default)]
struct Phase {
    q: V,
    p: V,
}

/// Reduced ADM Hamiltonian of an isolated binary, with canonical momentum per
/// reduced mass. G, a leaf mass and the initial inner separation are units.
/// Returns H_1, dq/dt and dp/dt before the common factor 1/c^2.
fn binary_pn(z: Phase, mu: f64) -> (f64, Phase) {
    let nu = 0.25; // equal masses
    let r = z.q.norm();
    let n = z.q / r;
    let u = mu / r;
    let p2 = z.p.dot(z.p);
    let pr = n.dot(z.p);
    let a = (3.0 * nu - 1.0) / 8.0;
    let b = (3.0 + nu) * p2 + nu * pr * pr;
    let h = a * p2 * p2 - 0.5 * u * b + 0.5 * u * u;
    let dq = z.p * (4.0 * a * p2 - u * (3.0 + nu)) - n * (u * nu * pr);
    let dp = n * ((u * u - 0.5 * u * b) / r) + (z.p - n * pr) * (u * nu * pr / r);
    (h, Phase { q: dq, p: dp })
}

// Implicit midpoint is canonical for this nonseparable Hamiltonian. Two fixed
// point refinements after the initial predictor reach roundoff for the physical
// weak fields. Check the residual explicitly when iterating at larger coupling.
fn pn_step(z: &mut Phase, mu: f64, h: f64) {
    let initial = *z;
    let mut mid = initial;
    for _ in 0..12 {
        let (_, f) = binary_pn(mid, mu);
        let next = Phase {
            q: initial.q + f.q * (0.5 * h),
            p: initial.p + f.p * (0.5 * h),
        };
        let error = (next.q - mid.q).dot(next.q - mid.q) + (next.p - mid.p).dot(next.p - mid.p);
        mid = next;
        if error < 1e-31 {
            z.q = mid.q + (mid.q - initial.q);
            z.p = mid.p + (mid.p - initial.p);
            return;
        }
    }
    panic!("binary 1PN midpoint failed to converge");
}

// Hyperbolic Gauss f and g, with a bracketed signed anomaly. A formal split
// substage can be hyperbolic even when the synchronized orbit is bound.
fn hyperbolic_drift(z: &mut Phase, mu: f64, dt: f64, a: f64) -> bool {
    let r = z.q.norm();
    let omega = (mu / a.powi(3)).sqrt();
    let dm = omega * dt;
    let es = z.q.dot(z.p) / (mu * a).sqrt();
    let ec = 1.0 + r / a;
    let mean = |x: f64| ec * x.sinh() - x + es * (2.0 * (x / 2.0).sinh().powi(2));
    let mut lo = -1.0;
    let mut hi = 1.0;
    while mean(lo) > dm && lo > -512.0 {
        lo *= 2.0;
    }
    while mean(hi) < dm && hi < 512.0 {
        hi *= 2.0;
    }
    let mut h = 0.0_f64;
    for _ in 0..80 {
        let sh = h.sinh();
        let ch = h.cosh();
        let w = 2.0 * (h / 2.0).sinh().powi(2);
        let rend = a * (ec * ch - 1.0 + es * sh);
        let corr = (ec * sh - h + es * w - dm) / (rend / a);
        if corr.abs() < 2e-14 {
            let f = 1.0 - a / r * w;
            let g = (sh * r / a + es * w) / omega;
            let fd = -omega * a * a * sh / (r * rend);
            let gd = 1.0 - a / rend * w;
            *z = Phase {
                q: z.q * f + z.p * g,
                p: z.q * fd + z.p * gd,
            };
            return true;
        }
        if corr > 0.0 {
            hi = h;
        } else {
            lo = h;
        }
        let next = h - corr;
        h = if next > lo && next < hi {
            next
        } else {
            (lo + hi) * 0.5
        };
    }
    false
}

// Exact elliptic Kepler drift in relative coordinates using Gauss f and g.
// Solve for the change in eccentric anomaly; valid for signed Yoshida stages.
fn kepler(z: &mut Phase, mu: f64, dt: f64) -> bool {
    let r = z.q.norm();
    let a = 1.0 / (2.0 / r - z.p.dot(z.p) / mu);
    if a < 0.0 {
        return hyperbolic_drift(z, mu, dt, -a);
    }
    if !a.is_finite() {
        return false;
    }
    let omega = (mu / (a * a * a)).sqrt();
    let dm = omega * dt;
    let ec = 1.0 - r / a;
    let es = z.q.dot(z.p) / (mu * a).sqrt();
    let mut de = dm;
    let (mut lo, mut hi) = (dm - 4.0, dm + 4.0);
    let mut iteration = 0;
    let (s, one_minus_c) = loop {
        iteration += 1;
        if iteration > 56 {
            return false;
        }
        let (s, c) = de.sin_cos();
        let w = 1.0 - c;
        let corr = (de - ec * s + es * w - dm) / (1.0 - ec * c + es * s);
        if corr.abs() < 2e-14 {
            break (s, w);
        }
        if corr > 0.0 {
            hi = de;
        } else {
            lo = de;
        }
        let next = de - corr;
        de = if next > lo && next < hi {
            next
        } else {
            0.5 * (lo + hi)
        };
    };
    let r_end = a * (1.0 - ec * (1.0 - one_minus_c) + es * s);
    let f = 1.0 - a / r * one_minus_c;
    let g = (s * r / a + es * one_minus_c) / omega;
    let fd = -omega * a * a * s / (r * r_end);
    let gd = 1.0 - a / r_end * one_minus_c;
    *z = Phase {
        q: z.q * f + z.p * g,
        p: z.q * fd + z.p * gd,
    };
    true
}

// Full many-body ADM 1PN Hamiltonian, in the same G=m_leaf=1 units as
// the Newtonian map. The potential-squared term contains the three-body EIH
// coupling. Canonical equations supply both the momentum and position kicks.
fn adm_field(z: &[Phase; 16]) -> (f64, [Phase; 16]) {
    let mut f = [Phase::default(); 16];
    let mut potential = [0.0; 16];
    let mut h = 0.0;
    let mut pairs = [[0.0; 16]; 16];
    for i in 0..16 {
        let p2 = z[i].p.dot(z[i].p);
        h -= p2 * p2 / 8.0;
        f[i].q = z[i].p * (-0.5 * p2);
        for j in i + 1..16 {
            let inv = 1.0 / (z[i].q - z[j].q).norm();
            pairs[i][j] = inv;
            potential[i] += inv;
            potential[j] += inv;
        }
    }
    for i in 0..16 {
        h += 0.5 * potential[i] * potential[i];
        for j in i + 1..16 {
            let inv = pairs[i][j];
            let n = (z[i].q - z[j].q) * inv;
            let (p, q) = (z[i].p, z[j].p);
            let (pn, qn) = (p.dot(n), q.dot(n));
            let b = -3.0 * (p.dot(p) + q.dot(q)) + 7.0 * p.dot(q) + pn * qn;
            h += 0.5 * inv * b;
            f[i].q = f[i].q + (q * 7.0 - p * 6.0 + n * qn) * (0.5 * inv);
            f[j].q = f[j].q + (p * 7.0 - q * 6.0 + n * pn) * (0.5 * inv);
            let force = (n * (potential[i] + potential[j] + 0.5 * b + pn * qn)
                - (p * qn + q * pn) * 0.5)
                * (inv * inv);
            f[i].p = f[i].p + force;
            f[j].p = f[j].p - force;
        }
    }
    (h, f)
}

struct Mobile {
    // Eight center-of-mass and eight canonical relative-coordinate pairs.
    cm: [Phase; 8],
    inner: [Phase; 8],
    inv_c2: f64,
}

impl Mobile {
    fn new(ratio: f64, inc_deg: f64, gr: bool) -> Self {
        Self::oriented(ratio, inc_deg, gr, false)
    }
    fn oriented(ratio: f64, inc_deg: f64, gr: bool, folded: bool) -> Self {
        let mut leaves = [Phase::default(); 16];
        for tier in (0..4).rev() {
            let size = 2usize << tier;
            let a = ratio.powi(tier);
            let tilt = if folded { tier % 2 } else { tier };
            let inc = (tilt as f64 * inc_deg).to_radians();
            for (j, block) in leaves.chunks_mut(size).enumerate() {
                let phase = 1.23 * j as f64 + 0.71 * tier as f64;
                let (s, c) = phase.sin_cos();
                let q = V(c, s * inc.cos(), s * inc.sin()) * a;
                let p = V(-s, c * inc.cos(), c * inc.sin()) * (size as f64 / a).sqrt();
                for (i, leaf) in block.iter_mut().enumerate() {
                    let sign = if i < size / 2 { -0.5 } else { 0.5 };
                    leaf.q = leaf.q + q * sign;
                    leaf.p = leaf.p + p * sign;
                }
            }
        }
        let cm = std::array::from_fn(|i| Phase {
            q: (leaves[2 * i + 1].q + leaves[2 * i].q) * 0.5,
            p: (leaves[2 * i + 1].p + leaves[2 * i].p) * 0.5,
        });
        let inner = std::array::from_fn(|i| Phase {
            q: leaves[2 * i + 1].q - leaves[2 * i].q,
            p: leaves[2 * i + 1].p - leaves[2 * i].p,
        });
        Self {
            cm,
            inner,
            inv_c2: if gr {
                G.val * (FUEL_KG / 16.0) / (3.0e9 * C.val.powi(2))
            } else {
                0.0
            },
        }
    }
    fn canonical_leaves(&self) -> [Phase; 16] {
        std::array::from_fn(|i| {
            let sign = if i % 2 == 0 { -0.5 } else { 0.5 };
            Phase {
                q: self.cm[i / 2].q + self.inner[i / 2].q * sign,
                p: self.cm[i / 2].p + self.inner[i / 2].p * sign,
            }
        })
    }
    // Apply a leaf-space increment through the linear Jacobi transformation.
    // Adding increments avoids cancellation in the tight relative coordinates.
    fn adm_step(&mut self, h: f64) -> bool {
        let initial = self.canonical_leaves();
        let mut mid = initial;
        for _ in 0..12 {
            let (_, f) = adm_field(&mid);
            let mut converged = true;
            for i in 0..16 {
                let q = initial[i].q + f[i].q * (0.5 * h);
                let p = initial[i].p + f[i].p * (0.5 * h);
                converged &= (q - mid[i].q).norm() <= 4.0 * f64::EPSILON * (1.0 + q.norm())
                    && (p - mid[i].p).norm() <= 4.0 * f64::EPSILON * (1.0 + p.norm());
                mid[i] = Phase { q, p };
            }
            if converged {
                for i in 0..8 {
                    let (l, r) = (f[2 * i], f[2 * i + 1]);
                    self.cm[i].q = self.cm[i].q + (l.q + r.q) * (0.5 * h);
                    self.cm[i].p = self.cm[i].p + (l.p + r.p) * (0.5 * h);
                    self.inner[i].q = self.inner[i].q + (r.q - l.q) * h;
                    self.inner[i].p = self.inner[i].p + (r.p - l.p) * h;
                }
                return true;
            }
        }
        false
    }
    fn positions(&self) -> [V; 16] {
        std::array::from_fn(|i| {
            self.cm[i / 2].q + self.inner[i / 2].q * (if i % 2 == 0 { -0.5 } else { 0.5 })
        })
    }
    fn tidal_kick(&mut self, h: f64) {
        let q = self.positions();
        let mut force = [V::default(); 16];
        for i in 0..16 {
            for j in ((i / 2 + 1) * 2)..16 {
                let d = q[j] - q[i];
                let inv = 1.0 / d.dot(d).sqrt();
                let f = d * (inv * inv * inv);
                force[i] = force[i] + f;
                force[j] = force[j] - f;
            }
        }
        for j in 0..8 {
            self.cm[j].p = self.cm[j].p + (force[2 * j] + force[2 * j + 1]) * (0.5 * h);
            self.inner[j].p = self.inner[j].p + (force[2 * j + 1] - force[2 * j]) * h;
        }
    }
    fn drift(&mut self, h: f64) -> bool {
        for (cm, z) in self.cm.iter_mut().zip(&mut self.inner) {
            cm.q = cm.q + cm.p * h;
            if self.inv_c2 > 0.0 {
                pn_step(z, 2.0, h * self.inv_c2 * 0.5);
            }
            if !kepler(z, 2.0, h) {
                return false;
            }
            if self.inv_c2 > 0.0 {
                pn_step(z, 2.0, h * self.inv_c2 * 0.5);
            }
        }
        true
    }
    fn snapshot(&self) -> Option<FuelTree> {
        let mut q = self.positions();
        let mut v: [V; 16] = std::array::from_fn(|i| {
            let z = self.inner[i / 2];
            self.cm[i / 2].p
                + (z.p + binary_pn(z, 2.0).1.q * self.inv_c2)
                    * (if i % 2 == 0 { -0.5 } else { 0.5 })
        });
        let speed = (G.val * FUEL_KG / (16.0 * 3e9)).sqrt();
        let mut tree = FuelTree::new(8.0);
        for tier in 0..4 {
            let count = 8 >> tier;
            for i in 0..count {
                let node = count - 1 + i;
                tree.nodes[node] = Orbit::from_state(
                    (q[2 * i + 1] - q[2 * i]) * 3e9,
                    (v[2 * i + 1] - v[2 * i]) * speed,
                    G.val * node_mass(node),
                )?;
                q[i] = (q[2 * i] + q[2 * i + 1]) * 0.5;
                v[i] = (v[2 * i] + v[2 * i + 1]) * 0.5;
            }
        }
        Some(tree)
    }
    fn orbit_crossing(&self) -> bool {
        // Stop at the first sampled osculating radial overlap. Beyond it the
        // fixed-step secular experiment cannot resolve arbitrary close scatterings.
        if self.inner.iter().any(|z| z.p.dot(z.p) >= 4.0 / z.q.norm()) {
            return true;
        }
        let mut nodes = self.cm;
        let mut radii = self.inner.map(|z| {
            let e = (z.p.cross(z.q.cross(z.p)) * 0.5 - z.q.unit()).norm();
            let a = 1.0 / (2.0 / z.q.norm() - z.p.dot(z.p) / 2.0);
            0.5 * a * (1.0 + e)
        });
        for tier in 1..4 {
            let count = 8 >> tier;
            let mu = (2 << tier) as f64;
            for i in 0..count {
                let (l, r) = (nodes[2 * i], nodes[2 * i + 1]);
                let q = r.q - l.q;
                let p = r.p - l.p;
                let e = (p.cross(q.cross(p)) / mu - q.unit()).norm();
                let a = 1.0 / (2.0 / q.norm() - p.dot(p) / mu);
                if e >= 1.0 || a * (1.0 - e) <= radii[2 * i] + radii[2 * i + 1] {
                    return true;
                }
                radii[i] = 0.5 * a * (1.0 + e) + radii[2 * i].max(radii[2 * i + 1]);
                nodes[i] = Phase {
                    q: (l.q + r.q) * 0.5,
                    p: (l.p + r.p) * 0.5,
                };
            }
        }
        false
    }
    fn energy(&self) -> f64 {
        let mut e = 0.0;
        let q = self.positions();
        for i in 0..16 {
            for j in (i + 1)..16 {
                e -= 1.0 / (q[j] - q[i]).norm();
            }
        }
        for (cm, z) in self.cm.iter().zip(&self.inner) {
            e += cm.p.dot(cm.p) + 0.25 * z.p.dot(z.p) + 0.5 * self.inv_c2 * binary_pn(*z, 2.0).0;
        }
        e
    }
}

#[derive(Debug, Clone)]
pub struct MobileSample {
    pub outer_orbits: f64,
    pub inner_e: [f64; 8],
    pub relative_energy_error: f64,
}

#[derive(Debug)]
pub struct MobileHistory {
    pub samples: Vec<MobileSample>,
    snapshot: Option<FuelTree>,
    tier_ratio: f64,
    pub max_sampled_energy_error: f64,
    pub max_sampled_inner_e: f64,
    pub contact: bool,
    /// Osculating sibling envelopes overlap; the hierarchy assumption needs review.
    pub orbit_crossing: bool,
    /// A substage solver failed. Last sample is the last
    /// synchronized observation; this is a numerical stop.
    pub unresolved_step: Option<usize>,
}

/// Direct 112 cross-pair Newtonian kicks, eight Kepler pairs with optional
/// unaveraged, two-body 1PN Hamiltonians. Omits relativistic cross-tier terms.
/// An osculating pericentre below two radii terminates a trajectory. One sample per 1/8
/// outer period; peaks are also checked at the shorter diagnostic cadence.
pub fn evolve_fuel_mobile(
    ratio: f64,
    inc_deg: f64,
    gr: bool,
    outer_periods: usize,
    steps_per_inner: usize,
) -> MobileHistory {
    evolve_oriented_mobile(ratio, inc_deg, gr, outer_periods, steps_per_inner, false)
}

/// Alternating the signs of successive tilts keeps adjacent inclinations
/// identical while changing the orientation of nonadjacent planes.
pub fn evolve_oriented_mobile(
    ratio: f64,
    inc_deg: f64,
    gr: bool,
    outer_periods: usize,
    steps_per_inner: usize,
    folded: bool,
) -> MobileHistory {
    assert!(ratio >= 4.7 && inc_deg.is_finite() && steps_per_inner >= 8 && outer_periods > 0);
    let mut state = Mobile::oriented(ratio, inc_deg, gr, folded);
    let period_ratio = (ratio.powi(9) / 8.0).sqrt();
    let per_outer = (period_ratio * steps_per_inner as f64).ceil() as usize;
    let h = 2.0 * PI / 2.0_f64.sqrt() * period_ratio / per_outer as f64;
    let w = 1.0 / (2.0 - 2.0_f64.cbrt());
    let middle = 1.0 - 2.0 * w;
    let initial_e = state.energy();
    let mut history = MobileHistory {
        snapshot: None,
        tier_ratio: ratio,
        samples: Vec::new(),
        max_sampled_energy_error: 0.0,
        max_sampled_inner_e: 0.0,
        contact: false,
        orbit_crossing: false,
        unresolved_step: None,
    };
    let n = per_outer.checked_mul(outer_periods).unwrap();
    let stride = (per_outer / 8).max(1);
    // Merge adjacent Newtonian potential kicks; undo the pending half kick
    // for observations so momenta and positions refer to the same epoch.
    state.tidal_kick(0.5 * w * h);
    for step in 0..=n {
        let save = step % stride == 0 || step == n;
        if save || step % steps_per_inner == 0 {
            state.tidal_kick(-0.5 * w * h);
            let inner_e = state.inner.map(|z| {
                let vel = z.p + binary_pn(z, 2.0).1.q * state.inv_c2;
                (vel.cross(z.q.cross(vel)) * 0.5 - z.q.unit()).norm()
            });
            let rel = (state.energy() / initial_e - 1.0).abs();
            history.max_sampled_energy_error = history.max_sampled_energy_error.max(rel);
            history.max_sampled_inner_e = history
                .max_sampled_inner_e
                .max(inner_e.into_iter().fold(0.0, f64::max));
            history.contact = state.inner.iter().any(|z| {
                let e = (z.p.cross(z.q.cross(z.p)) * 0.5 - z.q.unit()).norm();
                z.q.cross(z.p).dot(z.q.cross(z.p)) / (2.0 * (1.0 + e)) < 1.4e8 / 3.0e9
            });
            history.orbit_crossing = state.orbit_crossing();
            if save || history.contact || history.orbit_crossing {
                history.samples.push(MobileSample {
                    outer_orbits: step as f64 / per_outer as f64,
                    inner_e,
                    relative_energy_error: rel,
                });
            }
            if history.contact || history.orbit_crossing {
                break;
            }
            if step == n {
                history.snapshot = state.snapshot();
                break;
            }
            state.tidal_kick(0.5 * w * h);
        }
        if !state.drift(w * h) {
            history.unresolved_step = Some(step);
            break;
        }
        state.tidal_kick(0.5 * (w + middle) * h);
        if !state.drift(middle * h) {
            history.unresolved_step = Some(step);
            break;
        }
        state.tidal_kick(0.5 * (w + middle) * h);
        if !state.drift(w * h) {
            history.unresolved_step = Some(step);
            break;
        }
        state.tidal_kick(w * h);
    }
    history
}

/// Fully coupled ADM 1PN option. The Newtonian subflow takes `substeps`
/// second-order steps per symmetric half-step. The outer composition is fourth order. The full Hamiltonian gradient
/// includes the momentum-dependent pair terms and the three-body potential.
pub fn evolve_eih_mobile(
    ratio: f64,
    inc_deg: f64,
    outer_periods: usize,
    steps_per_inner: usize,
    substeps: usize,
) -> MobileHistory {
    assert!(
        ratio >= 4.7
            && inc_deg.is_finite()
            && outer_periods > 0
            && steps_per_inner >= 4
            && substeps > 0
    );
    let mut state = Mobile::new(ratio, inc_deg, false);
    let inv_c2 = G.val * (FUEL_KG / 16.0) / (3e9 * C.val.powi(2));
    let period_ratio = (ratio.powi(9) / 8.0).sqrt();
    let per_outer = (steps_per_inner as f64 * period_ratio).ceil() as usize;
    let h = 2.0 * PI / 2.0_f64.sqrt() * period_ratio / per_outer as f64;
    let w = 1.0 / (2.0 - 2.0_f64.cbrt());
    let energy = |s: &Mobile| s.energy() + inv_c2 * adm_field(&s.canonical_leaves()).0;
    let initial = energy(&state);
    let mut history = MobileHistory {
        samples: vec![],
        snapshot: None,
        tier_ratio: ratio,
        max_sampled_energy_error: 0.0,
        max_sampled_inner_e: 0.0,
        contact: false,
        orbit_crossing: false,
        unresolved_step: None,
    };
    let stop = outer_periods.checked_mul(per_outer).unwrap();
    for step in 0..=stop {
        if step % steps_per_inner == 0 || step == stop {
            let rel = (energy(&state) / initial - 1.0).abs();
            let (_, gradient) = adm_field(&state.canonical_leaves());
            let mut crossing = false;
            let inner_e = std::array::from_fn(|i| {
                let z = state.inner[i];
                let v = z.p + (gradient[2 * i + 1].q - gradient[2 * i].q) * inv_c2;
                let j = z.q.cross(v);
                let e = (v.cross(j) / 2.0 - z.q.unit()).norm();
                crossing |= j.dot(j) / (2.0 * (1.0 + e)) < 1.4e8 / 3e9;
                e
            });
            history.max_sampled_inner_e = history
                .max_sampled_inner_e
                .max(inner_e.into_iter().fold(0.0, f64::max));
            history.max_sampled_energy_error = history.max_sampled_energy_error.max(rel);
            history.contact = crossing;
            history.orbit_crossing = state.orbit_crossing();
            if step % (steps_per_inner * (per_outer / steps_per_inner / 8).max(1)) == 0
                || crossing
                || history.orbit_crossing
                || step == stop
            {
                history.samples.push(MobileSample {
                    outer_orbits: step as f64 / per_outer as f64,
                    inner_e,
                    relative_energy_error: rel,
                });
            }
            if history.contact || history.orbit_crossing {
                break;
            }
            if step == stop {
                // Convert canonical p_i to instantaneous physical velocities
                // before handing off to the Newtonian osculating element map.
                for i in 0..8 {
                    state.cm[i].p = state.cm[i].p
                        + (gradient[2 * i].q + gradient[2 * i + 1].q) * (0.5 * inv_c2);
                    state.inner[i].p =
                        state.inner[i].p + (gradient[2 * i + 1].q - gradient[2 * i].q) * inv_c2;
                }
                history.snapshot = state.snapshot();
                break;
            }
        }
        // Symmetric second-order bridge: external half kick, exact inner
        // Kepler flow on each side of a full ADM midpoint, external half kick.
        let mut ok = true;
        for coeff in [w, 1.0 - 2.0 * w, w] {
            let dt = coeff * h;
            let half = dt / (2 * substeps) as f64;
            for side in 0..2 {
                for _ in 0..substeps {
                    state.tidal_kick(0.5 * half);
                    if !state.drift(half) {
                        ok = false;
                        break;
                    }
                    state.tidal_kick(0.5 * half);
                }
                if !ok || (side == 0 && !state.adm_step(dt * inv_c2)) {
                    ok = false;
                    break;
                }
            }
            if !ok {
                break;
            }
        }
        if !ok {
            history.unresolved_step = Some(step);
            break;
        }
    }
    history
}

#[cfg(test)]
mod mobile_runs {
    use super::*;
    #[test]
    fn adm_gradient_and_fourth_order_energy() {
        let z = Mobile::new(5.0, 45.0, false).canonical_leaves();
        let (_, f) = adm_field(&z);
        for momentum in [false, true] {
            let mut plus = z;
            let mut minus = z;
            let h = 1e-5;
            if momentum {
                plus[3].p.1 += h;
                minus[3].p.1 -= h;
            } else {
                plus[3].q.1 += h;
                minus[3].q.1 -= h;
            }
            let numeric = (adm_field(&plus).0 - adm_field(&minus).0) / (2.0 * h);
            let expected = if momentum { f[3].q.1 } else { -f[3].p.1 };
            assert!((numeric - expected).abs() < 1e-7);
        }
        let a = evolve_eih_mobile(5.0, 0.5, 1, 8, 1);
        let b = evolve_eih_mobile(5.0, 0.5, 1, 16, 1);
        assert!(a.snapshot.is_some() && b.snapshot.is_some());
        assert!(b.max_sampled_energy_error < a.max_sampled_energy_error / 8.0);
    }
    #[test]
    fn hyperbolic_pair_reverses() {
        let mut z = Phase {
            q: V(1.0, 0.0, 0.0),
            p: V(0.2, 2.5, 0.0),
        };
        let initial = z;
        assert!(kepler(&mut z, 2.0, 0.7) && kepler(&mut z, 2.0, -0.7));
        assert!((z.q - initial.q).norm() + (z.p - initial.p).norm() < 1e-12);
    }

    #[test]
    #[ignore = "relative orientation of nonadjacent planes"]
    fn folded_inclinations() {
        [(5.0,true),(5.0,false),(8.0,true)].par_iter().for_each(|&(ratio,folded)|{
            let h=evolve_oriented_mobile(ratio,45.0,true,2048,32,folded);
            println!("tilts r={ratio} folded={folded} end={:.6} max_e={:.7} max_dE={:.3e} contact={} overlap={} unresolved={:?}",h.samples.last().unwrap().outer_orbits,h.max_sampled_inner_e,h.max_sampled_energy_error,h.contact,h.orbit_crossing,h.unresolved_step);
        });
    }
    #[test]
    #[ignore = "fully coupled many-body Hamiltonian"]
    fn eih_histories() {
        [(5.0,0.5,2048,4,3),(5.0,45.0,2048,8,2),(8.0,45.0,32,8,2),(8.0,0.5,2,8,2)].par_iter().for_each(|&(r,i,periods,steps,sub)|{
            let h=evolve_eih_mobile(r,i,periods,steps,sub);
            println!("EIH r={r} i={i} steps={steps} sub={sub} end={:.6} max_e={:.7} max_dE={:.3e} contact={} overlap={} unresolved={:?}",h.samples.last().unwrap().outer_orbits,h.max_sampled_inner_e,h.max_sampled_energy_error,h.contact,h.orbit_crossing,h.unresolved_step);
        });
    }
    #[test]
    #[ignore = "resolve the close approach in the compact inclined tree"]
    fn compact_encounter_refinement() {
        [64, 128, 256].par_iter().for_each(|&steps| {
            let h = evolve_fuel_mobile(5.0, 45.0, true, 2, steps);
            println!(
                "compact steps={steps} end={:.6} max_e={:.7} max_dE={:.3e} contact={} overlap={}",
                h.samples.last().unwrap().outer_orbits,
                h.max_sampled_inner_e,
                h.max_sampled_energy_error,
                h.contact,
                h.orbit_crossing
            );
            assert!(h.unresolved_step.is_none());
        });
    }
    #[test]
    #[ignore = "timestep refinement of inclined and planar trajectories"]
    fn orbit_refinement() {
        let cases = [
            (5.0, 45.0, 16),
            (5.0, 45.0, 32),
            (5.0, 45.0, 64),
            (8.0, 45.0, 16),
            (8.0, 45.0, 32),
            (8.0, 45.0, 64),
            (5.0, 0.5, 16),
            (5.0, 0.5, 32),
            (8.0, 0.5, 16),
            (8.0, 0.5, 32),
        ];
        cases.par_iter().for_each(|&(ratio,i,steps)|{
            let h=evolve_fuel_mobile(ratio,i,true,if i>40.0 {32} else {2},steps);
            println!("refinement r={ratio} i={i} steps={steps} end={:.5} max_e={:.7} max_dE={:.3e} contact={} overlap={} unresolved={:?}",h.samples.last().unwrap().outer_orbits,h.max_sampled_inner_e,h.max_sampled_energy_error,h.contact,h.orbit_crossing,h.unresolved_step);
        });
    }
    #[test]
    fn isolated_pair_precesses_at_einstein_rate() {
        let e = 0.3;
        let mut z = Phase {
            q: V(1.0 - e, 0.0, 0.0),
            p: V(0.0, (2.0 * (1.0 + e) / (1.0 - e)).sqrt(), 0.0),
        };
        let inv_c2 = G.val * FUEL_KG / (16.0 * 3e9 * C.val.powi(2));
        let dt = 2.0 * PI / (2.0_f64.sqrt() * 128.0);
        let w = 1.0 / (2.0 - 2.0_f64.cbrt());
        for _ in 0..(128 * 64) {
            for h in [w * dt, (1.0 - 2.0 * w) * dt, w * dt] {
                pn_step(&mut z, 2.0, 0.5 * h * inv_c2);
                assert!(kepler(&mut z, 2.0, h));
                pn_step(&mut z, 2.0, 0.5 * h * inv_c2);
            }
        }
        let apsis = z.p.cross(z.q.cross(z.p)) / 2.0 - z.q.unit();
        let angle = apsis.1.atan2(apsis.0) / 64.0;
        let prediction = 6.0 * PI * 2.0 * inv_c2 / (1.0 - e * e);
        println!("apsidal radians/orbit measured={angle:e} prediction={prediction:e}");
        assert!((angle / prediction - 1.0).abs() < 1e-3);
    }
    fn secular_case(ratio: f64, inclination: f64, pn: bool) {
        let result = evolve_fuel_mobile(ratio, inclination, pn, 2048, 16);
        let endpoint = result.samples.last().unwrap().outer_orbits;
        println!("ratio={ratio} tilt={inclination} pn={pn} end={endpoint:.6} max_e={:.7} max_dE={:.3e} contact={} overlap={}",result.max_sampled_inner_e,result.max_sampled_energy_error,result.contact,result.orbit_crossing);
        assert!(
            result.unresolved_step.is_none(),
            "unresolved split step {:?}",
            result.unresolved_step
        );
        assert!(endpoint == 2048.0 || result.contact || result.orbit_crossing);
    }
    #[test]
    #[ignore = "long near-coplanar secular integration"]
    fn secular_histories() {
        [(5.0, false), (5.0, true), (8.0, true)]
            .par_iter()
            .for_each(|&(ratio, pn)| secular_case(ratio, 0.5, pn));
    }
    #[test]
    #[ignore = "inclined trajectories until contact or envelope crossing"]
    fn inclined_secular_histories() {
        [(5.0, false), (5.0, true), (8.0, false), (8.0, true)]
            .par_iter()
            .for_each(|&(ratio, pn)| secular_case(ratio, 45.0, pn));
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ThroatReadout {
    Stream,
    Packet,
    DrivenPhoton,
    ThermalPhoton,
    PlanckPacket,
    PlanckStream,
}

#[derive(Debug)]
pub struct ReadoutScenario {
    pub mode: ThroatReadout,
    pub radius_m: f64,
    pub lambda: f64,
    pub power_w: Option<f64>,
    pub effective_temp_k: Option<f64>,
    pub capacity_bits: f64,
    pub budget_ops_per_capacity_bit: f64,
}

/// Capacity-saturating scenarios under the 2E/h operation convention.
/// The two Planck rows are formal evaluations of the geometric formulas.
pub fn pinned_tipler_readouts() -> Vec<ReadoutScenario> {
    use ThroatReadout::*;
    let d = LIGHT_YEAR * Qty::scalar(30.0);
    let lp = (HBAR.val * G.val / C.val.powi(3)).sqrt();
    [
        Stream,
        Packet,
        DrivenPhoton,
        ThermalPhoton,
        PlanckPacket,
        PlanckStream,
    ]
    .into_iter()
    .map(|mode| {
        let radius = if matches!(mode, PlanckPacket | PlanckStream) {
            lp
        } else {
            1e-9
        };
        let sigma_area = sigma_sb().val * 4.0 * PI * radius * radius;
        let power = match mode {
            DrivenPhoton => Some(1e6),
            ThermalPhoton => Some(sigma_area * 1000_f64.powi(4)),
            _ => None,
        };
        let m = analyze_tipler_oracle(
            d,
            Qty::new(radius, Dim::METER),
            Qty::new(power.unwrap_or(1.0), Dim::POWER),
        );
        let bits = match mode {
            Stream | PlanckStream => m.throat_holographic_stream_bits,
            Packet | PlanckPacket => m.throat_holographic_bits,
            _ => m.throat_photon_bits,
        };
        ReadoutScenario {
            mode,
            radius_m: radius,
            lambda: m.turnaround_scale_a_max_m.val / radius,
            power_w: power,
            effective_temp_k: power.map(|p| (p / sigma_area).powf(0.25)),
            capacity_bits: bits.val,
            budget_ops_per_capacity_bit: m.interior_ops_analytic.val / bits.val,
        }
    })
    .collect()
}

#[derive(Debug)]
pub struct FuelConstraints {
    pub ring_capacity_kg: f64,
    pub min_leaves: usize,
    pub min_depth: u32,
    pub gw_floor_m: f64,
    pub min_outer_m: f64,
    pub hard_axis_m: f64,
    pub mass_exponent: f64,
}

pub fn balanced_fuel_constraints(levels: u32, eta: f64, sigma_1d_m_s: f64) -> FuelConstraints {
    assert!((1..=60).contains(&levels) && eta > 1.0 && sigma_1d_m_s > 0.0);
    let leaf_mass = FUEL_KG / 2f64.powi(levels as i32);
    let min_leaves = (FUEL_KG / (0.085 * M_SUN.val)).floor() as usize + 1;
    let gw =
        (512.0 * (G.val * leaf_mass).powi(3) * 1e13 * YEAR_S / (5.0 * C.val.powi(5))).powf(0.25);
    FuelConstraints {
        ring_capacity_kg: 2.76e28 * ((3.0 * PI / 512.0) * (PC_M / (2000.0 * AU.val)).ln()).exp_m1(),
        min_leaves,
        min_depth: min_leaves.next_power_of_two().ilog2(),
        gw_floor_m: gw,
        min_outer_m: gw * eta.powi(levels as i32 - 1),
        hard_axis_m: G.val * FUEL_KG / (6.0 * sigma_1d_m_s.powi(2)),
        mass_exponent: 0.75 - eta.log2(),
    }
}

/// Ideal rest-mass expenditure for a collimated photon rocket or a massive
/// exhaust of fixed proper-frame speed. The input is the sum of rapidity
/// increments times c (ordinary cumulative delta-v in the low-speed limit).
pub fn rocket_fractions(delta_rapidity_m_s: f64, exhaust_m_s: f64) -> (f64, f64) {
    assert!(delta_rapidity_m_s >= 0.0 && exhaust_m_s > 0.0 && exhaust_m_s <= C.val);
    let spent = -(-delta_rapidity_m_s / exhaust_m_s).exp_m1();
    let beta = exhaust_m_s / C.val;
    // Exhaust kinetic energy as a fraction of initial rest energy:
    // (1 - gamma_e^-1) times the relativistic rocket mass loss.
    (
        spent,
        spent * beta.powi(2) / (1.0 + (1.0 - beta.powi(2)).sqrt()),
    )
}

#[derive(Debug)]
pub struct StellarBoost {
    pub mass_converted_to_photons: f64,
    pub stellar_mass_processed: f64,
    pub emission_years: f64,
}

/// Constant luminosity before disassembly. Directionality is Fc/L including
/// the entire star and mirror. Fusion ash stays with the system.
pub fn stellar_light_boost(
    speed_m_s: f64,
    directionality: f64,
    yield_fraction: f64,
    mass_kg: f64,
    luminosity_w: f64,
) -> StellarBoost {
    assert!((0.0..C.val).contains(&speed_m_s) && directionality > 0.0 && directionality <= 1.0);
    assert!(yield_fraction > 0.0 && yield_fraction <= 1.0 && mass_kg > 0.0 && luminosity_w > 0.0);
    let mass_converted_to_photons = -(-(speed_m_s / C.val).atanh() / directionality).exp_m1();
    StellarBoost {
        mass_converted_to_photons,
        stellar_mass_processed: mass_converted_to_photons / yield_fraction,
        emission_years: mass_converted_to_photons * mass_kg * C.val.powi(2)
            / (luminosity_w * YEAR_S),
    }
}

/// Sum of circular GW-replacement burn magnitudes on a leaf, an upper bound
/// when simultaneous thrust vectors from different tiers partially cancel.
pub fn circular_gw_trim_m_s(ratio: f64, years: f64) -> f64 {
    assert!(ratio > 1.0 && years >= 0.0);
    (0..4)
        .map(|tier| {
            let a = 3e9 * ratio.powi(tier);
            let mass = FUEL_KG / 8.0 * 2f64.powi(tier);
            let tau = 5.0 * C.val.powi(5) * a.powi(4) / (64.0 * (G.val * mass).powi(3));
            0.5 * (G.val * mass / a).sqrt() * years * YEAR_S / (8.0 * tau)
        })
        .sum()
}

#[derive(Debug, Clone, Copy)]
struct Orbit {
    a: f64,
    e: V,
    normal: V,
    axis: V,
}
impl Orbit {
    fn from_state(q: V, v: V, mu: f64) -> Option<Self> {
        let h = q.cross(v);
        let e = v.cross(h) / mu - q.unit();
        let inv_a = 2.0 / q.norm() - v.dot(v) / mu;
        if inv_a <= 0.0 || e.dot(e) >= 1.0 {
            return None;
        }
        Some(Self {
            a: 1.0 / inv_a,
            e,
            normal: h.unit(),
            axis: q.unit(),
        })
    }
    fn state(self, mu: f64, mean: f64) -> (V, V) {
        let e = self.e.norm();
        let x = if e > 1e-12 {
            self.e / e
        } else {
            (self.axis - self.normal * self.axis.dot(self.normal)).unit()
        };
        let y = self.normal.cross(x);
        let mut lo = 0.0;
        let mut hi = 2.0 * PI;
        let mut anomaly = mean;
        for _ in 0..48 {
            let (s, c) = anomaly.sin_cos();
            let error = anomaly - e * s - mean;
            if error.abs() < 1e-13 {
                break;
            }
            if error > 0.0 {
                hi = anomaly;
            } else {
                lo = anomaly;
            }
            let next = anomaly - error / (1.0 - e * c);
            anomaly = if next > lo && next < hi {
                next
            } else {
                0.5 * (lo + hi)
            };
        }
        let (s, c) = anomaly.sin_cos();
        let f = (1.0 - e * e).sqrt();
        (
            (x * (c - e) + y * (f * s)) * self.a,
            (y * (f * c) - x * s) * ((mu / self.a).sqrt() / (1.0 - e * c)),
        )
    }
    // Orbit-averaged quadrupole from the integrated straight-line tidal tensor.
    // Trace-free tensor has eigenvalues (+k,-k,0). At equal component masses
    // the secular octupole vanishes. The slow tide conserves a to this order.
    fn secular(&mut self, mu: f64, bhat: V, side: V, k: f64) {
        let tensor = |u: V| (bhat * u.dot(bhat) - side * u.dot(side)) * k;
        let j = self.normal * (1.0 - self.e.dot(self.e)).sqrt();
        let scale = 0.5 * (self.a.powi(3) / mu).sqrt();
        let dj = (self.e.cross(tensor(self.e)) * 5.0 - j.cross(tensor(j))) * scale;
        let de = (j.cross(tensor(self.e)) * 5.0 - self.e.cross(tensor(j))) * scale;
        self.normal = (j + dj).unit();
        self.e = self.e + de;
        self.e = self.e - self.normal * self.normal.dot(self.e);
    }
    // Orbit-averaged Peters loss. Guard the contact threshold with short
    // fractional steps when a very eccentric orbit approaches coalescence.
    fn age(&mut self, mut dt: f64, mass: f64) -> bool {
        let beta = (64.0 / 5.0) * (G.val * mass).powi(3) * 0.25 / C.val.powi(5);
        while dt > 0.0 {
            let e2 = self.e.dot(self.e);
            let f = 1.0 - e2;
            if f <= 0.0 || self.a * f / (1.0 + e2.sqrt()) <= 1.4e8 {
                return false;
            }
            let da = -beta / self.a.powi(3) * (1.0 + 73.0 / 24.0 * e2 + 37.0 / 96.0 * e2 * e2)
                / f.powf(3.5);
            let de_rate =
                -(19.0 / 12.0) * beta / self.a.powi(4) * (1.0 + 121.0 / 304.0 * e2) / f.powf(2.5);
            let h = dt.min(-0.005 * self.a / da);
            self.a += da * h;
            self.e = self.e * (1.0 + de_rate * h);
            dt -= h;
        }
        self.a * (1.0 - self.e.norm()) > 1.4e8
    }
}

#[derive(Debug, Clone, Copy)]
pub struct EncounterField {
    pub density_pc3: f64,
    pub sigma_m_s: f64,
    pub perturber_kg: f64,
    pub b_min_au: f64,
    pub b_max_au: f64,
    pub duration_yr: f64,
}
impl EncounterField {
    pub fn disk() -> Self {
        Self {
            density_pc3: 0.1,
            sigma_m_s: 40000.0,
            perturber_kg: 0.5 * M_SUN.val,
            b_min_au: 0.0,
            b_max_au: 256.0,
            duration_yr: 1e13,
        }
    }
    fn rate_s(self) -> f64 {
        self.density_pc3 / PC_M.powi(3)
            * PI
            * (self.b_max_au.powi(2) - self.b_min_au.powi(2))
            * AU.val.powi(2)
            * (8.0 / PI).sqrt()
            * self.sigma_m_s
    }
}
fn isotropic(rng: &mut Rng64) -> V {
    let z = 2.0 * rng.next_f64() - 1.0;
    let (s, c) = (2.0 * PI * rng.next_f64()).sin_cos();
    let r = (1.0 - z * z).sqrt();
    V(r * c, r * s, z)
}
fn basis(u: V) -> V {
    u.cross(if u.0.abs() < 0.8 {
        V(1.0, 0.0, 0.0)
    } else {
        V(0.0, 1.0, 0.0)
    })
    .unit()
}
fn exp_sample(rng: &mut Rng64) -> f64 {
    -(1.0 - rng.next_f64()).ln()
}
fn node_mass(i: usize) -> f64 {
    FUEL_KG / 2f64.powi((i + 1).ilog2() as i32)
}

struct Encounter {
    b: V,
    direction: V,
    speed: f64,
}
impl Encounter {
    fn draw(field: EncounterField, rng: &mut Rng64) -> Self {
        let radius = (field.b_min_au.powi(2)
            + rng.next_f64() * (field.b_max_au.powi(2) - field.b_min_au.powi(2)))
        .sqrt()
            * AU.val;
        let direction = isotropic(rng);
        let u = basis(direction);
        let (s, c) = (2.0 * PI * rng.next_f64()).sin_cos();
        // Event flux is v f_Maxwell(v), normalized: v^2/(2 sigma^2) ~ Gamma(2,1).
        let speed = field.sigma_m_s * (2.0 * (exp_sample(rng) + exp_sample(rng))).sqrt();
        Self {
            b: (u * c + direction.cross(u) * s) * radius,
            direction,
            speed,
        }
    }
    fn perpendicular(&self, q: V) -> V {
        self.b - q + self.direction * q.dot(self.direction)
    }
    fn impulse(&self, q: V, gm: f64) -> V {
        // Hyperbolic test-particle scattering regularizes close passages.
        let b = self.perpendicular(q);
        let b90 = gm / self.speed.powi(2);
        (b + self.direction * b90) * (2.0 * self.speed * b90 / (b.dot(b) + b90 * b90))
    }
}

#[derive(Debug, Clone)]
struct FuelTree {
    nodes: [Orbit; 15],
}
impl FuelTree {
    fn new(ratio: f64) -> Self {
        Self {
            nodes: std::array::from_fn(|i| Orbit {
                a: 3e9 * ratio.powi(3 - (i + 1).ilog2() as i32),
                e: V::default(),
                normal: V(0.0, 0.0, 1.0),
                axis: V(1.0, 0.0, 0.0),
            }),
        }
    }
    fn age(&mut self, dt: f64) -> Result<(), EncounterLoss> {
        if self
            .nodes
            .iter_mut()
            .enumerate()
            .any(|(i, n)| !n.age(dt, node_mass(i)))
        {
            return Err(EncounterLoss::PetersContact);
        }
        self.check_envelopes()
    }
    fn positions(&self, phases: &[f64; 15]) -> ([V; 31], [V; 15], [V; 15]) {
        let mut q = [V::default(); 31];
        let mut sep = [V::default(); 15];
        let mut vel = [V::default(); 15];
        for i in 0..15 {
            (sep[i], vel[i]) = self.nodes[i].state(G.val * node_mass(i), phases[i]);
            q[2 * i + 1] = q[i] - sep[i] * 0.5;
            q[2 * i + 2] = q[i] + sep[i] * 0.5;
        }
        (q, sep, vel)
    }
    fn flyby(&mut self, enc: &Encounter, gm: f64, phases: &[f64; 15]) -> Result<(), EncounterLoss> {
        let (q, sep, v) = self.positions(phases);
        let mut dv = [V::default(); 31];
        for i in 15..31 {
            dv[i] = enc.impulse(q[i], gm);
        }
        for i in (0..15).rev() {
            let l = 2 * i + 1;
            dv[i] = (dv[l] + dv[l + 1]) * 0.5;
            let b = enc.perpendicular(q[i]);
            let r = b.norm();
            let mu = G.val * node_mass(i);
            let n = (mu / self.nodes[i].a.powi(3)).sqrt();
            let slow = n * r / enc.speed;
            // Fast or penetrating encounters use differential impulses. At
            // large b and long passage time, use the orbit-averaged tidal map.
            if r > 3.0 * self.nodes[i].a && slow > 3.0 {
                self.nodes[i].secular(
                    mu,
                    b / r,
                    enc.direction.cross(b / r),
                    2.0 * gm / (enc.speed * r * r),
                );
                if self.nodes[i].e.dot(self.nodes[i].e) >= 1.0 {
                    return Err(EncounterLoss::SecularMapLimit);
                }
            } else if let Some(next) = Orbit::from_state(sep[i], v[i] + dv[l + 1] - dv[l], mu) {
                self.nodes[i] = next;
            } else {
                return Err(EncounterLoss::Unbound);
            }
        }
        self.check_envelopes()
    }

    fn check_envelopes(&self) -> Result<(), EncounterLoss> {
        let mut extent = [0.7e8; 31];
        for i in (0..15).rev() {
            let l = 2 * i + 1;
            let o = self.nodes[i];
            if o.a * (1.0 - o.e.norm()) <= extent[l] + extent[l + 1] {
                return Err(EncounterLoss::EnvelopeOverlap);
            }
            extent[i] = 0.5 * o.a * (1.0 + o.e.norm()) + extent[l].max(extent[l + 1]);
        }
        Ok(())
    }
    // Explicit continuous controller: on a prescribed Kepler mobile cancel
    // each leaf's external acceleration in the common freely falling frame.
    // Integrate mass-weighted |a_control| dt with midpoint quadrature using
    // t=(b/v)tan(u). No large common translation is charged to the mobile.
    fn trim(
        &self,
        enc: &Encounter,
        gm: f64,
        phase: &[f64; 15],
        panels: usize,
    ) -> ([f64; 16], [f64; 16]) {
        let b = enc.b.norm();
        let mut total = [0.0; 16];
        let mut anchored = [0.0; 16];
        let n: [f64; 15] =
            std::array::from_fn(|i| (G.val * node_mass(i) / self.nodes[i].a.powi(3)).sqrt());
        for p in 0..panels {
            let u = PI * ((p as f64 + 0.5) / panels as f64 - 0.5);
            let t = b / enc.speed * u.tan();
            let star = enc.b + enc.direction * (enc.speed * t);
            let mut q = [V::default(); 31];
            for i in 0..15 {
                let (s, c) = (phase[i] + n[i] * t).sin_cos();
                let sep = V(c, s, 0.0) * (0.5 * self.nodes[i].a);
                q[2 * i + 1] = q[i] - sep;
                q[2 * i + 2] = q[i] + sep;
            }
            let acc: [V; 16] = std::array::from_fn(|i| {
                let d = star - q[15 + i];
                d * (gm / d.norm().powi(3))
            });
            let mean = acc.iter().copied().fold(V::default(), |x, y| x + y) / 16.0;
            let dt = PI / panels as f64 * b / (enc.speed * u.cos().powi(2));
            for i in 0..16 {
                total[i] += (acc[i] - mean).norm() * dt;
                anchored[i] += acc[i].norm() * dt;
            }
        }
        (total, anchored)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EncounterLoss {
    Unbound,
    EnvelopeOverlap,
    PetersContact,
    SecularMapLimit,
}

#[derive(Debug, Clone)]
pub struct EncounterOutcome {
    pub loss: Option<EncounterLoss>,
    /// End of the interval in which loss was detected (upper bound for GW loss).
    pub terminal_yr: f64,
    pub encounters: usize,
    /// Ideal instantaneous unlimited-thrust control over the full interval.
    pub control_delta_v_m_s: f64,
    pub leaf_delta_v_m_s: [f64; 16],
    /// Also cancel the common acceleration to hold a prescribed Galactic track.
    pub anchored_leaf_delta_v_m_s: [f64; 16],
}

impl EncounterOutcome {
    pub fn retained(&self) -> bool {
        self.loss.is_none()
    }
    /// Ideal engines assigned to initially equal-mass leaves. Mass and exhaust kinetic energy / initial Mc^2.
    pub fn control_fractions(&self, exhaust_m_s: f64) -> (f64, f64) {
        Self::leaf_fractions(&self.leaf_delta_v_m_s, exhaust_m_s)
    }
    pub fn anchored_fractions(&self, exhaust_m_s: f64) -> (f64, f64) {
        Self::leaf_fractions(&self.anchored_leaf_delta_v_m_s, exhaust_m_s)
    }
    fn leaf_fractions(trims: &[f64; 16], exhaust_m_s: f64) -> (f64, f64) {
        trims.iter().fold((0.0, 0.0), |(m, e), &dv| {
            let (dm, de) = rocket_fractions(dv, exhaust_m_s);
            (m + dm / 16.0, e + de / 16.0)
        })
    }
}

/// A direct trajectory that reached its requested endpoint supplies the 15
/// osculating orbits for the long encounter calculation. Re-randomizing mean
/// anomaly assumes flyby intervals are long compared with all orbital periods.
pub fn flybys_after_mobile(
    history: &MobileHistory,
    field: EncounterField,
    seed: u64,
    runs: usize,
    panels: usize,
) -> Option<Vec<EncounterOutcome>> {
    history
        .snapshot
        .as_ref()
        .map(|tree| flyby_ensemble(tree, field, history.tier_ratio, seed, runs, panels))
}

/// Random orbital phases between rare encounters, same field history for the
/// passive and controlled copies. Retention requires all 15 original orbits.
pub fn simulate_flybys(
    field: EncounterField,
    ratio: f64,
    seed: u64,
    runs: usize,
    panels: usize,
) -> Vec<EncounterOutcome> {
    flyby_ensemble(&FuelTree::new(ratio), field, ratio, seed, runs, panels)
}

fn flyby_ensemble(
    initial: &FuelTree,
    field: EncounterField,
    ratio: f64,
    seed: u64,
    runs: usize,
    panels: usize,
) -> Vec<EncounterOutcome> {
    assert!(
        field.b_max_au > field.b_min_au
            && field.b_min_au >= 0.0
            && field.duration_yr > 0.0
            && field.sigma_m_s > 0.0
            && field.density_pc3 >= 0.0
            && field.perturber_kg > 0.0
            && ratio >= 4.7
            && panels >= 8
    );
    (0..runs)
        .into_par_iter()
        .map(|id| {
            let mut rng = Rng64::new(seed ^ (id as u64).wrapping_mul(0x9e3779b97f4a7c15));
            let mut passive = initial.clone();
            let kept = FuelTree::new(ratio);
            let mut t = 0.0;
            let mut result = EncounterOutcome {
                loss: None,
                terminal_yr: field.duration_yr,
                encounters: 0,
                control_delta_v_m_s: 0.0,
                leaf_delta_v_m_s: [0.0; 16],
                anchored_leaf_delta_v_m_s: [0.0; 16],
            };
            let end = field.duration_yr * YEAR_S;
            while t < end {
                let dt = if field.density_pc3 == 0.0 {
                    f64::INFINITY
                } else {
                    exp_sample(&mut rng) / field.rate_s()
                };
                let next = (t + dt).min(end);
                if result.retained() {
                    if let Err(reason) = passive.age(next - t) {
                        result.loss = Some(reason);
                        result.terminal_yr = next / YEAR_S;
                    }
                }
                t = next;
                if t == end {
                    break;
                }
                let enc = Encounter::draw(field, &mut rng);
                let phase = std::array::from_fn(|_| 2.0 * PI * rng.next_f64());
                result.encounters += 1;
                let gm = G.val * field.perturber_kg;
                let (dv, anchored) = kept.trim(&enc, gm, &phase, panels);
                for (total, delta) in result.anchored_leaf_delta_v_m_s.iter_mut().zip(anchored) {
                    *total += delta;
                }
                for (total, delta) in result.leaf_delta_v_m_s.iter_mut().zip(dv) {
                    *total += delta;
                }
                if result.retained() {
                    if let Err(reason) = passive.flyby(&enc, gm, &phase) {
                        result.loss = Some(reason);
                        result.terminal_yr = t / YEAR_S;
                    }
                }
            }
            result.control_delta_v_m_s = result.leaf_delta_v_m_s.iter().sum::<f64>() / 16.0;
            result
        })
        .collect()
}

#[cfg(test)]
mod field_runs {
    use super::*;
    #[test]
    fn readout_capacities_and_soft_tree_bounds() {
        let rows = pinned_tipler_readouts();
        let expected = [
            1.49497e25,
            4.24306e51,
            1.92098e73,
            7.83261e86,
            1.62427e103,
            9.24960e50,
        ];
        for (r, x) in rows.iter().zip(expected) {
            assert!((r.budget_ops_per_capacity_bit / x - 1.0).abs() < 5e-5);
            if let (Some(t), Some(p)) = (r.effective_temp_k, r.power_w) {
                assert!(
                    (4.0 * PI * r.radius_m.powi(2) * sigma_sb().val * t.powi(4) / p - 1.0).abs()
                        < 1e-12
                );
            }
        }
        for eta in [4.7, 5.0] {
            let four = balanced_fuel_constraints(4, eta, 35000.0);
            assert_eq!((four.min_leaves, four.min_depth), (12, 4));
            assert!((four.ring_capacity_kg / 2.459e27 - 1.0).abs() < 1e-3);
            assert!(four.min_outer_m > four.hard_axis_m && four.gw_floor_m > 1.60e9);
            let five = balanced_fuel_constraints(5, eta, 35000.0);
            assert!(
                (five.min_outer_m / four.min_outer_m - 2f64.powf(-four.mass_exponent)).abs()
                    < 1e-12
            );
        }
        let boost = stellar_light_boost(400000.0, 0.5, 0.007, FUEL_KG, L_SUN.val);
        assert!((boost.stellar_mass_processed - 0.380708).abs() < 1e-6);
        assert!((circular_gw_trim_m_s(8.0, 1e13) - 373.003).abs() < 0.001);
        let (mass, energy) = rocket_fractions(C.val * (250000.0 / C.val).atanh(), C.val);
        assert!((mass - 0.0008335628).abs() < 1e-10 && mass == energy);
    }
    #[test]
    fn circular_field_limit_and_seed_replay() {
        let field = EncounterField {
            density_pc3: 0.0,
            ..EncounterField::disk()
        };
        let zero = simulate_flybys(field, 8.0, 47, 1, 16);
        assert!(
            zero[0].retained() && zero[0].encounters == 0 && zero[0].control_delta_v_m_s == 0.0
        );
        let field = EncounterField {
            duration_yr: 1e12,
            ..EncounterField::disk()
        };
        let a = simulate_flybys(field, 8.0, 47, 3, 8);
        let b = simulate_flybys(field, 8.0, 47, 3, 8);
        for (x, y) in a.iter().zip(b) {
            assert_eq!(x.encounters, y.encounters);
            assert_eq!(x.control_delta_v_m_s, y.control_delta_v_m_s);
            assert!(x.control_delta_v_m_s > 0.0);
        }
    }
    #[test]
    #[ignore = "encounter histories and quadrature refinement"]
    fn field_histories() {
        for (density, ratio, panels, bmax) in [
            (0.1, 8.0, 32, 256.0),
            (0.1, 8.0, 64, 256.0),
            (1e-4, 8.0, 32, 256.0),
            (0.1, 5.0, 32, 256.0),
            (0.1, 8.0, 32, 512.0),
        ] {
            let field = EncounterField {
                density_pc3: density,
                b_max_au: bmax,
                ..EncounterField::disk()
            };
            let direct = evolve_fuel_mobile(ratio, 0.5, true, 2, 32);
            let r = flybys_after_mobile(&direct, field, 0x57a275, 512, panels).unwrap();
            let events = [
                EncounterLoss::Unbound,
                EncounterLoss::EnvelopeOverlap,
                EncounterLoss::PetersContact,
                EncounterLoss::SecularMapLimit,
            ];
            println!(
                "first loss [unbound,overlap,Peters,map limit] {:?}",
                events.map(|loss| r.iter().filter(|x| x.loss == Some(loss)).count())
            );
            let mut dv: Vec<_> = r.iter().map(|x| x.control_delta_v_m_s).collect();
            dv.sort_by(f64::total_cmp);
            let mut anchored: Vec<_> = r
                .iter()
                .map(|x| {
                    (
                        x.anchored_leaf_delta_v_m_s.iter().sum::<f64>() / 16.0,
                        x.anchored_fractions(100000.0),
                    )
                })
                .collect();
            anchored.sort_by(|a, b| a.0.total_cmp(&b.0));
            println!("fixed Galactic track median cumulative dv={:.2} mass fraction={:.6} energy fraction={:.5e}",anchored[256].0,anchored[256].1.0,anchored[256].1.1);
            let mut costs: Vec<_> = r.iter().map(|o| o.control_fractions(100000.0)).collect();
            costs.sort_by(|a, b| a.1.total_cmp(&b.1));
            println!(
                "controlled energy budget 1e-8 retained={}/512; median fuel={} exhaust_energy={}",
                costs.iter().filter(|c| c.1 <= 1e-8).count(),
                costs[256].0,
                costs[256].1
            );
            println!("field n={density} ratio={ratio} panels={panels} bmax={bmax} retained={}/512 total_enc={} dv mean={:.2} p05={:.2} median={:.2} p95={:.2}",r.iter().filter(|x|x.retained()).count(),r.iter().map(|x|x.encounters).sum::<usize>(),dv.iter().sum::<f64>()/512.0,dv[25],dv[256],dv[486]);
        }
    }
}
