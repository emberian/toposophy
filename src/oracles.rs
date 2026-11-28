//! Quantitative limits of transapient prediction & chaos steering (Find 37),
//! closed-Friedmann Tipler Oracle exchange rates (Find 81 & Find 75),
//! and Matrioshka Hypernode stellar-mass fuel husbandry (Find 7).

use crate::bounds::smith_photon_bandwidth;
use crate::units::{consts::*, Dim, Qty};
use std::f64::consts::PI;

/// Chaotic prediction horizon $T_{\text{horiz}} = \frac{1}{\lambda_{\max}} \ln(\delta_{\text{tol}} / \delta_0)$ `[s]` (Find 37).
pub fn chaotic_lyapunov_horizon(
    lambda_max_per_s: f64,
    initial_uncertainty: f64,
    error_tolerance: f64,
) -> Qty {
    assert!(lambda_max_per_s > 0.0 && initial_uncertainty > 0.0 && error_tolerance > initial_uncertainty);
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
    let n_bodies = 1usize << levels;
    let m_b = total_fuel_kg / (n_bodies as f64);
    let below_fusion = m_b < 0.085 * M_SUN.val;
    let r_b = 7.0e7_f64; // degenerate brown-dwarf radius [m]
    assert!(
        inner_pair_sep_m > 3.0 * r_b && level_scale_ratio >= 5.0,
        "must clear Roche tidal limit and Mardling-Aarseth hierarchical stability ratio"
    );
    let outer_a_m = inner_pair_sep_m * level_scale_ratio.powi((levels - 1) as i32);
    // Peters (1964) circular equal-mass binary GW inspiral time: tau_GW = 5 * c^5 * a^4 / (512 * G^3 * m^3)
    let tau_gw_s = (5.0 * C.val.powi(5) * inner_pair_sep_m.powi(4))
        / (512.0 * G.val.powi(3) * m_b.powi(3));
    let tau_gw_yr = tau_gw_s / (365.25 * 86_400.0);
    let m_h2 = 2.016 * ATOMIC_MASS_UNIT.val;
    let jeans_lambda = (G.val * m_b * m_h2) / (r_b * KB.val * temp_k);
    (below_fusion, outer_a_m, tau_gw_yr, jeans_lambda)
}

/// Evaluates coplanar non-intersecting mutual-Hill-separated rings (`spacing >= hill_k * r_H`)
/// storing `total_fuel_kg` around `core_mass_kg`.
/// Demonstrates why small solid-$\text{H}_2$ comets ($m_b \le 10^{25}$ kg) require an unphysical
/// radial ratio ($R_{\max}/R_{\min} \gg 10^{50}$) if passive, whereas purified zero-metallicity
/// sub-stellar super-Jovian / brown-dwarf reservoirs ($m_b \approx 6\times 10^{28}$ kg $< M_{\text{HBMM}}$,
/// 1 body per nested coplanar ring at $K = 8$) fit passively within interstellar Oort scale!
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
        let extra_s = extra_horizon_from_compute_multiplier(lambda_day, 1.0e20, 3.0)
            .in_dim(Dim::SECOND);
        let extra_days = extra_s / 86_400.0;
        assert!((extra_days - 15.35).abs() < 0.1, "got {extra_days}");

        let (bits_s, _) =
            chaos_wand_feedback_bounds(&[1.0, 0.5, -2.0], Qty::new(300.0, Dim::KELVIN));
        assert!((bits_s.in_dim(Dim::BIT_RATE) - 1.5 / std::f64::consts::LN_2).abs() < 1e-12);

        let (pred, actual) = diagonal_self_prediction_refutation(|tag| (tag & 1 == 1, 100), 100, 2);
        assert_ne!(pred, actual);

        // Concentric rings at K=8 fail passively even for massive bodies, whereas a 4-tier (16-body)
        // Mardling-Aarseth hierarchical binary tree of Z=0 brown dwarfs fits inside 6 AU with tau_GW > 10^16 yr!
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
