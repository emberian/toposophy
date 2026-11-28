//! Relativistic consensus latency bounds, 3D ball quorum geometry, and endogenous vs. external
//! agent unity scaling across biological (`MaleCNS`) and astrophysical (`S0`–`S7`) minds
//! (Finds 43 & 64).

use crate::table::synthesize_consistent_hierarchy;
use crate::units::{
    consts::{ln2_per_bit, sigma_sb, C, G, KB, LIGHT_YEAR},
    Dim, Qty,
};

/// Attiya & Welch (1994) Theorems 3.1 & 3.2 delay-uncertainty lower bounds on linearizable
/// read and write latencies: `(min_read_s, min_write_s) = (u/4, u/2)`.
pub fn linearizable_jitter_bounds(delay_uncertainty_u: Qty) -> (Qty, Qty) {
    let _ = delay_uncertainty_u.in_dim(Dim::SECOND);
    (
        Qty::scalar(0.25) * delay_uncertainty_u,
        Qty::scalar(0.5) * delay_uncertainty_u,
    )
}

/// Attiya & Welch (1994) Theorems 4.1 & 4.4 zero-jitter ($u = 0$) lower bound on
/// sequential consistency across diameter delay $d = D_g / v_s$:
/// $T_{\text{read}} + T_{\text{write}} \ge d$ and $T_{\text{deq}} \ge d$ `[s]`.
pub fn sequential_consistency_diameter_bound(metric_diameter: Qty, signal_speed: Qty) -> Qty {
    let _ = metric_diameter.in_dim(Dim::METER);
    let _ = signal_speed.in_dim(Dim::VELOCITY);
    let d = metric_diameter / signal_speed;
    let _ = d.in_dim(Dim::SECOND);
    d
}

/// Fractional volume $F_b(r) = \frac{|B(z, r) \cap B_R|}{|B_R|} \in [0, 1]$ of a uniform 3-ball $B_R$
/// covered within distance `r` of a coordinator at radial offset `b = ||z|| in [0, R]`.
pub fn ball_coverage_fraction(r_ball: f64, offset_b: f64, reach_r: f64) -> f64 {
    assert!(r_ball > 0.0 && offset_b >= 0.0 && offset_b <= r_ball * (1.0 + 1e-12));
    let b = offset_b.min(r_ball);
    if reach_r <= 0.0 {
        return 0.0;
    }
    if reach_r >= r_ball + b {
        return 1.0;
    }
    if b <= 1e-15 || reach_r <= r_ball - b {
        return (reach_r / r_ball).powi(3).min(1.0);
    }
    let num = (r_ball + reach_r - b).powi(2)
        * (b.powi(2) + 2.0 * b * (reach_r + r_ball) - 3.0 * (reach_r - r_ball).powi(2));
    (num / (16.0 * b * r_ball.powi(3))).clamp(0.0, 1.0)
}

/// Minimum quorum reach radius $r_q(b)$ `[m]` from a coordinator at radial offset `b` (`0 <= b <= R`)
/// required to cover fraction `q_fraction in (0, 1]` of the 3-ball $B_R$.
///
/// - For `b <= R * (1 - q^(1/3))`, the quorum ball fits wholly inside $B_R$ and $r_q(b) = R q^{1/3}$!
/// - At the sensory boundary `b = R`, solves the exact quartic $3\hat{\rho}^4 - 8\hat{\rho}^3 + 16 q = 0$.
pub fn spatial_quorum_radius(r_ball: Qty, offset_b: Qty, q_fraction: f64) -> Qty {
    assert!(
        (0.0..=1.0).contains(&q_fraction) && q_fraction > 0.0,
        "quorum fraction must lie in (0, 1]"
    );
    let r = r_ball.in_dim(Dim::METER);
    let b = offset_b.in_dim(Dim::METER);
    assert!(b >= 0.0 && b <= r * (1.0 + 1e-12));

    if q_fraction >= 1.0 {
        return Qty::new(r + b.min(r), Dim::METER);
    }

    let inner_limit = r * (1.0 - q_fraction.cbrt());
    if b <= inner_limit {
        return Qty::new(r * q_fraction.cbrt(), Dim::METER);
    }

    let mut lo = (r * q_fraction.cbrt()).max(0.0);
    let mut hi = r + b.min(r);
    for _ in 0..90 {
        let mid = 0.5 * (lo + hi);
        if ball_coverage_fraction(r, b, mid) < q_fraction {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Qty::new(0.5 * (lo + hi), Dim::METER)
}

/// Minimum 1-round certificate commit latency $T_{\text{commit}}(b, q) = \frac{2 r_q(b)}{v_s}$ `[s]`.
pub fn spatial_quorum_commit_latency(
    r_ball: Qty,
    offset_b: Qty,
    q_fraction: f64,
    signal_speed: Qty,
) -> Qty {
    let rq = spatial_quorum_radius(r_ball, offset_b, q_fraction);
    let t = Qty::scalar(2.0) * rq / signal_speed;
    let _ = t.in_dim(Dim::SECOND);
    t
}

/// Minimum symmetric honest-intersection quorum fraction $q$ and worst-case withholding reach
/// fraction $p_{\text{worst}} = q + \alpha_b + \alpha_c$ for Byzantine fraction $\alpha_b$ and crash fraction $\alpha_c$.
/// Feasible iff $3 \alpha_b + 2 \alpha_c < 1$.
pub fn continuum_quorum_fractions(alpha_byzantine: f64, alpha_crash: f64) -> Option<(f64, f64)> {
    assert!(alpha_byzantine >= 0.0 && alpha_crash >= 0.0);
    if 3.0 * alpha_byzantine + 2.0 * alpha_crash >= 1.0 {
        return None;
    }
    let q_min = 0.5 * (1.0 + alpha_byzantine);
    let p_worst = q_min + alpha_byzantine + alpha_crash;
    Some((q_min, p_worst.min(1.0)))
}

/// Causal Disunity Number $\Xi = T_{\text{commit}} / \tau_{\text{state}}$ `[1]` and maximum unified radius
/// $R_{\text{unity}} = \frac{v_s \tau_{\text{state}}}{2 q^{1/3}}$ `[m]`.
pub fn unity_metrics(
    r_ball: Qty,
    tau_state: Qty,
    q_fraction: f64,
    signal_speed: Qty,
) -> (Qty, Qty) {
    let t_commit = spatial_quorum_commit_latency(
        r_ball,
        Qty::new(0.0, Dim::METER),
        q_fraction,
        signal_speed,
    );
    let xi = t_commit / tau_state;
    let _ = xi.in_dim(Dim::UNITLESS);
    let r_unity = signal_speed * tau_state / Qty::scalar(2.0 * q_fraction.cbrt());
    let _ = r_unity.in_dim(Dim::METER);
    (xi, r_unity)
}

/// Mean Little's-Law in-flight bits across uniform random chords in a 3-ball $B_R$:
/// $I_{\text{flight}} = B_{\text{sync}} \cdot \frac{36 R}{35 v_s}$ `[bit]`.
pub fn uniform_ball_in_flight_bits(r_ball: Qty, sync_bit_rate: Qty, signal_speed: Qty) -> Qty {
    let _ = r_ball.in_dim(Dim::METER);
    let _ = sync_bit_rate.in_dim(Dim::BIT_RATE);
    let _ = signal_speed.in_dim(Dim::VELOCITY);
    let mean_chord = Qty::scalar(36.0 / 35.0) * r_ball;
    let bits = sync_bit_rate * (mean_chord / signal_speed);
    let _ = bits.in_dim(Dim::BIT);
    bits
}

/// Lundelius & Lynch (1984) + oscillator-drift physical clock-skew lower bound `[s]`:
/// $$\varepsilon_{\text{clock}} \ge \frac{u_{\text{jitter}}}{2} + \alpha_{\text{drift}} \tau_{\text{sync}} \quad [\text{s}],$$
/// where `delay_uncertainty_u` `[s]` is two-way link-delay asymmetry/jitter, `oscillator_drift_alpha`
/// is dimensionless fractional frequency instability (e.g. $10^{-16}$ optical atomic clock, $10^{-6}$
/// biological/quartz), and `resync_interval_tau` `[s]` is the clock-resynchronization period.
pub fn clock_synchronization_skew_bound(
    delay_uncertainty_u: Qty,
    oscillator_drift_alpha: f64,
    resync_interval_tau: Qty,
) -> Qty {
    assert!(oscillator_drift_alpha >= 0.0);
    let _ = delay_uncertainty_u.in_dim(Dim::SECOND);
    let _ = resync_interval_tau.in_dim(Dim::SECOND);
    let eps = Qty::scalar(0.5) * delay_uncertainty_u
        + Qty::scalar(oscillator_drift_alpha) * resync_interval_tau;
    let _ = eps.in_dim(Dim::SECOND);
    eps
}

/// Minimum safe closed-timestamp lag $\Delta_{\text{safe}}(b)$ `[s]` at radial offset `offset_b`
/// (`0 <= b <= R`) required to read a **globally complete, consistent snapshot** over Hybrid Logical
/// Clocks + bounded physical clock skew $|pt_i(t) - t| \le \varepsilon_{\text{clock}}$ (Kulkarni et al.
/// 2014; Corbett et al. 2012 Spanner TrueTime):
///
/// HLCs alone track only causal `hb` and cannot detect spacelike-concurrent writes still in flight!
/// Node $z$ (`||z|| = b`) knows all writes with timestamp $\le T_{\text{cut}}$ from every point in
/// $B_R$ have arrived only once its local physical clock reaches $T_{\text{cut}} + \Delta_{\text{safe}}(b)$,
/// where:
/// $$\Delta_{\text{safe}}(b) = \frac{R + b}{v_s} + 2 \varepsilon_{\text{clock}} \quad [\text{s}]$$
/// ($R/c + 2\varepsilon_{\text{clock}}$ at the center $b = 0$; $2R/c + 2\varepsilon_{\text{clock}}$ at
/// the sensory rim $b = R$; whereas an unclocked Chandy–Lamport marker round-trip takes twice the
/// one-way reach, $\frac{2(R + b)}{v_s}$, i.e., $2R/c$ from the center vs. $4R/c$ from the rim!).
pub fn truetime_global_snapshot_safe_lag(
    r_ball: Qty,
    offset_b: Qty,
    signal_speed: Qty,
    clock_skew_eps: Qty,
) -> Qty {
    let r = r_ball.in_dim(Dim::METER);
    let b = offset_b.in_dim(Dim::METER);
    assert!(r > 0.0 && b >= 0.0 && b <= r * (1.0 + 1e-12));
    let _ = signal_speed.in_dim(Dim::VELOCITY);
    let _ = clock_skew_eps.in_dim(Dim::SECOND);
    let max_one_way = (r_ball + offset_b.min_checked(r_ball)) / signal_speed;
    let lag = max_one_way + Qty::scalar(2.0) * clock_skew_eps;
    let _ = lag.in_dim(Dim::SECOND);
    lag
}

/// Evaluates S0-S7 causal disunity numbers at a fixed external decision deadline `tau_state_s` (`v_s = c`).
pub fn evaluate_hierarchy_unity(tau_state_s: f64) -> Vec<(&'static str, f64, f64, f64)> {
    let tau = Qty::new(tau_state_s, Dim::SECOND);
    let archetypes = [
        ("S0 Turingrade", 0.033),
        ("S1 Hyperturing", 0.125),
        ("S2 High Transapient", 25.0),
        ("S3 Moon-Brain", 2.0e6),
        ("S4a Jupiter-Brain", 7.0e7),
        ("S5 Matrioshka Hypernode", 3.0e11),
        ("S6a 711-Star Cluster", 15.0 * 9.46073e15),
        ("S7 Galactic Halo Mind", 5.0e4 * 9.46073e15),
    ];
    archetypes
        .into_iter()
        .map(|(name, r_m)| {
            let r = Qty::new(r_m, Dim::METER);
            let t_c = spatial_quorum_commit_latency(r, Qty::new(0.0, Dim::METER), 0.5, C)
                .in_dim(Dim::SECOND);
            let (xi, _) = unity_metrics(r, tau, 0.5, C);
            (name, r_m, t_c, xi.in_dim(Dim::UNITLESS))
        })
        .collect()
}

/// External planetary/astrophysical encounter & self-gravitational dynamical horizon `[s]`:
/// $\tau_{\text{ext}}(R, M, v_{\text{env}}) = \min\!\left(\frac{R}{v_{\text{env}}},\, \sqrt{\frac{R^3}{G M}}\right)$.
///
/// Since $v_{\text{env}} \ll c$ and $R > R_s = 2 G M / c^2$, $\Xi_{\text{ext}} < 1$ holds for
/// every sub-relativistic body: no giant mind fails unity merely from external ballistic encounters
/// at its own scale $R$.
pub fn astrophysical_encounter_horizon(r_ball: Qty, mass: Qty, env_velocity: Qty) -> Qty {
    let _ = r_ball.in_dim(Dim::METER);
    let _ = mass.in_dim(Dim::KILOGRAM);
    let _ = env_velocity.in_dim(Dim::VELOCITY);
    let t_cross = r_ball / env_velocity;
    let t_dyn = (r_ball.powi(3) / (G * mass)).sqrt();
    let out = t_cross.min_checked(t_dyn);
    let _ = out.in_dim(Dim::SECOND);
    out
}

/// Endogenous self-referential working-state turnover horizon `[s]`:
/// $\tau_{\text{endo}} = \frac{\theta_{\text{div}} I_{\text{work}}}{\dot{B}_{\text{mut}}}$,
/// the time required for the mind's own internal computation to mutate fraction `divergence_theta`
/// of its working state $I_{\text{work}}$.
pub fn endogenous_turnover_horizon(
    working_bits: Qty,
    mutation_bit_rate: Qty,
    divergence_theta: f64,
) -> Qty {
    assert!(divergence_theta > 0.0 && divergence_theta <= 1.0);
    let _ = working_bits.in_dim(Dim::BIT);
    let _ = mutation_bit_rate.in_dim(Dim::BIT_RATE);
    let t = Qty::scalar(divergence_theta) * working_bits / mutation_bit_rate;
    let _ = t.in_dim(Dim::SECOND);
    t
}

/// Architectural Global-Workspace recurrent ignition period `[s]` across $K_{\text{ign}}$ causal
/// transit hops over geodesic diameter $D_g$:
/// $\tau_{\text{GW}} = K_{\text{ign}} \left(\frac{D_g}{v_s} + \tau_{\text{gate}}\right)$.
pub fn global_workspace_ignition_horizon(
    metric_diameter: Qty,
    signal_speed: Qty,
    gate_delay: Qty,
    ignition_hops_k: f64,
) -> Qty {
    assert!(ignition_hops_k >= 1.0);
    let _ = metric_diameter.in_dim(Dim::METER);
    let _ = signal_speed.in_dim(Dim::VELOCITY);
    let _ = gate_delay.in_dim(Dim::SECOND);
    let t = Qty::scalar(ignition_hops_k) * (metric_diameter / signal_speed + gate_delay);
    let _ = t.in_dim(Dim::SECOND);
    t
}

/// Exact scale-invariant Causal Disunity $\Xi_{\text{mono,irr}}$ for a monolithic blackbody-cooled
/// sphere of arbitrary radius $R$, volumetric memory density $n_{\text{bit}}$ `[bit m^-3]`, and
/// surface radiator temperature $T$ `[K]`:
///
/// Because $I_{\text{work}} = \frac{4}{3}\pi R^3 n_{\text{bit}}$ and $\dot{B}_{\text{irr}} = \frac{4\pi R^2 \sigma_{\text{SB}} T^3}{k_B \ln 2}$,
/// $\tau_{\text{endo,irr}} \propto R^3 / R^2 = R^1$, cancelling $R$ identically in $T_{\text{commit}} / \tau_{\text{endo,irr}}$:
/// $$\Xi_{\text{mono,irr}} = \frac{6 q^{1/3} \sigma_{\text{SB}} T^3}{\theta_{\text{div}} c \, n_{\text{bit}} \, k_B \ln 2} \quad [1].$$
pub fn monolithic_radiative_scale_invariant_disunity(
    bit_density: Qty,
    radiator_temp: Qty,
    q_fraction: f64,
    divergence_theta: f64,
) -> Qty {
    assert!(q_fraction > 0.0 && q_fraction <= 1.0 && divergence_theta > 0.0);
    let _ = bit_density.in_dim(Dim::BIT_DENSITY);
    let _ = radiator_temp.in_dim(Dim::KELVIN);
    let num = Qty::scalar(6.0 * q_fraction.cbrt()) * sigma_sb() * radiator_temp.powi(3);
    let den = Qty::scalar(divergence_theta) * C * bit_density * KB * ln2_per_bit();
    let xi = num / den;
    let _ = xi.in_dim(Dim::UNITLESS);
    xi
}

/// Endogenous vs. external Causal Disunity audit row for a mind archetype (`S0`–`S7`).
#[derive(Clone, Debug)]
pub struct EndogenousUnityRow {
    pub name: &'static str,
    pub radius_m: Qty,
    pub t_commit_s: Qty,
    pub tau_external_s: Qty,
    pub tau_endo_irreversible_s: Qty,
    pub tau_endo_reversible_s: Qty,
    pub tau_global_workspace_s: Qty,
    pub xi_external: Qty,
    pub xi_endo_irreversible: Qty,
    pub xi_endo_reversible: Qty,
    pub xi_global_workspace: Qty,
}

/// Evaluates `S0`–`S7` under external astrophysical encounter timescales AND endogenous
/// self-mutation / global-workspace timescales (`divergence_theta` working-set fraction,
/// `ignition_hops_k` recurrent global-workspace hops, `q = 0.5` majority quorum).
pub fn evaluate_endogenous_hierarchy_unity(
    divergence_theta: f64,
    ignition_hops_k: f64,
) -> Vec<EndogenousUnityRow> {
    let mut designs = synthesize_consistent_hierarchy();
    // Append dispersed multi-star swarm archetypes (S6a 711-star 15-ly cluster & S7 10^11-star 50-kly halo)
    let s5 = designs
        .iter()
        .find(|d| d.name.starts_with("S5 "))
        .expect("S5 row present")
        .clone();
    for (name, n_stars, r_ly) in [
        ("S6a Dispersed 711-Star Cluster (15 ly)", 711.0, 15.0),
        ("S7 Galactic Halo Swarm (1e11 stars, 50 kly)", 1.0e11, 5.0e4),
    ] {
        let n_sc = Qty::scalar(n_stars);
        let r_sw = Qty::scalar(r_ly) * LIGHT_YEAR;
        designs.push(crate::table::MindDesignRow {
            name,
            mass_kg: n_sc * s5.mass_kg,
            radius_m: r_sw,
            radiator_area_m2: n_sc * s5.radiator_area_m2,
            radiator_temp_k: s5.radiator_temp_k,
            background_infinity_k: s5.background_infinity_k,
            power_w: n_sc * s5.power_w,
            max_irreversible_ops_s: n_sc * s5.max_irreversible_ops_s,
            max_reversible_ops_s: n_sc * s5.max_reversible_ops_s,
            storage_bits: n_sc * s5.storage_bits,
            photon_egress_bits_s: n_sc * s5.photon_egress_bits_s,
            backup_time_s: s5.backup_time_s,
            no_shortcut_rtt_s: Qty::scalar(2.0) * r_sw / C,
        });
    }

    let one_bit_per_op = Qty::new(1.0, Dim::BIT_PER_OP);
    let zero_m = Qty::new(0.0, Dim::METER);
    let zero_s = Qty::new(0.0, Dim::SECOND);

    designs
        .into_iter()
        .map(|d| {
            let r_val = d.radius_m.in_dim(Dim::METER);
            // Characteristic external relative velocity: 10 m/s terrestrial (< 1 km),
            // 30 km/s planetary/orbital (< 1e14 m), 220 km/s galactic (>= 1e14 m).
            let v_env_mps = if r_val < 1.0e3 {
                10.0
            } else if r_val < 1.0e14 {
                3.0e4
            } else {
                2.2e5
            };
            let v_env = Qty::new(v_env_mps, Dim::VELOCITY);

            let t_commit_s = spatial_quorum_commit_latency(d.radius_m, zero_m, 0.5, C);
            let tau_external_s = astrophysical_encounter_horizon(d.radius_m, d.mass_kg, v_env);
            let irr_bps = d.max_irreversible_ops_s * one_bit_per_op;
            let rev_bps = d.max_reversible_ops_s * one_bit_per_op;
            let tau_endo_irreversible_s =
                endogenous_turnover_horizon(d.storage_bits, irr_bps, divergence_theta);
            let tau_endo_reversible_s =
                endogenous_turnover_horizon(d.storage_bits, rev_bps, divergence_theta);
            let tau_global_workspace_s = global_workspace_ignition_horizon(
                Qty::scalar(2.0) * d.radius_m,
                C,
                zero_s,
                ignition_hops_k,
            );

            let xi_external = t_commit_s / tau_external_s;
            let xi_endo_irreversible = t_commit_s / tau_endo_irreversible_s;
            let xi_endo_reversible = t_commit_s / tau_endo_reversible_s;
            let xi_global_workspace = t_commit_s / tau_global_workspace_s;
            let _ = xi_external.in_dim(Dim::UNITLESS);
            let _ = xi_endo_irreversible.in_dim(Dim::UNITLESS);
            let _ = xi_endo_reversible.in_dim(Dim::UNITLESS);
            let _ = xi_global_workspace.in_dim(Dim::UNITLESS);

            EndogenousUnityRow {
                name: d.name,
                radius_m: d.radius_m,
                t_commit_s,
                tau_external_s,
                tau_endo_irreversible_s,
                tau_endo_reversible_s,
                tau_global_workspace_s,
                xi_external,
                xi_endo_irreversible,
                xi_endo_reversible,
                xi_global_workspace,
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bounds::{blackbody_power, landauer_isothermal_bit_rate};
    use std::f64::consts::PI;

    #[test]
    fn ball_quorum_geometry_matches_exact_analytic_roots() {
        let r = Qty::new(1.0, Dim::METER);
        let center = Qty::new(0.0, Dim::METER);
        let off_inner = Qty::new(0.20, Dim::METER); // <= 1 - 0.5^(1/3) = 0.206299
        let surface = Qty::new(1.0, Dim::METER);

        let r_c_half = spatial_quorum_radius(r, center, 0.5).in_dim(Dim::METER);
        let r_in_half = spatial_quorum_radius(r, off_inner, 0.5).in_dim(Dim::METER);
        assert!((r_c_half - 0.5_f64.cbrt()).abs() < 1e-12);
        assert!((r_in_half - r_c_half).abs() < 1e-12);

        let r_surf_half = spatial_quorum_radius(r, surface, 0.5).in_dim(Dim::METER);
        assert!((r_surf_half - 1.228545).abs() < 2e-6, "got {r_surf_half}");

        let r_surf_bft = spatial_quorum_radius(r, surface, 2.0 / 3.0).in_dim(Dim::METER);
        assert!((r_surf_bft - 1.417007).abs() < 2e-6, "got {r_surf_bft}");

        // Exact q -> 1 interpolation from 2R/c (center-to-rim RTT) to 4R/c (antipodal rim RTT):
        // At q = 1, 3*rho^4 - 8*rho^3 + 16 = (rho - 2)^2 * (3*rho^2 + 4*rho + 4) = 0 => rho = 2!
        for frac in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let b = Qty::new(frac, Dim::METER);
            let rq_full = spatial_quorum_radius(r, b, 1.0).in_dim(Dim::METER);
            assert!(
                (rq_full - (1.0 + frac)).abs() < 1e-11,
                "b={frac}: expected 1 + b = {}, got {rq_full}",
                1.0 + frac
            );
            let rtt_full = spatial_quorum_commit_latency(r, b, 1.0, C).in_dim(Dim::SECOND);
            let expected_rtt = 2.0 * (1.0 + frac) / C.val;
            assert!((rtt_full - expected_rtt).abs() / expected_rtt < 1e-11);
        }

        // TrueTime + HLC safe snapshot lag vs Lundelius-Lynch clock skew
        let skew = clock_synchronization_skew_bound(
            Qty::new(1.0e-6, Dim::SECOND),
            1.0e-9,
            Qty::new(100.0, Dim::SECOND),
        );
        assert!((skew.in_dim(Dim::SECOND) - 6.0e-7).abs() < 1e-15);
        let lag_center = truetime_global_snapshot_safe_lag(r, center, C, skew).in_dim(Dim::SECOND);
        let lag_rim = truetime_global_snapshot_safe_lag(r, surface, C, skew).in_dim(Dim::SECOND);
        assert!((lag_center - (1.0 / C.val + 1.2e-6)).abs() < 1e-15);
        assert!((lag_rim - (2.0 / C.val + 1.2e-6)).abs() < 1e-15);
    }

    #[test]
    fn s3_is_unified_at_100ms_while_s4_crosses_slow_god_threshold() {
        let rows = evaluate_hierarchy_unity(0.1);
        let s3_xi = rows.iter().find(|r| r.0 == "S3 Moon-Brain").unwrap().3;
        let s4_xi = rows.iter().find(|r| r.0 == "S4a Jupiter-Brain").unwrap().3;
        assert!(s3_xi < 1.0 && s3_xi > 0.05);
        assert!(s4_xi > 1.0);
    }

    #[test]
    fn monolithic_radiative_disunity_is_exact_r0_invariant_while_dispersed_swarms_diverge() {
        let n_bit = Qty::new(4.88e25, Dim::BIT_DENSITY); // 1% diamondoid memory density
        let t_rad = Qty::new(1000.0, Dim::KELVIN);
        let xi_closed = monolithic_radiative_scale_invariant_disunity(n_bit, t_rad, 0.5, 0.01)
            .in_dim(Dim::UNITLESS);

        // Check explicitly at R = 2e6 m (S3 Moon) and R = 7e7 m (S4a Jupiter): exact equality!
        for r_m in [2.0e6, 7.0e7] {
            let r = Qty::new(r_m, Dim::METER);
            let vol = Qty::scalar(4.0 * PI / 3.0) * r.powi(3);
            let area = Qty::scalar(4.0 * PI) * r.powi(2);
            let stor = vol * n_bit;
            let b_irr = landauer_isothermal_bit_rate(blackbody_power(area, t_rad), t_rad);
            let tau_endo = endogenous_turnover_horizon(stor, b_irr, 0.01);
            let (xi_num, _) = unity_metrics(r, tau_endo, 0.5, C);
            assert!(
                (xi_num.in_dim(Dim::UNITLESS) - xi_closed).abs() / xi_closed < 1e-12,
                "R={r_m}: expected {xi_closed:e}, got {:e}",
                xi_num.val
            );
        }

        // Across dispersed stellar swarms (S5 -> S6a -> S7), external ballistic encounters stay
        // sub-unity (Xi_ext < 1), Global-Workspace ignition is scale-invariant, while endogenous
        // state-mutation disunity diverges far past 1 at S6a and S7!
        let rows = evaluate_endogenous_hierarchy_unity(1.0, 8.0);
        for row in &rows {
            assert!(
                row.xi_external.in_dim(Dim::UNITLESS) < 1.0,
                "{}: unexpected Xi_ext >= 1 ({})",
                row.name,
                row.xi_external
            );
            let xi_gw = row.xi_global_workspace.in_dim(Dim::UNITLESS);
            assert!((xi_gw - 0.5_f64.cbrt() / 8.0).abs() < 1e-12);
        }
        assert!(xi_closed < 1.0e-6);
        let s5 = rows.iter().find(|r| r.name.starts_with("S5 ")).unwrap();
        let s6a = rows.iter().find(|r| r.name.starts_with("S6a ")).unwrap();
        let s7 = rows.iter().find(|r| r.name.starts_with("S7 ")).unwrap();
        assert!(
            (s6a.tau_endo_irreversible_s.val - s5.tau_endo_irreversible_s.val).abs()
                / s5.tau_endo_irreversible_s.val
                < 1e-12
        );
        assert!(s6a.xi_endo_irreversible.val > 1.0e3);
        assert!(s7.xi_endo_irreversible.val > 1.0e6);
    }
}
