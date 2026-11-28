//! Relativistic consensus latency bounds, 3D ball quorum geometry, and agent unity (Finds 43 & 64).

use crate::units::{consts::C, Dim, Qty};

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

/// Evaluates S0-S7 causal disunity numbers at a given decision deadline `tau_state_s` (`v_s = c`).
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

#[cfg(test)]
mod tests {
    use super::*;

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
    }

    #[test]
    fn s3_is_unified_at_100ms_while_s4_crosses_slow_god_threshold() {
        let rows = evaluate_hierarchy_unity(0.1);
        let s3_xi = rows.iter().find(|r| r.0 == "S3 Moon-Brain").unwrap().3;
        let s4_xi = rows.iter().find(|r| r.0 == "S4a Jupiter-Brain").unwrap().3;
        assert!(s3_xi < 1.0 && s3_xi > 0.05);
        assert!(s4_xi > 1.0);
    }
}
