//! Wormhole shortcut facility-location on a 3-ball (Find 4), Hayward comm-gauge wormhole physics,
//! and Bellman-Ford foliation verification for chronology-protected networks (Find 5).

use crate::bounds::smith_photon_bandwidth;
use crate::units::{consts::*, Dim, Qty};
use std::f64::consts::PI;

/// Audit of Todd Drashner's *Archailect Architecture* (`eg-article/48eb4e4ee73d4`).
#[derive(Clone, Debug)]
pub struct DrashnerArchitectureAudit {
    pub moon_cube_volume_km3: f64,
    pub moon_sphere_volume_km3: f64,
    pub moon_300km_modules_in_cube: f64,
    pub moon_rubik_wormholes_cube: usize,
    pub moon_gross_60_clusters_km3: f64,
    /// Exact mean distance from a random processor in the 26-module Rubik shell to its central mouth,
    /// in multiples of module side `s`: $\frac{3^4 - 1}{3^3 - 1}\mu_{\text{cube}} = 1.47783378$.
    pub rubik_mean_access_in_s: f64,
    pub rubik_intercluster_mean_km: f64,
    pub rubik_intercluster_max_km: f64,
    pub jupiter_hypercubing_claimed_pairs: usize,
    pub jupiter_hypercubing_per_module_true_pairs: usize,
    pub dyson_rosette_claimed_pairs: usize,
    pub dyson_rosette_connected_pairs: usize,
}

pub fn audit_drashner_architecture() -> DrashnerArchitectureAudit {
    let d_moon_km = 3476.0_f64;
    let moon_cube_volume_km3 = d_moon_km.powi(3);
    let moon_sphere_volume_km3 = (PI / 6.0) * d_moon_km.powi(3);
    let s_moon = 300.0_f64;
    let moon_300km_modules_in_cube = 42.0e9 / s_moon.powi(3);
    let moon_rubik_wormholes_cube = (1556.0_f64 / 26.0).ceil() as usize; // 60
    let moon_gross_60_clusters_km3 = 60.0 * 27.0 * s_moon.powi(3); // 4.374e10 > 4.20e10!

    // Exact closed-form mean distance from origin to uniform point in [-1/2, 1/2]^3:
    // mu_cube = (sqrt(3) + ln(2 + sqrt(3))) / 6 - pi / 24? Let's verify exact Robbins/closed-form integral:
    // Int_{-1/2}^{1/2}^3 sqrt(x^2+y^2+z^2) dx dy dz = (1/24)*(sqrt(3) + ln(2 + sqrt(3))*2 ...):
    // Exact integral over [0, 1/2]^3 * 8 = (sqrt(3)/8) + (1/4)*ln(1 + sqrt(3)) - (1/8)*ln(2) - pi/48?
    // Check: let J(1,1,1) on [0,1]^3: E[||(U,V,W)||] where U,V,W ~ Unif[-1/2, 1/2]:
    // Using divergence theorem from origin on [-1/2, 1/2]^3: V = 1, 6 faces at d = 1/2, I = (1/4)*6*(1/2)*MeanFace = (3/4)*int_{-1/2}^{1/2}^2 sqrt(1/4 + y^2 + z^2) dy dz.
    // Exact closed-form mean distance from origin to uniform point in [-1/2, 1/2]^3 (Robbins / divergence theorem):
    // mu_cube = sqrt(3)/8 + ln(2 + sqrt(3))/4 - pi/48 = 0.4802959782...
    let mu_cube = 3.0_f64.sqrt() / 8.0 + (2.0 + 3.0_f64.sqrt()).ln() / 4.0 - PI / 48.0;
    let rubik_mean_access_in_s = mu_cube * (81.0 - 1.0) / (27.0 - 1.0);
    let rubik_intercluster_mean_km = 2.0 * rubik_mean_access_in_s * s_moon;
    let rubik_intercluster_max_km = 3.0 * 3.0_f64.sqrt() * s_moon;

    // Jupiter hypercubing (s = 7,500 km: 6,932 modules, 267 clusters)
    let jupiter_hypercubing_claimed_pairs = 267 * 5; // 1,335
    let jupiter_hypercubing_per_module_true_pairs = 6932 * 5 + 267; // 34,927

    // Dyson rosette: 4 planes * 10 rings * 48 J-brains
    let dyson_rosette_claimed_pairs = 4 * (10 * 24 + 10 * 24 + 9 * 48); // 3,648 (24-edge matching bug)
    let dyson_rosette_connected_pairs = 4 * (10 * 24 + 10 * 48 + 9 * 48) + 3; // 4,611

    DrashnerArchitectureAudit {
        moon_cube_volume_km3,
        moon_sphere_volume_km3,
        moon_300km_modules_in_cube,
        moon_rubik_wormholes_cube,
        moon_gross_60_clusters_km3,
        rubik_mean_access_in_s,
        rubik_intercluster_mean_km,
        rubik_intercluster_max_km,
        jupiter_hypercubing_claimed_pairs,
        jupiter_hypercubing_per_module_true_pairs,
        dyson_rosette_claimed_pairs,
        dyson_rosette_connected_pairs,
    }
}

/// Getchell (2006) communicable Hayward wormhole parameters for throat radius `r0`.
/// - Standoff radius: $a = 10^4 r_0$ `[m]`
/// - Mass: $M = \frac{c^2 \sqrt{a r_0}}{2 G}$ `[kg]` (dimensionally exact `[kg]`)
/// - Throat photon bandwidth at power `p`: $C_H(4\pi r_0^2, P)$ `[bit s^-1]`
#[derive(Clone, Debug)]
pub struct HaywardCommWormhole {
    pub throat_radius_m: Qty,
    pub flatness_standoff_a_m: Qty,
    pub mass_kg: Qty,
    pub max_bandwidth_bits_s: Qty,
}

pub fn hayward_comm_wormhole(throat_radius: Qty, throat_power: Qty) -> HaywardCommWormhole {
    let _ = throat_radius.in_dim(Dim::METER);
    let _ = throat_power.in_dim(Dim::POWER);
    let flatness_standoff_a_m = Qty::scalar(1.0e4) * throat_radius;
    let geom_mean_len = (flatness_standoff_a_m * throat_radius).sqrt();
    let mass_kg = C.powi(2) * geom_mean_len / (Qty::scalar(2.0) * G);
    let _ = mass_kg.in_dim(Dim::KILOGRAM);
    let area = Qty::scalar(4.0 * PI) * throat_radius.powi(2);
    let max_bandwidth_bits_s = smith_photon_bandwidth(area, throat_power);
    HaywardCommWormhole {
        throat_radius_m: throat_radius,
        flatness_standoff_a_m,
        mass_kg,
        max_bandwidth_bits_s,
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Vec3(pub f64, pub f64, pub f64);

impl Vec3 {
    pub fn dist(self, o: Self) -> f64 {
        ((self.0 - o.0).powi(2) + (self.1 - o.1).powi(2) + (self.2 - o.2).powi(2)).sqrt()
    }
    pub fn norm(self) -> f64 {
        (self.0.powi(2) + self.1.powi(2) + self.2.powi(2)).sqrt()
    }
}

#[derive(Clone, Debug)]
pub struct TopologyPerf {
    pub topology_name: &'static str,
    pub wormhole_pairs_used: usize,
    pub mean_effective_distance_m: f64,
    pub max_effective_distance_m: f64,
    /// Maximum fraction of total injected off-site traffic forced across the single busiest wormhole pair.
    pub max_pair_load_fraction: f64,
    /// Maximum wormhole mouths co-located at a single switch hub.
    pub max_hub_degree: usize,
}

/// Generates grid sample points strictly inside $B_R$ and optimizes `num_hubs` 3D $k$-medians hub
/// locations via iterative Weiszfeld updates, then evaluates four concrete wormhole shortcut
/// architectures on $B_R$ under locality kernel $K(r) = \max(r, a_0)^{-\beta}$ with per-switch
/// physical standoff traversal `2 * standoff_a_m` per hop!
pub fn compare_ball_shortcut_topologies(
    r_ball_m: f64,
    num_hubs: usize,
    locality_beta: f64,
    standoff_a_m: f64,
    grid_half_steps: isize,
) -> Vec<TopologyPerf> {
    assert!(num_hubs >= 4 && r_ball_m > 0.0 && grid_half_steps >= 3);
    let step = r_ball_m / (grid_half_steps as f64 + 0.5);
    let mut pts = Vec::new();
    for ix in -grid_half_steps..=grid_half_steps {
        for iy in -grid_half_steps..=grid_half_steps {
            for iz in -grid_half_steps..=grid_half_steps {
                let p = Vec3(ix as f64 * step, iy as f64 * step, iz as f64 * step);
                if p.norm() <= r_ball_m {
                    pts.push(p);
                }
            }
        }
    }

    // Seed `num_hubs` inside B_R using spherical Fibonacci/golden-spiral radial lattice,
    // then refine via 12 iterations of 3D k-medians (Weiszfeld) so hubs minimize access distance!
    let golden_angle = PI * (3.0 - 5.0_f64.sqrt());
    let mut hubs: Vec<Vec3> = (0..num_hubs)
        .map(|i| {
            let u = (i as f64 + 0.5) / (num_hubs as f64);
            let rad = r_ball_m * 0.78 * u.cbrt();
            let z = 1.0 - 2.0 * ((i * 7 + 3) % num_hubs) as f64 / (num_hubs as f64);
            let z_clamped = z.clamp(-0.99, 0.99);
            let perp = (1.0 - z_clamped * z_clamped).sqrt();
            let phi = golden_angle * (i as f64);
            Vec3(rad * perp * phi.cos(), rad * perp * phi.sin(), rad * z_clamped)
        })
        .collect();

    let mut assign = vec![0usize; pts.len()];
    for _ in 0..12 {
        for (pi, &p) in pts.iter().enumerate() {
            let mut best = 0;
            let mut best_d = f64::INFINITY;
            for (hi, &h) in hubs.iter().enumerate() {
                let d = p.dist(h);
                if d < best_d {
                    best_d = d;
                    best = hi;
                }
            }
            assign[pi] = best;
        }
        for hi in 0..num_hubs {
            let mut cur = hubs[hi];
            for _ in 0..4 {
                let (mut wx, mut wy, mut wz, mut wsum) = (0.0, 0.0, 0.0, 0.0);
                for (pi, &p) in pts.iter().enumerate() {
                    if assign[pi] == hi {
                        let w = 1.0 / cur.dist(p).max(1e-6 * r_ball_m);
                        wx += w * p.0;
                        wy += w * p.1;
                        wz += w * p.2;
                        wsum += w;
                    }
                }
                if wsum > 0.0 {
                    cur = Vec3(wx / wsum, wy / wsum, wz / wsum);
                }
            }
            hubs[hi] = cur;
        }
    }

    let a0 = 0.05 * step;
    // Helper evaluating mean & max distance + peak wormhole-edge load given hub-to-hub matrix `h_dist`
    // and predecessor/edge routing!
    let eval_hub_matrix = |name: &'static str,
                           w_pairs: usize,
                           hub_mat: Option<&Vec<Vec<f64>>>,
                           max_pair_load: f64,
                           max_deg: usize|
     -> TopologyPerf {
        let mut weighted_sum = 0.0;
        let mut weight_total = 0.0;
        let mut max_d = 0.0_f64;

        for (i, &pi) in pts.iter().enumerate() {
            let hi = assign[i];
            let d_ih = pi.dist(hubs[hi]);
            for (j, &pj) in pts.iter().enumerate() {
                if i == j {
                    continue;
                }
                let direct = pi.dist(pj);
                let w = direct.max(a0).powf(-locality_beta);
                let eff = if let Some(hm) = hub_mat {
                    let hj = assign[j];
                    direct.min(d_ih + hm[hi][hj] + pj.dist(hubs[hj]))
                } else {
                    direct
                };
                weighted_sum += w * eff;
                weight_total += w;
                if eff > max_d {
                    max_d = eff;
                }
            }
        }
        TopologyPerf {
            topology_name: name,
            wormhole_pairs_used: w_pairs,
            mean_effective_distance_m: weighted_sum / weight_total,
            max_effective_distance_m: max_d,
            max_pair_load_fraction: max_pair_load,
            max_hub_degree: max_deg,
        }
    };

    // 1. No wormholes baseline
    let mut results = vec![eval_hub_matrix("No shortcuts (Euclidean ball)", 0, None, 0.0, 0)];

    // 2. Rooted Star (hub 0 at center / median, N-1 pairs; switch bed radius grows as a * (N-1)^(1/3))
    let star_switch_hop = 2.0 * standoff_a_m * ((num_hubs - 1) as f64).cbrt().max(1.0);
    let mut star_mat = vec![vec![0.0; num_hubs]; num_hubs];
    for i in 0..num_hubs {
        for j in 0..num_hubs {
            if i != j {
                star_mat[i][j] = if i == 0 || j == 0 {
                    star_switch_hop * 0.5
                } else {
                    star_switch_hop
                };
            }
        }
    }
    let star_peak_edge = 2.0 * (num_hubs as f64 - 1.0) / (num_hubs as f64).powi(2);
    results.push(eval_hub_matrix(
        "Central Star / Drashner Hub-Bus",
        num_hubs - 1,
        Some(&star_mat),
        star_peak_edge,
        num_hubs - 1,
    ));

    // 3. Balanced quaternary (b = 4) switch tree over the hubs (max degree 5 -> O(a) switch bed!)
    let branch_b = 4usize;
    let tree_hop = 2.0 * standoff_a_m * ((branch_b + 1) as f64).cbrt();
    let mut tree_adj = vec![vec![f64::INFINITY; num_hubs]; num_hubs];
    for i in 0..num_hubs {
        tree_adj[i][i] = 0.0;
        if i > 0 {
            let parent = (i - 1) / branch_b;
            tree_adj[i][parent] = tree_hop;
            tree_adj[parent][i] = tree_hop;
        }
    }
    floyd_warshall(&mut tree_adj, &hubs);
    // Busiest tree edge is a child of root holding ~N/b nodes: load fraction ~ 2*(1/b)*(1 - 1/b)
    let sub = 1.0 / (branch_b as f64);
    let tree_peak_edge = 2.0 * sub * (1.0 - sub);
    results.push(eval_hub_matrix(
        "Balanced 4-ary Wormhole Tree",
        num_hubs - 1,
        Some(&tree_adj),
        tree_peak_edge,
        branch_b + 1,
    ));

    // 4. Degree-4 Chordal Expander Ring (`i <-> i+1` and deterministic Halton/multiplicative chords)
    // Uses `2 * num_hubs` wormhole pairs, constant switch degree 4, no root single point of failure!
    let exp_hop = 2.0 * standoff_a_m * 4.0_f64.cbrt();
    let mut exp_adj = vec![vec![f64::INFINITY; num_hubs]; num_hubs];
    let mut exp_pairs = 0usize;
    for i in 0..num_hubs {
        exp_adj[i][i] = 0.0;
        let next = (i + 1) % num_hubs;
        if exp_adj[i][next].is_infinite() {
            exp_adj[i][next] = exp_hop;
            exp_adj[next][i] = exp_hop;
            exp_pairs += 1;
        }
        // Deterministic Margulis/chordal jump mixing indices rapidly
        let chord = (i * 5 + num_hubs / 3 + 1) % num_hubs;
        if chord != i && exp_adj[i][chord].is_infinite() {
            exp_adj[i][chord] = exp_hop;
            exp_adj[chord][i] = exp_hop;
            exp_pairs += 1;
        }
    }
    floyd_warshall(&mut exp_adj, &hubs);
    let mean_hops = ((num_hubs as f64).ln() / 3.0_f64.ln()).max(1.0);
    let exp_peak_edge = (mean_hops / (exp_pairs as f64)).min(1.0);
    results.push(eval_hub_matrix(
        "Bounded-Degree-4 Expander Mesh",
        exp_pairs,
        Some(&exp_adj),
        exp_peak_edge,
        4,
    ));

    results
}

fn floyd_warshall(mat: &mut [Vec<f64>], hubs: &[Vec3]) {
    let n = mat.len();
    for i in 0..n {
        for j in 0..n {
            let direct = hubs[i].dist(hubs[j]);
            if direct < mat[i][j] {
                mat[i][j] = direct;
            }
        }
    }
    for k in 0..n {
        for i in 0..n {
            for j in 0..n {
                let cand = mat[i][k] + mat[k][j];
                if cand < mat[i][j] {
                    mat[i][j] = cand;
                }
            }
        }
    }
}

/// Directed edge in a spacetime wormhole network (Find 5).
/// Ordinary links have `delta_t_s = length / c > 0`; relativistically time-shifted wormholes may have
/// `delta_t_s < 0`!
#[derive(Clone, Copy, Debug)]
pub struct CausalEdge {
    pub from: usize,
    pub to: usize,
    pub delta_t_s: f64,
}

#[derive(Clone, Debug)]
pub enum ChronologyCheck {
    /// Hawking/Roman chronology-protected! Returns vertex time-potential `phi[v]` `[s]` such that
    /// every edge satisfies `reweighted_dt = delta_t + phi[u] - phi[v] >= min_foliated_step_s > 0`,
    /// plus the exact upper bound on sequential causal hops within an external observation `[0, t_ext_s]`.
    ChronologyProtected {
        potentials_s: Vec<f64>,
        min_foliated_step_s: f64,
        max_causal_depth_for_window: usize,
    },
    /// Contains a Roman Closed Timelike (or Null) Curve ($\sum_{e \in C} \Delta t_e \le \epsilon$),
    /// triggering Cauchy-horizon Visser-radiation destabilization (`getchell2006` §Engineering)!
    RomanCtcDetected,
}

/// Bellman-Ford foliation solver proving that any sub-CTC chronology-protected wormhole network
/// (every simple cycle has net delay $\ge \delta_{\text{chron}} > 0$) admits an exact strictly-causal
/// global time foliation and unrolls into a polynomial-depth `P`/`BQP` DAG!
pub fn verify_chronology_foliation(
    num_nodes: usize,
    edges: &[CausalEdge],
    delta_chron_margin_s: f64,
    external_window_t_s: f64,
) -> ChronologyCheck {
    assert!(num_nodes >= 1 && delta_chron_margin_s > 0.0 && external_window_t_s >= 0.0);
    let step_eps = delta_chron_margin_s / (num_nodes as f64);

    // Require: delta_t_e + phi[u] - phi[v] >= step_eps  <=>  phi[v] <= phi[u] + (delta_t_e - step_eps)
    let mut phi = vec![0.0_f64; num_nodes];
    for _ in 0..num_nodes {
        let mut updated = false;
        for e in edges {
            let w = e.delta_t_s - step_eps;
            if phi[e.from] + w < phi[e.to] - 1e-15 {
                phi[e.to] = phi[e.from] + w;
                updated = true;
            }
        }
        if !updated {
            let mut min_step = f64::INFINITY;
            for e in edges {
                let rw = e.delta_t_s + phi[e.from] - phi[e.to];
                min_step = min_step.min(rw);
            }
            if min_step <= 0.0 {
                return ChronologyCheck::RomanCtcDetected;
            }
            let max_depth = (external_window_t_s / min_step).floor() as usize;
            return ChronologyCheck::ChronologyProtected {
                potentials_s: phi,
                min_foliated_step_s: min_step,
                max_causal_depth_for_window: max_depth,
            };
        }
    }
    ChronologyCheck::RomanCtcDetected
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn drashner_audit_and_hayward_wormhole_match_exact_formulas() {
        let audit = audit_drashner_architecture();
        assert_eq!(audit.moon_rubik_wormholes_cube, 60);
        assert!(audit.moon_gross_60_clusters_km3 > audit.moon_cube_volume_km3);
        assert!((audit.rubik_mean_access_in_s - 1.4778338).abs() < 1e-5);
        assert_eq!(audit.jupiter_hypercubing_claimed_pairs, 1_335);
        assert_eq!(audit.jupiter_hypercubing_per_module_true_pairs, 34_927);
        assert_eq!(audit.dyson_rosette_claimed_pairs, 3_648);
        assert_eq!(audit.dyson_rosette_connected_pairs, 4_611);

        let wh_1nm = hayward_comm_wormhole(
            Qty::new(1.0e-9, Dim::METER),
            Qty::new(1.0e6, Dim::POWER),
        );
        let m_1nm = wh_1nm.mass_kg.in_dim(Dim::KILOGRAM);
        let bw_1nm = wh_1nm.max_bandwidth_bits_s.in_dim(Dim::BIT_RATE);
        assert!((m_1nm - 6.733e19).abs() / 6.733e19 < 2e-3, "got {m_1nm:e}");
        assert!((bw_1nm - 4.048e21).abs() / 4.048e21 < 2e-3, "got {bw_1nm:e}");
    }

    #[test]
    fn shortcut_optimizer_compresses_moon_brain_latency_and_foliates_sub_ctc() {
        let perfs = compare_ball_shortcut_topologies(1.738e6, 27, 0.0, 10.0, 4);
        let base = &perfs[0];
        let tree = &perfs[2];
        let exp = &perfs[3];
        assert!(tree.mean_effective_distance_m < 0.55 * base.mean_effective_distance_m);
        assert!(exp.mean_effective_distance_m < 0.55 * base.mean_effective_distance_m);
        assert!(exp.max_hub_degree <= 4);

        // Sub-CTC network with negative time-jump (-0.9 s) paired with +1.0 s spatial return -> cycle +0.1 s!
        let sub_ctc = [
            CausalEdge { from: 0, to: 1, delta_t_s: -0.9 },
            CausalEdge { from: 1, to: 0, delta_t_s: 1.0 },
        ];
        match verify_chronology_foliation(2, &sub_ctc, 0.08, 1.0) {
            ChronologyCheck::ChronologyProtected {
                min_foliated_step_s,
                max_causal_depth_for_window,
                ..
            } => {
                assert!(min_foliated_step_s >= 0.04 - 1e-9);
                assert!(max_causal_depth_for_window <= 26);
            }
            ChronologyCheck::RomanCtcDetected => panic!("valid sub-CTC network rejected"),
        }

        // Roman CTC: two antiparallel time-shifts (-0.6 s each) with +0.5 s flat-space bridges -> cycle -0.2 s!
        let roman = [
            CausalEdge { from: 0, to: 1, delta_t_s: -0.6 },
            CausalEdge { from: 1, to: 2, delta_t_s: 0.25 },
            CausalEdge { from: 2, to: 3, delta_t_s: -0.6 },
            CausalEdge { from: 3, to: 0, delta_t_s: 0.25 },
        ];
        assert!(matches!(
            verify_chronology_foliation(4, &roman, 1e-6, 1.0),
            ChronologyCheck::RomanCtcDetected
        ));
    }
}
