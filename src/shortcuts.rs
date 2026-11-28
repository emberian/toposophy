//! Wormhole shortcut facility-location on a 3-ball (Find 4), Hayward comm-gauge wormhole physics,
//! capacitated multi-commodity routing + throat-sizing SOCP optimization (`clarabel`), and
//! Visser (1992, 1997) chronology-horizon back-reaction makespan bounds (Find 5).

use crate::bounds::smith_photon_bandwidth;
use crate::connectome::scaled_connectome_ball_instance;
use crate::units::{consts::*, Dim, Qty};
use clarabel::algebra::CscMatrix;
use clarabel::solver::{
    DefaultSettingsBuilder, DefaultSolver, IPSolver, SolverStatus, SupportedConeT,
};
use std::f64::consts::PI;

/// Audit of Todd Drashner's *Archailect Architecture* (`eg-article/48eb4e4ee73d4`).
#[derive(Clone, Debug)]
pub struct DrashnerArchitectureAudit {
    pub moon_cube_volume_km3: f64,
    pub moon_sphere_volume_km3: f64,
    pub moon_300km_modules_in_cube: f64,
    pub moon_rubik_wormholes_cube: usize,
    pub moon_gross_60_clusters_km3: f64,
    /// Disjoint axis-aligned $900\;\text{km}$ Rubik-cluster cubes packed inside $R = 1{,}738\;\text{km}$
    /// via shifted two-layer cross `(x,y) in {(0,0),(+-1,0),(0,+-1)}`, `z in {-0.6, 0.4}` (`10` cubes,
    /// max corner radius `1,733.53 km < 1,738 km`, vs. `8` on centered octants and `<= 30` by volume).
    pub moon_packed_900km_cubes_witness: usize,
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
    let r_moon_km = 0.5 * d_moon_km;
    let moon_cube_volume_km3 = d_moon_km.powi(3);
    let moon_sphere_volume_km3 = (PI / 6.0) * d_moon_km.powi(3);
    let s_moon = 300.0_f64;
    let moon_300km_modules_in_cube = 42.0e9 / s_moon.powi(3);
    let moon_rubik_wormholes_cube = (1556.0_f64 / 26.0).ceil() as usize; // 60
    let moon_gross_60_clusters_km3 = 60.0 * 27.0 * s_moon.powi(3); // 4.374e10 > 4.20e10!

    let cluster_side_km = 3.0 * s_moon; // 900 km
    let xy_cross = [(0.0_f64, 0.0_f64), (1.0, 0.0), (-1.0, 0.0), (0.0, 1.0), (0.0, -1.0)];
    let z_layers = [-0.6_f64, 0.4_f64];
    let mut moon_packed_900km_cubes_witness = 0usize;
    for &(cx, cy) in &xy_cross {
        for &cz in &z_layers {
            let max_x = (cx.abs() + 0.5) * cluster_side_km;
            let max_y = (cy.abs() + 0.5) * cluster_side_km;
            let max_z = (cz.abs() + 0.5) * cluster_side_km;
            let corner_r = (max_x * max_x + max_y * max_y + max_z * max_z).sqrt();
            if corner_r <= r_moon_km {
                moon_packed_900km_cubes_witness += 1;
            }
        }
    }

    let mu_cube = 3.0_f64.sqrt() / 8.0 + (2.0 + 3.0_f64.sqrt()).ln() / 4.0 - PI / 48.0;
    let rubik_mean_access_in_s = mu_cube * (81.0 - 1.0) / (27.0 - 1.0);
    let rubik_intercluster_mean_km = 2.0 * rubik_mean_access_in_s * s_moon;
    let rubik_intercluster_max_km = 3.0 * 3.0_f64.sqrt() * s_moon;

    let jupiter_hypercubing_claimed_pairs = 267 * 5; // 1,335
    let jupiter_hypercubing_per_module_true_pairs = 6932 * 5 + 267; // 34,927

    let dyson_rosette_claimed_pairs = 4 * (10 * 24 + 10 * 24 + 9 * 48); // 3,648 (24-edge matching bug)
    let dyson_rosette_connected_pairs = 4 * (10 * 24 + 10 * 48 + 9 * 48) + 3; // 4,611

    DrashnerArchitectureAudit {
        moon_cube_volume_km3,
        moon_sphere_volume_km3,
        moon_300km_modules_in_cube,
        moon_rubik_wormholes_cube,
        moon_gross_60_clusters_km3,
        moon_packed_900km_cubes_witness,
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

/// Throat radius $r_0$ `[m]` and photon capacity $C_H(r_0, P)$ `[bit s^-1]` of a Hayward
/// comm-wormhole ($a = 10^4 r_0 \implies r_0 = \frac{G M}{50 c^2}$) given exotic mass budget
/// `exotic_mass` `[kg]` and throat power `throat_power` `[W]`.
pub fn hayward_throat_from_mass_and_power(
    exotic_mass: Qty,
    throat_power: Qty,
) -> HaywardCommWormhole {
    let _ = exotic_mass.in_dim(Dim::KILOGRAM);
    let _ = throat_power.in_dim(Dim::POWER);
    let r0 = G * exotic_mass / (Qty::scalar(50.0) * C.powi(2));
    let _ = r0.in_dim(Dim::METER);
    hayward_comm_wormhole(r0, throat_power)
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

/// Optimizes `num_hubs` 3D $k$-medians hub locations inside $B_R$ via Weiszfeld updates and returns
/// `(hub_positions_m, mean_processor_to_hub_access_m, cluster_weights)`.
pub fn optimize_ball_weiszfeld_hubs(
    r_ball_m: f64,
    num_hubs: usize,
    grid_half_steps: isize,
) -> (Vec<Vec3>, f64, Vec<f64>) {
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

    let mut access_sum = 0.0;
    let mut counts = vec![0usize; num_hubs];
    for (pi, &p) in pts.iter().enumerate() {
        let hi = assign[pi];
        access_sum += p.dist(hubs[hi]);
        counts[hi] += 1;
    }
    let mean_access = access_sum / (pts.len() as f64);
    let weights = counts
        .into_iter()
        .map(|c| (c as f64) / (pts.len() as f64))
        .collect();
    (hubs, mean_access, weights)
}

/// Unloaded geometric baseline comparator (kept for `main.rs` reporting; for real capacitated
/// congestion and $M/M/1$ queuing see [`solve_capacitated_wormhole_network`] and
/// [`compare_capacitated_connectome_topologies`]).
pub fn compare_ball_shortcut_topologies(
    r_ball_m: f64,
    num_hubs: usize,
    locality_beta: f64,
    standoff_a_m: f64,
    grid_half_steps: isize,
) -> Vec<TopologyPerf> {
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
    let (hubs, _, _) = optimize_ball_weiszfeld_hubs(r_ball_m, num_hubs, grid_half_steps);
    let mut assign = vec![0usize; pts.len()];
    for (pi, &p) in pts.iter().enumerate() {
        assign[pi] = (0..num_hubs)
            .min_by(|&a, &b| p.dist(hubs[a]).partial_cmp(&p.dist(hubs[b])).unwrap())
            .unwrap();
    }

    let a0 = 0.05 * step;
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

    let mut results = vec![eval_hub_matrix("No shortcuts (Euclidean ball)", 0, None, 0.0, 0)];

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
    let sub = 1.0 / (branch_b as f64);
    let tree_peak_edge = 2.0 * sub * (1.0 - sub);
    results.push(eval_hub_matrix(
        "Balanced 4-ary Wormhole Tree",
        num_hubs - 1,
        Some(&tree_adj),
        tree_peak_edge,
        branch_b + 1,
    ));

    let exp_hop = 2.0 * standoff_a_m * 4.0_f64.cbrt();
    let empty_dem = vec![vec![0.0; num_hubs]; num_hubs];
    let exp_edges = build_topology_edges(
        ShortcutTopologyKind::BoundedDegreeExpander,
        &hubs,
        &empty_dem,
    );
    let mut exp_adj = vec![vec![f64::INFINITY; num_hubs]; num_hubs];
    let mut exp_deg = vec![0usize; num_hubs];
    for i in 0..num_hubs {
        exp_adj[i][i] = 0.0;
    }
    for &(u, v) in &exp_edges {
        exp_adj[u][v] = exp_hop;
        exp_adj[v][u] = exp_hop;
        exp_deg[u] += 1;
        exp_deg[v] += 1;
    }
    let exp_pairs = exp_edges.len();
    let exp_max_deg = exp_deg.into_iter().max().unwrap_or(0);
    floyd_warshall(&mut exp_adj, &hubs);
    let mean_hops = ((num_hubs as f64).ln() / 3.0_f64.ln()).max(1.0);
    let exp_peak_edge = (mean_hops / (exp_pairs as f64)).min(1.0);
    results.push(eval_hub_matrix(
        "Bounded-Degree-4 Expander Mesh",
        exp_pairs,
        Some(&exp_adj),
        exp_peak_edge,
        exp_max_deg,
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

// ============================================================================
// DELIVERABLE 2: CAPACITATED MULTI-COMMODITY WORMHOLE ROUTING & THROAT-SIZING
//                CONVEX OPTIMIZER (`clarabel` Nesterov-Todd SOCP)
// ============================================================================

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum ShortcutTopologyKind {
    CentralStar,
    BalancedQuaternaryTree,
    BoundedDegreeExpander,
    ConnectomeSmallWorldTract,
}

impl ShortcutTopologyKind {
    pub fn label(self) -> &'static str {
        match self {
            Self::CentralStar => "Central Star (Drashner Hub-Bus)",
            Self::BalancedQuaternaryTree => "Balanced 4-ary Switch Tree",
            Self::BoundedDegreeExpander => "Bounded-Degree-4 Expander",
            Self::ConnectomeSmallWorldTract => "Connectome-Matched Small-World Tract",
        }
    }
}

/// Physical budget and routing configuration for capacitated wormhole optimization.
#[derive(Clone, Debug)]
pub struct WormholeBudgetConfig {
    /// Total exotic mass budget $\sum_{e=1}^W M_e \le M_{\text{worm}}$ `[kg]`.
    pub total_exotic_mass_kg: Qty,
    /// Total photon carrier power across all wormhole throats $\sum_{e=1}^W P_e \le P_{\text{worm}}$ `[W]`.
    pub total_throat_power_w: Qty,
    /// Maximum local thermal/photon power injectable into mouths co-located at a single switch hub,
    /// expressed as a multiple $\eta_{\text{hub}} \ge 1$ of the uniform per-hub share $P_{\text{worm}} / N_h$:
    /// $\sum_{e \ni h} \frac{1}{2} P_e \le \eta_{\text{hub}} \frac{P_{\text{worm}}}{N_h}$.
    /// Prevents concentrating an entire moon/planet's gigawatts into a single 10-meter cavity!
    pub max_hub_power_over_mean: f64,
    /// Mean coherence packet / message size $b$ `[bit]` entering $M/M/1$ serialization + queueing
    /// delay $\frac{b}{C_e - f_e}$ `[s]`.
    pub packet_size_bits: Qty,
    /// Mean intra-cluster round-trip access distance $2 \bar{d}_{\text{cluster}}$ `[m]` added to
    /// inter-hub transit (`0 m` when evaluating hub-to-hub compartment delay directly).
    pub mean_access_distance_m: Qty,
    /// Whether overflow traffic is allowed to fall back onto slow flat-space optical chords
    /// ($\ell_{uv} / c$). Setting `false` tests pure wormhole bus survivability so latency diverges
    /// to $+\infty$ (`SaturatedInfeasible`) once demand reaches the wormhole cut capacity $D_{\text{crit}}$.
    pub allow_ambient_fallback: bool,
}

#[derive(Clone, Debug)]
pub struct CapacitatedTopologyResult {
    pub topology: ShortcutTopologyKind,
    pub wormhole_pairs: usize,
    pub max_hub_degree: usize,
    /// Exact maximum total demand $D_{\text{crit}}$ `[bit s^-1]` sustainable on the wormhole fabric
    /// (`clarabel` multi-commodity max-concurrent-flow + SOCP power-allocation optimum).
    pub critical_load_bits_s: Qty,
    /// Solved mean end-to-end latency $\bar{T}$ `[s]` (propagation + serialization + $M/M/1$ queue),
    /// or `None` when `total_demand >= critical_load_bits_s` without ambient fallback (`+inf` blowup!).
    pub mean_latency_s: Option<Qty>,
    /// Mean propagation-only component `[s]` of the solved flow.
    pub mean_propagation_s: Option<Qty>,
    /// Mean serialization + $M/M/1$ queueing delay component `[s]` of the solved flow.
    pub mean_queueing_s: Option<Qty>,
    /// Peak throat utilization $\max_e (f_e / C_e) \in [0, 1)$ (`>= 1.0` if saturated).
    pub peak_throat_utilization: f64,
    pub solver_status: String,
}

/// Builds the undirected wormhole edge list `(u, v)` (`u < v`) for each topology on `n` hubs.
pub fn build_topology_edges(
    kind: ShortcutTopologyKind,
    hubs: &[Vec3],
    demand_bits_s: &[Vec<f64>],
) -> Vec<(usize, usize)> {
    let n = hubs.len();
    assert!(n >= 4);
    let mut edges: Vec<(usize, usize)> = Vec::new();
    let add_edge = |a: usize, b: usize, list: &mut Vec<(usize, usize)>| {
        if a == b {
            return;
        }
        let (u, v) = if a < b { (a, b) } else { (b, a) };
        if !list.contains(&(u, v)) {
            list.push((u, v));
        }
    };

    match kind {
        ShortcutTopologyKind::CentralStar => {
            // Hub closest to origin acts as the central switch bed
            let center = (0..n)
                .min_by(|&a, &b| hubs[a].norm().partial_cmp(&hubs[b].norm()).unwrap())
                .unwrap();
            for i in 0..n {
                if i != center {
                    add_edge(center, i, &mut edges);
                }
            }
        }
        ShortcutTopologyKind::BalancedQuaternaryTree => {
            for i in 1..n {
                let parent = (i - 1) / 4;
                add_edge(parent, i, &mut edges);
            }
        }
        ShortcutTopologyKind::BoundedDegreeExpander => {
            let mut deg = vec![0usize; n];
            // 1. Hamiltonian ring (degree 2 everywhere)
            for i in 0..n {
                let j = (i + 1) % n;
                add_edge(i, j, &mut edges);
                deg[i] += 1;
                deg[j] += 1;
            }
            // 2. Deterministic antipodal + golden-step chords capped strictly at degree <= 4
            let strides = [n / 2, (n * 5 + 3) / 13, (n * 3 + 1) / 7, 3];
            for &s in &strides {
                if s == 0 {
                    continue;
                }
                for i in 0..n {
                    let j = (i + s) % n;
                    let (u, v) = if i < j { (i, j) } else { (j, i) };
                    if u != v && deg[u] < 4 && deg[v] < 4 && !edges.contains(&(u, v)) {
                        edges.push((u, v));
                        deg[u] += 1;
                        deg[v] += 1;
                    }
                }
            }
        }
        ShortcutTopologyKind::ConnectomeSmallWorldTract => {
            // Small-world brain connectome architecture (max hub degree <= 5, target <= 2*n pairs):
            // 1. Greedy maximum-traffic spanning tree so all compartments are connected
            // 2. Remaining wormhole pairs (up to 2 * n, matching Expander pair budget!) placed
            //    greedily on the heaviest bidirectional synapse-demand tracts D_{uv} + D_{vu}
            let max_pairs = 2 * n - 2;
            let max_deg = 5usize;
            let mut deg = vec![0usize; n];
            let mut pairs_ranked: Vec<(f64, usize, usize)> = Vec::new();
            for u in 0..n {
                for v in (u + 1)..n {
                    let sym_d = demand_bits_s[u][v] + demand_bits_s[v][u];
                    // Break ties by longer Euclidean span (shortcuts save more delay on long tracts)
                    let score = sym_d + 1e-18 * hubs[u].dist(hubs[v]);
                    pairs_ranked.push((score, u, v));
                }
            }
            pairs_ranked.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());

            // Kruskal maximum-demand degree-bounded spanning forest
            let mut parent: Vec<usize> = (0..n).collect();
            fn find(p: &mut [usize], x: usize) -> usize {
                if p[x] != x {
                    p[x] = find(p, p[x]);
                }
                p[x]
            }
            for &(_, u, v) in &pairs_ranked {
                let ru = find(&mut parent, u);
                let rv = find(&mut parent, v);
                if ru != rv && deg[u] < max_deg && deg[v] < max_deg {
                    edges.push((u, v));
                    deg[u] += 1;
                    deg[v] += 1;
                    parent[ru] = rv;
                }
            }
            // Ensure full connectivity if degree cap skipped any component
            for v in 1..n {
                let r0 = find(&mut parent, 0);
                let rv = find(&mut parent, v);
                if r0 != rv {
                    let u = (0..n)
                        .filter(|&k| find(&mut parent, k) == r0)
                        .min_by_key(|&k| deg[k])
                        .unwrap();
                    add_edge(u, v, &mut edges);
                    deg[u] += 1;
                    deg[v] += 1;
                    parent[rv] = r0;
                }
            }
            // Add top remaining heavy-hitter tracts (bilateral commissures + neck tracts)
            for &(_, u, v) in &pairs_ranked {
                if edges.len() >= max_pairs {
                    break;
                }
                if deg[u] < max_deg && deg[v] < max_deg && !edges.contains(&(u, v)) {
                    edges.push((u, v));
                    deg[u] += 1;
                    deg[v] += 1;
                }
            }
        }
    }
    edges
}

struct ColBuilder {
    n_rows: usize,
    cols: Vec<Vec<(usize, f64)>>,
}

impl ColBuilder {
    fn new(n_rows: usize, n_cols: usize) -> Self {
        Self {
            n_rows,
            cols: vec![Vec::new(); n_cols],
        }
    }

    fn push(&mut self, row: usize, col: usize, val: f64) {
        if val.abs() > 0.0 {
            self.cols[col].push((row, val));
        }
    }

    fn build(mut self) -> CscMatrix<f64> {
        let n_cols = self.cols.len();
        let mut colptr = Vec::with_capacity(n_cols + 1);
        let mut rowval = Vec::new();
        let mut nzval = Vec::new();
        colptr.push(0);
        for col in &mut self.cols {
            col.sort_by_key(|&(r, _)| r);
            // Coalesce duplicate row entries if any
            let mut merged: Vec<(usize, f64)> = Vec::with_capacity(col.len());
            for &(r, v) in col.iter() {
                if let Some(last) = merged.last_mut() {
                    if last.0 == r {
                        last.1 += v;
                        continue;
                    }
                }
                merged.push((r, v));
            }
            for (r, v) in merged {
                if v.abs() > 0.0 {
                    rowval.push(r);
                    nzval.push(v);
                }
            }
            colptr.push(rowval.len());
        }
        CscMatrix::new(self.n_rows, n_cols, colptr, rowval, nzval)
    }
}

/// Solves the joint **multi-commodity throughput + SOCP throat-power allocation** problem in
/// `clarabel` to determine:
/// 1. Optimal throat power allocation $P_e^*$ under $\sum_e P_e \le P_{\text{worm}}$ and per-hub
///    radiator cap $\sum_{e \ni h} \frac{1}{2} P_e \le \eta_{\text{hub}} P_{\text{worm}} / N_h$,
///    using the exact Nesterov–Todd dyadic second-order cone representation of Smith's $P_e^{3/4}$
///    photon bandwidth law ($w_e^2 \le \hat{P}_e \cdot 1$, $\hat{c}_e^2 \le \hat{P}_e \cdot w_e \implies \hat{c}_e \le \hat{P}_e^{3/4}$)!
/// 2. Exact maximum sustainable demand $D_{\text{crit}} = \lambda_{\max} D_{\text{tot}}$ `[bit s^-1]`
///    before the bottleneck wormhole cut saturates ($\rho_{\max} = 1$).
fn solve_throat_capacities_and_critical_load(
    n_hubs: usize,
    wh_edges: &[(usize, usize)],
    exotic_mass_weights: &[f64],
    demand_bits_s: &[Vec<f64>],
    cfg: &WormholeBudgetConfig,
) -> (Vec<f64>, Vec<f64>, Qty) {
    let w = wh_edges.len();
    assert!(w >= 1 && exotic_mass_weights.len() == w);

    let m_tot_kg = cfg.total_exotic_mass_kg.in_dim(Dim::KILOGRAM);
    let p_tot_w = cfg.total_throat_power_w.in_dim(Dim::POWER);
    let p_unit_w = p_tot_w / (w as f64);

    // Reference capacity kappa_e [bit/s] of throat e when powered at P_e = p_unit_w:
    // For variable normalized power x_e = P_e / p_unit_w, exact Smith capacity is kappa_e * x_e^(3/4)!
    let mut kappa_bps = Vec::with_capacity(w);
    let mut r0_m = Vec::with_capacity(w);
    for e in 0..w {
        let m_e = Qty::new(m_tot_kg * exotic_mass_weights[e], Dim::KILOGRAM);
        let wh = hayward_throat_from_mass_and_power(m_e, Qty::new(p_unit_w, Dim::POWER));
        kappa_bps.push(wh.max_bandwidth_bits_s.in_dim(Dim::BIT_RATE));
        r0_m.push(wh.throat_radius_m.in_dim(Dim::METER));
    }
    let c_scale = kappa_bps.iter().copied().fold(0.0_f64, f64::max).max(1.0);

    let d_tot: f64 = demand_bits_s
        .iter()
        .enumerate()
        .map(|(u, row)| {
            row.iter()
                .enumerate()
                .filter(|&(v, _)| u != v)
                .map(|(_, &val)| val)
                .sum::<f64>()
        })
        .sum();

    if d_tot <= 0.0 {
        return (kappa_bps, r0_m, Qty::new(f64::INFINITY, Dim::BIT_RATE));
    }

    // Normalize base demand to sum to 1.0 (in units of c_scale), so lambda * 1.0 * c_scale = D_crit!
    let mut d_unit = vec![vec![0.0; n_hubs]; n_hubs];
    for u in 0..n_hubs {
        for v in 0..n_hubs {
            if u != v {
                d_unit[u][v] = demand_bits_s[u][v] / d_tot;
            }
        }
    }

    // Decision variables x:
    // - [0 .. 2*w*n_hubs): directed commodity flows f_{a, k} >= 0 (2*w arcs: 2*e is u->v, 2*e+1 is v->u)
    // - [2*w*n_hubs .. 2*w*n_hubs + w): normalized throat power p_e = P_e / p_unit_w >= 0
    // - [.. + w): auxiliary w_e >= 0 (w_e <= p_e^(1/2))
    // - [.. + w): normalized capacity z_e >= 0 (z_e <= p_e^(3/4), so C_e = kappa_e * z_e)
    // - [last]: throughput multiplier lambda >= 0 (maximize lambda <=> minimize -lambda)
    let n_arcs = 2 * w;
    let off_f = 0usize;
    let off_p = n_arcs * n_hubs;
    let off_w = off_p + w;
    let off_z = off_w + w;
    let col_lambda = off_z + w;
    let n_vars = col_lambda + 1;

    // Count constraint rows:
    // 1. ZeroConeT: n_hubs * (n_hubs - 1) flow conservation equations:
    //    sum_{in(v)} f^k - sum_{out(v)} f^k - d_unit[k][v] * lambda = 0  (for all k, v != k)
    let n_eq = n_hubs * (n_hubs - 1);
    // 2. NonnegativeConeT:
    //    - n_arcs * n_hubs: f_{a,k} >= 0
    //    - 3 * w: p_e >= 0, w_e >= 0, z_e >= 0
    //    - 1: lambda >= 0
    //    - w: edge capacity sum_k (f_{2e,k} + f_{2e+1,k}) <= (kappa_e / c_scale) * z_e
    //    - 1: total power sum_e p_e <= w  (since p_e = P_e / (P_tot / w))
    //    - n_hubs: per-hub thermal power cap sum_{e ni h} 0.5 * p_e <= eta_hub * (w / n_hubs)
    let n_ineq = n_arcs * n_hubs + 3 * w + 1 + w + 1 + n_hubs;
    // 3. 2 * w SecondOrderConeT(3) blocks for z_e <= p_e^(3/4)
    let n_soc_rows = 6 * w;
    let total_rows = n_eq + n_ineq + n_soc_rows;

    let mut cb = ColBuilder::new(total_rows, n_vars);
    let mut b_vec = vec![0.0; total_rows];
    let mut cones = vec![
        SupportedConeT::ZeroConeT(n_eq),
        SupportedConeT::NonnegativeConeT(n_ineq),
    ];
    for _ in 0..(2 * w) {
        cones.push(SupportedConeT::SecondOrderConeT(3));
    }

    // 1. Flow conservation rows
    let mut r = 0usize;
    for k in 0..n_hubs {
        for v in 0..n_hubs {
            if v == k {
                continue;
            }
            for (e, &(u_e, v_e)) in wh_edges.iter().enumerate() {
                let col_uv = off_f + k * n_arcs + 2 * e;
                let col_vu = off_f + k * n_arcs + 2 * e + 1;
                if v_e == v {
                    cb.push(r, col_uv, 1.0);
                    cb.push(r, col_vu, -1.0);
                } else if u_e == v {
                    cb.push(r, col_vu, 1.0);
                    cb.push(r, col_uv, -1.0);
                }
            }
            if d_unit[k][v] > 0.0 {
                cb.push(r, col_lambda, -d_unit[k][v]);
            }
            r += 1;
        }
    }
    assert_eq!(r, n_eq);

    // 2. Nonnegative orthant rows (A x + s = b, s >= 0  <=>  -A x + b >= 0  <=>  A x <= b)
    // Variable nonnegativity: -x_j + s = 0
    for j in 0..n_vars {
        cb.push(r, j, -1.0);
        r += 1;
    }
    // Edge capacity: sum_k (f_{2e,k} + f_{2e+1,k}) - (kappa_e / c_scale) * z_e <= 0
    for e in 0..w {
        for k in 0..n_hubs {
            cb.push(r, off_f + k * n_arcs + 2 * e, 1.0);
            cb.push(r, off_f + k * n_arcs + 2 * e + 1, 1.0);
        }
        cb.push(r, off_z + e, -(kappa_bps[e] / c_scale));
        r += 1;
    }
    // Total power budget: sum_e p_e <= w
    for e in 0..w {
        cb.push(r, off_p + e, 1.0);
    }
    b_vec[r] = w as f64;
    r += 1;

    // Per-hub local thermal power cap: sum_{e ni h} 0.5 * p_e <= max_hub_power_over_mean * (w / n_hubs)
    let hub_p_cap = cfg.max_hub_power_over_mean * (w as f64) / (n_hubs as f64);
    for h in 0..n_hubs {
        for (e, &(u_e, v_e)) in wh_edges.iter().enumerate() {
            if u_e == h || v_e == h {
                cb.push(r, off_p + e, 0.5);
            }
        }
        b_vec[r] = hub_p_cap;
        r += 1;
    }
    assert_eq!(r, n_eq + n_ineq);

    // 3. Exact dyadic SOCP blocks for z_e <= p_e^(3/4)
    for e in 0..w {
        let cp = off_p + e;
        let cw = off_w + e;
        let cz = off_z + e;
        // Block A: w_e^2 <= p_e * 1  <=>  (p_e + 1, p_e - 1, 2 w_e) in SOC(3)
        cb.push(r, cp, -1.0);
        b_vec[r] = 1.0;
        cb.push(r + 1, cp, -1.0);
        b_vec[r + 1] = -1.0;
        cb.push(r + 2, cw, -2.0);
        b_vec[r + 2] = 0.0;
        r += 3;

        // Block B: z_e^2 <= p_e * w_e  <=>  (p_e + w_e, p_e - w_e, 2 z_e) in SOC(3)
        cb.push(r, cp, -1.0);
        cb.push(r, cw, -1.0);
        cb.push(r + 1, cp, -1.0);
        cb.push(r + 1, cw, 1.0);
        cb.push(r + 2, cz, -2.0);
        r += 3;
    }
    assert_eq!(r, total_rows);

    let p_mat = CscMatrix::zeros((n_vars, n_vars));
    let mut q_vec = vec![0.0; n_vars];
    q_vec[col_lambda] = -1.0;
    // Tiny flow regularization (1e-9) to suppress zero-net cycles without perturbing lambda_max
    for j in 0..(n_arcs * n_hubs) {
        q_vec[j] = 1.0e-9;
    }
    let a_mat = cb.build();

    let settings = DefaultSettingsBuilder::default()
        .verbose(false)
        .tol_gap_abs(1e-10)
        .tol_gap_rel(1e-10)
        .tol_feas(1e-10)
        .build()
        .unwrap();

    let mut solver = DefaultSolver::new(&p_mat, &q_vec, &a_mat, &b_vec, &cones, settings).unwrap();
    solver.solve();

    let sol = &solver.solution.x;
    let lambda_star = sol[col_lambda].max(0.0);
    let crit_bps = lambda_star * c_scale;
    let mut cap_bps = Vec::with_capacity(w);
    for e in 0..w {
        let p_e = sol[off_p + e].max(1e-12);
        cap_bps.push(kappa_bps[e] * p_e.powf(0.75));
    }
    (cap_bps, r0_m, Qty::new(crit_bps, Dim::BIT_RATE))
}

/// Solves the **capacitated multi-commodity wormhole routing + throat-sizing + $M/M/1$ queueing
/// SOCP** (`clarabel`) for `kind` over `hubs` and directed traffic matrix `demand_bits_s`.
///
/// Each wormhole throat $e$ enforces the exact rotated-to-standard Second-Order Cone epigraph:
/// $$u_e (C_e - f_e) \ge C_e \iff \left\| \begin{pmatrix} u_e - (C_e - f_e) \\ 2 \sqrt{C_e} \end{pmatrix} \right\|_2 \le u_e + (C_e - f_e),$$
/// minimizing exact expected end-to-end propagation + serialization + $M/M/1$ queueing delay `[s]`.
pub fn solve_capacitated_wormhole_network(
    kind: ShortcutTopologyKind,
    hubs: &[Vec3],
    demand_bits_s: &[Vec<f64>],
    cfg: &WormholeBudgetConfig,
) -> CapacitatedTopologyResult {
    let n_hubs = hubs.len();
    assert_eq!(demand_bits_s.len(), n_hubs);
    let wh_edges = build_topology_edges(kind, hubs, demand_bits_s);
    let w = wh_edges.len();

    let mut deg = vec![0usize; n_hubs];
    for &(u, v) in &wh_edges {
        deg[u] += 1;
        deg[v] += 1;
    }
    let max_hub_degree = deg.iter().copied().max().unwrap_or(0);

    // Exotic-mass allocation: uniform for fixed-degree symmetric topologies; demand-matched
    // (with 25% uniform floor so every spanning link stays open) for ConnectomeSmallWorldTract.
    let mass_weights: Vec<f64> = if kind == ShortcutTopologyKind::ConnectomeSmallWorldTract {
        let mut raw: Vec<f64> = wh_edges
            .iter()
            .map(|&(u, v)| (demand_bits_s[u][v] + demand_bits_s[v][u]).sqrt())
            .collect();
        let sum_raw: f64 = raw.iter().sum();
        if sum_raw > 0.0 {
            for x in &mut raw {
                *x = 0.25 / (w as f64) + 0.75 * (*x / sum_raw);
            }
            raw
        } else {
            vec![1.0 / (w as f64); w]
        }
    } else {
        vec![1.0 / (w as f64); w]
    };

    // Phase 1: Joint SOCP throat-power allocation + critical load capacity D_crit
    let (cap_bps, r0_m, crit_load) = solve_throat_capacities_and_critical_load(
        n_hubs,
        &wh_edges,
        &mass_weights,
        demand_bits_s,
        cfg,
    );

    let d_tot: f64 = demand_bits_s
        .iter()
        .enumerate()
        .map(|(u, row)| {
            row.iter()
                .enumerate()
                .filter(|&(v, _)| u != v)
                .map(|(_, &val)| val)
                .sum::<f64>()
        })
        .sum();

    let c_mps = C.in_dim(Dim::VELOCITY);
    let access_delay_s = cfg.mean_access_distance_m.in_dim(Dim::METER) / c_mps;
    let pkt_bits = cfg.packet_size_bits.in_dim(Dim::BIT);

    if d_tot <= 0.0 {
        return CapacitatedTopologyResult {
            topology: kind,
            wormhole_pairs: w,
            max_hub_degree,
            critical_load_bits_s: crit_load,
            mean_latency_s: Some(Qty::new(access_delay_s, Dim::SECOND)),
            mean_propagation_s: Some(Qty::new(access_delay_s, Dim::SECOND)),
            mean_queueing_s: Some(Qty::new(0.0, Dim::SECOND)),
            peak_throat_utilization: 0.0,
            solver_status: "ZeroLoad".to_string(),
        };
    }

    // Fast saturation check when ambient flat-space fallback is disabled:
    // M/M/1 queueing requires strictly f_e < C_e on every cut; at D_tot >= 0.99999 * D_crit,
    // steady-state queue length and latency diverge to +infinity!
    let crit_bps = crit_load.in_dim(Dim::BIT_RATE);
    if !cfg.allow_ambient_fallback && d_tot >= crit_bps * (1.0 - 1.0e-5) {
        return CapacitatedTopologyResult {
            topology: kind,
            wormhole_pairs: w,
            max_hub_degree,
            critical_load_bits_s: crit_load,
            mean_latency_s: None,
            mean_propagation_s: None,
            mean_queueing_s: None,
            peak_throat_utilization: d_tot / crit_bps.max(1e-30),
            solver_status: "SaturatedQueueBlowup".to_string(),
        };
    }

    // Phase 2: Exact Multi-Commodity Propagation + M/M/1 Queueing Latency SOCP in `clarabel`!
    // Build directed arc list:
    // - First 2*w arcs are wormhole throats (with standoff traversal length 2 * a_standoff * deg^(1/3))
    // - Optional n_hubs*(n_hubs-1) ambient flat-space arcs of Euclidean length ||x_u - x_v||
    #[derive(Clone, Copy)]
    struct ArcSpec {
        src: usize,
        dst: usize,
        delay_s: f64,
    }
    let mut arcs = Vec::new();
    for (e, &(u, v)) in wh_edges.iter().enumerate() {
        let a_standoff = 1.0e4 * r0_m[e];
        let switch_dist_uv = a_standoff * ((deg[u] as f64).cbrt() + (deg[v] as f64).cbrt());
        let hop_s = switch_dist_uv / c_mps;
        arcs.push(ArcSpec {
            src: u,
            dst: v,
            delay_s: hop_s,
        });
        arcs.push(ArcSpec {
            src: v,
            dst: u,
            delay_s: hop_s,
        });
    }
    if cfg.allow_ambient_fallback {
        for u in 0..n_hubs {
            for v in 0..n_hubs {
                if u != v {
                    arcs.push(ArcSpec {
                        src: u,
                        dst: v,
                        delay_s: hubs[u].dist(hubs[v]) / c_mps,
                    });
                }
            }
        }
    }

    let n_arcs = arcs.len();
    let c_ref = cap_bps.iter().copied().fold(0.0_f64, f64::max).max(d_tot);

    // Variables x:
    // - [0 .. n_hubs * n_arcs): normalized source-commodity flows f_hat_{k, a} = f_{k, a} / c_ref >= 0
    // - [.. + w): normalized residual throat capacity s_hat_e = (C_e - f_e) / c_ref >= 0
    // - [.. + w): M/M/1 epigraph variable u_e >= C_e / (C_e - f_e)  (so u_e - 1 >= f_e / (C_e - f_e))
    let off_f = 0usize;
    let off_s = n_hubs * n_arcs;
    let off_u = off_s + w;
    let n_vars = off_u + w;

    let n_eq = n_hubs * (n_hubs - 1) + w;
    let n_nonneg = n_hubs * n_arcs + w;
    let n_soc_rows = 3 * w;
    let total_rows = n_eq + n_nonneg + n_soc_rows;

    let mut cb = ColBuilder::new(total_rows, n_vars);
    let mut b_vec = vec![0.0; total_rows];
    let mut cones = vec![
        SupportedConeT::ZeroConeT(n_eq),
        SupportedConeT::NonnegativeConeT(n_nonneg),
    ];
    for _ in 0..w {
        cones.push(SupportedConeT::SecondOrderConeT(3));
    }

    // 1a. Commodity flow conservation equalities (v != k)
    let mut r = 0usize;
    for k in 0..n_hubs {
        for v in 0..n_hubs {
            if v == k {
                continue;
            }
            for (a_idx, arc) in arcs.iter().enumerate() {
                let col = off_f + k * n_arcs + a_idx;
                if arc.dst == v {
                    cb.push(r, col, 1.0);
                } else if arc.src == v {
                    cb.push(r, col, -1.0);
                }
            }
            b_vec[r] = demand_bits_s[k][v] / c_ref;
            r += 1;
        }
    }
    // 1b. Throat slack equalities: sum_k (f_hat_{k, 2e} + f_hat_{k, 2e+1}) + s_hat_e = C_e / c_ref
    for e in 0..w {
        for k in 0..n_hubs {
            cb.push(r, off_f + k * n_arcs + 2 * e, 1.0);
            cb.push(r, off_f + k * n_arcs + 2 * e + 1, 1.0);
        }
        cb.push(r, off_s + e, 1.0);
        b_vec[r] = cap_bps[e] / c_ref;
        r += 1;
    }
    assert_eq!(r, n_eq);

    // 2. Nonnegativity: f_hat >= 0 and s_hat >= 0
    for j in 0..(n_hubs * n_arcs + w) {
        cb.push(r, j, -1.0);
        r += 1;
    }
    assert_eq!(r, n_eq + n_nonneg);

    // 3. Exact Second-Order Cone epigraph for every wormhole throat:
    //    ||(u_e - s_hat_e, 2 * sqrt(C_hat_e))||_2 <= u_e + s_hat_e
    //    <=> s_soc = (u_e + s_hat_e, u_e - s_hat_e, 2 * sqrt(C_hat_e)) in SOC(3)
    for e in 0..w {
        let c_hat = cap_bps[e] / c_ref;
        let cu = off_u + e;
        let cs = off_s + e;
        // s_0 = u_e + s_hat_e  => -u_e - s_hat_e + s_0 = 0
        cb.push(r, cu, -1.0);
        cb.push(r, cs, -1.0);
        // s_1 = u_e - s_hat_e  => -u_e + s_hat_e + s_1 = 0
        cb.push(r + 1, cu, -1.0);
        cb.push(r + 1, cs, 1.0);
        // s_2 = 2 * sqrt(c_hat)
        b_vec[r + 2] = 2.0 * c_hat.sqrt();
        r += 3;
    }
    assert_eq!(r, total_rows);

    // Normalize objective vector to O(1) for interior-point conditioning
    let t_ref = (arcs.iter().map(|a| a.delay_s).fold(0.0_f64, f64::max))
        .max(pkt_bits / c_ref)
        .max(1e-12);
    let mut q_vec = vec![0.0; n_vars];
    for k in 0..n_hubs {
        for (a_idx, arc) in arcs.iter().enumerate() {
            q_vec[off_f + k * n_arcs + a_idx] = (arc.delay_s * (c_ref / d_tot)) / t_ref;
        }
    }
    let queue_coeff = (pkt_bits / d_tot) / t_ref;
    for e in 0..w {
        q_vec[off_u + e] = queue_coeff;
    }

    let p_mat = CscMatrix::zeros((n_vars, n_vars));
    let a_mat = cb.build();
    let settings = DefaultSettingsBuilder::default()
        .verbose(false)
        .max_iter(300)
        .tol_gap_abs(1e-10)
        .tol_gap_rel(1e-10)
        .tol_feas(1e-10)
        .build()
        .unwrap();

    let mut solver = DefaultSolver::new(&p_mat, &q_vec, &a_mat, &b_vec, &cones, settings).unwrap();
    solver.solve();

    let status = solver.solution.status;
    let solved_ok = matches!(status, SolverStatus::Solved | SolverStatus::AlmostSolved);
    if !solved_ok {
        return CapacitatedTopologyResult {
            topology: kind,
            wormhole_pairs: w,
            max_hub_degree,
            critical_load_bits_s: crit_load,
            mean_latency_s: None,
            mean_propagation_s: None,
            mean_queueing_s: None,
            peak_throat_utilization: 1.0,
            solver_status: format!("{status:?}"),
        };
    }

    let sol = &solver.solution.x;
    let mut prop_s = access_delay_s;
    for k in 0..n_hubs {
        for (a_idx, arc) in arcs.iter().enumerate() {
            let f_bps = sol[off_f + k * n_arcs + a_idx].max(0.0) * c_ref;
            prop_s += (f_bps / d_tot) * arc.delay_s;
        }
    }

    let mut queue_s = 0.0;
    let mut peak_util = 0.0_f64;
    for e in 0..w {
        let mut f_edge = 0.0;
        for k in 0..n_hubs {
            f_edge += (sol[off_f + k * n_arcs + 2 * e].max(0.0)
                + sol[off_f + k * n_arcs + 2 * e + 1].max(0.0))
                * c_ref;
        }
        let util = (f_edge / cap_bps[e]).clamp(0.0, 1.0);
        peak_util = peak_util.max(util);
        // Evaluate exact SOCP epigraph (u_e - 1) * (b / D_tot)
        let u_val = sol[off_u + e].max(1.0);
        queue_s += (pkt_bits / d_tot) * (u_val - 1.0);
    }

    let total_s = prop_s + queue_s;
    CapacitatedTopologyResult {
        topology: kind,
        wormhole_pairs: w,
        max_hub_degree,
        critical_load_bits_s: crit_load,
        mean_latency_s: Some(Qty::new(total_s, Dim::SECOND)),
        mean_propagation_s: Some(Qty::new(prop_s, Dim::SECOND)),
        mean_queueing_s: Some(Qty::new(queue_s, Dim::SECOND)),
        peak_throat_utilization: peak_util,
        solver_status: format!("{status:?}"),
    }
}

/// Evaluates all four shortcut architectures (`Central Star`, `Balanced 4-ary Tree`,
/// `Bounded-Degree-4 Expander`, `Connectome-Matched Small-World Tract`) on the empirical
/// 19-compartment `MaleCNS` connectome traffic matrix scaled up to a 3D brain ball $B_R$.
pub fn compare_capacitated_connectome_topologies(
    r_ball: Qty,
    total_inter_compartment_bits_s: Qty,
    cfg: &WormholeBudgetConfig,
) -> Vec<CapacitatedTopologyResult> {
    let instance = scaled_connectome_ball_instance(r_ball, total_inter_compartment_bits_s);
    [
        ShortcutTopologyKind::CentralStar,
        ShortcutTopologyKind::BalancedQuaternaryTree,
        ShortcutTopologyKind::BoundedDegreeExpander,
        ShortcutTopologyKind::ConnectomeSmallWorldTract,
    ]
    .into_iter()
    .map(|kind| {
        solve_capacitated_wormhole_network(
            kind,
            &instance.compartment_positions_m,
            &instance.demand_bits_s,
            cfg,
        )
    })
    .collect()
}

// ============================================================================
// DELIVERABLE 3: CHRONOLOGY FOLIATION & VISSER (1992, 1997) SUB-CRITICAL
//                BACK-REACTION MAKESPAN COMPRESSION THEOREM (Find 5)
// ============================================================================

/// Directed edge in a stationary spacetime wormhole network (Find 5).
#[derive(Clone, Copy, Debug)]
pub struct CausalEdge {
    pub from: usize,
    pub to: usize,
    pub delta_t_s: f64,
}

#[derive(Clone, Debug)]
pub enum ChronologyCheck {
    ChronologyProtected {
        potentials_s: Vec<f64>,
        min_foliated_step_s: f64,
        max_causal_depth_for_window: usize,
    },
    RomanCtcDetected,
}

/// Stationary graph potential reweighting (Johnson 1977 / Farkas' lemma): verifies that every
/// simple directed cycle satisfies $\sum_{e \in C} \Delta t_e \ge \delta_{\text{chron}} > 0$
/// and computes vertex clock offsets $\phi$ (`t'(v) = t - phi[v]`) giving strictly forward retimed
/// delays $\widetilde{w}_e = \Delta t_e + \phi(u) - \phi(v) \ge \delta_{\text{chron}} / N > 0$.
///
/// Uses scale-relative tolerances so arbitrarily small chronology margins (down to Planck-scale
/// delays $\ll 10^{-15}\;\text{s}$) are never suppressed by floating-point clamps, and rejects
/// short simple cycles (such as self-loops with $0 < \Delta t_e < \delta_{\text{chron}}$) that
/// would pass a mean-cycle-only $\delta_{\text{chron}} / N$ check.
///
/// For moving subluminal mouth worldlines without staticity and McShane–Whitney $\kappa^*$-Lipschitz
/// foliation certificates, see sister repository `nexus` (`CHRONOLOGY.md`, `proofs/Chronology.lean`).
pub fn verify_chronology_foliation(
    num_nodes: usize,
    edges: &[CausalEdge],
    delta_chron_margin_s: f64,
    external_window_t_s: f64,
) -> ChronologyCheck {
    assert!(num_nodes >= 1 && delta_chron_margin_s > 0.0 && external_window_t_s >= 0.0);
    for e in edges {
        assert!(e.from < num_nodes && e.to < num_nodes);
        if !e.delta_t_s.is_finite() {
            return ChronologyCheck::RomanCtcDetected;
        }
    }
    let step_eps = delta_chron_margin_s / (num_nodes as f64);
    let rel_tol = 1.0e-12 * step_eps;

    let mut phi = vec![0.0_f64; num_nodes];
    let mut converged = false;
    for _ in 0..num_nodes {
        let mut updated = false;
        for e in edges {
            let w = e.delta_t_s - step_eps;
            if phi[e.from] + w < phi[e.to] - rel_tol {
                phi[e.to] = phi[e.from] + w;
                updated = true;
            }
        }
        if !updated {
            converged = true;
            break;
        }
    }
    if !converged {
        return ChronologyCheck::RomanCtcDetected;
    }

    let mut min_step = f64::INFINITY;
    for e in edges {
        let rw = e.delta_t_s + phi[e.from] - phi[e.to];
        min_step = min_step.min(rw);
    }
    if edges.is_empty() {
        return ChronologyCheck::ChronologyProtected {
            potentials_s: phi,
            min_foliated_step_s: step_eps,
            max_causal_depth_for_window: 0,
        };
    }
    if min_step <= 0.0 || min_step + rel_tol < step_eps {
        return ChronologyCheck::RomanCtcDetected;
    }

    // Verify the exact simple-cycle sum condition: every simple directed cycle C must have
    // total coordinate delay sum_{e in C} delta_t_e >= delta_chron_margin_s - N * rel_tol.
    // On positive retimed weights rw_e > 0, branch-and-bound from each start vertex s prunes any
    // partial path whose retimed sum already meets delta_chron_margin_s (since sum_C rw_e == sum_C delta_t_e!).
    let target_slack = delta_chron_margin_s - (num_nodes as f64) * rel_tol;
    let mut adj: Vec<Vec<(usize, f64)>> = vec![Vec::new(); num_nodes];
    for e in edges {
        let rw = e.delta_t_s + phi[e.from] - phi[e.to];
        adj[e.from].push((e.to, rw));
    }
    fn has_short_simple_cycle(
        start: usize,
        u: usize,
        acc_rw: f64,
        limit: f64,
        adj: &[Vec<(usize, f64)>],
        visited: &mut [bool],
    ) -> bool {
        for &(v, rw) in &adj[u] {
            let next_sum = acc_rw + rw;
            if next_sum >= limit {
                continue;
            }
            if v == start {
                return true;
            }
            if v > start && !visited[v] {
                visited[v] = true;
                if has_short_simple_cycle(start, v, next_sum, limit, adj, visited) {
                    return true;
                }
                visited[v] = false;
            }
        }
        false
    }
    let mut visited = vec![false; num_nodes];
    for s in 0..num_nodes {
        visited[s] = true;
        if has_short_simple_cycle(s, s, 0.0, target_slack, &adj, &mut visited) {
            return ChronologyCheck::RomanCtcDetected;
        }
        visited[s] = false;
    }

    let max_depth = (external_window_t_s / min_step).floor() as usize;
    ChronologyCheck::ChronologyProtected {
        potentials_s: phi,
        min_foliated_step_s: min_step,
        max_causal_depth_for_window: max_depth,
    }
}

/// Which physical barrier sets the minimum survivable chronology slack $\delta_{\text{chron}}^*$
/// of an $N$-wormhole Roman ring as $\delta_{\text{chron}} \to 0^+$.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum DominantChronologyBarrier {
    /// Vacuum polarization energy inside throat $|\rho_{\text{vac}}| \frac{4}{3}\pi r_0^3$ reaches
    /// classical exotic support energy $|M_{\text{ex}}| c^2$ (Visser 1992 Eqs. 3.21–3.24).
    ThroatDisruption,
    /// Linearized Einstein metric perturbation $|\delta g_{tt}|$ at mouths reaches $1$
    /// (Visser 1992 Eqs. 4.5–4.6).
    GravitationalBackReaction,
    /// Spherical-throat van Vleck defocusing $\Delta_\gamma = [N / U_{N-1}(1 + \ell/r_0)]^2$
    /// suppresses semiclassical back-reaction all the way down to the Planck reliability horizon
    /// $\sqrt{\ell^2 - c^2 T^2} = \ell_P$ (Visser 1997 Eqs. 6–10).
    PlanckReliabilityHorizon,
}

/// Exact semiclassical + Planck chronology-horizon back-reaction audit for a symmetric $N$-wormhole
/// Roman ring (Visser 1992 `hep-th/9202090`; Visser 1997 `gr-qc/9702043`).
#[derive(Clone, Debug)]
pub struct RomanRingBackreactionAudit {
    pub num_wormholes_n: usize,
    pub inter_mouth_separation_m: Qty,
    /// Exact $\ln \Delta_\gamma = 2 \ln\!\left(\frac{N}{U_{N-1}(1 + \ell/r_0)}\right)$ evaluated via
    /// hyperbolic Chebyshev identity without float underflow.
    pub ln_van_vleck_determinant: f64,
    pub sigma_segment_disruption_m: Qty,
    pub sigma_segment_backreaction_m: Qty,
    pub sigma_segment_planck_m: Qty,
    /// Surviving per-segment synchronous proper spacing $\sigma_1^* = \sqrt{\ell^2 - c^2 T^2}$ `[m]`.
    pub min_survivable_segment_sigma_m: Qty,
    /// Surviving total closed spacelike geodesic length $\sigma_{\text{chron}}^* = N \sigma_1^*$ `[m]`.
    pub min_closed_geodesic_length_m: Qty,
    /// Exact minimum survivable coordinate cycle slack $\delta_{\text{chron}}^* = W(C)^* / c$ `[s]`.
    pub min_survivable_cycle_slack_s: Qty,
    /// Maximum physical makespan compression $\mathcal{S}_{\max} = \frac{2 R_{\text{brain}} / c}{\delta_{\text{chron}}^*}$ `[1]`.
    pub max_makespan_compression: Qty,
    pub dominant_barrier: DominantChronologyBarrier,
}

/// Evaluates $\ln\sinh(y) = y - \ln 2 + \ln(1 - e^{-2y})$ accurately for all $y > 0$ without overflow.
fn ln_sinh_pos(y: f64) -> f64 {
    assert!(y > 0.0);
    if y < 1.0e-4 {
        y.sinh().ln()
    } else {
        y - std::f64::consts::LN_2 + (-(-2.0 * y).exp()).ln_1p()
    }
}

/// Exact natural logarithm of Visser's (1997, Eq. 6) Roman-ring van Vleck determinant:
/// $$\Delta_\gamma(N, r_0, \ell) = \left[ \frac{N}{U_{N-1}(1 + \ell / r_0)} \right]^2,$$
/// using $U_{N-1}(\cosh\theta) = \frac{\sinh(N\theta)}{\sinh\theta}$ for $\cosh\theta = 1 + \ell/r_0 > 1$.
pub fn roman_ring_ln_van_vleck(num_wormholes_n: usize, throat_radius_r0_m: f64, ell_m: f64) -> f64 {
    assert!(num_wormholes_n >= 1 && throat_radius_r0_m > 0.0 && ell_m > 0.0);
    if num_wormholes_n == 1 {
        return 0.0;
    }
    let ratio = ell_m / throat_radius_r0_m;
    // arcosh(1 + ratio) = ln(1 + ratio + sqrt(ratio * (ratio + 2))) — exact for both tiny & huge ratios!
    let theta = if ratio > 1.0e8 {
        ratio.ln() + std::f64::consts::LN_2
    } else {
        (1.0 + ratio + (ratio * (ratio + 2.0)).sqrt()).ln()
    };
    let n_f = num_wormholes_n as f64;
    2.0 * (n_f.ln() + ln_sinh_pos(theta) - ln_sinh_pos(n_f * theta))
}

/// Computes the exact minimum survivable chronology slack $\delta_{\text{chron}}^*$ `[s]` and
/// maximum makespan compression $\mathcal{S}_{\max} = \frac{2 R_{\text{brain}} / c}{\delta_{\text{chron}}^*}$
/// for an $N$-wormhole Roman ring of total ambient perimeter $L_C = N \ell$, throat radius $r_0$,
/// and per-throat classical exotic support mass $M_{\text{ex}}$.
pub fn analyze_roman_ring_backreaction(
    brain_radius: Qty,
    cycle_perimeter_l_c: Qty,
    num_wormholes_n: usize,
    throat_radius_r0: Qty,
    exotic_mass_per_throat: Qty,
    field_constant_c: f64,
) -> RomanRingBackreactionAudit {
    assert!(num_wormholes_n >= 1 && field_constant_c > 0.0);
    let r_brain_m = brain_radius.in_dim(Dim::METER);
    let l_c_m = cycle_perimeter_l_c.in_dim(Dim::METER);
    let r0_m = throat_radius_r0.in_dim(Dim::METER);
    let m_ex_kg = exotic_mass_per_throat.in_dim(Dim::KILOGRAM);
    assert!(r_brain_m > 0.0 && l_c_m > 0.0 && r0_m > 0.0 && m_ex_kg > 0.0);

    let c_val = C.in_dim(Dim::VELOCITY);
    let hbar_val = HBAR.in_dim(Dim::ACTION);
    let g_val = G.in_dim(Dim::int(3, -1, -2, 0, 0, 0));

    let l_planck_m = (hbar_val * g_val / c_val.powi(3)).sqrt();
    let n_f = num_wormholes_n as f64;
    let ell_m = l_c_m / n_f;
    let ln_dv = roman_ring_ln_van_vleck(num_wormholes_n, r0_m, ell_m);
    let r_grav_ex_m = g_val * m_ex_kg / c_val.powi(2);

    // 1. Throat disruption bound (Visser 1992 Eqs. 3.21–3.24):
    //    sigma_{1,disrupt}^6 = (16*pi/3) * C_field * (Delta_gamma / N^4) * l_P^2 * ell^2 * r0^3 / (G M_ex / c^2)
    let ln_sigma_disrupt = (1.0 / 6.0)
        * ((16.0 * PI / 3.0 * field_constant_c).ln()
            + ln_dv
            - 4.0 * n_f.ln()
            + 2.0 * l_planck_m.ln()
            + 2.0 * ell_m.ln()
            + 3.0 * r0_m.ln()
            - r_grav_ex_m.ln());
    let sigma_disrupt_m = ln_sigma_disrupt.exp();

    // 2. Linearized gravitational back-reaction bound |delta g_tt| <= 1 (Visser 1992 Eq. 4.6 + Visser 1997 Eq. 8):
    //    sigma_{1,backreact}^6 = 8*pi * C_field * (Delta_gamma / N^4) * l_P^2 * ell^4
    let ln_sigma_backreact = (1.0 / 6.0)
        * ((8.0 * PI * field_constant_c).ln()
            + ln_dv
            - 4.0 * n_f.ln()
            + 2.0 * l_planck_m.ln()
            + 4.0 * ell_m.ln());
    let sigma_backreact_m = ln_sigma_backreact.exp();

    let (sigma_star_m, barrier) =
        if sigma_disrupt_m >= sigma_backreact_m && sigma_disrupt_m >= l_planck_m {
            (sigma_disrupt_m, DominantChronologyBarrier::ThroatDisruption)
        } else if sigma_backreact_m >= l_planck_m {
            (
                sigma_backreact_m,
                DominantChronologyBarrier::GravitationalBackReaction,
            )
        } else {
            (
                l_planck_m,
                DominantChronologyBarrier::PlanckReliabilityHorizon,
            )
        };

    assert!(
        sigma_star_m < ell_m,
        "inter-mouth spacing ell={ell_m:e} smaller than critical chronology length {sigma_star_m:e}"
    );

    // Cancellation-free exact formula for ell - sqrt(ell^2 - sigma_1^2) = sigma_1^2 / (ell + sqrt(ell^2 - sigma_1^2))
    let denom = ell_m + (ell_m * ell_m - sigma_star_m * sigma_star_m).sqrt();
    let delta_chron_s = n_f * (sigma_star_m * sigma_star_m) / (c_val * denom);

    let inter_mouth_separation_m = Qty::new(ell_m, Dim::METER);
    let sigma_segment_disruption_m = Qty::new(sigma_disrupt_m, Dim::METER);
    let sigma_segment_backreaction_m = Qty::new(sigma_backreact_m, Dim::METER);
    let sigma_segment_planck_m = Qty::new(l_planck_m, Dim::METER);
    let min_survivable_segment_sigma_m = Qty::new(sigma_star_m, Dim::METER);
    let min_closed_geodesic_length_m = Qty::scalar(n_f) * min_survivable_segment_sigma_m;
    let min_survivable_cycle_slack_s = Qty::new(delta_chron_s, Dim::SECOND);
    let max_makespan_compression =
        (Qty::scalar(2.0) * brain_radius / C) / min_survivable_cycle_slack_s;
    let _ = max_makespan_compression.in_dim(Dim::UNITLESS);

    RomanRingBackreactionAudit {
        num_wormholes_n,
        inter_mouth_separation_m,
        ln_van_vleck_determinant: ln_dv,
        sigma_segment_disruption_m,
        sigma_segment_backreaction_m,
        sigma_segment_planck_m,
        min_survivable_segment_sigma_m,
        min_closed_geodesic_length_m,
        min_survivable_cycle_slack_s,
        max_makespan_compression,
        dominant_barrier: barrier,
    }
}

/// Sweeps Roman-ring wormhole count $N \in [1, n_{\max}]$ under a **fixed total ring exotic-mass
/// budget** $M_{\text{ring}}$ (`M_ex(N) = M_ring / N`, Hayward $r_0(N) = \frac{G M_{\text{ex}}(N)}{50 c^2}$)
/// and returns the full curve plus the unique $N^*$ maximizing makespan compression $\mathcal{S}_{\max}(N)$.
pub fn sweep_optimal_roman_ring(
    brain_radius: Qty,
    cycle_perimeter_l_c: Qty,
    total_ring_exotic_mass: Qty,
    field_constant_c: f64,
    n_max: usize,
) -> (usize, Vec<RomanRingBackreactionAudit>) {
    assert!(n_max >= 1);
    let mut curve = Vec::with_capacity(n_max);
    let mut best_idx = 0usize;
    let mut best_comp = -1.0_f64;

    for n in 1..=n_max {
        let m_per = total_ring_exotic_mass / Qty::scalar(n as f64);
        let wh = hayward_throat_from_mass_and_power(m_per, Qty::new(1.0e6, Dim::POWER));
        let audit = analyze_roman_ring_backreaction(
            brain_radius,
            cycle_perimeter_l_c,
            n,
            wh.throat_radius_m,
            m_per,
            field_constant_c,
        );
        let comp = audit.max_makespan_compression.in_dim(Dim::UNITLESS);
        if comp > best_comp {
            best_comp = comp;
            best_idx = n - 1;
        }
        curve.push(audit);
    }
    (curve[best_idx].num_wormholes_n, curve)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn drashner_audit_and_hayward_wormhole_match_exact_formulas() {
        let audit = audit_drashner_architecture();
        assert_eq!(audit.moon_rubik_wormholes_cube, 60);
        assert!(audit.moon_gross_60_clusters_km3 > audit.moon_cube_volume_km3);
        assert_eq!(audit.moon_packed_900km_cubes_witness, 10);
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

        // Regression tests from blinded audit:
        // 1. N = 25 hubs must have actual BoundedDegreeExpander max_hub_degree <= 4
        let perfs25 = compare_ball_shortcut_topologies(1.738e6, 25, 0.0, 10.0, 4);
        assert!(perfs25[3].max_hub_degree <= 4);

        // 2. Self-loop of +0.75 s on N = 2 with required simple-cycle slack delta = 1.0 s must fail
        let short_loop = [CausalEdge { from: 0, to: 0, delta_t_s: 0.75 }];
        assert!(matches!(
            verify_chronology_foliation(2, &short_loop, 1.0, 10.0),
            ChronologyCheck::RomanCtcDetected
        ));

        // 3. Sub-femtosecond / Planck-regime cycle (-1e-20 s + 3e-20 s = +2e-20 s >= 1e-20 s) must pass
        let tiny_sub_ctc = [
            CausalEdge { from: 0, to: 1, delta_t_s: -1.0e-20 },
            CausalEdge { from: 1, to: 0, delta_t_s: 3.0e-20 },
        ];
        match verify_chronology_foliation(2, &tiny_sub_ctc, 1.0e-20, 1.0e-18) {
            ChronologyCheck::ChronologyProtected { min_foliated_step_s, .. } => {
                assert!(min_foliated_step_s >= 0.5e-20 * (1.0 - 1e-9));
            }
            ChronologyCheck::RomanCtcDetected => {
                panic!("sub-1e-15 s chronology-protected network falsely rejected")
            }
        }
    }

    #[test]
    fn clarabel_socp_breaks_unloaded_tie_and_saturates_star_before_expander_and_connectome_tract() {
        // Moon-brain scale (R = 2,000 km) with MaleCNS empirical 19-compartment connectome traffic:
        // Total exotic mass = 2e21 kg (~28% of S3 mass), total throat power = 20 MW,
        // per-hub thermal dissipation cap = 2.0x mean share, packet size = 1e16 bits.
        let r_moon = Qty::new(2.0e6, Dim::METER);
        let cfg = WormholeBudgetConfig {
            total_exotic_mass_kg: Qty::new(2.0e21, Dim::KILOGRAM),
            total_throat_power_w: Qty::new(2.0e7, Dim::POWER),
            max_hub_power_over_mean: 2.0,
            packet_size_bits: Qty::new(1.0e19, Dim::BIT),
            mean_access_distance_m: Qty::new(2.5e5, Dim::METER),
            allow_ambient_fallback: false,
        };

        // Probe critical loads first using a light demand
        let light = compare_capacitated_connectome_topologies(
            r_moon,
            Qty::new(1.0e21, Dim::BIT_RATE),
            &cfg,
        );
        let star_crit = light[0].critical_load_bits_s.in_dim(Dim::BIT_RATE);
        let tree_crit = light[1].critical_load_bits_s.in_dim(Dim::BIT_RATE);
        let exp_crit = light[2].critical_load_bits_s.in_dim(Dim::BIT_RATE);
        let tract_crit = light[3].critical_load_bits_s.in_dim(Dim::BIT_RATE);

        assert!(
            star_crit < exp_crit && tree_crit < exp_crit,
            "expected Star ({star_crit:e}) and Tree ({tree_crit:e}) to saturate below Expander ({exp_crit:e})"
        );
        assert!(
            tract_crit > star_crit * 2.0 && tract_crit > tree_crit * 1.5,
            "expected Connectome-Matched Tract ({tract_crit:e}) to beat Star ({star_crit:e}) and Tree ({tree_crit:e})"
        );

        // Evaluate exactly at D = 1.15 * D_crit(Star): Central Star blows up to None (+inf),
        // while Bounded-Degree Expander and Connectome-Matched Tract remain finite & uncongested!
        let probe_load = Qty::new(1.15 * star_crit, Dim::BIT_RATE);
        let loaded = compare_capacitated_connectome_topologies(r_moon, probe_load, &cfg);
        assert!(
            loaded[0].mean_latency_s.is_none(),
            "Central Star must blow up above its critical load"
        );
        let exp_lat = loaded[2]
            .mean_latency_s
            .expect("Expander remains feasible above Star blowup")
            .in_dim(Dim::SECOND);
        let tract_lat = loaded[3]
            .mean_latency_s
            .expect("Connectome-Matched Tract remains feasible above Star blowup")
            .in_dim(Dim::SECOND);
        assert!(exp_lat.is_finite() && exp_lat > 0.0);
        assert!(
            tract_lat < exp_lat,
            "Connectome-Matched Tract ({tract_lat:e} s) should achieve lower latency on MaleCNS traffic than generic Expander ({exp_lat:e} s)"
        );

        // Also test on the 27-hub 3D Weiszfeld ball to verify no artificial 3-way tie under load!
        let (hubs27, mean_acc, weights27) = optimize_ball_weiszfeld_hubs(1.738e6, 27, 4);
        let mut dem27 = vec![vec![0.0; 27]; 27];
        let mut raw_sum = 0.0;
        for u in 0..27 {
            for v in 0..27 {
                if u != v {
                    let w = weights27[u] * weights27[v] * hubs27[u].dist(hubs27[v]).powf(-1.5);
                    dem27[u][v] = w;
                    raw_sum += w;
                }
            }
        }
        let cfg27 = WormholeBudgetConfig {
            mean_access_distance_m: Qty::new(2.0 * mean_acc, Dim::METER),
            ..cfg
        };
        let star27_probe = solve_capacitated_wormhole_network(
            ShortcutTopologyKind::CentralStar,
            &hubs27,
            &dem27,
            &cfg27,
        );
        let s27_crit = star27_probe.critical_load_bits_s.in_dim(Dim::BIT_RATE);
        // Scale dem27 to 0.92 * Star critical load: Star M/M/1 queue surges sharply above Expander!
        for row in &mut dem27 {
            for val in row {
                *val *= (0.92 * s27_crit) / raw_sum;
            }
        }
        let star27 = solve_capacitated_wormhole_network(
            ShortcutTopologyKind::CentralStar,
            &hubs27,
            &dem27,
            &cfg27,
        );
        let exp27 = solve_capacitated_wormhole_network(
            ShortcutTopologyKind::BoundedDegreeExpander,
            &hubs27,
            &dem27,
            &cfg27,
        );
        let t_star27 = star27.mean_latency_s.unwrap().in_dim(Dim::SECOND);
        let t_exp27 = exp27.mean_latency_s.unwrap().in_dim(Dim::SECOND);
        assert!(
            t_star27 > 1.25 * t_exp27,
            "92%-loaded Star ({t_star27:e} s) must break unloaded tie and lag Expander ({t_exp27:e} s)"
        );
    }

    #[test]
    fn visser_roman_ring_suppresses_backreaction_to_unique_planck_optimum_n_star() {
        // Moon-brain (R = 2,000 km, ring perimeter L_C = 4,000 km), total ring exotic mass = 6e20 kg
        let r_brain = Qty::new(2.0e6, Dim::METER);
        let l_c = Qty::new(4.0e6, Dim::METER);
        let m_ring = Qty::new(6.0e20, Dim::KILOGRAM);

        let (n_star, curve) = sweep_optimal_roman_ring(r_brain, l_c, m_ring, 1.0e-2, 16);
        let r1 = &curve[0]; // N = 1 synchronous loop
        let r2 = &curve[1]; // N = 2 two-wormhole Roman loop
        let r_opt = &curve[n_star - 1];
        let r16 = &curve[15];

        // At N = 1, van Vleck = 1 (ln = 0) and gravitational back-reaction stops far above l_P!
        assert!(r1.ln_van_vleck_determinant.abs() < 1e-12);
        assert_eq!(
            r1.dominant_barrier,
            DominantChronologyBarrier::GravitationalBackReaction
        );
        assert!(
            r1.min_survivable_segment_sigma_m.val > 1.0e20 * r1.sigma_segment_planck_m.val
        );

        // At N = 2, Chebyshev U_1(1 + l/r0) = 2(1 + l/r0) suppresses back-reaction by orders of magnitude!
        assert!(
            r2.min_survivable_cycle_slack_s.val < 1.0e-8 * r1.min_survivable_cycle_slack_s.val
        );

        // Unique optimum N* in 5..=10 reaches the Planck reliability horizon, beating both N=1 and N=16!
        assert!(
            (5..=10).contains(&n_star),
            "expected optimal Roman ring N* in 5..=10, got {n_star}"
        );
        assert_eq!(
            r_opt.dominant_barrier,
            DominantChronologyBarrier::PlanckReliabilityHorizon
        );
        assert!(r_opt.max_makespan_compression.val > 1.0e40 * r1.max_makespan_compression.val);
        // Past N*, adding extra hops grows Planck slack as N^2, strictly reducing S_max!
        assert!(r_opt.max_makespan_compression.val > r16.max_makespan_compression.val * 2.0);
    }
}
