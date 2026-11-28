//! Empirical 165,122-neuron adult male *Drosophila* CNS connectome (`MaleCNS v1.0`)
//! spatial locality, cervical-connective bisection, causal-cone latencies, and
//! 3D brain-ball traffic scaling (`simulations/connectome/analyze_malecns.py`).

use crate::shortcuts::Vec3;
use crate::units::{Dim, Qty};
use serde::Deserialize;
use std::collections::BTreeMap;
use std::sync::OnceLock;

const RAW_MALECNS_JSON: &str = include_str!("../simulations/connectome/malecns_summary.json");

#[derive(Clone, Debug, Deserialize)]
pub struct MaleCnsSummary {
    pub dataset: DatasetMeta,
    pub populations: BTreeMap<String, usize>,
    pub executive_bottleneck: ExecutiveBottleneck,
    pub compartments: Vec<AnatomicalCompartment>,
    pub compartment_euclidean_um: Vec<Vec<f64>>,
    pub compartment_tract_um: Vec<Vec<f64>>,
    pub compartment_synapses: Vec<Vec<u64>>,
    pub compartment_edges: Vec<Vec<u64>>,
    pub spatial_locality: SpatialLocalitySummary,
    pub latency_runs: BTreeMap<String, LatencyRun>,
    pub behavioral_clocks_and_disunity: BehavioralDisunitySummary,
    pub elapsed_analysis_seconds: f64,
}

#[derive(Clone, Debug, Deserialize)]
pub struct DatasetMeta {
    pub name: String,
    pub doi: String,
    pub neurons: usize,
    pub directed_edges: usize,
    pub total_synapses: u64,
    pub bounding_neuraxis_span_um: f64,
    pub effective_3d_equivalent_radius_um: f64,
}

#[derive(Clone, Debug, Deserialize)]
pub struct ExecutiveBottleneck {
    pub neck_neurons_total: usize,
    pub descending_neurons: usize,
    pub ascending_neurons: usize,
    pub cx_plus_mbon_plus_dan: usize,
    pub executive_fraction_of_cns: f64,
}

#[derive(Clone, Debug, Deserialize)]
pub struct AnatomicalCompartment {
    pub index: usize,
    pub id: String,
    pub region: String,
    pub zone: String,
    pub side: String,
    pub xyz_um: [f64; 3],
    pub r_local_um: f64,
    pub neuron_count: usize,
}

#[derive(Clone, Debug, Deserialize)]
pub struct SpatialLocalitySummary {
    pub intra_compartment_synapses: u64,
    pub intra_compartment_fraction: f64,
    pub brain_internal_synapses: u64,
    pub brain_internal_fraction: f64,
    pub vnc_internal_synapses: u64,
    pub vnc_internal_fraction: f64,
    pub brain_to_vnc_descending_synapses: u64,
    pub vnc_to_brain_ascending_synapses: u64,
    pub cervical_neck_bisection_synapses: u64,
    pub cervical_neck_bisection_fraction: f64,
    pub bilateral_commissural_lr_synapses: u64,
    pub bilateral_commissural_lr_fraction: f64,
    pub mean_synapse_tract_distance_um: f64,
    pub mean_synapse_euclidean_distance_um: f64,
    pub distance_histogram: Vec<DistanceBin>,
    pub model_fits: LocalityModelFits,
}

#[derive(Clone, Debug, Deserialize)]
pub struct DistanceBin {
    pub d_min_um: f64,
    pub d_max_um: f64,
    pub synapses: u64,
    pub synapse_fraction: f64,
    pub edges: u64,
}

#[derive(Clone, Debug, Deserialize)]
pub struct LocalityModelFits {
    pub num_nonzero_compartment_pairs: usize,
    pub power_law: PowerLawFit,
    pub exponential: ExponentialFit,
    pub two_component_mixture: TwoComponentMixtureFit,
}

#[derive(Clone, Debug, Deserialize)]
pub struct PowerLawFit {
    pub beta: f64,
    pub scale_c: f64,
    pub log_r2: f64,
    pub log_rmse: f64,
    pub aic: f64,
}

#[derive(Clone, Debug, Deserialize)]
pub struct ExponentialFit {
    pub d0_um: f64,
    pub scale_a: f64,
    pub log_r2: f64,
    pub log_rmse: f64,
    pub aic: f64,
}

#[derive(Clone, Debug, Deserialize)]
pub struct TwoComponentMixtureFit {
    pub a_local: f64,
    pub d_local_um: f64,
    pub a_tract: f64,
    pub d_tract_um: f64,
    pub log_r2: f64,
    pub log_rmse: f64,
    pub aic: f64,
}

#[derive(Clone, Debug, Deserialize)]
pub struct LatencyRun {
    pub v_axon_m_s: f64,
    pub tau_syn_ms: f64,
    pub min_synapses: usize,
    pub retained_edges: usize,
    pub hops_from_sensory: BTreeMap<String, HopStats>,
    pub multi_source_pathways: BTreeMap<String, BTreeMap<String, QuantileSummary>>,
    pub single_neuron_causal_cone: SingleNeuronConeSummary,
    pub round_trip_latencies: RoundTripSummary,
}

#[derive(Clone, Debug, Deserialize)]
pub struct HopStats {
    pub min_hops: usize,
    pub median_hops: f64,
    pub p90_hops: f64,
    pub mean_hops: f64,
}

#[derive(Clone, Debug, Deserialize)]
pub struct QuantileSummary {
    pub reachable_count: usize,
    pub total_count: usize,
    #[serde(default)]
    pub reachable_fraction: f64,
    #[serde(default)]
    pub min_ms: f64,
    #[serde(default)]
    pub mean_ms: f64,
    #[serde(default)]
    pub max_ms: f64,
    #[serde(default)]
    pub p01_ms: f64,
    #[serde(default)]
    pub p05_ms: f64,
    #[serde(default)]
    pub p10_ms: f64,
    #[serde(default)]
    pub p25_ms: f64,
    #[serde(default)]
    pub p50_ms: f64,
    #[serde(default)]
    pub p75_ms: f64,
    #[serde(default)]
    pub p90_ms: f64,
    #[serde(default)]
    pub p99_ms: f64,
}

#[derive(Clone, Debug, Deserialize)]
pub struct SingleNeuronConeSummary {
    pub active_seeds: usize,
    pub mean_reachable_fraction: f64,
    pub t_cone_50pct_median_ms: Option<f64>,
    pub t_cone_50pct_p90_ms: Option<f64>,
    pub t_cone_90pct_median_ms: Option<f64>,
    pub t_cone_90pct_p90_ms: Option<f64>,
    pub t_cone_99pct_median_ms: Option<f64>,
    pub t_cone_99pct_p90_ms: Option<f64>,
}

#[derive(Clone, Debug, Deserialize)]
pub struct RoundTripSummary {
    pub core_pairwise_rtt: QuantileSummary,
    pub head_tail_ol_to_caudal_vnc_rtt: QuantileSummary,
    pub executive_sensorimotor_loop_ms: f64,
    pub proprioceptive_cx_motor_closed_loop_ms: f64,
}

#[derive(Clone, Debug, Deserialize)]
pub struct BehavioralDisunitySummary {
    pub wingbeat_period_ms: f64,
    pub haltere_escape_reflex_ms: f64,
    pub visual_saccade_decision_ms: f64,
    pub olfactory_consolidation_ms: f64,
    pub xi_wingbeat_w5_core_p90: f64,
    pub xi_wingbeat_w5_head_tail_median: f64,
    pub xi_wingbeat_w1_core_p90: f64,
    pub xi_wingbeat_w1_head_tail_median: f64,
    pub xi_saccade_w5_core_p90: f64,
}

/// Returns the parsed `MaleCNS v1.0` empirical summary (`165,122` neurons, `25,563,197` edges,
/// `124,025,046` synapses).
pub fn malecns_summary() -> &'static MaleCnsSummary {
    static SUMMARY: OnceLock<MaleCnsSummary> = OnceLock::new();
    SUMMARY.get_or_init(|| {
        serde_json::from_str(RAW_MALECNS_JSON)
            .expect("valid simulations/connectome/malecns_summary.json")
    })
}

/// Empirical `MaleCNS` 19-compartment geometry and directed inter-compartment traffic matrix
/// embedded and scaled up to a 3D brain ball $B_R$.
#[derive(Clone, Debug)]
pub struct ScaledConnectomeBall {
    pub radius_m: Qty,
    pub compartment_labels: Vec<String>,
    pub compartment_positions_m: Vec<Vec3>,
    pub neuron_weights: Vec<f64>,
    /// Directed inter-compartment traffic demand $D_{uv}$ `[bit s^-1]` (`D_{uu} = 0`),
    /// summing to `total_inter_compartment_bits_s`.
    pub demand_bits_s: Vec<Vec<f64>>,
    pub total_inter_compartment_bits_s: Qty,
    /// Fraction of all `124,025,046` connectome synapses that remain strictly inside their local
    /// anatomical compartment (`~75-85%`) and never traverse inter-hub buses.
    pub intra_compartment_synapse_fraction: f64,
    /// Fraction of all synapses crossing the cervical neck connective (`Brain <-> VNC`).
    pub cervical_neck_bisection_fraction: f64,
}

/// Embeds the 19 `MaleCNS` anatomical compartments inside a 3D ball $B_R$ (re-centered at the
/// neuron-weighted CNS centroid and scaled so the furthest compartment sits at `0.88 * R`),
/// and scales the empirical off-diagonal synapse matrix $S_{uv}$ to `total_inter_compartment_bits_s`.
pub fn scaled_connectome_ball_instance(
    r_ball: Qty,
    total_inter_compartment_bits_s: Qty,
) -> ScaledConnectomeBall {
    let r_m = r_ball.in_dim(Dim::METER);
    let total_bps = total_inter_compartment_bits_s.in_dim(Dim::BIT_RATE);
    assert!(r_m > 0.0 && total_bps >= 0.0);

    let s = malecns_summary();
    let n_c = s.compartments.len();
    let total_neurons = s.dataset.neurons as f64;

    let mut cx = 0.0;
    let mut cy = 0.0;
    let mut cz = 0.0;
    for c in &s.compartments {
        let w = (c.neuron_count as f64) / total_neurons;
        cx += w * c.xyz_um[0];
        cy += w * c.xyz_um[1];
        cz += w * c.xyz_um[2];
    }

    let mut max_rad_um = 0.0_f64;
    for c in &s.compartments {
        let dx = c.xyz_um[0] - cx;
        let dy = c.xyz_um[1] - cy;
        let dz = c.xyz_um[2] - cz;
        max_rad_um = max_rad_um.max((dx * dx + dy * dy + dz * dz).sqrt());
    }
    let scale_m_per_um = (0.88 * r_m) / max_rad_um.max(1.0);

    let mut positions = Vec::with_capacity(n_c);
    let mut labels = Vec::with_capacity(n_c);
    let mut n_weights = Vec::with_capacity(n_c);
    for c in &s.compartments {
        labels.push(c.id.clone());
        n_weights.push((c.neuron_count as f64) / total_neurons);
        positions.push(Vec3(
            (c.xyz_um[0] - cx) * scale_m_per_um,
            (c.xyz_um[1] - cy) * scale_m_per_um,
            (c.xyz_um[2] - cz) * scale_m_per_um,
        ));
    }

    let mut off_diag_syn: u64 = 0;
    for u in 0..n_c {
        for v in 0..n_c {
            if u != v {
                off_diag_syn += s.compartment_synapses[u][v];
            }
        }
    }

    let mut demand = vec![vec![0.0; n_c]; n_c];
    if off_diag_syn > 0 && total_bps > 0.0 {
        let inv = total_bps / (off_diag_syn as f64);
        for u in 0..n_c {
            for v in 0..n_c {
                if u != v {
                    demand[u][v] = (s.compartment_synapses[u][v] as f64) * inv;
                }
            }
        }
    }

    ScaledConnectomeBall {
        radius_m: r_ball,
        compartment_labels: labels,
        compartment_positions_m: positions,
        neuron_weights: n_weights,
        demand_bits_s: demand,
        total_inter_compartment_bits_s,
        intra_compartment_synapse_fraction: s.spatial_locality.intra_compartment_fraction,
        cervical_neck_bisection_fraction: s.spatial_locality.cervical_neck_bisection_fraction,
    }
}

/// Units-checked summary of *Drosophila* `MaleCNS` causal latencies vs. measured behavioral clocks.
#[derive(Clone, Debug)]
pub struct FlyDisunityAudit {
    pub fast_reflex_haltere_to_wing_s: Qty,
    pub fast_reflex_proprio_to_leg_s: Qty,
    pub executive_sensorimotor_loop_s: Qty,
    pub head_tail_rtt_median_s: Qty,
    pub core_p90_rtt_s: Qty,
    pub wingbeat_period_s: Qty,
    pub visual_saccade_clock_s: Qty,
    pub xi_wingbeat_head_tail: Qty,
    pub xi_wingbeat_core_p90: Qty,
    pub xi_saccade_core_p90: Qty,
}

/// Audits the `MaleCNS v1.0` pathway latencies (`run_key`, e.g. `"baseline_reliable_w5"` or
/// `"baseline_all_edges"`) against *Drosophila* flight and decision clocks with exact SI units.
pub fn audit_malecns_causal_disunity(run_key: &str) -> FlyDisunityAudit {
    let s = malecns_summary();
    let run = s
        .latency_runs
        .get(run_key)
        .unwrap_or_else(|| panic!("missing latency run {run_key}"));

    let haltere_wing_ms = run.multi_source_pathways["haltere_sensory"]["wing_motor"].p50_ms;
    let proprio_leg_ms = run.multi_source_pathways["leg_proprioceptive"]["leg_motor"].p50_ms;
    let exec_loop_ms = run.round_trip_latencies.executive_sensorimotor_loop_ms;
    let head_tail_ms = run
        .round_trip_latencies
        .head_tail_ol_to_caudal_vnc_rtt
        .p50_ms;
    let core_p90_ms = run.round_trip_latencies.core_pairwise_rtt.p90_ms;

    let fast_reflex_haltere_to_wing_s = Qty::new(1e-3 * haltere_wing_ms, Dim::SECOND);
    let fast_reflex_proprio_to_leg_s = Qty::new(1e-3 * proprio_leg_ms, Dim::SECOND);
    let executive_sensorimotor_loop_s = Qty::new(1e-3 * exec_loop_ms, Dim::SECOND);
    let head_tail_rtt_median_s = Qty::new(1e-3 * head_tail_ms, Dim::SECOND);
    let core_p90_rtt_s = Qty::new(1e-3 * core_p90_ms, Dim::SECOND);
    let wingbeat_period_s = Qty::new(
        1e-3 * s.behavioral_clocks_and_disunity.wingbeat_period_ms,
        Dim::SECOND,
    );
    let visual_saccade_clock_s = Qty::new(
        1e-3 * s.behavioral_clocks_and_disunity.visual_saccade_decision_ms,
        Dim::SECOND,
    );

    let xi_wingbeat_head_tail = head_tail_rtt_median_s / wingbeat_period_s;
    let xi_wingbeat_core_p90 = core_p90_rtt_s / wingbeat_period_s;
    let xi_saccade_core_p90 = core_p90_rtt_s / visual_saccade_clock_s;
    let _ = xi_wingbeat_head_tail.in_dim(Dim::UNITLESS);
    let _ = xi_wingbeat_core_p90.in_dim(Dim::UNITLESS);
    let _ = xi_saccade_core_p90.in_dim(Dim::UNITLESS);

    FlyDisunityAudit {
        fast_reflex_haltere_to_wing_s,
        fast_reflex_proprio_to_leg_s,
        executive_sensorimotor_loop_s,
        head_tail_rtt_median_s,
        core_p90_rtt_s,
        wingbeat_period_s,
        visual_saccade_clock_s,
        xi_wingbeat_head_tail,
        xi_wingbeat_core_p90,
        xi_saccade_core_p90,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn malecns_compartment_partition_conserves_all_neurons_edges_and_synapses() {
        let s = malecns_summary();
        assert_eq!(s.dataset.neurons, 165_122);
        assert_eq!(s.dataset.directed_edges, 25_563_197);
        assert_eq!(s.dataset.total_synapses, 124_025_046);
        assert_eq!(s.compartments.len(), 19);

        let sum_neurons: usize = s.compartments.iter().map(|c| c.neuron_count).sum();
        assert_eq!(sum_neurons, 165_122);

        let sum_edges: u64 = s
            .compartment_edges
            .iter()
            .flat_map(|r| r.iter())
            .copied()
            .sum();
        assert_eq!(sum_edges, 25_563_197);

        let sum_synapses: u64 = s
            .compartment_synapses
            .iter()
            .flat_map(|r| r.iter())
            .copied()
            .sum();
        assert_eq!(sum_synapses, 124_025_046);

        let hist_synapses: u64 = s
            .spatial_locality
            .distance_histogram
            .iter()
            .map(|b| b.synapses)
            .sum();
        assert_eq!(hist_synapses, 124_025_046);
    }

    #[test]
    fn malecns_exhibits_local_microcircuit_dominance_neck_bottleneck_and_wingbeat_disunity() {
        let s = malecns_summary();
        // Majority of synapses are strictly intra-compartment, while a sparse neck bundle links Brain <-> VNC
        assert!(s.spatial_locality.intra_compartment_fraction > 0.60);
        assert!(
            s.spatial_locality.cervical_neck_bisection_fraction > 0.003
                && s.spatial_locality.cervical_neck_bisection_fraction < 0.10
        );
        assert!(s.executive_bottleneck.executive_fraction_of_cns < 0.035);

        // Two-component local + long-tract mixture beats single power-law and single exponential
        let fits = &s.spatial_locality.model_fits;
        assert!(fits.two_component_mixture.log_rmse <= fits.power_law.log_rmse + 1e-6);
        assert!(fits.two_component_mixture.log_rmse <= fits.exponential.log_rmse + 1e-6);

        // Even a 1.5 mm fly CNS has Xi_global > 1 relative to its 4.8 ms wingbeat period,
        // while feed-forward sensorimotor reflexes beat the wingbeat/reflex deadline!
        for key in ["baseline_all_edges", "baseline_reliable_w5"] {
            let audit = audit_malecns_causal_disunity(key);
            assert!(
                audit.xi_wingbeat_head_tail.in_dim(Dim::UNITLESS) > 1.0,
                "{key}: expected head-tail RTT > wingbeat, got {}",
                audit.xi_wingbeat_head_tail
            );
            assert!(
                audit.xi_wingbeat_core_p90.in_dim(Dim::UNITLESS) > 1.0,
                "{key}: expected core p90 RTT > wingbeat, got {}",
                audit.xi_wingbeat_core_p90
            );
            assert!(
                audit.fast_reflex_proprio_to_leg_s.in_dim(Dim::SECOND)
                    < audit.wingbeat_period_s.in_dim(Dim::SECOND)
            );
        }
    }
}
