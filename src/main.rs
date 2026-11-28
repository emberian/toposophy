//! Executable summary report reproducing all audited tables, physical bounds,
//! reversible pebbling measurements, shortcut topologies, and Tipler Oracle exchange rates.

use toposophy::consensus::evaluate_hierarchy_unity;
use toposophy::conveyor::{
    ballistic_breakeven_velocity, evaluate_diamond_phonon_gate,
};
use toposophy::diversification::compare_diversification_on_nk;
use toposophy::oracles::{
    analyze_tipler_oracle, evaluate_hierarchical_binary_fuel_tree, evaluate_hypernode_fuel_swarm,
    extra_horizon_from_compute_multiplier,
};
use toposophy::pebble::{compile_bennett, IrrevStep, ReversibleMachine, STATE_WORDS};
use toposophy::shortcuts::{audit_drashner_architecture, compare_ball_shortcut_topologies};
use toposophy::table::{audit_s0_to_s3_table, audit_ultimate_chip, synthesize_consistent_hierarchy};
use toposophy::units::{consts::*, Dim, Qty};

fn main() {
    println!("=== 1. ULTIMATE CHIP FORENSIC AUDIT ===");
    let uc = audit_ultimate_chip();
    println!("  Mass:                   {}", uc.mass_kg);
    println!("  Smith Eq. (58) rate:    {} (canon: 5.09911e21 bit/s)", uc.smith_eq58_bit_rate);
    println!("  Implied radiator temp:  {} (canon claims 300 K!)", uc.implied_radiative_temp_k);
    println!("  300 K isothermal cap:   {}", uc.isothermal_300k_bit_rate);
    println!("  Smith phonon I/O (2cm2):{} at T_ph = {}", uc.phonon_io_2cm2_bit_rate, uc.implied_phonon_temp_k);

    println!("\n=== 2. S0 TO S3 CANON TABLE PROVENANCE ===");
    for row in audit_s0_to_s3_table() {
        println!("  [{}]", row.level);
        for c in row.cells {
            println!(
                "    {:20} canon={:.4e}  derived={:.4e} [{}]  -> {:?}",
                c.name, c.canon_value, c.derived_value, c.unit, c.provenance
            );
        }
    }

    println!("\n=== 3. PHYSICALLY CONSISTENT S0-S6 + SANDBERG HIERARCHY ===");
    for d in synthesize_consistent_hierarchy() {
        d.check_all_bounds().expect("all bounds satisfied");
        println!(
            "  {:44} irr={:.2e} op/s  rev={:.2e} op/s  stor={:.2e} bit  RTT={:.2e} s",
            d.name,
            d.max_irreversible_ops_s.val,
            d.max_reversible_ops_s.val,
            d.storage_bits.val,
            d.no_shortcut_rtt_s.val
        );
    }

    println!("\n=== 4. CONSENSUS LATENCY & AGENT UNITY (tau_state = 0.1 s) ===");
    for (name, r_m, t_commit_s, xi) in evaluate_hierarchy_unity(0.1) {
        println!(
            "  {:24} R={:.2e} m  T_commit={:.3e} s  Xi={:.3e}",
            name, r_m, t_commit_s, xi
        );
    }

    println!("\n=== 5. REMOTE ERASURE & BENNETT PEBBLING VM ===");
    let v_nuc = ballistic_breakeven_velocity(
        Qty::new(5.0, Dim::KELVIN),
        Qty::new(1.0 / 6.022_140_76e26, Dim::MASS_PER_BIT),
        1.0,
    );
    println!("  5 K nucleon-bit break-even speed: {} (Jenkins wrote 28801 m/s)", v_nuc);
    let r300 = evaluate_diamond_phonon_gate(300.0, 1.0e12, 0.011);
    let r1k = evaluate_diamond_phonon_gate(1.0, 1.0e11, 0.0007);
    println!(
        "  Diamond 300 K @ 1 THz:  n_BE={:.2}, l_U={:.2e} m, l_tot={:.2e} m",
        r300.thermal_bose_occupancy, r300.umklapp_mfp_m, r300.combined_mfp_m
    );
    println!(
        "  Diamond 1 K @ 100 GHz:  n_BE={:.4}, l_U={:.2e} m, l_tot={:.2e} m",
        r1k.thermal_bose_occupancy, r1k.umklapp_mfp_m, r1k.combined_mfp_m
    );

    let steps: Vec<IrrevStep> = (0..64)
        .map(|i| IrrevStep::NonlinearMix {
            round_const: (i as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15),
            rot: (i % 63 + 1) as u32,
        })
        .collect();
    let compiled = compile_bennett(&steps, 4);
    let mut vm = ReversibleMachine::new(compiled.num_state_slots, [1, 2, 3, 4], 4 * STATE_WORDS);
    let _ = vm.run_streaming_epochs(&compiled, 4);
    println!(
        "  Bennett k=4, T=64 x 4 epochs: {} macro-invocations/epoch, {} peak pebbles, {} swapped bits (vs {} naive erased bits)",
        compiled.macro_step_invocations,
        compiled.peak_live_pebbles,
        vm.swapped_zero_bits,
        4 * 64 * 256
    );

    println!("\n=== 6. SHORTCUT TOPOLOGIES ON A MOON-BRAIN BALL (R = 1738 km, 27 hubs) ===");
    let dr = audit_drashner_architecture();
    println!(
        "  Drashner audit: Rubik mean={:.2} km / max={:.2} km; Jupiter hypercubing={} vs true {}; Dyson={} vs connected {}",
        dr.rubik_intercluster_mean_km,
        dr.rubik_intercluster_max_km,
        dr.jupiter_hypercubing_claimed_pairs,
        dr.jupiter_hypercubing_per_module_true_pairs,
        dr.dyson_rosette_claimed_pairs,
        dr.dyson_rosette_connected_pairs
    );
    for tp in compare_ball_shortcut_topologies(1.738e6, 27, 0.0, 10.0, 4) {
        println!(
            "  {:32} W={:2}  mean={:.3e} m  max={:.3e} m  peak_pair_load={:.3}  max_deg={}",
            tp.topology_name,
            tp.wormhole_pairs_used,
            tp.mean_effective_distance_m,
            tp.max_effective_distance_m,
            tp.max_pair_load_fraction,
            tp.max_hub_degree
        );
    }

    println!("\n=== 7. TIPLER ORACLE, CHAOS HORIZON, & HYPERNODE FUEL SWARM ===");
    let oracle = analyze_tipler_oracle(
        Qty::scalar(30.0) * LIGHT_YEAR,
        Qty::new(1.0e-9, Dim::METER),
        Qty::new(1.0e6, Dim::POWER),
    );
    println!(
        "  30-ly Tipler Oracle (r0=1 nm): N_ops={:.3e}, I_Bek={:.3e} bits, exchange={:.3e} op/bit",
        oracle.interior_ops_analytic.val,
        oracle.throat_holographic_bits.val,
        oracle.ops_per_holographic_bit.val
    );
    let extra_days =
        extra_horizon_from_compute_multiplier(1.0 / 86_400.0, 1.0e20, 3.0).val / 86_400.0;
    println!("  1e20x extra compute on 3D chaos (lambda=1/day): +{:.2} days", extra_days);
    let comets = evaluate_hypernode_fuel_swarm(1.9e30, 2.76e28, 1.0e22, 1.0e11, 8.0, 10.0);
    let (below_fus, outer_a_m, tau_gw_yr, _) =
        evaluate_hierarchical_binary_fuel_tree(1.9e30, 4, 3.0e9, 8.0, 50.0);
    println!(
        "  Hypernode 1.9e30 kg passive storage: K=8 rings -> log10(Rmax/Rmin)={:.1} (fits<1ly={}); 2^4 Z=0 brown-dwarf binary tree -> a_out={:.2} AU, tau_GW={:.2e} yr (below_fusion={})",
        comets.log10_radial_span,
        comets.passively_fits_within_one_light_year,
        outer_a_m / AU.val,
        tau_gw_yr,
        below_fus
    );

    println!("\n=== 8. TOPOSOPHIC DIVERSIFICATION (FIND 65 NK LANDSCAPES, N=12) ===");
    for k in [0usize, 6usize] {
        let cmp = compare_diversification_on_nk(12, k, 100, 450);
        println!(
            "  K={}: Pure Apex mean={:.4} (global hit={:5.1}%) | Sanctuary Hedge mean={:.4} (global hit={:5.1}%)",
            k,
            cmp.pure_apex_mean_fitness,
            100.0 * cmp.pure_apex_global_hit_rate,
            cmp.sanctuary_mean_fitness,
            100.0 * cmp.sanctuary_global_hit_rate
        );
    }
}
