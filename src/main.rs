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
use toposophy::table::{audit_s0_to_s3_table, audit_ultimate_chip, numerical_tables};
use toposophy::units::{consts::*, Dim, Qty};

fn print_frontier(csv: bool) {
    let scenario = toposophy::frontier::Scenario::default();
    if csv {
        println!("mass_kg,objective,architecture,device,limit,useful_ops_s,gate_ops_s,radius_m,serial_hz,tc_k,tr_k,tau_s,power_inf_w,area_m2,logic_kg,memory_kg,radiator_kg,plant_kg,fuel_kg,structure_kg,reserve_kg,trace_retained,sync_wait_s,alpha,memory_bits,nodes,mass_util,surface_util,active_gates,one_way_diameter_s,dynamical_time_s,energy_per_useful_op_j,global_layer_ceiling_hz");
    } else {
        println!("\n=== REVERSIBLE MIND FRONTIER ===");
        println!("       kg         aggregate op/s                  pipelined op/s       coherent op/s      coherent turnover/s");
    }
    for (i, [a, b, c]) in scenario.mass_grid_all().into_iter().enumerate() {
        if csv {
            for d in [a, b, c] {
                print!(
                    "{:.9e},{:?},{:?},{},{:?}",
                    d.mass_kg, d.objective, d.architecture, d.device, d.limit
                );
                for v in [
                    d.useful_ops_s,
                    d.physical_gates_s,
                    d.radius_m,
                    d.serial_depth_hz,
                    d.local_core_k,
                    d.local_radiator_k,
                    d.switch_s,
                    d.power_infinity_w,
                    d.area_m2,
                    d.logic_kg,
                    d.memory_kg,
                    d.radiator_kg,
                    d.plant_kg,
                    d.fuel_kg,
                    d.structure_kg,
                    d.reserve_kg,
                    d.retained_trace_fraction,
                    d.sync_wait_s,
                    d.lapse,
                    d.memory_bits,
                    d.nodes,
                    d.mass_utilization,
                    d.surface_utilization,
                    d.active_gate_count,
                    1. / d.serial_depth_hz,
                    d.dynamical_time_s,
                    d.local_energy_per_useful_op_j,
                    d.global_layer_ceiling_hz(),
                ] {
                    print!(",{v:.9e}");
                }
                println!();
            }
        } else if i % 10 == 0 || a.mass_kg == toposophy::frontier::compact_peak().mass_kg || a.mass_kg == 1e36 {
            println!(
                "  {:10.3e}  {:10.3e} {:14?}  {:10.3e} {:14?}  {:10.3e} {:14?}  {:10.3e}",
                a.mass_kg,
                a.useful_ops_s,
                a.architecture,
                b.useful_ops_s,
                b.architecture,
                c.useful_ops_s, c.architecture, c.global_layer_ceiling_hz()
            );
        }
    }
}

fn main() {
    if std::env::args().nth(1).as_deref() == Some("--frontier-boundaries") {
        for (label, (lo, hi)) in toposophy::frontier::reference_crossovers() {
            println!("{label}   [{lo:.5e}, {hi:.5e}] kg");
        }
        let threshold = toposophy::eos::SubstrateEos::ColdCarbon
            .integrate(toposophy::eos::FC8_LIMIT_PA)
            .unwrap();
        println!(
            "FC8 central phase boundary   {:.6e} kg   {:.6e} m",
            threshold.mass_kg, threshold.radius_m
        );
        for d in toposophy::frontier::reference_stellar_designs() {
            println!("{:?} {} at {:.9e} kg   R={:.6e} m   {:.6e} coherent op/s   Tc={:.6e} K   Tr={:.6e} K",
                d.architecture, d.device, d.mass_kg, d.radius_m, d.useful_ops_s, d.local_core_k, d.local_radiator_k);
        }
        let mut quiet = toposophy::frontier::Scenario::default();
        quiet.devices[2].spontaneous_hz /= 10.;
        let peak = toposophy::frontier::compact_peak().mass_kg;
        for mass in [peak, peak * (1. + 1e-5)] {
            let d = quiet.optimize_objective(mass, toposophy::frontier::Objective::Coherent).unwrap();
            println!("10 Hz compact residual flips, winning {:?} at {:.9e} kg   {:.6e} coherent op/s",
                d.architecture, mass, d.useful_ops_s);
        }
        return;
    }
    if std::env::args().nth(1).as_deref() == Some("--frontier") {
        print_frontier(true);
        return;
    }
    if std::env::args().nth(1).as_deref() == Some("--table-markdown") {
        for row in numerical_tables() {
            println!("{}", row.markdown());
        }
        println!(
            "{}",
            toposophy::table::frontier_comparison_markdown(
                &toposophy::table::frontier_mass_anchors()
            )
        );
        return;
    }
    println!("=== 1. ULTIMATE CHIP FORENSIC AUDIT ===");
    let uc = audit_ultimate_chip();
    println!("  Mass:                   {}", uc.mass_kg);
    println!(
        "  Smith Eq. (58) rate:    {} (canon: 5.09911e21 bit/s)",
        uc.smith_eq58_bit_rate
    );
    println!(
        "  Implied radiator temp:  {} (canon claims 300 K!)",
        uc.implied_radiative_temp_k
    );
    println!("  300 K isothermal cap:   {}", uc.isothermal_300k_bit_rate);
    println!(
        "  Smith phonon I/O (2cm2):{} at T_ph = {}",
        uc.phonon_io_2cm2_bit_rate, uc.implied_phonon_temp_k
    );

    println!("\n=== 2. S0 TO S3 CANON TABLE PROVENANCE ===");
    for row in audit_s0_to_s3_table() {
        println!("{}", row.markdown());
    }

    let isco = toposophy::table::isco_radiator();
    isco.check_all_bounds().expect("ISCO equilibrium");
    println!(
        "\nStatic ISCO radiator   local {:.6e} K   distant {:.6e} erasures/s",
        isco.radiator_temp_k.val, isco.max_irreversible_ops_s.val
    );

    print_frontier(false);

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
