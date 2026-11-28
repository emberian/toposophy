//! Three-part remote-erasure heat engine (Find 3) and diamondoid phonon transport (Find 2).

use crate::bounds::*;
use crate::units::{consts::*, Dim, Qty};
use std::f64::consts::PI;

#[derive(Clone, Debug)]
pub struct BallisticConveyorSpec {
    /// Mass per stored bit $\mu_{\text{bit}}$ `[kg bit^-1]`.
    pub mass_per_bit: Qty,
    /// Solid carrier material density $\rho_s$ `[kg m^-3]`.
    pub carrier_density: Qty,
    /// Core surface areal aperture fraction dedicated to conveyor `f_pack in (0, 0.5]`.
    pub aperture_fraction: f64,
    /// Carrier docking/injection speed at the core $v$ `[m s^-1]`.
    pub speed: Qty,
    /// Gravitational potential climb $\Delta\Phi = \Phi(R_c + L) - \Phi(R_c)$ `[m^2 s^-2]`.
    pub delta_phi: Qty,
    /// Fraction $\eta_{\text{kin}} \in [0, 1]$ of mechanical energy leaked as heat *at the cold core*.
    pub core_loss_fraction: f64,
    /// Total carrier mass budget $M_{\text{conv,max}}$ `[kg]` available in flight.
    pub max_in_flight_mass: Qty,
}

#[derive(Clone, Debug)]
pub struct ThreePartEngineSpec {
    pub core_radius: Qty,
    pub core_density: Qty,
    pub core_temp: Qty,
    pub core_max_heat_w: Qty,
    /// Residual reversible gate dissipation $\Upsilon_{\text{pebble}} E_{\text{rev}}$ `[J op^-1]`.
    pub rev_leak_per_op: Qty,
    /// Irreducible swapped bits per useful op $\gamma_{\text{irr}}$ `[bit op^-1]`.
    pub gamma_irr: Qty,
    /// Distance $L$ `[m]` from core surface to remote radiator shell.
    pub radiator_standoff_l: Qty,
    pub radiator_temp: Qty,
    pub radiator_power_w: Qty,
}

#[derive(Clone, Debug)]
pub struct RemoteErasurePoint {
    pub standoff_l_m: f64,
    pub op_density_m3_s: Qty,
    pub total_ops_s: Qty,
    pub core_port_heat_per_bit_j: Qty,
    pub local_landauer_per_bit_j: Qty,
    pub beats_local_erasure: bool,
    pub limiting_bottleneck: &'static str,
}

/// Evaluates the coupled four-bottleneck remote-erasure theorem at standoff distance `L`.
pub fn evaluate_ballistic_remote_erasure(
    engine: &ThreePartEngineSpec,
    conv: &BallisticConveyorSpec,
) -> RemoteErasurePoint {
    let rc = engine.core_radius;
    let vc = Qty::scalar(4.0 * PI / 3.0) * rc.powi(3);
    let ac = Qty::scalar(4.0 * PI) * rc.powi(2);
    let mc = engine.core_density * vc;

    // 1. Margolus-Levitin rest-mass bound
    let cap_ml = margolus_levitin_mass_op_rate(mc);

    // 2. Core surface zero-bit intake flux bound: Phi_0 = f_pack * rho_s * v / (2 * mu_bit)
    let phi_0 = Qty::scalar(0.5 * conv.aperture_fraction) * conv.carrier_density * conv.speed
        / conv.mass_per_bit;
    let _ = phi_0.in_dim(Dim::BIT_FLUX);
    let cap_surface_flux = (phi_0 * ac) / engine.gamma_irr;
    let _ = cap_surface_flux.in_dim(Dim::OP_RATE);

    // 3. Core parasitic thermal budget (reversible gate leakage + catch/launch mechanical loss)
    let specific_mech = Qty::scalar(0.5) * conv.speed.powi(2) + conv.delta_phi;
    let _ = specific_mech.in_dim(Dim::SPECIFIC_ENERGY);
    let e_port = Qty::scalar(conv.core_loss_fraction) * conv.mass_per_bit * specific_mech;
    let _ = e_port.in_dim(Dim::ENERGY_PER_BIT);
    let heat_per_op = engine.rev_leak_per_op + engine.gamma_irr * e_port;
    let cap_core_heat = engine.core_max_heat_w / heat_per_op;
    let _ = cap_core_heat.in_dim(Dim::OP_RATE);

    // 4. Little's Law in-flight carrier mass cap: Z_dot <= M_max * v / (2 * mu_bit * L)
    let l_eff = engine.radiator_standoff_l.max_checked(Qty::new(1e-9, Dim::METER));
    let z_flight_cap =
        conv.max_in_flight_mass * conv.speed / (Qty::scalar(2.0) * conv.mass_per_bit * l_eff);
    let cap_flight_mass = z_flight_cap / engine.gamma_irr;
    let _ = cap_flight_mass.in_dim(Dim::OP_RATE);

    // 5. Remote radiator Landauer erasure cap at R_r = R_c + L
    let rr = rc + engine.radiator_standoff_l;
    let ar = Qty::scalar(4.0 * PI) * rr.powi(2);
    let p_rad_cap = blackbody_power(ar, engine.radiator_temp);
    let p_r = engine.radiator_power_w.min_checked(p_rad_cap);
    let z_remote = landauer_isothermal_bit_rate(p_r, engine.radiator_temp);
    let cap_remote_radiator = z_remote / engine.gamma_irr;
    let _ = cap_remote_radiator.in_dim(Dim::OP_RATE);

    let candidates = [
        ("margolus_levitin", cap_ml),
        ("core_surface_zero_flux", cap_surface_flux),
        ("core_parasitic_heating", cap_core_heat),
        ("in_flight_conveyor_mass", cap_flight_mass),
        ("remote_radiator_erasure", cap_remote_radiator),
    ];
    let (limiting_bottleneck, total_ops_s) = candidates
        .into_iter()
        .min_by(|a, b| a.1.val.partial_cmp(&b.1.val).unwrap())
        .unwrap();

    let op_density_m3_s = total_ops_s / vc;
    let _ = op_density_m3_s.in_dim(Dim::OP_DENSITY_RATE);
    let local_landauer = landauer_energy_per_bit(engine.core_temp);
    let beats_local_erasure =
        e_port.in_dim(Dim::ENERGY_PER_BIT) < local_landauer.in_dim(Dim::ENERGY_PER_BIT);

    RemoteErasurePoint {
        standoff_l_m: engine.radiator_standoff_l.in_dim(Dim::METER),
        op_density_m3_s,
        total_ops_s,
        core_port_heat_per_bit_j: e_port,
        local_landauer_per_bit_j: local_landauer,
        beats_local_erasure,
        limiting_bottleneck,
    }
}

/// Computes the break-even effective velocity $v_{\text{crit}} = \sqrt{\frac{2 k_B T_c \ln 2}{\eta_{\text{kin}} \mu_{\text{bit}}}}$ `[m s^-1]`
/// above which ballistic bit transport heats the core MORE than erasing bits locally at `t_core`!
pub fn ballistic_breakeven_velocity(
    t_core: Qty,
    mass_per_bit: Qty,
    core_loss_fraction: f64,
) -> Qty {
    let e_land = landauer_energy_per_bit(t_core);
    let v2 = Qty::scalar(2.0 / core_loss_fraction) * e_land / mass_per_bit;
    let v = v2.sqrt();
    let _ = v.in_dim(Dim::VELOCITY);
    v
}

/// Solid-state phonon scattering & noise metrics for diamondoid logic (Find 2).
#[derive(Clone, Debug)]
pub struct DiamondPhononMetrics {
    pub temp_k: f64,
    pub freq_hz: f64,
    pub thermal_bose_occupancy: f64,
    pub umklapp_mfp_m: f64,
    pub isotope_rayleigh_mfp_m: f64,
    pub combined_mfp_m: f64,
    pub min_irreversible_20sigma_gate_energy_j: f64,
}

/// Evaluates three-phonon Umklapp + Klemens $^{12}\text{C}/^{13}\text{C}$ isotopic Rayleigh scattering
/// and Bose-Einstein thermal noise occupancy in diamond at `(temp_k, freq_hz, c13_fraction)`.
pub fn evaluate_diamond_phonon_gate(
    temp_k: f64,
    freq_hz: f64,
    c13_fraction: f64,
) -> DiamondPhononMetrics {
    let omega = 2.0 * PI * freq_hz;
    let theta_d = 2230.0_f64; // Diamond Debye temperature [K]
    let v_group = 13_500.0_f64; // Mode-averaged acoustic group speed [m/s]
    let v_atom = 12.011e-3 / (3515.0 * NA_PER_MOL); // ~5.67e-30 m^3 per carbon atom

    let x = (H.val * freq_hz) / (KB.val * temp_k);
    let thermal_bose_occupancy = if x > 500.0 { 0.0 } else { 1.0 / (x.exp() - 1.0) };

    // Slack/Ward-Broido anharmonic three-phonon Umklapp rate calibrated to isotopically pure
    // 12C diamond at 300 K (kappa = 3300 W/(m K) -> ell_U(300 K, thermal ~17.6 THz) = 410 nm):
    // tau_U^-1(omega, T) = B_U * omega^2 * T * exp(-theta_D / (3 * T))
    let omega_th_300 = 2.0 * PI * 17.6e12;
    let tau_u_300 = 409.8e-9 / v_group;
    let b_u = (1.0 / tau_u_300) / (omega_th_300.powi(2) * 300.0 * (-theta_d / 900.0).exp());
    let rate_u = b_u * omega.powi(2) * temp_k * (-theta_d / (3.0 * temp_k)).exp();
    let umklapp_mfp_m = if rate_u > 0.0 {
        v_group / rate_u
    } else {
        f64::INFINITY
    };

    // Klemens Rayleigh mass-defect scattering for 13C in 12C:
    // Gamma_iso = c * (1 - c) * (1 / (12 + c))^2
    let m_bar = 12.0 + c13_fraction;
    let gamma_iso = c13_fraction * (1.0 - c13_fraction) * (1.0 / m_bar).powi(2);
    let rate_iso = (v_atom * gamma_iso / (4.0 * PI * v_group.powi(3))) * omega.powi(4);
    let isotope_rayleigh_mfp_m = if rate_iso > 0.0 {
        v_group / rate_iso
    } else {
        f64::INFINITY
    };

    let combined_mfp_m = v_group / (rate_u + rate_iso).max(1e-30);
    // Gate energy for bit-error probability p_err <= exp(-E_sig / k_B T) <= 10^-20 -> ln(10^20) = 46.05
    let min_irreversible_20sigma_gate_energy_j = 46.0517 * KB.val * temp_k;

    DiamondPhononMetrics {
        temp_k,
        freq_hz,
        thermal_bose_occupancy,
        umklapp_mfp_m,
        isotope_rayleigh_mfp_m,
        combined_mfp_m,
        min_irreversible_20sigma_gate_energy_j,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn jenkins_escape_velocity_paradox_and_microgravity_win() {
        let t_5k = Qty::new(5.0, Dim::KELVIN);
        let mu_nucleon = Qty::new(1.0 / 6.022_140_76e26, Dim::MASS_PER_BIT);
        let v_crit_nuc = ballistic_breakeven_velocity(t_5k, mu_nucleon, 1.0);
        // True break-even speed is ~240.1 m/s, NOT 28,801 m/s!
        assert!(
            (v_crit_nuc.in_dim(Dim::VELOCITY) - 240.07).abs() < 0.2,
            "got {}",
            v_crit_nuc
        );

        let mu_uc_diamond = Qty::new(3520.0 / 4.88e27, Dim::MASS_PER_BIT);
        let v_crit_uc = ballistic_breakeven_velocity(t_5k, mu_uc_diamond, 1.0);
        assert!((v_crit_uc.in_dim(Dim::VELOCITY) - 11.52).abs() < 0.1);

        // In microgravity (v = 1 m/s, delta_phi = 0, eta = 0.01), ballistic erasure beats local 0.5 K erasure!
        let engine = ThreePartEngineSpec {
            core_radius: Qty::new(1000.0, Dim::METER),
            core_density: RHO_DIAMONDOID_OA,
            core_temp: Qty::new(0.5, Dim::KELVIN),
            core_max_heat_w: blackbody_power(
                Qty::scalar(4.0 * PI * 1.0e6) * Qty::new(1.0, Dim::AREA),
                Qty::new(0.5, Dim::KELVIN),
            ),
            rev_leak_per_op: Qty::new(1.0e-30, Dim::ENERGY_PER_OP),
            gamma_irr: Qty::new(1.0e-6, Dim::BIT_PER_OP),
            radiator_standoff_l: Qty::new(1.0e5, Dim::METER),
            radiator_temp: Qty::new(300.0, Dim::KELVIN),
            radiator_power_w: Qty::new(1.0e18, Dim::POWER),
        };
        let conv_micro = BallisticConveyorSpec {
            mass_per_bit: mu_uc_diamond,
            carrier_density: RHO_DIAMONDOID_OA,
            aperture_fraction: 0.1,
            speed: Qty::new(1.0, Dim::VELOCITY),
            delta_phi: Qty::new(0.0, Dim::SPECIFIC_ENERGY),
            core_loss_fraction: 0.01,
            max_in_flight_mass: Qty::new(1.0e12, Dim::KILOGRAM),
        };
        let pt_micro = evaluate_ballistic_remote_erasure(&engine, &conv_micro);
        assert!(pt_micro.beats_local_erasure);

        // At solar escape potential (0.5 * 617500^2 J/kg) without 10^9x Q recovery, it loses badly!
        let mut conv_solar = conv_micro.clone();
        conv_solar.delta_phi = Qty::new(0.5 * 617_500.0_f64.powi(2), Dim::SPECIFIC_ENERGY);
        let pt_solar = evaluate_ballistic_remote_erasure(&engine, &conv_solar);
        assert!(!pt_solar.beats_local_erasure);
    }

    #[test]
    fn diamond_phonon_gate_freezes_out_umklapp_at_1k() {
        let room = evaluate_diamond_phonon_gate(300.0, 10.0e12, 0.0276);
        let cryo = evaluate_diamond_phonon_gate(1.0, 100.0e9, 0.0);
        assert!(room.umklapp_mfp_m < 2.0e-6, "room mfp={:e}", room.umklapp_mfp_m);
        assert!(cryo.umklapp_mfp_m > 1.0e6, "cryo mfp={:e}", cryo.umklapp_mfp_m);
        assert!(cryo.thermal_bose_occupancy < 0.01);
    }
}
