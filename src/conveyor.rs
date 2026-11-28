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

// ---- Workload-coupled design curves (SI throughout) ----

use crate::dag_pebble::{initialization_error, scrubbed_error, Measurement};
use std::f64::consts::LN_2;

/// Entropy in bits of a bosonic mode of mean occupancy n.
pub fn boson_bits(n: f64) -> f64 {
    assert!(n >= 0.);
    if n == 0. {
        0.
    } else {
        let log_ratio = if n < 1. {
            n.ln_1p() - n.ln()
        } else {
            (1. / n).ln_1p()
        };
        (n.ln_1p() + n * log_ratio) / LN_2
    }
}
/// Orthogonal temporal slots per second = spatial/polarization modes * Hz.
/// Exact for degenerate mode energies; narrowband approximation to a guide.
pub fn narrowband_capacity(
    power_w: f64,
    modes: f64,
    band_hz: f64,
    frequency_hz: f64,
    transmission: f64,
) -> f64 {
    assert!(
        power_w >= 0.
            && modes >= 0.
            && band_hz > 0.
            && frequency_hz > 0.
            && (0.0..=1.).contains(&transmission)
    );
    let slots = modes * band_hz;
    if slots == 0. {
        return 0.;
    }
    slots * boson_bits(transmission * power_w / (slots * H.val * frequency_hz))
}
/// A frequency bin supplies modes * bandwidth orthogonal slots per second.
/// Finer frequency bins converge to the continuum band integral.
#[derive(Clone, Copy)]
pub struct ModeBand {
    pub frequency_hz: f64,
    pub slots_s: f64,
    pub transmission: f64,
}

/// Maximize the entropy of all received pure-loss modes for one input power
/// budget. The common Lagrange multiplier allocates power between the bands.
pub fn band_capacity(power_w: f64, bands: &[ModeBand]) -> f64 {
    assert!(power_w >= 0.);
    for b in bands {
        assert!(b.frequency_hz > 0. && b.slots_s >= 0. && (0.0..=1.).contains(&b.transmission));
    }
    if power_w == 0. || !bands.iter().any(|b| b.transmission > 0. && b.slots_s > 0.) {
        return 0.;
    }
    let totals = |energy: f64| {
        let mut watts = 0.;
        let mut bits = 0.;
        for b in bands
            .iter()
            .filter(|b| b.transmission > 0. && b.slots_s > 0.)
        {
            let cost = H.val * b.frequency_hz / b.transmission;
            let n = 1. / (cost / energy).exp_m1();
            watts += b.slots_s * cost * n;
            bits += b.slots_s * boson_bits(n);
        }
        (watts, bits)
    };
    let mut hi = bands
        .iter()
        .filter(|b| b.transmission > 0. && b.slots_s > 0.)
        .map(|b| H.val * b.frequency_hz / b.transmission)
        .fold(f64::INFINITY, f64::min);
    while totals(hi).0 < power_w {
        hi *= 2.;
    }
    let mut lo = 0.;
    for _ in 0..100 {
        let mid = (lo + hi) / 2.;
        if totals(mid).0 > power_w {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    totals(lo).1
}
pub fn aperture_capacity(power_w: f64, area_m2: f64) -> f64 {
    assert!(power_w >= 0. && area_m2 >= 0.);
    smith_photon_bandwidth(Qty::new(area_m2, Dim::AREA), Qty::new(power_w, Dim::POWER)).val
}
pub fn regenerative_loss_ceiling(
    entropy_nats: f64,
    temp_k: f64,
    kg_per_bit: f64,
    delta_phi: f64,
) -> f64 {
    assert!(entropy_nats > 0. && temp_k > 0. && kg_per_bit > 0. && delta_phi >= 0.);
    entropy_nats * KB.val * temp_k / (kg_per_bit * delta_phi)
}

#[derive(Clone, Copy, Debug)]
pub enum Channel {
    Thermal,
    /// Fresh carriers are supplied in microgravity. Spent carriers leave the
    /// system. We charge their kinetic energy and report raw mass consumption.
    OpenMass,
    Loop {
        recovery: f64,
    },
    /// Incident power is variable. Escaping light can either leave to space
    /// or end at the same remote radiator that rejects refrigeration heat.
    Beam {
        absorption: f64,
        remote_absorber: bool,
    },
}
#[derive(Clone, Copy, Debug)]
pub enum BeamEncoding {
    /// Binary phase modulation with asymptotic collective decoding.
    BinaryPhase,
    /// Unrestricted narrowband pure-loss bosonic capacity.
    Gaussian,
    /// One externally prepared photon per orthogonal dual-rail symbol.
    SinglePhoton,
}
#[derive(Clone, Copy, Debug)]
pub struct Design {
    pub cold_k: f64,
    pub hot_k: f64,
    pub background_k: f64,
    pub carnot_fraction: f64,
    /// Electrical power available per gross installed cubic metre.
    pub watts_m3: f64,
    pub switch_s: f64,
    pub adiabatic_j_s: f64,
    pub bit_cells_m3: f64,
    pub vascular_fraction: f64,
    pub cold_pipe_w_m2: f64,
    pub kg_per_bit: f64,
    pub pellet_kg_m3: f64,
    pub pellet_m_s: f64,
    pub docking_loss: f64,
    pub gap_j: f64,
    pub scrub_pellets: bool,
    pub beam_encoding: BeamEncoding,
    pub beam_hz: f64,
    pub band_hz: f64,
    pub modes_m2: f64,
    pub imprint_j_bit: f64,
}
impl Default for Design {
    fn default() -> Self {
        Self {
            cold_k: 1.,
            hot_k: 300.,
            background_k: 0.,
            carnot_fraction: 0.2,
            watts_m3: 1.,
            switch_s: 1e-9,
            adiabatic_j_s: 1e-36,
            bit_cells_m3: 4.88e27,
            vascular_fraction: 0.1,
            cold_pipe_w_m2: 1e3,
            kg_per_bit: 3520. / 4.88e27,
            pellet_kg_m3: 3520.,
            pellet_m_s: 1.,
            docking_loss: 0.01,
            gap_j: 12. * KB.val * 300.,
            scrub_pellets: true,
            beam_encoding: BeamEncoding::BinaryPhase,
            beam_hz: C.val / 1.55e-6,
            band_hz: 1e11,
            modes_m2: 1e11,
            imprint_j_bit: 1e-24,
        }
    }
}
#[derive(Clone, Copy, Debug)]
pub struct Path {
    pub length_m: f64,
    pub cold_area_m2_m3: f64,
    pub radiator_area_m2_m3: f64,
    /// Mass-weighted potential rise for a regenerative return path, J/kg.
    pub delta_phi: f64,
}
impl Path {
    /// A slab of gross volume A*L, facing separate cold sky and hot emitter.
    /// Reference potential is the exterior field of the given spherical body.
    pub fn slab(length_m: f64, mass_kg: f64, radius_m: f64) -> Self {
        assert!(length_m > 0. && mass_kg >= 0. && radius_m > 0.);
        Self {
            length_m,
            cold_area_m2_m3: 1. / length_m,
            radiator_area_m2_m3: 1. / length_m,
            delta_phi: G.val * mass_kg / radius_m * (length_m / (radius_m + length_m)),
        }
    }
}
#[derive(Clone, Copy, Debug)]
pub struct Job {
    pub schedule: Measurement,
    /// Input and output ports occupy hardware even though they are excluded
    /// from the compiler workspace budget.
    pub port_bits: usize,
    /// Independent, full-entropy result bits retired per invocation. Set zero
    /// for a consumer that reversibly uses/retains the result.
    pub retired_bits: usize,
}
#[derive(Clone, Copy, Debug)]
pub struct DesignPoint {
    pub useful_ops_m3_s: f64,
    pub incident_w_m3: f64,
    pub cold_load_w_m3: f64,
    pub refrigerator_electric_w_m3: f64,
    pub remote_heat_w_m3: f64,
    pub physical_bits_m3_s: f64,
    pub open_mass_kg_m3_s: f64,
    pub carrier_error: f64,
}

fn binary_entropy(p: f64) -> f64 {
    if p <= 0. || p >= 1. {
        0.
    } else {
        (-p * p.ln() - (1. - p) * (-p).ln_1p()) / LN_2
    }
}
/// Holevo information of equal-prior coherent |+a>,|-a> outputs. This gives
/// an explicit alphabet ceiling below the unconstrained bosonic capacity.
fn phase_bits(slots: f64, out_w: f64, hnu: f64) -> f64 {
    if slots == 0. {
        return 0.;
    }
    let n = out_w / (slots * hnu);
    slots * binary_entropy(-(-2. * n).exp_m1() / 2.)
}

impl Design {
    /// Optimize useful throughput and incident beam power at fixed wiring,
    /// workspace and switch time. Rates/areas/powers use the same gross volume.
    pub fn point(&self, job: Job, path: Path, ch: Channel) -> DesignPoint {
        let m = job.schedule;
        assert!(
            m.useful_ops > 0
                && m.gate_cycles > 0
                && self.cold_k > 0.
                && self.hot_k > self.cold_k
                && self.background_k >= 0.
                && self.background_k < self.cold_k
                && self.carnot_fraction > 0.
                && self.carnot_fraction <= 1.
                && (0.0..1.).contains(&self.vascular_fraction)
                && self.vascular_fraction > 0.
                && path.length_m > 0.
                && path.delta_phi >= 0.
                && path.cold_area_m2_m3 > 0.
                && path.radiator_area_m2_m3 > 0.
                && self.watts_m3 > 0.
                && self.switch_s > 0.
                && self.adiabatic_j_s > 0.
                && self.bit_cells_m3 > 0.
                && self.cold_pipe_w_m2 >= 0.
                && self.kg_per_bit > 0.
                && self.pellet_kg_m3 > 0.
                && self.pellet_m_s > 0.
                && (0.0..=1.).contains(&self.docking_loss)
                && self.beam_hz > 0.
                && self.band_hz > 0.
                && self.modes_m2 > 0.
                && self.imprint_j_bit >= 0.
        );
        let pellet = matches!(ch, Channel::Loop { .. } | Channel::OpenMass);
        let scrub = pellet && self.scrub_pellets;
        let gamma = (m.exported_bits + job.retired_bits) as f64 / m.useful_ops as f64;
        let ports = job.retired_bits as f64 / m.useful_ops as f64;
        let gates = m.gates_per_op() + 3. * ports + if scrub { 3. * gamma } else { 0. };
        let bits = if scrub { 3. * gamma } else { gamma };
        let heat_gate = gates * self.adiabatic_j_s / self.switch_s;
        let clock = (1. - self.vascular_fraction) * self.bit_cells_m3
            / ((m.workspace_bits + job.port_bits) as f64 * self.switch_s * gates);
        let area = self.vascular_fraction * path.cold_area_m2_m3.min(1. / path.length_m) / 2.;
        let sig = sigma_sb().val;
        // Cold sky occupies a separate, unshadowed half of the enclosing surface.
        let passive =
            0.5 * path.cold_area_m2_m3 * sig * (self.cold_k.powi(4) - self.background_k.powi(4));
        let rad = path.radiator_area_m2_m3 * sig * (self.hot_k.powi(4) - self.background_k.powi(4));
        let pump = (self.hot_k - self.cold_k) / (self.carnot_fraction * self.cold_k);
        let pipe = self.cold_pipe_w_m2 * area;
        let kinetic = 0.5 * self.kg_per_bit * self.pellet_m_s.powi(2);
        let mut cold_op = heat_gate;
        let mut warm_op = 0.;
        let mut supply_op = heat_gate;
        let mut slots_limit = f64::INFINITY;
        let mut alpha = 0.;
        let mut absorbed_remote = 0.;
        match ch {
            Channel::Thermal => {
                let q = gamma * KB.val * self.cold_k * LN_2;
                cold_op += q;
                supply_op += q;
                // This channel transfers the erasure heat specifically to cold sky.
                if q > 0. {
                    slots_limit = passive / q;
                }
            }
            Channel::OpenMass | Channel::Loop { .. } => {
                let loss = match ch {
                    Channel::Loop { recovery } => {
                        assert!((0.0..=1.).contains(&recovery));
                        (1. - recovery) * self.kg_per_bit * path.delta_phi
                    }
                    _ => 0.,
                };
                let open = matches!(ch, Channel::OpenMass);
                // Two lanes for continuous inward/outward exchange, even when
                // the departure carrier is never recovered by this installation.
                if bits > 0. {
                    slots_limit =
                        area * self.pellet_kg_m3 * self.pellet_m_s / (2. * self.kg_per_bit * bits);
                }
                let docking = bits * self.docking_loss * kinetic;
                cold_op += docking;
                // Warm guide drive and remote initialization, with uncompressed
                // one-bit resets. Open carriers consume source material.
                warm_op = bits * (loss + KB.val * self.hot_k * LN_2);
                supply_op += docking + warm_op + if open { bits * kinetic } else { 0. };
            }
            Channel::Beam {
                absorption,
                remote_absorber,
            } => {
                assert!(absorption > 0. && absorption < 1.);
                alpha = absorption;
                absorbed_remote = if remote_absorber { 1. - alpha } else { 0. };
                cold_op += gamma * self.imprint_j_bit;
                supply_op += gamma * self.imprint_j_bit;
            }
        }
        let beam = matches!(ch, Channel::Beam { .. });
        let aperture_factor = aperture_capacity(1., area);
        let cap = |p: f64| {
            let out = (1. - alpha) * p;
            let slots = area * self.modes_m2 * self.band_hz;
            // BPSK is attainable asymptotically with collective decoding;
            // the aperture bound is an additional independent upper bound.
            let hnu = H.val * self.beam_hz;
            let rate = match self.beam_encoding {
                BeamEncoding::BinaryPhase => phase_bits(slots, out, hnu),
                BeamEncoding::Gaussian => slots * boson_bits(out / (slots * hnu)),
                BeamEncoding::SinglePhoton => (1. - alpha) * (slots / 2.).min(p / hnu),
            };
            rate.min(aperture_factor * out.powf(0.75))
        };
        let feasible = |o: f64| {
            let base = o * cold_op - passive;
            let elec = self.watts_m3 - o * supply_op;
            let hot = rad - o * warm_op;
            if o > slots_limit
                || o * cold_op > pipe
                || elec < pump * base.max(0.)
                || hot < (1. + pump) * base.max(0.)
            {
                return false;
            }
            if !beam || gamma == 0. {
                return true;
            }
            // Largest P consistent with all three shared budgets, including
            // the kink at zero refrigeration. No double spending the power plant.
            let mut p = elec
                .min((elec - pump * base) / (1. + pump * alpha))
                .min((pipe - o * cold_op) / alpha);
            if absorbed_remote > 0. {
                p = p.min(hot / absorbed_remote);
            }
            p = p.min((hot - (1. + pump) * base) / (absorbed_remote + (1. + pump) * alpha));
            p >= 0. && o * gamma <= cap(p)
        };
        let mut lo = 0.;
        let mut hi = clock.min(slots_limit).min(self.watts_m3 / supply_op);
        // Absolute range can span many decades. A feasible lower endpoint is
        // retained even when rate is limited by the much colder surface.
        for _ in 0..110 {
            let mid = (lo + hi) / 2.;
            if feasible(mid) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let o = lo;
        let incident = if beam && o * gamma > 0. {
            let mut l = 0.;
            let mut h = self.watts_m3;
            for _ in 0..110 {
                let mid = (l + h) / 2.;
                if cap(mid) >= o * gamma {
                    h = mid;
                } else {
                    l = mid;
                }
            }
            h
        } else {
            0.
        };
        let cold = o * cold_op + alpha * incident;
        let lifted = (cold - passive).max(0.);
        let e = if pellet {
            initialization_error(self.hot_k, self.gap_j)
        } else {
            0.
        };
        DesignPoint {
            useful_ops_m3_s: o,
            incident_w_m3: incident,
            cold_load_w_m3: cold,
            refrigerator_electric_w_m3: pump * lifted,
            remote_heat_w_m3: o * warm_op + (1. + pump) * lifted + absorbed_remote * incident,
            physical_bits_m3_s: o * bits,
            open_mass_kg_m3_s: if matches!(ch, Channel::OpenMass) {
                o * bits * self.kg_per_bit
            } else {
                0.
            },
            carrier_error: if scrub { scrubbed_error(e) } else { e },
        }
    }
}

pub const JUPITER_MASS_KG: f64 = 1.9e27;
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Shape {
    Solid,
    Shell,
    Layered { shells: usize },
}
#[derive(Clone, Copy, Debug)]
pub struct Body {
    pub mass_kg: f64,
    pub installed_density_kg_m3: f64,
    pub radiator_kg_m2: f64,
    pub gap_m: f64,
}
impl Default for Body {
    fn default() -> Self {
        Self {
            mass_kg: JUPITER_MASS_KG,
            installed_density_kg_m3: 3520.,
            radiator_kg_m2: 5.,
            gap_m: 1000.,
        }
    }
}
#[derive(Clone, Copy, Debug)]
pub struct ShapePoint {
    pub shape: Shape,
    pub radius_m: f64,
    pub outer_layer_thickness_m: f64,
    pub mean_path_m: f64,
    pub installed_m3: f64,
    pub total_ops_s: f64,
    pub diameter_time_s: f64,
    pub ops_s_per_latency: f64,
    pub channel: Channel,
}
impl Body {
    fn installed(&self, r: f64) -> f64 {
        (self.mass_kg - 4. * PI * (r + self.gap_m).powi(2) * self.radiator_kg_m2)
            / self.installed_density_kg_m3
    }
    pub fn solid_radius(&self) -> f64 {
        assert!(
            self.mass_kg > 0.
                && self.installed_density_kg_m3 > 0.
                && self.radiator_kg_m2 > 0.
                && self.gap_m >= 0.
        );
        let mut lo = 0.;
        let mut hi = (3. * self.mass_kg / (4. * PI * self.installed_density_kg_m3)).cbrt();
        assert!(self.installed(0.) > 0.);
        for _ in 0..70 {
            let m = (lo + hi) / 2.;
            if self.installed(m) > 4. * PI / 3. * m.powi(3) {
                lo = m;
            } else {
                hi = m;
            }
        }
        hi
    }
    /// Concentric material shells, equal installed volumes, at the outside of
    /// equal-volume radial bins. Integrate the self-field through the gaps too.
    fn layout(&self, r: f64, layers: usize) -> (f64, f64, Path) {
        assert!(layers > 0 && r > 0.);
        let volume = self.installed(r);
        let mass = volume * self.installed_density_kg_m3;
        let cube = 3. * volume / (4. * PI * layers as f64);
        let mut previous: f64 = 0.;
        let mut mean_depth = 0.;
        let mut potential = 0.;
        let mut thickness = 0.;
        for j in 0..layers {
            let outer = r * ((j + 1) as f64 / layers as f64).cbrt();
            let inner = (outer.powi(3) - cube).max(0.).cbrt();
            // Stable thin-shell difference even when r is many orders larger.
            thickness = cube / (outer * outer + outer * inner + inner * inner);
            let fraction = j as f64 / layers as f64;
            if previous > 0. {
                potential += fraction.powi(2) * ((inner - previous) / (inner * previous));
            }
            // Four-point Gauss-Legendre quadrature. Mean depth integrates r^2
            // times depth; the other integrand is F_enclosed(r)^2/r^2.
            for (u, w) in [
                (0.069431844202974, 0.173927422568727),
                (0.330009478207572, 0.326072577431273),
                (0.669990521792428, 0.326072577431273),
                (0.930568155797026, 0.173927422568727),
            ] {
                let x = inner + u * thickness;
                let within = u * thickness * (x * x + x * inner + inner * inner) / cube;
                let enclosed = fraction + within / layers as f64;
                potential += w * thickness * (enclosed / x).powi(2);
                mean_depth += w * 3. * x * x * thickness / (cube * layers as f64)
                    * ((r - outer) + (1. - u) * thickness);
            }
            previous = outer;
        }
        potential += self.gap_m / (r * (r + self.gap_m));
        let path = Path {
            length_m: mean_depth + self.gap_m,
            cold_area_m2_m3: 4. * PI * r * r / volume,
            radiator_area_m2_m3: 2. * PI * (r + self.gap_m).powi(2) / volume,
            delta_phi: G.val * mass * potential,
        };
        (volume, thickness, path)
    }
    /// Best aggregate and best aggregate/diameter light time on a logarithmic
    /// radius grid. Use identical plant power and radiator areal mass for all
    /// candidates. Open mass is a consumable microgravity comparison only.
    pub fn optimize(
        &self,
        design: &Design,
        job: Job,
        shape: Shape,
        channels: &[Channel],
        samples: usize,
    ) -> (ShapePoint, ShapePoint) {
        assert!(
            samples >= 2
                && !channels.is_empty()
                && !channels.iter().any(|c| matches!(c, Channel::OpenMass))
        );
        let layers = match shape {
            Shape::Solid | Shape::Shell => 1,
            Shape::Layered { shells } => {
                assert!(shells >= 2);
                shells
            }
        };
        let min = self.solid_radius();
        let max = (self.mass_kg / (4. * PI * self.radiator_kg_m2)).sqrt() - self.gap_m;
        let mut best: Option<ShapePoint> = None;
        let mut fastest: Option<ShapePoint> = None;
        let mut radii = vec![min];
        if shape != Shape::Solid {
            for i in 1..samples {
                let t = i as f64 / samples as f64;
                radii.push(min * (max / min).powf(t));
                // Resolve the other boundary too: installed mass vanishes as
                // the radiator and its support consume the last material.
                radii.push(max - (max - min) * 10f64.powf(-12. * t));
            }
            radii.sort_by(f64::total_cmp);
        }
        let at = |r: f64, ch: Channel| {
            let (v, t, path) = self.layout(r, layers);
            let mut d = *design;
            d.watts_m3 *= self.mass_kg / (self.installed_density_kg_m3 * v);
            let rate = d.point(job, path, ch).useful_ops_m3_s * v;
            let latency = 2. * (r + self.gap_m) / C.val;
            ShapePoint {
                shape,
                radius_m: r,
                outer_layer_thickness_m: t,
                mean_path_m: path.length_m,
                installed_m3: v,
                total_ops_s: rate,
                diameter_time_s: latency,
                ops_s_per_latency: rate / latency,
                channel: ch,
            }
        };
        for &ch in channels {
            let series: Vec<_> = radii.iter().map(|&r| at(r, ch)).collect();
            for latency in [false, true] {
                let score = |p: ShapePoint| {
                    if latency {
                        p.ops_s_per_latency
                    } else {
                        p.total_ops_s
                    }
                };
                let index = (0..series.len())
                    .max_by(|&i, &j| score(series[i]).total_cmp(&score(series[j])))
                    .unwrap();
                let mut p = series[index];
                if series.len() > 1 {
                    let mut a = radii[index.saturating_sub(1)].ln();
                    let mut b = radii[(index + 1).min(radii.len() - 1)].ln();
                    for _ in 0..40 {
                        let u = (2. * a + b) / 3.;
                        let v = (a + 2. * b) / 3.;
                        let x = at(u.exp(), ch);
                        let y = at(v.exp(), ch);
                        if score(x) > score(p) {
                            p = x;
                        }
                        if score(y) > score(p) {
                            p = y;
                        }
                        if score(x) > score(y) {
                            b = v;
                        } else {
                            a = u;
                        }
                    }
                }
                let winner = if latency { &mut fastest } else { &mut best };
                if winner.is_none_or(|old| score(p) > score(old)) {
                    *winner = Some(p);
                }
            }
        }
        (best.unwrap(), fastest.unwrap())
    }
}

/// Six comparable columns for the slab curve, in this order.
pub const SLAB_CHANNELS: [Channel; 6] = [
    Channel::Thermal,
    Channel::OpenMass,
    Channel::Loop { recovery: 0.999999 },
    Channel::Beam {
        absorption: 1e-6,
        remote_absorber: false,
    },
    Channel::Beam {
        absorption: 1e-4,
        remote_absorber: false,
    },
    Channel::Beam {
        absorption: 1e-2,
        remote_absorber: false,
    },
];

pub fn distance_curve(design: &Design, job: Job) -> Vec<(f64, [DesignPoint; 6])> {
    let body = Body::default();
    let r = body.solid_radius();
    (-3..=8)
        .map(|e| {
            let l = 10f64.powi(e);
            let path = Path::slab(l, body.mass_kg, r);
            (l, SLAB_CHANNELS.map(|ch| design.point(job, path, ch)))
        })
        .collect()
}

#[cfg(test)]
mod design_tests {
    use super::*;
    use crate::dag_pebble::{sha256_compression_steps, Compiler, Scheduler};
    fn job() -> Job {
        let d = sha256_compression_steps(4);
        let c = Compiler::new(&d);
        Job {
            schedule: c
                .scheduler(Scheduler::Bennett { arity: 2 })
                .measure(c.minimum_bits),
            port_bits: 1024,
            retired_bits: 256,
        }
    }
    #[test]
    fn coupled_beam_and_shared_budgets() {
        let d = Design::default();
        let j = job();
        for (l, row) in distance_curve(&d, j) {
            let p = Path::slab(l, JUPITER_MASS_KG, Body::default().solid_radius());
            assert!(
                row[3].useful_ops_m3_s >= row[4].useful_ops_m3_s
                    && row[4].useful_ops_m3_s >= row[5].useful_ops_m3_s
            );
            for (ch, v) in SLAB_CHANNELS.into_iter().zip(row) {
                assert!(v.useful_ops_m3_s > 0.);
                assert!(v.remote_heat_w_m3 <= sigma_sb().val * d.hot_k.powi(4) / l * (1. + 1e-9));
                assert!(v.refrigerator_electric_w_m3 + v.incident_w_m3 <= d.watts_m3 * (1. + 1e-9));
                if let Channel::Beam { absorption, .. } = ch {
                    let area = d.vascular_fraction / (2. * l);
                    let cap = narrowband_capacity(
                        v.incident_w_m3,
                        area * d.modes_m2,
                        d.band_hz,
                        d.beam_hz,
                        1. - absorption,
                    );
                    assert!(v.physical_bits_m3_s <= cap * (1. + 1e-9));
                    let sink = d.point(
                        j,
                        p,
                        Channel::Beam {
                            absorption,
                            remote_absorber: true,
                        },
                    );
                    assert!(sink.useful_ops_m3_s <= v.useful_ops_m3_s * (1. + 1e-9));
                }
            }
        }
    }
    #[test]
    fn mode_allocation_and_orthogonal_photons() {
        let band = ModeBand {
            frequency_hz: 1.9e14,
            slots_s: 1e13,
            transmission: 0.8,
        };
        let reference = narrowband_capacity(0.1, 2., band.slots_s, band.frequency_hz, 0.8);
        assert!((band_capacity(0.1, &[band, band]) / reference - 1.).abs() < 1e-12);
        let d = Design {
            beam_encoding: BeamEncoding::SinglePhoton,
            ..Design::default()
        };
        let j = job();
        let path = Path::slab(1., 0., 1.);
        let point = d.point(j, path, SLAB_CHANNELS[3]);
        let photon_rate = point.incident_w_m3 / (H.val * d.beam_hz);
        assert!(point.physical_bits_m3_s <= photon_rate * (1. - 1e-6) * (1. + 1e-10));
    }
    #[test]
    fn layers_conserve_mass_and_self_field() {
        let b = Body::default();
        let r = b.solid_radius();
        let (v, _, p) = b.layout(r, 1);
        let mass = v * b.installed_density_kg_m3;
        assert!(
            (mass + 4. * PI * (r + b.gap_m).powi(2) * b.radiator_kg_m2 - b.mass_kg).abs()
                < 1e-12 * b.mass_kg
        );
        assert!((p.length_m - b.gap_m - r / 4.).abs() < 1e-7 * r);
        let expected = G.val * mass / r * (0.2 + b.gap_m / (r + b.gap_m));
        assert!((p.delta_phi / expected - 1.).abs() < 1e-8);
        let (_, _, q) = b.layout(5. * r, 1);
        let (_, _, s) = b.layout(5. * r, 8);
        assert!(s.length_m > q.length_m);
        let a = b.optimize(
            &Design::default(),
            job(),
            Shape::Shell,
            &[Channel::Thermal, SLAB_CHANNELS[2]],
            80,
        );
        assert!(a.0.total_ops_s >= a.1.total_ops_s);
    }
}

/// Tabulate the measured gate and carrier counts, the density curves for
/// tight and clean schedules, and the two geometry objectives in SI units.
/// Exact integer numerators and the common useful-op denominator are written
/// for each circuit. Output is tab-separated for plotting or further analysis.
pub fn write_design_tables(mut out: impl std::io::Write) -> std::io::Result<()> {
    use crate::dag_pebble::{
        branching_sat_filter, gemm_int8_4x4, pareto, sha256_compression_steps, sha256_feistel,
        Compiler, Scheduler, FILTER_CLAUSES,
    };
    let design = Design::default();
    let body = Body::default();
    let channels = [
        SLAB_CHANNELS[0],
        SLAB_CHANNELS[2],
        SLAB_CHANNELS[3],
        SLAB_CHANNELS[4],
        SLAB_CHANNELS[5],
    ];
    for (name, dag, ports, retired, rounds) in [
        ("SHA4", sha256_compression_steps(4), 1024, 256, 4),
        ("SHA8", sha256_compression_steps(8), 1024, 256, 8),
        ("SHA16", sha256_compression_steps(16), 1024, 256, 16),
        ("GEMM", gemm_int8_4x4(), 768, 512, 0),
        ("SAT", branching_sat_filter(6, &FILTER_CLAUSES), 12, 9, 0),
    ] {
        let c = Compiler::new(&dag);
        let greedy = c.scheduler(Scheduler::Greedy {
            export_cycles_per_bit: 12,
        });
        let mut points = vec![];
        for (policy, curve) in [
            (
                "Bennett",
                c.scheduler(Scheduler::Bennett { arity: 2 }).curve(),
            ),
            ("Greedy", greedy.curve()),
        ] {
            for m in &curve {
                writeln!(
                    out,
                    "curve\t{name}\t{policy}\t{}\t{}\t{}\t{}",
                    m.workspace_bits, m.gate_cycles, m.exported_bits, m.useful_ops
                )?;
            }
            points.extend(curve);
        }
        for m in pareto(points) {
            writeln!(
                out,
                "front\t{name}\t{}\t{}\t{}\t{}",
                m.workspace_bits, m.gate_cycles, m.exported_bits, m.useful_ops
            )?;
        }
        let clean = if rounds > 0 {
            let m = sha256_feistel(rounds).stats;
            writeln!(
                out,
                "round-aware\t{name}\t{}\t{}\t{}\t{}",
                m.workspace_bits, m.gate_cycles, m.exported_bits, m.useful_ops
            )?;
            m
        } else {
            greedy.measure(c.full_history_bits)
        };
        for (policy, schedule) in [("tight", greedy.measure(c.minimum_bits)), ("clean", clean)] {
            let job = Job {
                schedule,
                port_bits: ports,
                retired_bits: retired,
            };
            for (length, row) in distance_curve(&design, job) {
                write!(out, "slab\t{name}\t{policy}\t{length}")?;
                for p in row {
                    write!(out, "\t{:.8e}", p.useful_ops_m3_s)?;
                }
                writeln!(out)?;
            }
            for shape in [Shape::Solid, Shape::Shell, Shape::Layered { shells: 8 }] {
                let (a, b) = body.optimize(&design, job, shape, &channels, 512);
                for (obj, p) in [("rate", a), ("latency", b)] {
                    writeln!(out,"body\t{name}\t{policy}\t{shape:?}\t{obj}\t{:.8e}\t{:.8e}\t{:.8e}\t{:.8e}\t{:.8e}\t{:.8e}\t{:?}",
                        p.radius_m,p.outer_layer_thickness_m,p.mean_path_m,p.diameter_time_s,p.total_ops_s,p.ops_s_per_latency,p.channel)?;
                }
            }
        }
    }
    Ok(())
}
