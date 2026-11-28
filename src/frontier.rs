//! Conditional frontier for parallel gates, pipelined streams and globally mixed state.
//! Rates are per distant second; device times, temperatures and heats are local.
use crate::bounds::SchwarzschildSurface;
use crate::eos::{peak, Body, SubstrateEos, FC8_LIMIT_PA};
use crate::units::consts::{ATOMIC_MASS_UNIT, C, G, H, HBAR, KB, M_SUN};
use cobyla::{minimize, RhoBeg, StopTols};
use std::f64::consts::{LN_2, PI};
use std::sync::OnceLock;

const SIGMA: f64 = 5.670374419e-8;
const C2: f64 = C.val * C.val;
pub const CMB: f64 = 2.725;
const YEAR: f64 = 31557600.;

#[derive(Clone, Copy, Debug)]
pub enum ActionModel {
    /// Thermal viscous drag calibrated at the mode frequency; hysteresis is priced separately.
    Mechanical {
        mode_mass_kg: f64,
        omega_s: f64,
        stroke_m: f64,
        inverse_q_ref: f64,
        reference_k: f64,
        temperature_exponent: f64,
    },
    /// Overdamped phase ramp: V = (h/2e) d(phi/2pi)/dt.
    Josephson {
        flux_excursion_wb: f64,
        shunt_ohm: f64,
    },
    /// Linear-response loss of a moment following a rotating field with relaxation lag.
    Spin {
        alignment_j: f64,
        response_s: f64,
        angle_rad: f64,
    },
}

impl ActionModel {
    pub fn xi(self, t: f64) -> f64 {
        match self {
            Self::Mechanical {
                mode_mass_kg,
                omega_s,
                stroke_m,
                inverse_q_ref,
                reference_k,
                temperature_exponent,
            } => {
                mode_mass_kg
                    * omega_s
                    * stroke_m.powi(2)
                    * inverse_q_ref
                    * (t / reference_k).powf(temperature_exponent)
            }
            Self::Josephson {
                flux_excursion_wb,
                shunt_ohm,
            } => flux_excursion_wb.powi(2) / shunt_ohm,
            Self::Spin {
                alignment_j,
                response_s,
                angle_rad,
            } => alignment_j * response_s * angle_rad.powi(2),
        }
    }
}

/// Loss angle for one switching half-cycle. The frequency sets the retention energy
/// of the signal mode, independently of the duration of the controlled stroke.
#[derive(Clone, Copy, Debug)]
pub struct Hysteresis {
    pub omega_s: f64,
    pub quality_factor: f64,
    pub retention_quanta: f64,
}

impl Hysteresis {
    pub fn half_cycle_j(self, tc: f64, drive_min_j: f64) -> f64 {
        let zero_point = 0.5 * HBAR.val * self.omega_s;
        let mode_energy = if tc == 0. {
            zero_point
        } else {
            zero_point / (zero_point / (KB.val * tc)).tanh()
        };
        PI * drive_min_j.max(self.retention_quanta * mode_energy) / self.quality_factor
    }
}

/// Radiator heat per joule removed from the cold stage at second-law efficiency eta.
pub fn refrigerator_multiplier(tc: f64, tr: f64, eta: f64) -> f64 {
    1. + (tr - tc) / (eta * tc)
}

#[derive(Clone, Copy, Debug)]
pub struct Device {
    pub name: &'static str,
    pub action: ActionModel,
    pub hysteresis: Option<Hysteresis>,
    /// Equilibrium symmetric flip rate per kelvin (half the longitudinal relaxation rate).
    pub korringa_flip_hz_per_k: f64,
    pub mass_kg: f64,
    pub minimum_switch_s: f64,
    pub drive_excitation_j: f64,
    pub core_range_k: (f64, f64),
    pub barrier_j: f64,
    pub attempt_hz: f64,
    pub spontaneous_hz: f64,
    /// Recovery samples independent parity-flip errors once per correction interval.
    pub correction_interval_s: f64,
    pub max_syndrome_probability: f64,
}

impl Device {
    pub fn diamond() -> Self {
        Self {
            name: "diamond",
            action: ActionModel::Mechanical {
                mode_mass_kg: 1e-22,
                omega_s: 2. * PI * 1e10,
                stroke_m: 1e-9,
                inverse_q_ref: 1e-4,
                reference_k: 100.,
                temperature_exponent: 3.,
            },
            hysteresis: Some(Hysteresis {
                omega_s: 2. * PI * 1e10,
                quality_factor: 1e7,
                retention_quanta: 40.,
            }),
            korringa_flip_hz_per_k: 0.,
            mass_kg: 3e-21,
            minimum_switch_s: 1e-10,
            drive_excitation_j: 1e-20,
            core_range_k: (0.5, 500.),
            barrier_j: KB.val * 3500.,
            attempt_hz: 1e11,
            spontaneous_hz: 0.01,
            correction_interval_s: 1e-8,
            max_syndrome_probability: 0.01,
        }
    }
    pub fn josephson() -> Self {
        Self {
            name: "Josephson",
            action: ActionModel::Josephson {
                flux_excursion_wb: 2.067833848e-15,
                shunt_ohm: 1000.,
            },
            hysteresis: None,
            korringa_flip_hz_per_k: 0.,
            mass_kg: 1e-18,
            minimum_switch_s: 2e-11,
            drive_excitation_j: 1e-21,
            core_range_k: (0.05, 8.),
            barrier_j: KB.val * 150.,
            attempt_hz: 1e11,
            spontaneous_hz: 0.1,
            correction_interval_s: 1e-9,
            max_syndrome_probability: 0.01,
        }
    }
    pub fn compact() -> Self {
        Self {
            name: "spin",
            action: ActionModel::Spin {
                alignment_j: 1e-15,
                response_s: 1e-18,
                angle_rad: PI,
            },
            hysteresis: None,
            korringa_flip_hz_per_k: 0.,
            mass_kg: 1e-23,
            minimum_switch_s: 1e-16,
            drive_excitation_j: 1e-15,
            core_range_k: (1., 1e8),
            barrier_j: 1e-14,
            attempt_hz: 1e19,
            spontaneous_hz: 100.,
            correction_interval_s: 1e-13,
            max_syndrome_probability: 0.01,
        }
    }

    /// Phenomenological 13C register in conducting carbon. K_s is the spin Knight shift.
    pub fn carbon_spin(knight_shift: f64) -> Self {
        let omega = 2. * PI * 1e8;
        let korringa_constant =
            HBAR.val / (4. * PI * KB.val) * (1.76085963e11_f64 / 6.728284e7).powi(2);
        Self {
            name: "carbon-13 spin",
            action: ActionModel::Spin {
                alignment_j: HBAR.val * omega,
                response_s: 1e-9,
                angle_rad: PI,
            },
            hysteresis: Some(Hysteresis {
                omega_s: omega,
                quality_factor: 3e7,
                retention_quanta: 40.,
            }),
            korringa_flip_hz_per_k: knight_shift.powi(2) / (2. * korringa_constant),
            mass_kg: 2e-23,
            minimum_switch_s: 1e-8,
            drive_excitation_j: 1e-22,
            core_range_k: (0.5, 1e4),
            barrier_j: KB.val * 3500.,
            attempt_hz: 1e9,
            spontaneous_hz: 0.01,
            correction_interval_s: 1e-8,
            max_syndrome_probability: 0.01,
        }
    }

    pub fn carbon_lattice() -> Self {
        let omega = 2. * PI * 1e12;
        Self {
            name: "Coulomb lattice",
            action: ActionModel::Mechanical {
                mode_mass_kg: 2e-24,
                omega_s: omega,
                stroke_m: 1e-11,
                inverse_q_ref: 1e-3,
                reference_k: 100.,
                temperature_exponent: 2.,
            },
            hysteresis: Some(Hysteresis {
                omega_s: omega,
                quality_factor: 100.,
                retention_quanta: 40.,
            }),
            minimum_switch_s: 1e-12,
            mass_kg: 2e-23,
            ..Self::diamond()
        }
    }

    pub fn hysteretic_j(self, tc: f64) -> f64 {
        self.hysteresis
            .map_or(0., |h| h.half_cycle_j(tc, self.drive_excitation_j))
    }

    // Once per local physical gate. Keeping these coefficients common to the public
    // energy law and the clock optimizer also prices the error heat of a stalled lane.
    fn gate_heat(self, tc: f64, tr: f64, eff: f64) -> Option<Cost> {
        let lift = refrigerator_multiplier(tc, tr, eff);
        Some(Cost {
            inverse: lift * self.action.xi(tc),
            fixed: lift * self.hysteretic_j(tc),
            linear: lift * KB.val * tc * LN_2 * self.syndrome_bits_s(tc)?,
        })
    }

    fn valid(self) -> bool {
        let (lo, hi) = self.core_range_k;
        lo > 0.
            && hi >= lo
            && hi.is_finite()
            && self.mass_kg > 0.
            && self.minimum_switch_s > 0.
            && self.drive_excitation_j > 0.
            && self.barrier_j >= 0.
            && self.attempt_hz >= 0.
            && self.korringa_flip_hz_per_k.is_finite()
            && self.korringa_flip_hz_per_k >= 0.
            && self.hysteresis.is_none_or(|h| {
                h.quality_factor > 0.
                    && h.omega_s > 0.
                    && h.retention_quanta >= 0.
                    && h.half_cycle_j(hi, self.drive_excitation_j).is_finite()
            })
            && self.spontaneous_hz >= 0.
            && self.correction_interval_s > 0.
            && (0.0..0.5).contains(&self.max_syndrome_probability)
            && [self.action.xi(lo), self.action.xi(hi)]
                .iter()
                .all(|x| x.is_finite() && *x > 0.)
    }

    /// Shannon limit for a compressible stream of parity syndromes; includes the information
    /// in the no-error outcomes. The threshold is an assumed code operating condition.
    pub fn syndrome_bits_s(self, t: f64) -> Option<f64> {
        let rate = self.spontaneous_hz
            + self.korringa_flip_hz_per_k * t
            + self.attempt_hz * (-self.barrier_j / (KB.val * t)).exp();
        let p = -0.5 * (-2. * rate * self.correction_interval_s).exp_m1();
        if !(p >= 0. && p <= self.max_syndrome_probability) {
            return None;
        }
        if p == 0. {
            return Some(0.);
        }
        Some((-p * p.ln() - (1. - p) * (-p).ln_1p()) / (LN_2 * self.correction_interval_s))
    }

    pub fn radiator_energy_j(
        self,
        tau: f64,
        tc: f64,
        tr: f64,
        eff: f64,
        algorithm_bits: f64,
    ) -> Option<f64> {
        if !(tau > 0. && tr >= tc && tc > 0. && eff > 0. && eff <= 1. && algorithm_bits >= 0.) {
            return None;
        }
        Some(self.gate_heat(tc, tr, eff)?.at(tau) + algorithm_bits * KB.val * tr * LN_2)
    }
}

pub fn adiabatic_rate(power_w: f64, gates: f64, xi: f64, tc: f64, tr: f64, eff: f64) -> f64 {
    (power_w * gates / (refrigerator_multiplier(tc, tr, eff) * xi)).sqrt()
}

#[derive(Clone, Copy, Debug)]
pub enum Supply {
    /// service life is measured at infinity; plant power and fuel energy are local.
    Stored {
        life_s: f64,
        efficiency: f64,
        plant_w_kg: f64,
    },
    /// Delivered power after collection/conversion; receiver mass is charged per local watt.
    External {
        max_w_at_infinity: f64,
        receiver_w_kg: f64,
    },
}

#[derive(Clone, Copy, Debug)]
pub struct Scenario {
    pub devices: [Device; 3],
    pub carbon_devices: [Device; 2],
    pub mixing_kappa: f64,
    pub external_service_life_s: f64,
    /// Managed clusters pay orbital infrastructure mass. Unguided ones must survive relaxation.
    pub unguided_compact_clusters: bool,
    pub supply: Supply,
    pub radiator_kg_m2: f64,
    pub radiator_max_k: f64,
    pub carnot_efficiency: f64,
    pub memory_site_fraction: f64,
    pub sync_fraction: f64,
    pub message_bits: f64,
    pub trace_bits: f64,
    pub trace_residence_s: f64,
    pub io_bits: f64,
    pub orbital_fill: f64,
    pub orbital_speed_limit_m_s: f64,
    pub support_fraction: f64,
    pub orbital_overhead_fraction: f64,
    pub dynamical_deadlines: f64,
}

impl Default for Scenario {
    fn default() -> Self {
        Self {
            carbon_devices: [Device::carbon_spin(1e-4), Device::carbon_lattice()],
            mixing_kappa: 1.,
            external_service_life_s: 1e10 * YEAR,
            unguided_compact_clusters: false,
            devices: [Device::diamond(), Device::josephson(), Device::compact()],
            supply: Supply::Stored {
                life_s: 1e10 * YEAR,
                efficiency: 0.007,
                plant_w_kg: 1e4,
            },
            radiator_kg_m2: 0.001,
            radiator_max_k: 1200.,
            carnot_efficiency: 0.5,
            memory_site_fraction: 0.05,
            sync_fraction: 0.01,
            message_bits: 64.,
            trace_bits: 0.25,
            trace_residence_s: 1e-3,
            io_bits: 1e-5,
            orbital_fill: 0.01,
            orbital_speed_limit_m_s: 0.01 * C.val,
            support_fraction: 0.08,
            orbital_overhead_fraction: 0.12,
            dynamical_deadlines: 1.,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Objective {
    Aggregate,
    Integrated,
    Coherent,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Architecture {
    CarbonBody,
    DegenerateCarbonBody,
    IronBody,
    Orbital,
    CompactBody,
    CompactCluster,
}

#[derive(Debug, Clone, Copy)]
struct Layout {
    kind: Architecture,
    device: Device,
    min_r: f64,
    max_r: f64,
    node_area: f64,
    node_lapse: f64,
    qualified_kg: f64,
    atom_kg: f64,
    nodes: f64,
}

fn sphere_area(r: f64) -> f64 {
    4. * PI * r * r
}
fn log_lerp(lo: f64, hi: f64, x: f64) -> f64 {
    if x <= 0. {
        lo
    } else if x >= 1. {
        hi
    } else {
        (lo * (x * (hi / lo).ln()).exp()).clamp(lo, hi)
    }
}

pub fn compact_peak() -> Body {
    static PEAK: OnceLock<Body> = OnceLock::new();
    *PEAK.get_or_init(|| peak(SubstrateEos::DegenerateCompact, (1e34, 1e36), |b| b.mass_kg))
}

/// Peters circular-orbit coalescence time inverted for initial relative semimajor axis.
pub fn peters_spacing_m(m1: f64, m2: f64, life_s: f64) -> f64 {
    ((256. / 5.) * (G.val * m1) * (G.val * m2) * (G.val * (m1 + m2)) * life_s / C.val.powi(5))
        .sqrt()
        .sqrt()
}

fn compact_cluster_floor(m: f64, n: f64, node_radius: f64, s: &Scenario) -> Option<f64> {
    let life = match s.supply {
        Supply::Stored { life_s, .. } => life_s,
        Supply::External { .. } => s.external_service_life_s,
    };
    let virial = G.val * m / s.orbital_speed_limit_m_s.powi(2);
    let packing = node_radius * (n / s.orbital_fill).cbrt();
    let gw = peters_spacing_m(m / n, m / n, life) * n.cbrt();
    // Half-mass relaxation for a many-body equal-mass cluster with r_h = R/2.
    // A free binary has no many-body relaxation. Small unguided multiples need an
    // explicitly stable hierarchy, which this homogeneous cluster family does not provide.
    let relaxation = if s.unguided_compact_clusters && n > 2. {
        if n < 32. {
            return None;
        }
        2. * ((G.val * m) * (life * (0.11 * n).ln() / (0.138 * n)).powi(2)).cbrt()
    } else {
        0.
    };
    Some(virial.max(packing).max(gw).max(relaxation))
}

fn layouts(m: f64, s: &Scenario) -> Vec<Layout> {
    let mut out = Vec::new();
    let solid = |body: Body, kind, device, atom_kg| Layout {
        kind,
        device,
        min_r: body.radius_m,
        max_r: body.radius_m,
        node_area: f64::INFINITY,
        node_lapse: 1.,
        qualified_kg: f64::INFINITY,
        atom_kg,
        nodes: 1.,
    };
    for (e, limit, kind, dev, a) in [
        (
            SubstrateEos::ColdCarbon,
            FC8_LIMIT_PA.next_down(),
            Architecture::CarbonBody,
            s.devices[0],
            12.,
        ),
        // Operating pressure qualification of the assumed superconducting assembly.
        (
            SubstrateEos::ColdIron,
            1e9,
            Architecture::IronBody,
            s.devices[1],
            56.,
        ),
    ] {
        if let Some(b) = e.at_mass(m, limit, 1.) {
            out.push(solid(b, kind, dev, a * ATOMIC_MASS_UNIT.val));
        }
    }
    let carbon = SubstrateEos::ColdCarbon;
    static FC8_END: OnceLock<Body> = OnceLock::new();
    if m > FC8_END
        .get_or_init(|| carbon.integrate(FC8_LIMIT_PA).unwrap())
        .mass_kg
    {
        if let Some(b) = carbon.at_mass(m, carbon.maximum_central_pressure(), 1.) {
            if b.post_fc8_mass_kg > 0. {
                // Dilute spin-bearing 13C in a predominantly 12C host. For lattice modes
                // every ion is an eligible memory site.
                for (dev, site_fraction) in s.carbon_devices.into_iter().zip([0.011, 1.]) {
                    out.push(Layout {
                        qualified_kg: b.post_fc8_mass_kg,
                        ..solid(
                            b,
                            Architecture::DegenerateCarbonBody,
                            dev,
                            12. * ATOMIC_MASS_UNIT.val / site_fraction,
                        )
                    });
                }
            }
        }
    }
    let orbital_min = (G.val * m / s.orbital_speed_limit_m_s.powi(2))
        .max((3. * m / (4. * PI * 3515. * s.orbital_fill)).cbrt());
    let max_r = orbital_min.max((m / (4. * PI * s.radiator_kg_m2)).sqrt());
    for (device, a) in [(s.devices[0], 12.), (s.devices[1], 56.)] {
        out.push(Layout {
            kind: Architecture::Orbital,
            device,
            min_r: orbital_min,
            max_r,
            node_lapse: 1.,
            node_area: f64::INFINITY,
            qualified_kg: f64::INFINITY,
            atom_kg: a * ATOMIC_MASS_UNIT.val,
            nodes: 1.,
        });
    }
    // Accessible astrophysical nodes are assumed to require a stellar reservoir.
    if m >= 0.8 * M_SUN.val {
        let limit = compact_peak();
        let nodes = (m / limit.mass_kg).ceil();
        let b = SubstrateEos::DegenerateCompact
            .at_mass(m / nodes, limit.central_pressure_pa, 1.)
            .unwrap();
        if nodes == 1. {
            out.push(solid(
                b,
                Architecture::CompactBody,
                s.devices[2],
                ATOMIC_MASS_UNIT.val,
            ));
        } else if let Some(min_r) = compact_cluster_floor(m, nodes, b.radius_m, s) {
            out.push(Layout {
                kind: Architecture::CompactCluster,
                device: s.devices[2],
                min_r,
                max_r: min_r,
                node_area: nodes * sphere_area(b.radius_m),
                node_lapse: SchwarzschildSurface::new(b.mass_kg, b.radius_m)
                    .unwrap()
                    .lapse,
                qualified_kg: f64::INFINITY,
                atom_kg: ATOMIC_MASS_UNIT.val,
                nodes,
            });
        }
    }
    out
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Limit {
    Mass,
    Surface,
    Supply,
    Storage,
    Substrate,
    Quantum,
}

#[derive(Debug, Clone)]
pub struct Design {
    pub objective: Objective,
    pub architecture: Architecture,
    pub device: &'static str,
    pub limit: Limit,
    pub mass_kg: f64,
    pub radius_m: f64,
    pub nodes: f64,
    pub local_core_k: f64,
    pub local_radiator_k: f64,
    pub lapse: f64,
    pub switch_s: f64,
    pub useful_ops_s: f64,
    pub physical_gates_s: f64,
    pub mass_utilization: f64,
    pub surface_utilization: f64,
    pub active_gate_count: f64,
    pub serial_depth_hz: f64,
    pub dynamical_time_s: f64,
    pub sync_wait_s: f64,
    pub power_infinity_w: f64,
    pub local_energy_per_useful_op_j: f64,
    pub area_m2: f64,
    pub memory_bits: f64,
    pub retained_trace_fraction: f64,
    pub logic_kg: f64,
    pub memory_kg: f64,
    pub radiator_kg: f64,
    pub plant_kg: f64,
    pub fuel_kg: f64,
    pub structure_kg: f64,
    pub reserve_kg: f64,
}

impl Design {
    /// Distant whole-state physical layers/s when computation and communication overlap.
    /// Both the local physical clock and a one-way diameter crossing must fit in each layer.
    pub fn global_layer_ceiling_hz(&self) -> f64 {
        self.serial_depth_hz.min(self.lapse / self.switch_s)
    }
}

/// Each reciprocal capacity is a*tau + b/tau + d. The maximum is convex in log(tau).
#[derive(Debug, Clone, Copy, Default)]
struct Cost {
    linear: f64,
    inverse: f64,
    fixed: f64,
}
impl Cost {
    fn at(self, t: f64) -> f64 {
        self.linear * t + self.inverse / t + self.fixed
    }
    fn scaled(self, k: f64) -> Self {
        Self {
            linear: self.linear * k,
            inverse: self.inverse * k,
            fixed: self.fixed * k,
        }
    }
    fn plus(self, b: Self) -> Self {
        Self {
            linear: self.linear + b.linear,
            inverse: self.inverse + b.inverse,
            fixed: self.fixed + b.fixed,
        }
    }
}

fn clock_optimum(limits: &[(Limit, Cost)], min_tau: f64, max_tau: f64) -> (f64, Limit, f64) {
    let binding = |t: f64| {
        let mut best = limits[0];
        for &entry in &limits[1..] {
            if entry.1.at(t) > best.1.at(t) {
                best = entry;
            }
        }
        best
    };
    let mut best = (min_tau, binding(min_tau).0, binding(min_tau).1.at(min_tau));
    let mut consider = |t: f64| {
        if t.is_finite() && t >= min_tau && t <= max_tau {
            let (id, c) = binding(t);
            if c.at(t) < best.2 {
                best = (t, id, c.at(t));
            }
        }
    };
    consider(max_tau);
    for (i, &(_, c)) in limits.iter().enumerate() {
        if c.linear > 0. {
            consider((c.inverse / c.linear).sqrt());
        }
        // Smooth minima and pairwise intersections exhaust the possible active sets.
        for &(_, d) in &limits[..i] {
            let (a, b, k) = (
                c.linear - d.linear,
                c.fixed - d.fixed,
                c.inverse - d.inverse,
            );
            if a == 0. {
                if b != 0. {
                    consider(-k / b);
                }
                continue;
            }
            let disc = b * b - 4. * a * k;
            if disc >= 0. {
                let root = -0.5 * (b + disc.sqrt().copysign(b));
                consider(root / a);
                if root != 0. {
                    consider(k / root);
                }
            }
        }
    }
    (best.0, best.1, 1. / best.2)
}

fn evaluate(m: f64, s: &Scenario, l: Layout, obj: Objective, x: &[f64]) -> Option<Design> {
    let r = log_lerp(l.min_r, l.max_r, x[3]);
    let surface = SchwarzschildSurface::new(m, r)?;
    let alpha = surface.lapse * l.node_lapse;
    let dev = l.device;
    let compact = matches!(
        l.kind,
        Architecture::CompactBody | Architecture::CompactCluster
    );
    let hot = if compact { 1e8 } else { s.radiator_max_k };
    let low = dev.core_range_k.0.max(CMB / alpha * (1. + 1e-8));
    if low > hot {
        return None;
    }
    let tr = log_lerp(low, hot, x[1]);
    // Temperature-dependent heat terms have different minima, particularly at zero lift.
    // Optimize their full sum on the physical interval, including the passive endpoint.
    let cold_max = dev.core_range_k.1.min(tr);
    let tc = log_lerp(dev.core_range_k.0, cold_max, x[0]);
    let retained = x[2];
    let gate_factor = 1. + retained * s.trace_bits; // one inverse gate per retained trace bit
    let gate_heat = dev.gate_heat(tc, tr, s.carnot_efficiency)?;
    let lag = 2. * r / C.val; // optimistic flat diameter lower bound as seen at infinity
    let dyn_time = (4. * PI * r.powi(3) / (3. * G.val * m)).sqrt();
    let sync = if obj == Objective::Integrated {
        s.sync_fraction
    } else {
        0.
    };
    let mixed = obj == Objective::Coherent;
    if (mixed || sync > 0.) && lag > dyn_time * s.dynamical_deadlines {
        return None;
    }
    let wait = sync * lag;
    let lane_seconds = Cost {
        linear: gate_factor / alpha,
        inverse: 0.,
        fixed: wait,
    };
    let trace = retained * s.trace_bits * s.trace_residence_s;
    let bits = lane_seconds.plus(Cost {
        fixed: trace + (if mixed { gate_factor * lag } else { wait }) * s.message_bits,
        ..Cost::default()
    });
    let kg_per_bit = l.atom_kg / s.memory_site_fraction;
    let memory = bits.scaled(kg_per_bit);
    let logic = lane_seconds.scaled(dev.mass_kg);
    let heat = gate_heat.scaled(gate_factor).plus(Cost {
        fixed: gate_heat.linear * alpha * wait
            + KB.val * tr * LN_2 * (s.io_bits + (1. - retained) * s.trace_bits),
        ..Cost::default()
    });
    let local_w = heat.scaled(1. / alpha);
    let bath = CMB / alpha;
    let flux = SIGMA * surface.escape * (tr - bath) * (tr + bath) * (tr * tr + bath * bath);
    let area = local_w.scaled(1. / flux);
    let (fuel_per_w, plant_per_w, max_power) = match s.supply {
        Supply::Stored {
            life_s,
            efficiency,
            plant_w_kg,
        } => (
            alpha * life_s / (efficiency * C2),
            1. / plant_w_kg,
            f64::INFINITY,
        ),
        Supply::External {
            max_w_at_infinity,
            receiver_w_kg,
        } => (0., 1. / receiver_w_kg, max_w_at_infinity),
    };
    let orbital = matches!(l.kind, Architecture::Orbital | Architecture::CompactCluster);
    let mut structure = m * s.support_fraction;
    if orbital {
        structure += m * s.orbital_overhead_fraction;
    }
    let mass_cost = logic
        .plus(memory)
        .plus(area.scaled(s.radiator_kg_m2))
        .plus(local_w.scaled(fuel_per_w + plant_per_w));
    let avail_area = sphere_area(r).min(l.node_area);
    let bek = 2. * PI * r * m * C.val / (HBAR.val * LN_2);
    let quantum = 4. * m * C2 / H.val * alpha;
    let limits = [
        (Limit::Mass, mass_cost.scaled(1. / (m - structure))),
        (Limit::Surface, area.scaled(1. / avail_area)),
        (Limit::Supply, local_w.scaled(alpha * alpha / max_power)),
        (Limit::Storage, bits.scaled(1. / bek)),
        (
            Limit::Substrate,
            logic.plus(memory).scaled(1. / l.qualified_kg),
        ),
        (
            Limit::Quantum,
            Cost {
                fixed: gate_factor / quantum,
                ..Cost::default()
            },
        ),
    ];
    let min_tau = dev
        .minimum_switch_s
        .max(H.val / (4. * dev.drive_excitation_j))
        .max(if mixed {
            alpha * lag / s.mixing_kappa
        } else {
            0.
        });
    let deadline_tau = if mixed {
        // The state exchange overlaps a physical layer; its propagation was checked above.
        alpha * s.dynamical_deadlines * dyn_time
    } else if sync > 0. {
        alpha * (s.dynamical_deadlines * dyn_time - lag) / gate_factor
    } else {
        f64::INFINITY
    };
    if deadline_tau < min_tau {
        return None;
    }
    let (tau, limit, q) = clock_optimum(&limits, min_tau, deadline_tau);
    let power = q * local_w.at(tau);
    let (logic_kg, memory_kg, radiator_kg) = (
        q * logic.at(tau),
        q * memory.at(tau),
        q * area.at(tau) * s.radiator_kg_m2,
    );
    let (plant_kg, fuel_kg) = (power * plant_per_w, power * fuel_per_w);
    Some(Design {
        objective: obj,
        architecture: l.kind,
        device: dev.name,
        limit,
        mass_kg: m,
        radius_m: r,
        nodes: l.nodes,
        local_core_k: tc,
        local_radiator_k: tr,
        lapse: alpha,
        switch_s: tau,
        useful_ops_s: q,
        physical_gates_s: q * gate_factor,
        mass_utilization: q * limits[0].1.at(tau),
        surface_utilization: q * limits[1].1.at(tau),
        active_gate_count: q * lane_seconds.at(tau),
        serial_depth_hz: 1. / lag,
        dynamical_time_s: dyn_time,
        sync_wait_s: wait,
        power_infinity_w: alpha * alpha * power,
        local_energy_per_useful_op_j: heat.at(tau),
        area_m2: q * area.at(tau),
        memory_bits: q * bits.at(tau),
        retained_trace_fraction: retained,
        logic_kg,
        memory_kg,
        radiator_kg,
        plant_kg,
        fuel_kg,
        structure_kg: structure,
        reserve_kg: (m - structure - logic_kg - memory_kg - radiator_kg - plant_kg - fuel_kg)
            .max(0.),
    })
}

/// Profile the radius before the temperature search. Feasible swarms can always expand the
/// enclosing area for aggregate work. Global dependencies introduce an interior optimum.
fn profile_radius(m: f64, s: &Scenario, l: Layout, obj: Objective, x: &[f64]) -> Option<Design> {
    let at = |r: f64| evaluate(m, s, l, obj, &[x[0], x[1], x[2], r]);
    if l.min_r == l.max_r
        || (matches!(s.supply, Supply::Stored { .. })
            && (obj == Objective::Aggregate
                || (obj == Objective::Integrated && s.sync_fraction == 0.)))
    {
        return at(1.);
    }
    let (mut lo, mut hi) = (0., 1.);
    let phi = 0.5 * (5_f64.sqrt() - 1.);
    let mut a = hi - phi * (hi - lo);
    let mut b = lo + phi * (hi - lo);
    let mut va = at(a);
    let mut vb = at(b);
    let score = |d: &Option<Design>| d.as_ref().map_or(0., |d| d.useful_ops_s);
    for _ in 0..26 {
        if score(&va) < score(&vb) {
            lo = a;
            a = b;
            va = vb;
            b = lo + phi * (hi - lo);
            vb = at(b);
        } else {
            hi = b;
            b = a;
            vb = va;
            a = hi - phi * (hi - lo);
            va = at(a);
        }
    }
    [va, vb, at(0.), at(1.)]
        .into_iter()
        .flatten()
        .max_by(|a, b| a.useful_ops_s.total_cmp(&b.useful_ops_s))
}

fn best_design(m: f64, s: &Scenario, candidates: &[Layout], obj: Objective) -> Option<Design> {
    let mut best: Option<Design> = None;
    for &l in candidates {
        let loss = |x: &[f64], _: &mut ()| {
            profile_radius(m, s, l, obj, x).map_or(1e6, |d| -(d.useful_ops_s / m).ln())
        };
        let bounds = [(0., 1.); 3];
        let cons: [fn(&[f64], &mut ()) -> f64; 0] = [];
        for initial in [
            [1.00, 0.02, 1.],
            [1.00, 0.70, 1.],
            [0.20, 0.95, 0.],
            [0.72, 0.95, 0.5],
        ] {
            let solution = minimize(
                loss,
                &initial,
                &bounds,
                &cons,
                (),
                220,
                RhoBeg::All(0.16),
                Some(StopTols {
                    xtol_abs: vec![2e-5; 3],
                    ..Default::default()
                }),
            );
            let x = match solution {
                Ok((_, v, _)) | Err((_, v, _)) => v,
            };
            if x.len() != 3 || !x.iter().all(|v| (0.0..=1.0).contains(v)) {
                continue;
            }
            if let Some(d) = profile_radius(m, s, l, obj, &x) {
                if best
                    .as_ref()
                    .is_none_or(|old| d.useful_ops_s > old.useful_ops_s)
                {
                    best = Some(d);
                }
            }
        }
    }
    best
}

impl Scenario {
    fn choices(&self, m: f64) -> Option<Vec<Layout>> {
        if !(m.is_finite()
            && (1e-3..=1e36).contains(&m)
            && self
                .devices
                .iter()
                .chain(&self.carbon_devices)
                .all(|d| d.valid())
            && self.mixing_kappa > 0.
            && self.mixing_kappa.is_finite()
            && self.external_service_life_s > 0.
            && self.external_service_life_s.is_finite()
            && self.radiator_kg_m2 > 0.
            && self.radiator_max_k > CMB
            && self.carnot_efficiency > 0.
            && self.carnot_efficiency <= 1.
            && self.memory_site_fraction > 0.
            && self.memory_site_fraction <= 1.
            && (0.0..=1.0).contains(&self.sync_fraction)
            && self.dynamical_deadlines > 0.
            && self.orbital_fill > 0.
            && self.orbital_fill <= 1.
            && self.orbital_speed_limit_m_s > 0.
            && self.orbital_speed_limit_m_s < C.val
            && self.support_fraction >= 0.
            && self.orbital_overhead_fraction >= 0.
            && self.support_fraction + self.orbital_overhead_fraction < 1.
            && [
                self.message_bits,
                self.trace_bits,
                self.trace_residence_s,
                self.io_bits,
            ]
            .iter()
            .all(|v| v.is_finite() && *v >= 0.))
        {
            return None;
        }
        match self.supply {
            Supply::Stored {
                life_s,
                efficiency,
                plant_w_kg,
            } if !(life_s > 0. && efficiency > 0. && efficiency <= 1. && plant_w_kg > 0.) => {
                return None
            }
            Supply::External {
                max_w_at_infinity,
                receiver_w_kg,
            } if !(max_w_at_infinity > 0. && receiver_w_kg > 0.) => return None,
            _ => {}
        }
        Some(layouts(m, self))
    }

    pub fn optimize_objective(&self, m: f64, objective: Objective) -> Option<Design> {
        best_design(m, self, &self.choices(m)?, objective)
    }

    pub fn optimize_all(&self, m: f64) -> Option<[Design; 3]> {
        let choices = self.choices(m)?;
        Some([
            best_design(m, self, &choices, Objective::Aggregate)?,
            best_design(m, self, &choices, Objective::Integrated)?,
            best_design(m, self, &choices, Objective::Coherent)?,
        ])
    }

    pub fn optimize(&self, m: f64) -> Option<(Design, Design)> {
        let choices = self.choices(m)?;
        Some((
            best_design(m, self, &choices, Objective::Aggregate)?,
            best_design(m, self, &choices, Objective::Integrated)?,
        ))
    }

    /// Include the narrow stellar window and sample either side of each endpoint.
    pub fn mass_grid_all(&self) -> Vec<[Design; 3]> {
        let mut masses: Vec<_> = (0..=90)
            .map(|i| 10f64.powf(-3. + 39. * i as f64 / 90.))
            .collect();
        let carbon = SubstrateEos::ColdCarbon;
        for m in [
            carbon.integrate(FC8_LIMIT_PA).unwrap().mass_kg,
            0.8 * M_SUN.val,
            carbon
                .integrate(carbon.maximum_central_pressure())
                .unwrap()
                .mass_kg,
            compact_peak().mass_kg,
        ] {
            masses.extend([m * (1. - 1e-5), m, m * (1. + 1e-5)]);
        }
        masses.sort_by(f64::total_cmp);
        masses
            .into_iter()
            .map(|m| self.optimize_all(m).expect("feasible frontier"))
            .collect()
    }

    pub fn mass_grid(&self) -> Vec<(Design, Design)> {
        (0..=90)
            .map(|i| {
                self.optimize(10f64.powf(-3. + 39. * i as f64 / 90.))
                    .expect("feasible frontier")
            })
            .collect()
    }
}

/// Log-mass brackets for changes in the reference scenario. Locate activation of a radius
/// or temperature inequality by following the relaxed branch up to its intersection.
pub fn reference_crossovers() -> Vec<(&'static str, (f64, f64))> {
    let default = Scenario::default();
    let root = |range: (f64, f64), crossed: &dyn Fn(f64) -> bool| {
        let (mut lo, mut hi) = range;
        assert!(
            !crossed(lo) && crossed(hi),
            "crossover outside bracket {lo:e}..{hi:e}"
        );
        while hi / lo > 1.005 {
            let mid = (lo * hi).sqrt();
            if crossed(mid) {
                hi = mid
            } else {
                lo = mid
            }
        }
        (lo, hi)
    };
    let orbital = |m, s: &Scenario, obj| {
        let options: Vec<_> = layouts(m, s)
            .into_iter()
            .filter(|l| l.kind == Architecture::Orbital && l.device.name == "diamond")
            .collect();
        best_design(m, s, &options, obj).unwrap()
    };
    let piped = |m| orbital(m, &default, Objective::Integrated);
    let packing = Scenario {
        orbital_fill: 1.,
        ..default
    };
    let hotter = Scenario {
        radiator_max_k: 2000.,
        ..default
    };
    let mut drive_only = default;
    drive_only.devices[0]
        .hysteresis
        .as_mut()
        .unwrap()
        .retention_quanta = 0.;
    let mut retention_only = default;
    retention_only.devices[0].drive_excitation_j = 1e-22; // below thermal retention throughout this bracket
    let retention_temperature = {
        let dev = default.devices[0];
        let h = dev.hysteresis.unwrap();
        let e0 = 0.5 * HBAR.val * h.omega_s;
        e0 / (KB.val * (h.retention_quanta * e0 / dev.drive_excitation_j).atanh())
    };
    let coherent_body_wins = |m| {
        let choices: Vec<_> = layouts(m, &default)
            .into_iter()
            .filter(|l| l.device.name == "diamond")
            .collect();
        best_design(m, &default, &choices, Objective::Coherent)
            .unwrap()
            .architecture
            == Architecture::CarbonBody
    };
    vec![
        (
            "Integrated: global wait equals local gate time",
            root((1e5, 2e6), &|m| {
                let d = piped(m);
                d.sync_wait_s > d.switch_s / d.lapse * d.physical_gates_s / d.useful_ops_s
            }),
        ),
        (
            "Integrated: passive sink enters the retention crossover",
            root((1e12, 1e14), &|m| {
                orbital(m, &drive_only, Objective::Integrated).local_core_k > retention_temperature
            }),
        ),
        (
            "Integrated: passive sink leaves the retention crossover",
            root((1e13, 2e14), &|m| {
                orbital(m, &retention_only, Objective::Integrated).local_core_k
                    > retention_temperature
            }),
        ),
        (
            "Integrated: refrigerated branch overtakes passive sink",
            root((1e18, 2e19), &|m| {
                let d = piped(m);
                d.local_core_k < 0.99 * d.local_radiator_k
            }),
        ),
        (
            "Integrated: enclosing radius reaches packing floor",
            root((1e20, 1e21), &|m| {
                let d = orbital(m, &packing, Objective::Integrated);
                d.radius_m < (3. * m / (4. * PI * 3515. * default.orbital_fill)).cbrt()
            }),
        ),
        (
            "Integrated: radiator reaches material ceiling",
            root((1e22, 1e23), &|m| {
                orbital(m, &hotter, Objective::Integrated).local_radiator_k > default.radiator_max_k
            }),
        ),
        (
            "Coherent: global mixing sets the clock",
            root((1., 1e3), &|m| {
                let d = orbital(m, &default, Objective::Coherent);
                d.switch_s * d.serial_depth_hz / d.lapse <= 1. + 1e-8
            }),
        ),
        (
            "Coherent: FC8 monolith overtakes orbital diamond",
            root((5e14, 2e15), &coherent_body_wins),
        ),
        (
            "Coherent: orbital diamond overtakes FC8 monolith",
            root((3e19, 1e20), &|m| !coherent_body_wins(m)),
        ),
    ]
}

/// Compare gate families under the same objective even when another architecture wins.
pub fn reference_stellar_designs() -> Vec<Design> {
    let s = Scenario::default();
    let carbon = SubstrateEos::ColdCarbon;
    let end = carbon.integrate(carbon.maximum_central_pressure()).unwrap();
    let mut result = Vec::new();
    for m in [
        end.mass_kg,
        compact_peak().mass_kg,
        compact_peak().mass_kg * (1. + 1e-5),
    ] {
        for l in layouts(m, &s) {
            if matches!(
                l.kind,
                Architecture::DegenerateCarbonBody
                    | Architecture::CompactBody
                    | Architecture::CompactCluster
            ) {
                if let Some(d) = best_design(m, &s, &[l], Objective::Coherent) {
                    result.push(d)
                }
            }
        }
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn clock_tradeoff_and_syndromes() {
        let device = Device::diamond();
        let (tc, tr, eff, p, n) = (10., 50., 0.5, 1., 1e14);
        let xi = device.action.xi(tc);
        let limits = [
            (
                Limit::Mass,
                Cost {
                    linear: 1. / n,
                    ..Cost::default()
                },
            ),
            (
                Limit::Supply,
                Cost {
                    inverse: xi * refrigerator_multiplier(tc, tr, eff) / p,
                    ..Cost::default()
                },
            ),
        ];
        // The known crossing is exact even with a strictly zero error floor.
        let expected = adiabatic_rate(p, n, xi, tc, tr, eff);
        let (tau, _, numerical) = clock_optimum(&limits, 1e-18, f64::INFINITY);
        assert!((numerical / expected - 1.).abs() < 1e-8);
        assert!((tau * expected / n - 1.).abs() < 1e-8);
        for eta in [0.01, 0.5, 1.] {
            assert_eq!(refrigerator_multiplier(tc, tc, eta), 1.);
            assert_eq!(
                device.radiator_energy_j(tau, tc, tc, eta, 0.),
                device.radiator_energy_j(tau, tc, tc, 1., 0.)
            );
        }
        assert_eq!(refrigerator_multiplier(tc, tr, 1.), tr / tc);
        assert_eq!(refrigerator_multiplier(tc, tr, 0.5), 9.);
        let t = 4.;
        assert_eq!(device.action.xi(0.), 0.);
        let eps = device.hysteretic_j(t);
        assert!((eps / 3.14159265e-27 - 1.).abs() < 1e-8);
        let h = device.hysteresis.unwrap();
        let zero_point_loss =
            PI * (0.5 * HBAR.val * h.omega_s) * h.retention_quanta / h.quality_factor;
        assert!((h.half_cycle_j(0., 0.) / zero_point_loss - 1.).abs() < 1e-14);
        assert!(
            (h.half_cycle_j(300., 0.)
                / (PI * h.retention_quanta * KB.val * 300. / h.quality_factor)
                - 1.)
                .abs()
                < 1e-6
        );
        let ideal = Device {
            attempt_hz: 0.,
            spontaneous_hz: 0.,
            ..device
        };
        let crossover = ideal.action.xi(t) / eps;
        for multiple in [0.01, 1., 100., 1e12] {
            let energy = ideal
                .radiator_energy_j(crossover * multiple, t, 2. * t, 0.5, 0.)
                .unwrap();
            assert!((energy / (3. * eps * (1. + 1. / multiple)) - 1.).abs() < 1e-12);
        }

        assert!((limits[0].1.at(tau) * expected - 1.).abs() < 1e-8);
        assert!((limits[1].1.at(tau) * expected - 1.).abs() < 1e-8);
        for k in [0.25, 4.] {
            assert!((adiabatic_rate(p * k, n, xi, tc, tr, eff) / expected - k.sqrt()).abs() < 1e-12)
        }
        let bits = device.syndrome_bits_s(tc).unwrap();
        let best_tau = (xi / (bits * KB.val * tc * LN_2)).sqrt();
        let energy = |t| device.radiator_energy_j(t, tc, tr, eff, 0.).unwrap();
        assert!(
            energy(0.1 * best_tau) > energy(best_tau) && energy(10. * best_tau) > energy(best_tau)
        );
    }
    #[test]
    fn stellar_branches_and_inspiral() {
        let s = Scenario::default();
        let m = 1.5 * M_SUN.val;
        let t = 1e10 * YEAR;
        let a = peters_spacing_m(m, m, t);
        assert!((a / 3.20322e9 - 1.).abs() < 2e-6);
        assert!((1e10 * (4.4e7 / a).powi(4) / 356.01 - 1.).abs() < 1e-5);
        assert!((peters_spacing_m(m, 2. * m, t) / a - 3_f64.powf(0.25)).abs() < 1e-12);
        assert_eq!(
            compact_cluster_floor(2. * m, 2., 1.2e4, &s),
            Some(a * 2_f64.cbrt())
        );
        let external = Scenario {
            supply: Supply::External {
                max_w_at_infinity: 1e30,
                receiver_w_kg: 1e4,
            },
            external_service_life_s: t / 16.,
            unguided_compact_clusters: true,
            ..s
        };
        assert_eq!(
            compact_cluster_floor(2. * m, 2., 1.2e4, &external),
            Some(a * 0.5 * 2_f64.cbrt())
        );
        assert!(compact_cluster_floor(3. * m, 3., 1.2e4, &external).is_none());
        let n: f64 = 100.;
        let r = compact_cluster_floor(n * m, n, 1.2e4, &external).unwrap();
        let relaxation = 0.138 * n / (0.11 * n).ln() * ((r / 2.).powi(3) / (G.val * n * m)).sqrt();
        assert!((relaxation / external.external_service_life_s - 1.).abs() < 1e-12);
        let carbon = SubstrateEos::ColdCarbon;
        let onset = carbon.integrate(FC8_LIMIT_PA).unwrap();
        assert_eq!(onset.post_fc8_mass_kg, 0.);
        let just_inside = carbon.integrate(1.01 * FC8_LIMIT_PA).unwrap();
        assert!(
            just_inside.post_fc8_mass_kg > 0.
                && just_inside.post_fc8_mass_kg < 0.01 * just_inside.mass_kg
        );
        let options = layouts(just_inside.mass_kg, &s);
        let high: Vec<_> = options
            .iter()
            .filter(|l| l.kind == Architecture::DegenerateCarbonBody)
            .collect();
        assert_eq!(high.len(), 2);
        for &l in &high {
            let d = best_design(just_inside.mass_kg, &s, &[*l], Objective::Coherent).unwrap();
            assert!(d.logic_kg + d.memory_kg <= l.qualified_kg * (1. + 1e-10));
        }
        let spin = s.carbon_devices[0];
        assert!((spin.korringa_flip_hz_per_k / 0.0012 - 1.).abs() < 0.02);
        assert!(spin.syndrome_bits_s(10.) > spin.syndrome_bits_s(1.));
        let models = reference_stellar_designs();
        assert_eq!(models.len(), 5);
        assert!(models[0].useful_ops_s > 100. * models[1].useful_ops_s);
        assert_eq!(models[3].architecture, Architecture::CompactBody);
        assert_eq!(models[4].architecture, Architecture::CompactCluster);
        assert!(models[3].useful_ops_s > 1e5 * models[4].useful_ops_s);
        let peak = compact_peak().mass_kg;
        let cutoff = carbon
            .integrate(carbon.maximum_central_pressure())
            .unwrap()
            .mass_kg;
        assert!(layouts(cutoff.next_up(), &s)
            .iter()
            .all(|l| l.kind != Architecture::DegenerateCarbonBody));
        for factor in [1. - 1e-5, 1., 1. + 1e-5] {
            let opts = layouts(peak * factor, &s);
            assert_eq!(
                best_design(peak * factor, &s, &opts, Objective::Coherent)
                    .unwrap()
                    .architecture,
                Architecture::Orbital
            );
        }

        // One-decade uncertainty in the compact register's residual flips can move
        // the single-star discontinuity onto the winning coherent envelope.
        let mut quiet = s;
        quiet.devices[2].spontaneous_hz /= 10.;
        let single = quiet.optimize_objective(peak, Objective::Coherent).unwrap();
        let m_after = peak * (1. + 1e-5);
        let after = quiet
            .optimize_objective(m_after, Objective::Coherent)
            .unwrap();
        assert_eq!(single.architecture, Architecture::CompactBody);
        assert_eq!(after.architecture, Architecture::Orbital);
        assert!(single.useful_ops_s > 2. * after.useful_ops_s);
    }

    #[test]
    fn pipelined_radius_plateau_and_mixing_clock() {
        let s = Scenario::default();
        let low = s
            .optimize_objective(2.15443469e14, Objective::Integrated)
            .unwrap();
        let high = s
            .optimize_objective(3.16227766e16, Objective::Integrated)
            .unwrap();
        for d in [&low, &high] {
            assert!((1.2e6..1.6e6).contains(&d.radius_m));
        }
        let slope = (high.useful_ops_s / low.useful_ops_s).ln() / (high.mass_kg / low.mass_kg).ln();
        assert!((slope - 0.75).abs() < 0.01);
        // Relaxing stream dependencies cannot remove the independent whole-state clock bound.
        let parallel = Scenario {
            sync_fraction: 0.,
            ..s
        };
        let choices = layouts(1e12, &parallel);
        let d = best_design(1e12, &parallel, &choices, Objective::Coherent).unwrap();
        assert!((d.global_layer_ceiling_hz() / d.serial_depth_hz - 1.).abs() < 1e-9);
        let faster = Scenario {
            mixing_kappa: 2.,
            ..parallel
        };
        let fast = best_design(1e12, &faster, &choices, Objective::Coherent).unwrap();
        assert!(fast.useful_ops_s > d.useful_ops_s);
        assert!((fast.switch_s / fast.lapse * fast.serial_depth_hz - 0.5).abs() < 1e-9);
    }

    #[test]
    fn budgets_coherence_and_lifetime() {
        let s = Scenario::default();
        for m in [1e-3, 1e12, 1e25, 2.1 * M_SUN.val, 1e36] {
            let [a, b, c] = s.optimize_all(m).unwrap();
            assert!(a.useful_ops_s >= 0.995 * b.useful_ops_s.max(c.useful_ops_s));
            for d in [a, b, c] {
                let mass = d.logic_kg
                    + d.memory_kg
                    + d.radiator_kg
                    + d.plant_kg
                    + d.fuel_kg
                    + d.structure_kg
                    + d.reserve_kg;
                assert!((mass / m - 1.).abs() < 1e-9);
                assert!(d.local_radiator_k >= d.local_core_k && d.lapse * d.local_radiator_k > CMB);
                assert!(d.area_m2 <= sphere_area(d.radius_m) * (1. + 1e-9));
                assert!(
                    (d.power_infinity_w
                        / (d.lapse * d.local_energy_per_useful_op_j * d.useful_ops_s)
                        - 1.)
                        .abs()
                        < 1e-9
                );
                let emitter = SchwarzschildSurface::new(m, d.radius_m).unwrap();
                assert!(
                    (emitter.power_infinity(d.area_m2, d.local_radiator_k, CMB)
                        / d.power_infinity_w
                        - 1.)
                        .abs()
                        < 1e-8
                );
                let g = d.physical_gates_s / d.useful_ops_s;
                if d.objective == Objective::Integrated {
                    assert!(
                        1. / d.serial_depth_hz + g * d.switch_s / d.lapse
                            <= s.dynamical_deadlines * d.dynamical_time_s
                    );
                }
                let diameter = 1. / d.serial_depth_hz;
                let u = 2. * G.val * m / (C2 * d.radius_m);
                assert!(
                    (diameter / d.dynamical_time_s / (3. * u / (2. * PI)).sqrt() - 1.).abs()
                        < 1e-12
                );
                assert!(diameter / d.dynamical_time_s < 0.691);
                if d.objective == Objective::Coherent {
                    assert!(d.switch_s / d.lapse * s.mixing_kappa >= diameter * (1. - 1e-12));
                    assert!(
                        d.physical_gates_s
                            <= s.mixing_kappa * d.active_gate_count / diameter * (1. + 1e-12)
                    );
                    assert!(
                        d.memory_bits
                            >= d.active_gate_count + d.physical_gates_s * diameter * s.message_bits
                                - 1e-12 * d.memory_bits
                    );
                    assert!(d.switch_s / d.lapse <= s.dynamical_deadlines * d.dynamical_time_s);
                }
                let implemented = d.active_gate_count / (g * d.switch_s / d.lapse + d.sync_wait_s);
                assert!((implemented / d.useful_ops_s - 1.).abs() < 1e-12);
                assert!(d.memory_bits >= d.useful_ops_s * d.sync_wait_s * s.message_bits);
                assert!(d.fuel_kg * 0.007 * C2 >= d.power_infinity_w * 1e10 * YEAR * (1. - 1e-9));
            }
        }
        let parallel = Scenario {
            sync_fraction: 0.,
            ..s
        };
        let (a, b) = parallel.optimize(1e25).unwrap();
        assert_eq!(a.useful_ops_s, b.useful_ops_s);
        let ext = Scenario {
            supply: Supply::External {
                max_w_at_infinity: 1.,
                receiver_w_kg: 1e3,
            },
            ..s
        };
        let (d, _) = ext.optimize(1e6).unwrap();
        assert!(d.power_infinity_w <= 1. + 1e-9 && d.fuel_kg == 0.);
    }
}
