//! Conditional frontier for asynchronous gates and a stream with global dependencies.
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
    /// Viscous mode drag b = m*omega/Q(T), with inverse Q = residual + thermal loss.
    Mechanical {
        mode_mass_kg: f64,
        omega_s: f64,
        stroke_m: f64,
        inverse_q_zero: f64,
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
                inverse_q_zero,
                inverse_q_ref,
                reference_k,
                temperature_exponent,
            } => {
                mode_mass_kg
                    * omega_s
                    * stroke_m.powi(2)
                    * (inverse_q_zero
                        + inverse_q_ref * (t / reference_k).powf(temperature_exponent))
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

#[derive(Clone, Copy, Debug)]
pub struct Device {
    pub name: &'static str,
    pub action: ActionModel,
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
                inverse_q_zero: 1e-5,
                inverse_q_ref: 1e-4,
                reference_k: 100.,
                temperature_exponent: 3.,
            },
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
        let rate = self.spontaneous_hz + self.attempt_hz * (-self.barrier_j / (KB.val * t)).exp();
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
        Some(
            tr / (eff * tc)
                * (self.action.xi(tc) / tau + self.syndrome_bits_s(tc)? * tau * KB.val * tc * LN_2)
                + algorithm_bits * KB.val * tr * LN_2,
        )
    }
}

pub fn adiabatic_rate(power_w: f64, gates: f64, xi: f64, tc: f64, tr: f64, eff: f64) -> f64 {
    (eff * tc / tr * power_w * gates / xi).sqrt()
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
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Architecture {
    CarbonBody,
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
    atom_kg: f64,
    nodes: f64,
}

fn sphere_area(r: f64) -> f64 {
    4. * PI * r * r
}
fn log_lerp(lo: f64, hi: f64, x: f64) -> f64 {
    lo * (x * (hi / lo).ln()).exp()
}

pub fn compact_peak() -> Body {
    static PEAK: OnceLock<Body> = OnceLock::new();
    *PEAK.get_or_init(|| peak(SubstrateEos::DegenerateCompact, (1e34, 1e36), |b| b.mass_kg))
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
        } else {
            let min_r = (G.val * m / s.orbital_speed_limit_m_s.powi(2))
                .max(b.radius_m * (nodes / s.orbital_fill).cbrt());
            out.push(Layout {
                kind: Architecture::CompactCluster,
                device: s.devices[2],
                min_r,
                max_r: min_r,
                node_area: nodes * sphere_area(b.radius_m),
                node_lapse: SchwarzschildSurface::new(b.mass_kg, b.radius_m)
                    .unwrap()
                    .lapse,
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
    let mut cold_max = dev.core_range_k.1.min(tr);
    if let ActionModel::Mechanical {
        inverse_q_zero,
        inverse_q_ref,
        reference_k,
        temperature_exponent: n,
        ..
    } = dev.action
    {
        // Above the minimum of xi(T)/T both action per cold kelvin and thermal errors grow.
        if n > 1. && inverse_q_ref > 0. {
            cold_max = cold_max
                .min(reference_k * (inverse_q_zero / ((n - 1.) * inverse_q_ref)).powf(1. / n))
                .max(dev.core_range_k.0);
        }
    }
    let tc = if dev.syndrome_bits_s(cold_max).is_some()
        && dev.syndrome_bits_s(cold_max) == dev.syndrome_bits_s(dev.core_range_k.0)
    {
        cold_max // Identical syndrome stream throughout this interval; minimize drag directly.
    } else {
        log_lerp(dev.core_range_k.0, cold_max, x[0])
    };
    let retained = x[2];
    let gate_factor = 1. + retained * s.trace_bits; // one inverse gate per retained trace bit
    let syndrome = dev.syndrome_bits_s(tc)?;
    let lag = 2. * r / C.val; // optimistic flat diameter lower bound as seen at infinity
    let dyn_time = (4. * PI * r.powi(3) / (3. * G.val * m)).sqrt();
    let sync = if obj == Objective::Integrated {
        s.sync_fraction
    } else {
        0.
    };
    if sync > 0. && lag > dyn_time * s.dynamical_deadlines {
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
        fixed: trace + wait * s.message_bits,
        ..Cost::default()
    });
    let kg_per_bit = l.atom_kg / s.memory_site_fraction;
    let memory = bits.scaled(kg_per_bit);
    let logic = lane_seconds.scaled(dev.mass_kg);
    let syndrome_w = KB.val * tr * LN_2 * syndrome / s.carnot_efficiency;
    let heat = Cost {
        linear: gate_factor * syndrome_w,
        inverse: gate_factor * tr / (s.carnot_efficiency * tc) * dev.action.xi(tc),
        fixed: syndrome_w * alpha * wait
            + KB.val * tr * LN_2 * (s.io_bits + (1. - retained) * s.trace_bits),
    };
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
            Limit::Quantum,
            Cost {
                fixed: gate_factor / quantum,
                ..Cost::default()
            },
        ),
    ];
    let min_tau = dev
        .minimum_switch_s
        .max(H.val / (4. * dev.drive_excitation_j));
    let deadline_tau = if sync > 0. {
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
            && (obj == Objective::Aggregate || s.sync_fraction == 0.))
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
            [0.30, 0.00, 1.],
            [0.60, 0.70, 1.],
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
    pub fn optimize(&self, m: f64) -> Option<(Design, Design)> {
        if !(m.is_finite()
            && (1e-3..=1e36).contains(&m)
            && self.devices.iter().all(|d| d.valid())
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
        let choices = layouts(m, self);
        Some((
            best_design(m, self, &choices, Objective::Aggregate)?,
            best_design(m, self, &choices, Objective::Integrated)?,
        ))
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
    let root = |scenario: Scenario, range: (f64, f64), residual: fn(&Design, &Scenario) -> f64| {
        let mut lo = range.0;
        let mut hi = range.1;
        let sign = |m| {
            // Follow the winning reference family. Relaxing a bound for every material can
            // introduce a different architecture before this branch touches its constraint.
            let options: Vec<_> = layouts(m, &scenario)
                .into_iter()
                .filter(|l| l.kind == Architecture::Orbital && l.device.name == "diamond")
                .collect();
            let d = best_design(m, &scenario, &options, Objective::Integrated).unwrap();
            residual(&d, &default) > 0.
        };
        assert!(
            !sign(lo) && sign(hi),
            "crossover outside bracket {lo:e}..{hi:e}"
        );
        while hi / lo > 1.005 {
            let mid = (lo * hi).sqrt();
            if sign(mid) {
                hi = mid
            } else {
                lo = mid
            }
        }
        (lo, hi)
    };
    vec![
        (
            "global wait equals local gate time",
            root(default, (1e7, 1e9), |d, _| {
                d.sync_wait_s - d.switch_s / d.lapse * d.physical_gates_s / d.useful_ops_s
            }),
        ),
        (
            "core reaches minimum drag per cold kelvin",
            root(default, (1e13, 2e14), |d, _| {
                d.local_radiator_k - 100. * 0.05_f64.cbrt()
            }),
        ),
        (
            "swarm reaches maximum packing",
            root(
                Scenario {
                    orbital_fill: 1.,
                    ..default
                },
                (5e17, 9e18),
                |d, s| (3. * d.mass_kg / (4. * PI * 3515. * s.orbital_fill)).cbrt() - d.radius_m,
            ),
        ),
        (
            "radiator reaches material ceiling",
            root(
                Scenario {
                    radiator_max_k: 2000.,
                    ..default
                },
                (1e22, 1e23),
                |d, s| d.local_radiator_k - s.radiator_max_k,
            ),
        ),
    ]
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
                    inverse: xi * tr / (eff * tc * p),
                    ..Cost::default()
                },
            ),
        ];
        // The known crossing is exact even with a strictly zero error floor.
        let expected = adiabatic_rate(p, n, xi, tc, tr, eff);
        let (tau, _, numerical) = clock_optimum(&limits, 1e-18, f64::INFINITY);
        assert!((numerical / expected - 1.).abs() < 1e-8);
        assert!((tau * expected / n - 1.).abs() < 1e-8);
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
    fn budgets_coherence_and_lifetime() {
        let s = Scenario::default();
        for m in [1e-3, 1e12, 1e25, 2.1 * M_SUN.val, 1e36] {
            let (a, b) = s.optimize(m).unwrap();
            assert!(a.useful_ops_s >= 0.995 * b.useful_ops_s);
            for d in [a, b] {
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
