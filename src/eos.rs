//! Zero-temperature barotropes and static spherical equilibria. SI throughout.
//! The tabulation integrates the cold first law and retains both sides of phase jumps.
use crate::units::consts::{ATOMIC_MASS_UNIT, C, G, HBAR};
use std::f64::consts::PI;
use std::sync::OnceLock;

pub const FC8_LIMIT_PA: f64 = 1.03e12;
pub const SC_TRANSITION_PA: f64 = 2.75e12;
const C2: f64 = C.val * C.val;
const ME: f64 = 9.109_383_701_5e-31;
const FINE_STRUCTURE: f64 = 1.0 / 137.035_999_084;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SubstrateEos {
    ColdCarbon,
    ColdIron,
    DegenerateCompact,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Phase {
    Fc8,
    Bc8,
    SimpleCubic,
    Iron,
    ElectronDegenerate,
    Quark,
}

#[derive(Debug, Clone, Copy)]
pub struct Body {
    pub mass_kg: f64,
    pub radius_m: f64,
    pub central_pressure_pa: f64,
    pub central_density_kg_m3: f64,
    pub central_phase: Phase,
    /// Enclosed mass on the high-pressure side of the first carbon phase boundary.
    pub post_fc8_mass_kg: f64,
}

fn bisect(mut lo: f64, mut hi: f64, below: impl Fn(f64) -> bool) -> f64 {
    for _ in 0..62 {
        let mid = (lo + hi) * 0.5;
        if below(mid) {
            lo = mid
        } else {
            hi = mid
        }
    }
    (lo + hi) * 0.5
}

fn vinet(p: f64, rho0: f64, k: f64, kp: f64) -> f64 {
    // y = 1 - (V/V0)^(1/3); this variable is accurate at small compressions.
    let y = bisect(0.0, 1.0, |y| {
        3.0 * k * y * (1.5 * (kp - 1.0) * y).exp() / (1.0 - y).powi(2) < p
    });
    rho0 / (1.0 - y).powi(3)
}

// Salpeter & Zapolsky (1967), Eqs. 40–46 and Table I, with Seager et al.'s phi correction.
fn tfd_density(p: f64, z: f64, a: f64) -> f64 {
    let e = (3.0 / (32.0 * PI.powi(2) * z * z)).cbrt().sqrt();
    let phi = 3_f64.cbrt() / 20.0 + e * e / (4.0 * 3_f64.cbrt());
    let alpha = 1.0 / (0.01941 - 0.06277 * e + 1.076 * e * e);
    let b0 = phi / (0.008884 + 0.4988 * e + 0.52604 * e * e) - 1.0;
    let mut beta = [b0, b0 * alpha + (1.0 + b0) / phi, 0., 0., 0., 0.];
    let coefficients = [
        [0.01512, 0.08955, 0.1090, 5.089, -5.980],
        [0.002181, -0.4015, 1.698, -9.566, 9.873],
        [-0.0003328, 0.5167, -2.369, 13.49, -14.27],
        [-0.01384, -0.6520, 3.529, -20.95, 22.64],
    ];
    for (i, g) in coefficients.iter().enumerate() {
        beta[i + 2] = g
            .iter()
            .rev()
            .fold(0.0, |s, b| s * e + b)
            .powi(-(i as i32 + 2));
    }
    let xi = (p / 9.524e12).powf(0.2) / z.powf(2.0 / 3.0);
    let x0 =
        (1.0 + (-alpha * xi).exp() * beta.iter().rev().fold(0.0, |s, b| s * xi + b)) / (xi + phi);
    3886.0 * a * z / x0.powi(3)
}

/// Chandrasekhar kinetic pressure plus the bcc Madelung lattice term.
/// rho counts neutral atomic rest masses, including electron rest energy.
fn electron_pressure(rho: f64, z: f64, a: f64) -> f64 {
    let ions = rho / (a * ATOMIC_MASS_UNIT.val);
    let x = HBAR.val * (3.0 * PI * PI * z * ions).cbrt() / (ME * C.val);
    let integral = if x < 0.1 {
        x.powi(5) * (1.0 / 5.0 - x * x / 14.0 + x.powi(4) / 24.0 - 5.0 * x.powi(6) / 176.0)
    } else {
        (x * (2.0 * x * x - 3.0) * (1.0 + x * x).sqrt() + 3.0 * x.asinh()) / 8.0
    };
    let kinetic = ME.powi(4) * C.val.powi(5) / (3.0 * PI * PI * HBAR.val.powi(3)) * integral;
    let ion_spacing_inv = (4.0 * PI * ions / 3.0).cbrt();
    kinetic - 0.895929 / 3.0 * ions * z * z * FINE_STRUCTURE * HBAR.val * C.val * ion_spacing_inv
}

fn blend(p: f64, start: f64, end: f64, left: f64, right: f64) -> f64 {
    let t = ((p / start).ln() / (end / start).ln()).clamp(0., 1.);
    left * (right / left).powf(t * t * (3.0 - 2.0 * t))
}

#[derive(Clone, Copy)]
struct Sample {
    p: f64,
    rho: f64,
    energy_density_over_c2: f64,
}

fn table(eos: SubstrateEos) -> Vec<Sample> {
    let carbon = eos == SubstrateEos::ColdCarbon;
    let (z, a) = if carbon { (6., 12.) } else { (26., 56.) };
    let bc_ref =
        1.026 * vinet(FC8_LIMIT_PA, 3515., 443e9, 3.65) / vinet(FC8_LIMIT_PA, 1., 221.2e9, 4.697);
    // Preserve the relative BC8/SC volume change of the DFT curves (Benedict et al., Table I).
    let sc_ref = bc_ref * 6.242 / 7.9899;
    let mut pressure = vec![0.0];
    pressure.extend((0..=36 * 128).map(|i| 10f64.powf(i as f64 / 128.0)));
    if carbon {
        for p in [FC8_LIMIT_PA, SC_TRANSITION_PA] {
            pressure.extend([p.next_down(), p]);
        }
    }
    pressure.sort_by(f64::total_cmp);
    let mut samples: Vec<Sample> = Vec::new();
    let mut internal_j_kg = 0.0;
    for p in pressure {
        let (start, end) = if carbon { (3e12, 3e13) } else { (1e13, 4e13) };
        let mut rho = if p < end {
            if !carbon {
                vinet(p, 8300., 156.2e9, 6.08)
            } else if p < FC8_LIMIT_PA {
                vinet(p, 3515., 443e9, 3.65)
            } else if p < SC_TRANSITION_PA {
                vinet(p, bc_ref, 221.2e9, 4.697)
            } else {
                vinet(p, sc_ref, 59.09e9, 5.763)
            }
        } else {
            1.0
        };
        if p >= start {
            let tf = tfd_density(p, z, a);
            rho = if p < end {
                blend(p, start, end, rho, tf)
            } else {
                tf
            };
        }
        if p > 1e18 {
            let rel = bisect(1.0, 1e19, |d| electron_pressure(d, z, a) < p);
            rho = blend(p, 1e18, 1e20, rho, rel);
        }
        if let Some(last) = samples.last() {
            internal_j_kg += 0.5 * (p + last.p) * (1.0 / last.rho - 1.0 / rho);
        }
        samples.push(Sample {
            p,
            rho,
            energy_density_over_c2: rho * (1.0 + internal_j_kg / C2),
        });
    }
    samples
}

impl SubstrateEos {
    fn sample(self, p: f64) -> Sample {
        if self == Self::DegenerateCompact {
            // Massless three-flavour MIT bag EOS, B = 50 MeV/fm^3.
            let surface = 4.0 * 50.0 * 1.602176634e32 / C2;
            return Sample {
                p,
                rho: surface * (1.0 + 4.0 * p / (surface * C2)).powf(0.75),
                energy_density_over_c2: surface + 3.0 * p / C2,
            };
        }
        static CARBON: OnceLock<Vec<Sample>> = OnceLock::new();
        static IRON: OnceLock<Vec<Sample>> = OnceLock::new();
        let tab = if self == Self::ColdCarbon {
            &CARBON
        } else {
            &IRON
        }
        .get_or_init(|| table(self));
        let i = tab.partition_point(|s| s.p < p).clamp(1, tab.len() - 1);
        let (l, r) = (tab[i - 1], tab[i]);
        let f = (p - l.p) / (r.p - l.p);
        Sample {
            p,
            rho: l.rho + f * (r.rho - l.rho),
            energy_density_over_c2: l.energy_density_over_c2
                + f * (r.energy_density_over_c2 - l.energy_density_over_c2),
        }
    }

    pub fn phase(self, p: f64) -> Phase {
        match self {
            Self::DegenerateCompact => Phase::Quark,
            _ if p >= 4e13 => Phase::ElectronDegenerate,
            Self::ColdIron => Phase::Iron,
            _ if p >= SC_TRANSITION_PA => Phase::SimpleCubic,
            _ if p >= FC8_LIMIT_PA => Phase::Bc8,
            _ => Phase::Fc8,
        }
    }

    pub fn maximum_central_pressure(self) -> f64 {
        match self {
            Self::ColdCarbon => electron_pressure(3e12, 6., 12.),
            Self::ColdIron => electron_pressure(1.1e12, 26., 56.), // approximate electron capture cutoff
            Self::DegenerateCompact => 1e36, // includes the descending branch, for locating the peak
        }
    }

    pub fn integrate(self, pc: f64) -> Option<Body> {
        self.integrate_filled(pc, 1., 0.012)
    }

    /// Effective mixture closure rho_bulk(P) = fill * rho_solid(P).
    /// Models an imposed persistent void fraction; it supplies no strength law for void walls.
    pub fn integrate_filled(self, pc: f64, fill: f64, resolution: f64) -> Option<Body> {
        if !(pc > 0.
            && pc <= self.maximum_central_pressure()
            && fill > 0.
            && fill <= 1.
            && (1e-5..=0.05).contains(&resolution))
        {
            return None;
        }
        let ec = self.sample(pc).energy_density_over_c2 * fill;
        let curvature = 2.0 * PI * G.val * (ec + pc / C2) * (ec / 3.0 + pc / C2);
        let scale = (pc / curvature).sqrt();
        let surface_scale = if self == Self::DegenerateCompact {
            0.01 * pc
        } else {
            1e10
        };
        let mut r = scale * 1e-5;
        let mut m = 4.0 * PI / 3.0 * ec * r.powi(3);
        let mut p = pc - curvature * r * r;
        let slope = |r: f64, m: f64, p: f64, floor: f64| {
            let e = self.sample(p.max(floor)).energy_density_over_c2 * fill;
            (
                4.0 * PI * r * r * e,
                -G.val * (e + p / C2) * (m + 4.0 * PI * r.powi(3) * p / C2)
                    / (r * (r - 2.0 * G.val * m / C2)),
            )
        };
        let mut post_fc8_mass_kg = 0.;
        // Locate each interface before continuing on its low-pressure side.
        for floor in [SC_TRANSITION_PA, FC8_LIMIT_PA, 0.] {
            if floor >= p || (floor > 0. && self != Self::ColdCarbon) {
                continue;
            }
            loop {
                let k1 = slope(r, m, p, floor);
                let rk = |h: f64| {
                    let k2 = slope(r + h / 2., m + h * k1.0 / 2., p + h * k1.1 / 2., floor);
                    let k3 = slope(r + h / 2., m + h * k2.0 / 2., p + h * k2.1 / 2., floor);
                    let k4 = slope(r + h, m + h * k3.0, p + h * k3.1, floor);
                    (
                        m + h * (k1.0 + 2. * k2.0 + 2. * k3.0 + k4.0) / 6.,
                        p + h * (k1.1 + 2. * k2.1 + 2. * k3.1 + k4.1) / 6.,
                    )
                };
                let h = (resolution * (scale + r).min((p + surface_scale) / (-k1.1))).min(0.1 * r);
                if !(h > r * f64::EPSILON && k1.1 < 0.) {
                    return None;
                }
                let (mn, pn) = rk(h);
                if !pn.is_finite() || !mn.is_finite() {
                    return None;
                }
                if pn <= floor {
                    let end = bisect(0., h, |step| rk(step).1 > floor);
                    m = rk(end).0;
                    if floor == FC8_LIMIT_PA {
                        post_fc8_mass_kg = m;
                    }
                    r += end;
                    p = floor.next_down();
                    break;
                }
                r += h;
                (m, p) = (mn, pn);
            }
        }
        Some(Body {
            mass_kg: m,
            radius_m: r,
            central_pressure_pa: pc,
            central_density_kg_m3: self.sample(pc).rho * fill,
            central_phase: self.phase(pc),
            post_fc8_mass_kg,
        })
    }

    /// Invert a bracket on the increasing-mass branch. The caller sets its phase/stability limit.
    pub fn at_mass(self, mass: f64, upper_pc: f64, fill: f64) -> Option<Body> {
        if !(mass > 0.) || self.integrate_filled(upper_pc, fill, 0.012)?.mass_kg < mass {
            return None;
        }
        let mut lo = -65.0;
        let mut hi = upper_pc.ln();
        for _ in 0..46 {
            let mid = 0.5 * (lo + hi);
            if self.integrate_filled(mid.exp(), fill, 0.012)?.mass_kg < mass {
                lo = mid
            } else {
                hi = mid
            }
        }
        self.integrate_filled((0.5 * (lo + hi)).exp(), fill, 0.012)
    }
}

/// Locate an extremum on a specified pressure interval (logarithmic ternary search).
pub fn peak(eos: SubstrateEos, interval: (f64, f64), observable: fn(Body) -> f64) -> Body {
    let (mut lo, mut hi) = (interval.0.ln(), interval.1.ln());
    for _ in 0..38 {
        let a = lo + (hi - lo) / 3.;
        let b = hi - (hi - lo) / 3.;
        if observable(eos.integrate(a.exp()).unwrap()) < observable(eos.integrate(b.exp()).unwrap())
        {
            lo = a
        } else {
            hi = b
        }
    }
    eos.integrate(((lo + hi) / 2.).exp()).unwrap()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::units::consts::M_SUN;
    #[test]
    fn structure_and_turning_points() {
        let carbon = SubstrateEos::ColdCarbon;
        let fe = SubstrateEos::ColdIron;
        for eos in [carbon, fe] {
            let mut prev = 0.;
            for i in 0..3000 {
                let d = eos.sample(10f64.powf(i as f64 / 100.)).rho;
                assert!(d >= prev, "nonmonotone {eos:?} at {i}");
                prev = d;
            }
        }
        let jump = carbon.sample(FC8_LIMIT_PA).rho / carbon.sample(FC8_LIMIT_PA.next_down()).rho;
        assert!((jump - 1.026).abs() < 1e-10);
        let light = carbon.integrate(1e5).unwrap();
        let uniform = (1e5 / (2. * PI / 3. * G.val * 3515f64.powi(2))).sqrt();
        assert!((light.radius_m / uniform - 1.).abs() < 1e-6);
        let planet = peak(carbon, (1e14, 1e18), |b| b.radius_m);
        let dwarf = carbon.integrate(carbon.maximum_central_pressure()).unwrap();
        let quark = SubstrateEos::DegenerateCompact;
        let star = peak(quark, (1e34, 1e36), |b| b.mass_kg);
        eprintln!("planet {planet:?}; dwarf {dwarf:?}; star {star:?}");
        assert!((2.6e7..2.8e7).contains(&planet.radius_m));
        assert!((2.0..3.2).contains(&(planet.mass_kg / 1.898e27)));
        assert!((1.34..1.40).contains(&(dwarf.mass_kg / M_SUN.val)));
        assert!((2.1..2.2).contains(&(star.mass_kg / M_SUN.val)));
        assert!((11e3..12e3).contains(&star.radius_m));
        for (e, b) in [(carbon, planet), (carbon, dwarf), (quark, star)] {
            let finer = e
                .integrate_filled(b.central_pressure_pa, 1., 0.006)
                .unwrap();
            assert!((b.mass_kg / finer.mass_kg - 1.).abs() < 1e-5);
            assert!((b.radius_m / finer.radius_m - 1.).abs() < 1e-5);
        }
        assert!(
            fe.at_mass(1e25, 1e14, 1.).unwrap().radius_m
                < carbon.at_mass(1e25, 1e14, 1.).unwrap().radius_m
        );
        assert!(carbon
            .integrate(1.001 * carbon.maximum_central_pressure())
            .is_none());
    }
}
