//! Exact rational-exponent SI + information dimensional calculus (`twelfths` of base units).
//!
//! Base dimensions: `[m, kg, s, K, bit, op]`, each stored as `12 * exponent` (`i16`),
//! so fractional exponents appearing in radiative thermodynamics (`1/4`, `1/2`, `3/4`, `4/3`)
//! and 3D spatial geometry (`1/3`, `2/3`) compose with zero rounding error.

use std::fmt;
use std::ops::{Add, Div, Mul, Neg, Sub};

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub struct Dim {
    /// Exponents multiplied by 12 for `[m, kg, s, K, bit, op]`.
    pub q12: [i16; 6],
}

impl Dim {
    pub const UNITLESS: Self = Self { q12: [0, 0, 0, 0, 0, 0] };
    pub const METER: Self = Self::int(1, 0, 0, 0, 0, 0);
    pub const KILOGRAM: Self = Self::int(0, 1, 0, 0, 0, 0);
    pub const SECOND: Self = Self::int(0, 0, 1, 0, 0, 0);
    pub const KELVIN: Self = Self::int(0, 0, 0, 1, 0, 0);
    pub const BIT: Self = Self::int(0, 0, 0, 0, 1, 0);
    pub const OP: Self = Self::int(0, 0, 0, 0, 0, 1);

    pub const AREA: Self = Self::int(2, 0, 0, 0, 0, 0);
    pub const VOLUME: Self = Self::int(3, 0, 0, 0, 0, 0);
    pub const VELOCITY: Self = Self::int(1, 0, -1, 0, 0, 0);
    pub const ACCEL: Self = Self::int(1, 0, -2, 0, 0, 0);
    pub const DENSITY: Self = Self::int(-3, 1, 0, 0, 0, 0);
    pub const ENERGY: Self = Self::int(2, 1, -2, 0, 0, 0);
    pub const POWER: Self = Self::int(2, 1, -3, 0, 0, 0);
    pub const PRESSURE: Self = Self::int(-1, 1, -2, 0, 0, 0);
    pub const ACTION: Self = Self::int(2, 1, -1, 0, 0, 0);
    pub const ENTROPY_JK: Self = Self::int(2, 1, -2, -1, 0, 0);
    pub const SPECIFIC_ENERGY: Self = Self::int(2, 0, -2, 0, 0, 0);

    pub const BIT_RATE: Self = Self::int(0, 0, -1, 0, 1, 0);
    pub const OP_RATE: Self = Self::int(0, 0, -1, 0, 0, 1);
    pub const BIT_FLUX: Self = Self::int(-2, 0, -1, 0, 1, 0);
    pub const BIT_DENSITY: Self = Self::int(-3, 0, 0, 0, 1, 0);
    pub const OP_DENSITY_RATE: Self = Self::int(-3, 0, -1, 0, 0, 1);
    pub const MASS_PER_BIT: Self = Self::int(0, 1, 0, 0, -1, 0);
    pub const ENERGY_PER_BIT: Self = Self::int(2, 1, -2, 0, -1, 0);
    pub const ENERGY_PER_OP: Self = Self::int(2, 1, -2, 0, 0, -1);
    pub const BIT_PER_OP: Self = Self::int(0, 0, 0, 0, 1, -1);

    pub const fn int(m: i16, kg: i16, s: i16, k: i16, bit: i16, op: i16) -> Self {
        Self {
            q12: [m * 12, kg * 12, s * 12, k * 12, bit * 12, op * 12],
        }
    }

    pub const fn mul_dim(self, rhs: Self) -> Self {
        Self {
            q12: [
                self.q12[0] + rhs.q12[0],
                self.q12[1] + rhs.q12[1],
                self.q12[2] + rhs.q12[2],
                self.q12[3] + rhs.q12[3],
                self.q12[4] + rhs.q12[4],
                self.q12[5] + rhs.q12[5],
            ],
        }
    }

    pub const fn div_dim(self, rhs: Self) -> Self {
        Self {
            q12: [
                self.q12[0] - rhs.q12[0],
                self.q12[1] - rhs.q12[1],
                self.q12[2] - rhs.q12[2],
                self.q12[3] - rhs.q12[3],
                self.q12[4] - rhs.q12[4],
                self.q12[5] - rhs.q12[5],
            ],
        }
    }

    pub fn pow_frac(self, num: i16, den: i16) -> Self {
        assert!(den != 0, "zero denominator in dimensional power");
        let mut out = [0i16; 6];
        for (i, &e) in self.q12.iter().enumerate() {
            let prod = (e as i32) * (num as i32);
            assert!(
                prod % (den as i32) == 0,
                "fractional exponent {num}/{den} does not divide 12th-power unit index {i} (q12={e})"
            );
            out[i] = (prod / (den as i32)) as i16;
        }
        Self { q12: out }
    }
}

impl fmt::Display for Dim {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        const NAMES: [&str; 6] = ["m", "kg", "s", "K", "bit", "op"];
        let mut first = true;
        for (name, &q) in NAMES.iter().zip(self.q12.iter()) {
            if q == 0 {
                continue;
            }
            if !first {
                write!(f, " ")?;
            }
            first = false;
            if q == 12 {
                write!(f, "{name}")?;
            } else if q % 12 == 0 {
                write!(f, "{name}^{}", q / 12)?;
            } else {
                let g = gcd(q.unsigned_abs(), 12) as i16;
                write!(f, "{name}^({}/{})", q / g, 12 / g)?;
            }
        }
        if first {
            write!(f, "1")?;
        }
        Ok(())
    }
}

const fn gcd(mut a: u16, mut b: u16) -> u16 {
    while b != 0 {
        let t = b;
        b = a % b;
        a = t;
    }
    a
}

#[derive(Clone, Copy, Debug)]
pub struct Qty {
    pub val: f64,
    pub dim: Dim,
}

impl Qty {
    pub const fn new(val: f64, dim: Dim) -> Self {
        Self { val, dim }
    }

    pub const fn scalar(val: f64) -> Self {
        Self {
            val,
            dim: Dim::UNITLESS,
        }
    }

    pub fn in_dim(self, expected: Dim) -> f64 {
        assert_eq!(
            self.dim, expected,
            "dimensional mismatch: got [{}], expected [{}]",
            self.dim, expected
        );
        self.val
    }

    pub fn pow_frac(self, num: i16, den: i16) -> Self {
        assert!(
            self.val >= 0.0 || den == 1,
            "negative base {} in fractional power {num}/{den}",
            self.val
        );
        Self {
            val: self.val.powf((num as f64) / (den as f64)),
            dim: self.dim.pow_frac(num, den),
        }
    }

    pub fn powi(self, exp: i16) -> Self {
        Self {
            val: self.val.powi(exp as i32),
            dim: self.dim.pow_frac(exp, 1),
        }
    }

    pub fn sqrt(self) -> Self {
        self.pow_frac(1, 2)
    }

    pub fn cbrt(self) -> Self {
        self.pow_frac(1, 3)
    }

    pub fn min_checked(self, other: Self) -> Self {
        assert_eq!(
            self.dim, other.dim,
            "min_checked dimensional mismatch: [{}] vs [{}]",
            self.dim, other.dim
        );
        Self {
            val: self.val.min(other.val),
            dim: self.dim,
        }
    }

    pub fn max_checked(self, other: Self) -> Self {
        assert_eq!(
            self.dim, other.dim,
            "max_checked dimensional mismatch: [{}] vs [{}]",
            self.dim, other.dim
        );
        Self {
            val: self.val.max(other.val),
            dim: self.dim,
        }
    }
}

impl Add for Qty {
    type Output = Qty;
    fn add(self, rhs: Qty) -> Qty {
        assert_eq!(
            self.dim, rhs.dim,
            "cannot add [{}] and [{}]",
            self.dim, rhs.dim
        );
        Qty {
            val: self.val + rhs.val,
            dim: self.dim,
        }
    }
}

impl Sub for Qty {
    type Output = Qty;
    fn sub(self, rhs: Qty) -> Qty {
        assert_eq!(
            self.dim, rhs.dim,
            "cannot subtract [{}] and [{}]",
            self.dim, rhs.dim
        );
        Qty {
            val: self.val - rhs.val,
            dim: self.dim,
        }
    }
}

impl Mul for Qty {
    type Output = Qty;
    fn mul(self, rhs: Qty) -> Qty {
        Qty {
            val: self.val * rhs.val,
            dim: self.dim.mul_dim(rhs.dim),
        }
    }
}

impl Div for Qty {
    type Output = Qty;
    fn div(self, rhs: Qty) -> Qty {
        Qty {
            val: self.val / rhs.val,
            dim: self.dim.div_dim(rhs.dim),
        }
    }
}

impl Neg for Qty {
    type Output = Qty;
    fn neg(self) -> Qty {
        Qty {
            val: -self.val,
            dim: self.dim,
        }
    }
}

impl fmt::Display for Qty {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{:.4e} [{}]", self.val, self.dim)
    }
}

/// Exact / CODATA-2018 SI physical constants tagged with dimensions.
pub mod consts {
    use super::{Dim, Qty};
    use std::f64::consts::PI;

    pub const C: Qty = Qty::new(299_792_458.0, Dim::VELOCITY);
    pub const H: Qty = Qty::new(6.626_070_15e-34, Dim::ACTION);
    pub const HBAR: Qty = Qty::new(1.054_571_817e-34, Dim::ACTION);
    pub const KB: Qty = Qty::new(1.380_649e-23, Dim::ENTROPY_JK);
    pub const G: Qty = Qty::new(6.674_30e-11, Dim::int(3, -1, -2, 0, 0, 0));
    pub const NA_PER_MOL: f64 = 6.022_140_76e23;
    pub const ATOMIC_MASS_UNIT: Qty = Qty::new(1.660_539_066_60e-27, Dim::KILOGRAM);

    /// Stefan-Boltzmann constant $\sigma_{SB} = \frac{2 \pi^5 k_B^4}{15 c^2 h^3}$ `[kg s^-3 K^-4]`.
    pub fn sigma_sb() -> Qty {
        let num = Qty::scalar(2.0 * PI.powi(5)) * KB.powi(4);
        let den = Qty::scalar(15.0) * C.powi(2) * H.powi(3);
        let s = num / den;
        let _ = s.in_dim(Dim::int(0, 1, -3, -4, 0, 0));
        s
    }

    /// $\ln(2)$ carrying `[bit^-1]` so $k_B T \ln 2$ has exact units `[J bit^-1]`.
    pub fn ln2_per_bit() -> Qty {
        Qty::new(std::f64::consts::LN_2, Dim::int(0, 0, 0, 0, -1, 0))
    }

    /// Canonical Orion's Arm diamondoid density `3.52 g/cm^3 = 3520 kg/m^3`.
    pub const RHO_DIAMONDOID_OA: Qty = Qty::new(3_520.0, Dim::DENSITY);
    /// Crystallographic $^{12}\text{C}$ diamond density `3.515 g/cm^3 = 3515 kg/m^3`.
    pub const RHO_DIAMOND_C12: Qty = Qty::new(3_515.0, Dim::DENSITY);
    /// Longitudinal speed of sound in diamond from Smith (1995, p. 10): `18,000 m/s`.
    pub const CS_DIAMOND_SMITH: Qty = Qty::new(18_000.0, Dim::VELOCITY);
    /// Solar mass and luminosity (IAU 2015 nominal).
    pub const M_SUN: Qty = Qty::new(1.988_47e30, Dim::KILOGRAM);
    pub const L_SUN: Qty = Qty::new(3.828e26, Dim::POWER);
    pub const AU: Qty = Qty::new(1.495_978_707e11, Dim::METER);
    pub const LIGHT_YEAR: Qty = Qty::new(9.460_730_472_580_8e15, Dim::METER);
}
