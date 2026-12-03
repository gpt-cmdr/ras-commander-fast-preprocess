//! x87 extended-precision arithmetic as Ras.exe 7.0.2 performs it.
//!
//! Ras.exe runs with the x87 control word: round to nearest even, 64-bit mantissa. VB6
//! native code keeps intermediates on the x87 stack and rounds them only when it stores them: to
//! float64 for a Double, to float32 for a Single. [`Ext`] holds a 64-bit-mantissa value; every
//! operation returns the exact result rounded once to 64 bits, and [`Ext::f64`] / [`Ext::f32`]
//! apply the store rounding. Values here are never subnormal, infinite or NaN; the conversions
//! assert that.

use std::ops::{Add, Div, Mul, Neg, Sub};

/// A finite value `(-1)^neg · mant · 2^exp` with a 64-bit mantissa (top bit set unless zero).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Ext {
    neg: bool,
    exp: i32,
    mant: u64,
}

const ZERO: Ext = Ext {
    neg: false,
    exp: 0,
    mant: 0,
};

/// Round `(-1)^neg · m · 2^exp` (plus a sticky remainder below `m`) to `bits` significant bits,
/// to nearest with ties to even. Returns the mantissa normalised to exactly `bits` bits.
fn round(neg: bool, m: u128, exp: i32, sticky: bool, bits: u32) -> (bool, i32, u64) {
    if m == 0 {
        debug_assert!(!sticky);
        return (neg, 0, 0);
    }
    let width = 128 - m.leading_zeros();
    if width <= bits {
        debug_assert!(!sticky, "a sticky remainder needs guard bits");
        let shift = bits - width;
        return (neg, exp - shift as i32, (m << shift) as u64);
    }
    let shift = width - bits;
    let mut kept = m >> shift;
    let rem = m & ((1u128 << shift) - 1);
    let half = 1u128 << (shift - 1);
    if rem > half || (rem == half && (sticky || kept & 1 == 1)) {
        kept += 1;
    }
    let mut exp = exp + shift as i32;
    if kept >> bits != 0 {
        kept >>= 1;
        exp += 1;
    }
    (neg, exp, kept as u64)
}

fn pow2(e: i32) -> f64 {
    assert!((-1022..=1023).contains(&e), "exponent {e} out of range");
    f64::from_bits(((e + 1023) as u64) << 52)
}

/// `m · 2^e` for `m < 2^53`, exact for normal results.
fn scale(m: u64, e: i32) -> f64 {
    let m = m as f64;
    // Split the exponent so neither factor leaves the normal range.
    let half = e / 2;
    m * pow2(half) * pow2(e - half)
}

impl Ext {
    pub fn new(x: f64) -> Self {
        assert!(x.is_finite(), "non-finite value {x}");
        if x == 0.0 {
            return ZERO;
        }
        let bits = x.to_bits();
        let field = ((bits >> 52) & 0x7ff) as i32;
        assert!(field != 0, "subnormal value {x}");
        let mant = (bits & ((1 << 52) - 1)) | (1 << 52);
        let lz = mant.leading_zeros();
        Self {
            neg: x < 0.0,
            exp: field - 1075 - lz as i32,
            mant: mant << lz,
        }
    }

    pub fn from_f32(x: f32) -> Self {
        Self::new(f64::from(x))
    }

    fn from_round(neg: bool, m: u128, exp: i32, sticky: bool) -> Self {
        let (neg, exp, mant) = round(neg, m, exp, sticky, 64);
        if mant == 0 {
            ZERO
        } else {
            Self { neg, exp, mant }
        }
    }

    /// Store to a Double: round to 53 bits.
    pub fn f64(self) -> f64 {
        if self.mant == 0 {
            return 0.0;
        }
        let (neg, exp, mant) = round(self.neg, u128::from(self.mant), self.exp, false, 53);
        let v = scale(mant, exp);
        assert!(v.is_normal(), "{v} is not a normal double");
        if neg { -v } else { v }
    }

    /// Store to a Single: round to 24 bits.
    pub fn f32(self) -> f32 {
        if self.mant == 0 {
            return 0.0;
        }
        let (neg, exp, mant) = round(self.neg, u128::from(self.mant), self.exp, false, 24);
        let v = scale(mant, exp) as f32;
        assert!(v.is_normal(), "{v} is not a normal single");
        if neg { -v } else { v }
    }
}

impl From<f64> for Ext {
    fn from(x: f64) -> Self {
        Self::new(x)
    }
}

impl From<f32> for Ext {
    fn from(x: f32) -> Self {
        Self::from_f32(x)
    }
}

impl Neg for Ext {
    type Output = Ext;
    fn neg(self) -> Ext {
        if self.mant == 0 {
            self
        } else {
            Ext {
                neg: !self.neg,
                ..self
            }
        }
    }
}

impl Add for Ext {
    type Output = Ext;
    fn add(self, other: Ext) -> Ext {
        if self.mant == 0 {
            return other;
        }
        if other.mant == 0 {
            return self;
        }
        // Mantissas sit at bits 125..62 so a sum cannot overflow; bits shifted out of the
        // smaller operand fold into its lowest bit (sticky), far below the rounding position.
        let (big, small) = if (self.exp, self.mant) >= (other.exp, other.mant) {
            (self, other)
        } else {
            (other, self)
        };
        let a = u128::from(big.mant) << 62;
        let b = u128::from(small.mant) << 62;
        let d = (big.exp - small.exp) as u32;
        let b = if d == 0 {
            b
        } else if d >= 127 {
            1
        } else {
            (b >> d) | u128::from(b & ((1u128 << d) - 1) != 0)
        };
        let exp = big.exp - 62;
        if big.neg == small.neg {
            Ext::from_round(big.neg, a + b, exp, false)
        } else {
            // |big| >= |small|, so the difference keeps big's sign.
            Ext::from_round(big.neg, a - b, exp, false)
        }
    }
}

impl Sub for Ext {
    type Output = Ext;
    fn sub(self, other: Ext) -> Ext {
        self + (-other)
    }
}

impl Mul for Ext {
    type Output = Ext;
    fn mul(self, other: Ext) -> Ext {
        if self.mant == 0 || other.mant == 0 {
            return ZERO;
        }
        let m = u128::from(self.mant) * u128::from(other.mant);
        Ext::from_round(self.neg != other.neg, m, self.exp + other.exp, false)
    }
}

impl Div for Ext {
    type Output = Ext;
    fn div(self, other: Ext) -> Ext {
        assert!(other.mant != 0, "division by zero");
        if self.mant == 0 {
            return ZERO;
        }
        let b = u128::from(other.mant);
        let n = u128::from(self.mant) << 63;
        let (q1, r1) = (n / b, n % b);
        let n2 = r1 << 64;
        let (q2, r2) = (n2 / b, n2 % b);
        Ext::from_round(
            self.neg != other.neg,
            (q1 << 64) | q2,
            self.exp - other.exp - 127,
            r2 != 0,
        )
    }
}

/// `x` (extended) as a correctly rounded double, then that double: helper for "rounded to double
/// through memory".
pub fn store(x: Ext) -> Ext {
    Ext::new(x.f64())
}

/// The length kernel (polyline and face lengths): dx and dy rounded to double, dx² + dy² formed in
/// extended and rounded to double, then a correctly rounded square root (`^ 0.5`).
pub fn length(a: [f64; 2], b: [f64; 2]) -> f64 {
    let dx = Ext::new(b[0]) - Ext::new(a[0]);
    let dy = Ext::new(b[1]) - Ext::new(a[1]);
    let dx = store(dx);
    let dy = store(dy);
    (dx * dx + dy * dy).f64().sqrt()
}

/// The point-distance kernel (offsets): dx and dy rounded to double, each squared by the runtime
/// power function (a double), the squares summed in extended and rounded to double, then `Sqr`.
pub fn distance(a: [f64; 2], b: [f64; 2]) -> f64 {
    let dx = (Ext::new(b[0]) - Ext::new(a[0])).f64();
    let dy = (Ext::new(b[1]) - Ext::new(a[1])).f64();
    (Ext::new(dx * dx) + Ext::new(dy * dy)).f64().sqrt()
}

/// Point-to-segment projection parameter, unclamped: dx, dy (B − A), |AB|², the dot product
/// (P − A)·(B − A) and t, each rounded to double through memory.
pub fn projection(a: [f64; 2], b: [f64; 2], p: [f64; 2]) -> f64 {
    let dx = store(Ext::new(b[0]) - Ext::new(a[0]));
    let dy = store(Ext::new(b[1]) - Ext::new(a[1]));
    let l2 = store(dx * dx + dy * dy);
    let px = Ext::new(p[0]) - Ext::new(a[0]);
    let py = Ext::new(p[1]) - Ext::new(a[1]);
    let dot = store(px * dx + py * dy);
    (dot / l2).f64()
}

/// VB `Round(value, digits)` of a Single: banker's rounding of the exact decimal value, the result
/// stored as a Single.
pub fn vb_round(value: f32, digits: u32) -> f32 {
    let scale = 10f64.powi(digits as i32);
    // A float32 times 10^digits (digits <= 3) is exact in float64.
    let scaled = f64::from(value) * scale;
    let floor = scaled.floor();
    let diff = scaled - floor;
    let k = if diff > 0.5 || (diff == 0.5 && floor % 2.0 != 0.0) {
        floor + 1.0
    } else {
        floor
    };
    (k / scale) as f32
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_operations_round_trip() {
        let a = Ext::new(1.5);
        let b = Ext::new(0.25);
        assert_eq!((a + b).f64(), 1.75);
        assert_eq!((a - b).f64(), 1.25);
        assert_eq!((b - a).f64(), -1.25);
        assert_eq!((a * b).f64(), 0.375);
        assert_eq!((a / b).f64(), 6.0);
        assert_eq!((Ext::new(1.0) / Ext::new(3.0)).f32(), 1.0f32 / 3.0);
        assert_eq!((Ext::new(2.0) - Ext::new(2.0)).f64(), 0.0);
    }

    #[test]
    fn extended_keeps_bits_double_loses() {
        // 1 + 2^-60 is exact in 64 bits, lost in 53.
        let tiny = Ext::new(2f64.powi(-60));
        let sum = Ext::new(1.0) + tiny;
        assert_eq!((sum - Ext::new(1.0)).f64(), 2f64.powi(-60));
        assert_eq!(sum.f64(), 1.0);
        // 1 + 2^-70 is lost in 64 bits too.
        let sum = Ext::new(1.0) + Ext::new(2f64.powi(-70));
        assert_eq!((sum - Ext::new(1.0)).f64(), 0.0);
    }

    #[test]
    fn division_is_correctly_rounded_against_f64_when_double_rounding_is_harmless() {
        for (x, y) in [
            (10.0, 3.0),
            (7423.0227, 8558.27),
            (1e-9, 3.0),
            (123456.789, 0.001),
        ] {
            let q = (Ext::new(x) / Ext::new(y)).f64();
            assert!((q - x / y).abs() <= f64::EPSILON * (x / y).abs(), "{x}/{y}");
        }
    }

    #[test]
    fn bankers_rounding() {
        assert_eq!(vb_round(0.125, 2), 0.12);
        assert_eq!(vb_round(0.375, 2), 0.38);
        assert_eq!(vb_round(-66.234, 2), -66.23);
        assert_eq!(vb_round(7496.1143, 2), 7496.11);
    }
}
