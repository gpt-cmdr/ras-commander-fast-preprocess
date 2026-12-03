//! IEEE binary128 arithmetic for the rating-curve segment crossing
//! Native converts the
//! translated float32 endpoints to binary128, forms the line coefficients,
//! the determinant and the two Cramer quotients there, and rounds each
//! quotient once to float32. Stable Rust has no binary128 type, so this is a
//! small software implementation: normal finite values only, round to
//! nearest even. Subnormals, infinities and NaN do not arise from float32
//! inputs of these magnitudes; they are rejected rather than approximated.

/// Mantissa width of binary128 including the hidden bit.
const PRECISION: u32 = 113;

/// A finite binary128 value: (-1)^neg x m x 2^e, with m = 0 or
/// 2^112 <= m < 2^113.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Quad {
    neg: bool,
    m: u128,
    e: i32,
}

/// 256-bit unsigned integer as (high, low).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct U256(u128, u128);

impl U256 {
    fn bits(self) -> u32 {
        if self.0 != 0 {
            256 - self.0.leading_zeros()
        } else {
            128 - self.1.leading_zeros()
        }
    }

    fn shl(self, s: u32) -> Self {
        match s {
            0 => self,
            1..=127 => U256((self.0 << s) | (self.1 >> (128 - s)), self.1 << s),
            128..=255 => U256(self.1 << (s - 128), 0),
            _ => U256(0, 0),
        }
    }

    /// Shift right; the bool is set when a nonzero bit was shifted out.
    fn shr_sticky(self, s: u32) -> (Self, bool) {
        match s {
            0 => (self, false),
            1..=127 => (
                U256(self.0 >> s, (self.1 >> s) | (self.0 << (128 - s))),
                self.1 << (128 - s) != 0,
            ),
            128 => (U256(0, self.0), self.1 != 0),
            129..=255 => (
                U256(0, self.0 >> (s - 128)),
                self.1 != 0 || self.0 << (256 - s) != 0,
            ),
            _ => (U256(0, 0), self.0 != 0 || self.1 != 0),
        }
    }

    fn add(self, o: Self) -> Self {
        let (lo, c) = self.1.overflowing_add(o.1);
        U256(self.0 + o.0 + u128::from(c), lo)
    }

    fn sub(self, o: Self) -> Self {
        let (lo, b) = self.1.overflowing_sub(o.1);
        U256(self.0 - o.0 - u128::from(b), lo)
    }

    fn mul(a: u128, b: u128) -> Self {
        let mask = u128::from(u64::MAX);
        let (a1, a0) = (a >> 64, a & mask);
        let (b1, b0) = (b >> 64, b & mask);
        let p00 = a0 * b0;
        let p01 = a0 * b1;
        let p10 = a1 * b0;
        let p11 = a1 * b1;
        let mid = (p00 >> 64) + (p01 & mask) + (p10 & mask);
        let lo = (p00 & mask) | (mid << 64);
        let hi = p11 + (p01 >> 64) + (p10 >> 64) + (mid >> 64);
        U256(hi, lo)
    }
}

impl Quad {
    pub const ZERO: Quad = Quad {
        neg: false,
        m: 0,
        e: 0,
    };

    /// Round a 256-bit magnitude x 2^e (plus a sticky bit below it) to 113
    /// bits, nearest even.
    fn round(neg: bool, v: U256, e: i32, sticky: bool) -> Quad {
        if v == U256(0, 0) {
            return Quad { neg, ..Quad::ZERO };
        }
        let bits = v.bits();
        if bits <= PRECISION {
            // Exact unless a sticky bit came in from below; the callers keep
            // enough guard bits that this does not happen with sticky set.
            debug_assert!(!sticky);
            let v = v.shl(PRECISION - bits);
            return Quad {
                neg,
                m: v.1,
                e: e - (PRECISION - bits) as i32,
            };
        }
        let shift = bits - PRECISION;
        let (kept, _) = v.shr_sticky(shift);
        let half = U256(0, 1).shl(shift - 1);
        let rest = v.sub(kept.shl(shift));
        let mut m = kept.1;
        let mut e = e + shift as i32;
        // The sticky bit stands for a nonzero tail below `rest`.
        let up = rest > half || (rest == half && (sticky || m & 1 == 1));
        if up {
            m += 1;
            if m >> PRECISION != 0 {
                m >>= 1;
                e += 1;
            }
        }
        Quad { neg, m, e }
    }

    pub fn from_f32(x: f32) -> Quad {
        assert!(x.is_finite(), "binary128 crossing operand is not finite");
        if x == 0.0 {
            return Quad {
                neg: x.is_sign_negative(),
                ..Quad::ZERO
            };
        }
        let bits = x.to_bits();
        let neg = bits >> 31 != 0;
        let exp = ((bits >> 23) & 0xff) as i32;
        let frac = bits & 0x7f_ffff;
        let (m, e) = if exp == 0 {
            (frac, -149)
        } else {
            (frac | 0x80_0000, exp - 150)
        };
        Quad::round(neg, U256(0, u128::from(m)), e, false)
    }

    pub fn is_zero(self) -> bool {
        self.m == 0
    }

    pub fn neg(self) -> Quad {
        Quad {
            neg: !self.neg,
            ..self
        }
    }

    pub fn mul(self, o: Quad) -> Quad {
        let neg = self.neg != o.neg;
        if self.m == 0 || o.m == 0 {
            return Quad { neg, ..Quad::ZERO };
        }
        Quad::round(neg, U256::mul(self.m, o.m), self.e + o.e, false)
    }

    pub fn add(self, o: Quad) -> Quad {
        if self.m == 0 {
            return if o.m == 0 {
                Quad {
                    neg: self.neg && o.neg,
                    ..Quad::ZERO
                }
            } else {
                o
            };
        }
        if o.m == 0 {
            return self;
        }
        let (x, y) = if self.e >= o.e { (self, o) } else { (o, self) };
        // 120 guard bits below the larger operand's last bit.
        const GUARD: u32 = 120;
        let xv = U256(0, x.m).shl(GUARD);
        let d = (x.e - y.e) as u32;
        let (yv, sticky) = U256(0, y.m).shl(GUARD).shr_sticky(d);
        let e = x.e - GUARD as i32;
        if x.neg == y.neg {
            return Quad::round(x.neg, xv.add(yv), e, sticky);
        }
        // Subtraction: a lost tail of y makes the true difference slightly
        // smaller in magnitude when y is the subtrahend.
        if xv >= yv {
            let mut r = xv.sub(yv);
            if sticky {
                r = r.sub(U256(0, 1));
            }
            Quad::round(x.neg, r, e, sticky)
        } else {
            Quad::round(y.neg, yv.sub(xv), e, sticky)
        }
    }

    pub fn sub(self, o: Quad) -> Quad {
        self.add(o.neg())
    }

    pub fn div(self, o: Quad) -> Quad {
        assert!(o.m != 0, "binary128 division by zero");
        let neg = self.neg != o.neg;
        if self.m == 0 {
            return Quad { neg, ..Quad::ZERO };
        }
        // Quotient of (m1 << 130) / m2: 130 or 131 significant bits.
        const SHIFT: u32 = 130;
        let num = U256(0, self.m).shl(SHIFT);
        let mut q = U256(0, 0);
        let mut rem: u128 = 0;
        for i in (0..num.bits()).rev() {
            let bit = if i >= 128 {
                (num.0 >> (i - 128)) & 1
            } else {
                (num.1 >> i) & 1
            };
            rem = (rem << 1) | bit;
            q = q.shl(1);
            if rem >= o.m {
                rem -= o.m;
                q = q.add(U256(0, 1));
            }
        }
        Quad::round(neg, q, self.e - o.e - SHIFT as i32, rem != 0)
    }

    /// Round once to float32, nearest even (normal range only).
    pub fn to_f32(self) -> f32 {
        if self.m == 0 {
            return if self.neg { -0.0 } else { 0.0 };
        }
        let shift = PRECISION - 24;
        let kept = self.m >> shift;
        let rest = self.m & ((1u128 << shift) - 1);
        let half = 1u128 << (shift - 1);
        let mut m = kept;
        let mut e = self.e + shift as i32;
        if rest > half || (rest == half && m & 1 == 1) {
            m += 1;
            if m >> 24 != 0 {
                m >>= 1;
                e += 1;
            }
        }
        // m < 2^24 and the exponent is in the normal float32 range, so the
        // f64 product is exact and the narrowing is exact.
        let v = (m as f64) * 2f64.powi(e);
        assert!(v.abs() >= f64::from(f32::MIN_POSITIVE) && v.abs() <= f64::from(f32::MAX));
        let v = v as f32;
        if self.neg { -v } else { v }
    }
}

/// The crossing of segment 1 (p1 -> p2) with segment 2 (p3 -> p4) as
/// (flow, stage), each point given as (flow, stage).
pub fn segment_crossing(p1: [f32; 2], p2: [f32; 2], p3: [f32; 2], p4: [f32; 2]) -> [f32; 2] {
    let [q0, s0] = p1;
    // Translate by the first segment's first point in float32.
    let t = |p: [f32; 2]| (Quad::from_f32(p[0] - q0), Quad::from_f32(p[1] - s0));
    let (f1, t1) = t(p2);
    let (f3, t3) = t(p3);
    let (f4, t4) = t(p4);
    let zero = Quad::ZERO;
    let a1 = zero.sub(t1);
    let b1 = f1.sub(zero);
    let c1 = a1.mul(zero).add(b1.mul(zero));
    let a2 = t3.sub(t4);
    let b2 = f4.sub(f3);
    let c2 = b2.mul(t3).add(a2.mul(f3));
    let det = a1.mul(b2).sub(b1.mul(a2));
    let (mut flow, stage) = if det.is_zero() {
        (3.4e38f32, 3.4e38f32)
    } else {
        (
            c1.mul(b2).sub(b1.mul(c2)).div(det).to_f32(),
            a1.mul(c2).sub(c1.mul(a2)).div(det).to_f32(),
        )
    };
    if f1.is_zero() {
        flow = 0.0;
    } else if f4 == f3 {
        flow = (p3[0] - q0) as f32;
    }
    [flow + q0, stage + s0]
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(x: f64) -> Quad {
        Quad::from_f32(x as f32)
    }

    #[test]
    fn arithmetic_rounds_like_binary128() {
        assert_eq!(q(1.0).div(q(3.0)).to_f32(), 1.0f32 / 3.0);
        assert_eq!(
            q(0.1).add(q(0.2)).to_f32(),
            (0.1f32 as f64 + 0.2f32 as f64) as f32
        );
        assert_eq!(q(3.5).sub(q(1.25)).to_f32(), 2.25);
        assert_eq!(q(-2.0).mul(q(1.5)).to_f32(), -3.0);
        assert_eq!(q(7.0).sub(q(7.0)).to_f32(), 0.0);
        // 2^-30 below a float32 tie rounds by the binary128 value.
        let x = Quad::from_f32(1.0)
            .add(Quad::from_f32(2f32.powi(-24)))
            .add(Quad::from_f32(2f32.powi(-60)));
        assert_eq!(x.to_f32(), 1.0 + 2f32.powi(-23));
    }

    #[test]
    fn crossing_of_two_lines() {
        let [x, y] = segment_crossing([0.0, 0.0], [2.0, 2.0], [0.0, 2.0], [2.0, 0.0]);
        assert_eq!((x, y), (1.0, 1.0));
    }
}
