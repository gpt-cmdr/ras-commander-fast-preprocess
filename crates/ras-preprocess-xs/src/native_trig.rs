//! Binary32 sin, cos, asin and acos as HEC-RAS 7.0.2 computes them.
//!
//! The culvert shape routines call CPU-dispatched Intel math wrappers whose
//! AVX2/FMA bodies (dispatch index 10 and up) are **not correctly rounded**:
//! cos differs from the correctly rounded binary32 value on about 1.6 % of
//! arguments in [-1.6, 1.6], sin likewise, and asin on about 0.01 %. Each
//! difference is one ulp. These emulations match native results bitwise
//! on 60,000 sin/cos and 80,008 asin/acos arguments.
//!
//! This is native emulation, not a native defect: the native results are
//! within one ulp, and reproducing them is required for bitwise tables
//!
//! Hosts without AVX2/FMA are not modelled; the retained fixtures use the
//! AVX2/FMA class, as for the power routine (`crate::power`).
//!
//! All arithmetic is binary64 with fused multiply-adds where native uses
//! them, rounded once to binary32 at the end. The large-argument path of sin
//! and cos (|x| beyond about 2^23) was not decoded; culvert arguments are
//! angles of at most a few radians. asin and acos of |x| > 1 return NaN.

/// (sin(j pi/64), cos(j pi/64)) as stored in the native table, j = 0..63.
const TABLE: [(u64, u64); 64] = [
    (0x0000000000000000, 0x3ff0000000000000),
    (0x3fa91f65f10dd814, 0x3feff621e3796d7e),
    (0x3fb917a6bc29b42c, 0x3fefd88da3d12526),
    (0x3fc2c8106e8e613a, 0x3fefa7557f08a517),
    (0x3fc8f8b83c69a60b, 0x3fef6297cff75cb0),
    (0x3fcf19f97b215f1b, 0x3fef0a7efb9230d7),
    (0x3fd294062ed59f06, 0x3fee9f4156c62dda),
    (0x3fd58f9a75ab1fdd, 0x3fee212104f686e5),
    (0x3fd87de2a6aea963, 0x3fed906bcf328d46),
    (0x3fdb5d1009e15cc0, 0x3feced7af43cc773),
    (0x3fde2b5d3806f63b, 0x3fec38b2f180bdb1),
    (0x3fe073879922ffee, 0x3feb728345196e3e),
    (0x3fe1c73b39ae68c8, 0x3fea9b66290ea1a3),
    (0x3fe30ff7fce17035, 0x3fe9b3e047f38741),
    (0x3fe44cf325091dd6, 0x3fe8bc806b151741),
    (0x3fe57d69348ceca0, 0x3fe7b5df226aafaf),
    (0x3fe6a09e667f3bcd, 0x3fe6a09e667f3bcd),
    (0x3fe7b5df226aafaf, 0x3fe57d69348ceca0),
    (0x3fe8bc806b151741, 0x3fe44cf325091dd6),
    (0x3fe9b3e047f38741, 0x3fe30ff7fce17035),
    (0x3fea9b66290ea1a3, 0x3fe1c73b39ae68c8),
    (0x3feb728345196e3e, 0x3fe073879922ffee),
    (0x3fec38b2f180bdb1, 0x3fde2b5d3806f63b),
    (0x3feced7af43cc773, 0x3fdb5d1009e15cc0),
    (0x3fed906bcf328d46, 0x3fd87de2a6aea963),
    (0x3fee212104f686e5, 0x3fd58f9a75ab1fdd),
    (0x3fee9f4156c62dda, 0x3fd294062ed59f06),
    (0x3fef0a7efb9230d7, 0x3fcf19f97b215f1b),
    (0x3fef6297cff75cb0, 0x3fc8f8b83c69a60b),
    (0x3fefa7557f08a517, 0x3fc2c8106e8e613a),
    (0x3fefd88da3d12526, 0x3fb917a6bc29b42c),
    (0x3feff621e3796d7e, 0x3fa91f65f10dd814),
    (0x3ff0000000000000, 0x0000000000000000),
    (0x3feff621e3796d7e, 0xbfa91f65f10dd814),
    (0x3fefd88da3d12526, 0xbfb917a6bc29b42c),
    (0x3fefa7557f08a517, 0xbfc2c8106e8e613a),
    (0x3fef6297cff75cb0, 0xbfc8f8b83c69a60b),
    (0x3fef0a7efb9230d7, 0xbfcf19f97b215f1b),
    (0x3fee9f4156c62dda, 0xbfd294062ed59f06),
    (0x3fee212104f686e5, 0xbfd58f9a75ab1fdd),
    (0x3fed906bcf328d46, 0xbfd87de2a6aea963),
    (0x3feced7af43cc773, 0xbfdb5d1009e15cc0),
    (0x3fec38b2f180bdb1, 0xbfde2b5d3806f63b),
    (0x3feb728345196e3e, 0xbfe073879922ffee),
    (0x3fea9b66290ea1a3, 0xbfe1c73b39ae68c8),
    (0x3fe9b3e047f38741, 0xbfe30ff7fce17035),
    (0x3fe8bc806b151741, 0xbfe44cf325091dd6),
    (0x3fe7b5df226aafaf, 0xbfe57d69348ceca0),
    (0x3fe6a09e667f3bcd, 0xbfe6a09e667f3bcd),
    (0x3fe57d69348ceca0, 0xbfe7b5df226aafaf),
    (0x3fe44cf325091dd6, 0xbfe8bc806b151741),
    (0x3fe30ff7fce17035, 0xbfe9b3e047f38741),
    (0x3fe1c73b39ae68c8, 0xbfea9b66290ea1a3),
    (0x3fe073879922ffee, 0xbfeb728345196e3e),
    (0x3fde2b5d3806f63b, 0xbfec38b2f180bdb1),
    (0x3fdb5d1009e15cc0, 0xbfeced7af43cc773),
    (0x3fd87de2a6aea963, 0xbfed906bcf328d46),
    (0x3fd58f9a75ab1fdd, 0xbfee212104f686e5),
    (0x3fd294062ed59f06, 0xbfee9f4156c62dda),
    (0x3fcf19f97b215f1b, 0xbfef0a7efb9230d7),
    (0x3fc8f8b83c69a60b, 0xbfef6297cff75cb0),
    (0x3fc2c8106e8e613a, 0xbfefa7557f08a517),
    (0x3fb917a6bc29b42c, 0xbfefd88da3d12526),
    (0x3fa91f65f10dd814, 0xbfeff621e3796d7e),
];

const SHIFT: f64 = 105_553_116_266_496.0; // 1.5 * 2^46: rounds x/pi to 1/64.
// The reduction constants are written out as literals, beside their split PI_LO, so the
// emulated arithmetic can be read and checked against the native bodies term by term.
#[allow(clippy::approx_constant)]
const INV_PI: f64 = 0.318_309_886_183_790_7;
#[allow(clippy::approx_constant)]
const PI_HI: f64 = 3.141_592_653_589_793;
const PI_LO: f64 = 1.224_646_799_147_353_2e-16;
#[allow(clippy::approx_constant)]
const HALF_PI: f64 = 1.570_796_326_794_896_6;

fn reduce(x: f32) -> (usize, bool, f64, f64, f64, f64) {
    let xd = f64::from(x);
    let t = xd.mul_add(INV_PI, SHIFT);
    let n_bits = t.to_bits();
    let j = (n_bits & 63) as usize;
    let flip = (n_bits >> 6) & 1 == 1;
    let n = t - SHIFT;
    let r_hi = n.mul_add(-PI_HI, xd);
    let r = n.mul_add(-PI_LO, r_hi);
    // The squares use r_hi, not r.
    let z = r_hi * r_hi;
    let c = (-0.499_974_900_802_042_9f64).mul_add(z, 0.999_999_998_110_071_8);
    let s = (-0.166_661_646_798_275_94f64).mul_add(z, 0.999_999_999_622_011_1);
    (j, flip, r, z, c, s)
}

fn finish(v: f64, flip: bool) -> f32 {
    (if flip { -v } else { v }) as f32
}

/// Native binary32 sine.
pub fn native_sinf(x: f32) -> f32 {
    let (j, flip, r, _z, c, s) = reduce(x);
    let (sj, cj) = (f64::from_bits(TABLE[j].0), f64::from_bits(TABLE[j].1));
    let v = (s * cj).mul_add(r, c * sj);
    finish(v, flip)
}

/// Native binary32 cosine.
pub fn native_cosf(x: f32) -> f32 {
    let (j, flip, r, _z, c, s) = reduce(x);
    let (sj, cj) = (f64::from_bits(TABLE[j].0), f64::from_bits(TABLE[j].1));
    let v = (-r).mul_add(s * sj, c * cj);
    finish(v, flip)
}

/// The shared polynomial: returns (R, m, big).
fn arc_polynomial(xd: f64) -> (f64, f64, bool) {
    let a = xd.abs();
    let big = a > 0.5;
    let (z, m) = if big {
        let w = (-a).mul_add(0.5, 0.5);
        (w, w.sqrt())
    } else {
        (xd * xd, a * -0.5)
    };
    let p0 = z.mul_add(0.333_333_348_433_480_8, 1.999_999_999_969_806_2);
    let p0b = z.mul_add(0.049_423_101_862_508_38, 0.060_184_415_810_149_33);
    let p1 = z.mul_add(0.089_324_071_319_615_58, 0.149_998_763_971_760_1);
    let p1b = z.mul_add(0.069_903_165_088_144_81, 0.014_447_607_896_852_852);
    let z2 = z * z;
    let q = p1.mul_add(z2, p0);
    let qb = p1b.mul_add(z2, p0b);
    let z4 = z2 * z2;
    (qb.mul_add(z4, q), m, big)
}

/// Native binary32 arcsine.
pub fn native_asinf(x: f32) -> f32 {
    if !(x.abs() <= 1.0) {
        return f32::NAN;
    }
    let (r, m, big) = arc_polynomial(f64::from(x));
    let h = if big { HALF_PI } else { 0.0 };
    let v = (-r).mul_add(m, h) as f32;
    v.copysign(x)
}

/// Native binary32 arccosine.
pub fn native_acosf(x: f32) -> f32 {
    if !(x.abs() <= 1.0) {
        return f32::NAN;
    }
    let (r, m, big) = arc_polynomial(f64::from(x));
    let h = if big { HALF_PI } else { 0.0 };
    // The argument's sign is applied by flipping the sign bit of m and h.
    let (m, h) = if x.is_sign_negative() {
        (-m, -h)
    } else {
        (m, h)
    };
    let h = h - HALF_PI;
    r.mul_add(m, -h) as f32
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ulps(a: f32, b: f32) -> i64 {
        (i64::from(a.to_bits() as i32) - i64::from(b.to_bits() as i32)).abs()
    }

    #[test]
    fn within_one_ulp_of_correct_rounding() {
        let mut differ = [0usize; 4];
        for i in 0..20_001 {
            let x = -1.6 + 3.2 * (i as f32) / 20_000.0;
            let checks = [
                (native_sinf(x), f64::from(x).sin() as f32),
                (native_cosf(x), f64::from(x).cos() as f32),
            ];
            for (k, (a, b)) in checks.into_iter().enumerate() {
                assert!(ulps(a, b) <= 1, "{k} {x}: {a} {b}");
                differ[k] += usize::from(a != b);
            }
            let u = -1.0 + 2.0 * (i as f32) / 20_000.0;
            let checks = [
                (native_asinf(u), f64::from(u).asin() as f32),
                (native_acosf(u), f64::from(u).acos() as f32),
            ];
            for (k, (a, b)) in checks.into_iter().enumerate() {
                assert!(ulps(a, b) <= 1, "{k} {u}: {a} {b}");
                differ[k + 2] += usize::from(a != b);
            }
        }
        // About 1.6 % of sin/cos arguments differ.
        assert!(differ[0] > 100 && differ[1] > 100, "{differ:?}");
    }

    #[test]
    fn study_40_circle_cosine() {
        // s = asin(d/r) at the JunctionHydraulics h_old: native cos 0.6561384,
        // correctly rounded 0.65613836.
        let s = -0.855_106_2f32;
        assert_eq!(native_cosf(s), 0.656_138_4);
        assert_eq!(f64::from(s).cos() as f32, 0.656_138_36);
    }

    #[test]
    fn exact_points() {
        assert_eq!(native_sinf(0.0), 0.0);
        assert_eq!(native_cosf(0.0), 1.0);
        assert_eq!(native_asinf(1.0), std::f32::consts::FRAC_PI_2);
        assert_eq!(native_acosf(1.0), 0.0);
        assert_eq!(native_acosf(-1.0), std::f32::consts::PI);
        assert!(native_asinf(1.5).is_nan());
    }
}
