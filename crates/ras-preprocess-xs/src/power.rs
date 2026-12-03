//! Binary32 power used by the 7.0.2 Manning and composite-roughness arithmetic.
//!
//! HEC-RAS 7.0.2 calls a CPU-dispatched math-library `powf`. Hosts with AVX2,
//! FMA and operating-system YMM state run the `l9` body. Older or masked hosts
//! run one of two legacy bodies. The legacy bodies agree with each other
//! everywhere and differ from `l9` by one binary32 step on about 0.093 % of
//! positive radii. The CPU vendor and AVX-512 do not change the result.
//!
//! [`PowerBody::L9`] reproduces the native results exactly, for every positive normal
//! binary32 base at exponent 2/3.
//! [`PowerBody::Legacy`] is binary64 `pow` rounded to binary32. It models the
//! legacy class and differs from it on 84 further positive normal bases at
//! exponent 2/3.

use std::sync::atomic::{AtomicU8, Ordering};

/// The arithmetic class of the native power routine to reproduce.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PowerBody {
    /// The native AVX2/FMA body, selected on Haswell-or-later Intel and
    /// Zen-or-later AMD hosts. The retained 7.0.2 fixtures use this class.
    L9,
    /// The legacy class selected on hosts without usable AVX2 and FMA.
    Legacy,
}

impl PowerBody {
    /// The class the native dispatcher selects on this host.
    ///
    /// Native requires AVX2 and FMA with operating-system YMM support. HEC-RAS
    /// 7.0.2 ships only for x86-64. Other targets report `L9`, the class of
    /// current supported Windows hosts.
    pub fn host() -> Self {
        #[cfg(target_arch = "x86_64")]
        {
            // Feature detection includes the operating system's XSAVE state.
            if std::arch::is_x86_feature_detected!("avx2")
                && std::arch::is_x86_feature_detected!("fma")
            {
                Self::L9
            } else {
                Self::Legacy
            }
        }
        #[cfg(not(target_arch = "x86_64"))]
        {
            Self::L9
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::L9 => "l9",
            Self::Legacy => "legacy",
        }
    }
}

impl std::str::FromStr for PowerBody {
    type Err = anyhow::Error;

    fn from_str(value: &str) -> anyhow::Result<Self> {
        match value {
            "host" => Ok(Self::host()),
            "l9" => Ok(Self::L9),
            "legacy" => Ok(Self::Legacy),
            _ => anyhow::bail!("power body must be host, l9 or legacy; found {value:?}"),
        }
    }
}

// 0 means unresolved. The host dispatch resolves it on first use.
static SELECTED: AtomicU8 = AtomicU8::new(0);

/// Select the power class for later evaluations in this process.
pub fn set_power_body(body: PowerBody) {
    SELECTED.store(
        match body {
            PowerBody::L9 => 1,
            PowerBody::Legacy => 2,
        },
        Ordering::Relaxed,
    );
}

/// The power class in effect. The host dispatch applies until one is set.
pub fn power_body() -> PowerBody {
    match SELECTED.load(Ordering::Relaxed) {
        1 => PowerBody::L9,
        2 => PowerBody::Legacy,
        _ => {
            let body = PowerBody::host();
            set_power_body(body);
            body
        }
    }
}

/// Native binary32 power with the selected dispatch class.
pub fn powf(base: f32, exponent: f32) -> f32 {
    match power_body() {
        PowerBody::L9 => powf_l9(base, exponent),
        PowerBody::Legacy => powf_legacy(base, exponent),
    }
}

/// Alias of [`powf`] for callers written against the earlier name.
pub fn native_powf(base: f32, exponent: f32) -> f32 {
    powf(base, exponent)
}

/// Binary64 power rounded to binary32.
pub fn powf_legacy(base: f32, exponent: f32) -> f32 {
    f64::from(base).powf(f64::from(exponent)) as f32
}

/// The native `l9` body.
///
/// Native `l9` passes bases other than positive normals to the legacy body.
/// The hydraulic callers trap nonpositive area and perimeter first.
pub fn powf_l9(base: f32, exponent: f32) -> f32 {
    let bits = base.to_bits();
    if !(0x0080_0000..=0x7f7f_ffff).contains(&bits) {
        return powf_legacy(base, exponent);
    }
    // Reduced mantissa in [2^-8, 2^-7) and the biased exponent.
    let t = f32::from_bits((bits & 0x007f_ffff) | (0x77 << 23));
    let biased = f64::from(bits >> 23);
    // Reciprocal bin from the top 11 fraction bits.
    let m = ((bits >> 12) & 0x7ff) as u16;
    let h = 0x4380 - RECIPROCAL_THRESHOLDS.partition_point(|&x| x <= m) as u32;
    let s = f32::from_bits(h << 16);
    let r = f64::from(s.mul_add(t, -1.0));

    // Each plain product and sum rounds separately. `black_box` keeps the
    // compiler from contracting them into fused operations.
    let a = f64::from_bits(C3).mul_add(r, f64::from_bits(C2));
    let b = f64::from_bits(C1).mul_add(r, f64::from_bits(C0));
    let rr = std::hint::black_box(r * r);
    let q = rr.mul_add(a, b);
    let offset = std::hint::black_box(biased + f64::from_bits(LOG2_OFFSETS[(h & 0xff) as usize]));
    let log2 = r.mul_add(q, offset);

    let y = f64::from(exponent);
    let j = std::hint::black_box(y.mul_add(log2, SHIFT)) - SHIFT;
    let u = y.mul_add(log2, -j);
    let k = (j * 32.0) as i64;
    let scale = f64::from_bits(EXP2_FRACTIONS[(k & 31) as usize]) * exp2_int(k >> 5);
    let p = f64::from_bits(E2)
        .mul_add(u, f64::from_bits(E1))
        .mul_add(u, f64::from_bits(E0));
    let us = std::hint::black_box(u * scale);
    us.mul_add(p, scale) as f32
}

// 3 * 2^46 places the binary64 unit in the last place at 1/32.
const SHIFT: f64 = 211_106_232_532_992.0;

// Exact power of two. The scaled result is a binary32 value, so the binary64
// normal range covers every finite result.
fn exp2_int(exponent: i64) -> f64 {
    f64::from_bits((exponent.clamp(-1022, 1023) + 1023) as u64 * (1 << 52))
}

const C3: u64 = 0xbfd7_1563_027e_14e2; // -0.3606803440419083
const C2: u64 = 0x3fde_c71f_f3a9_12b3; // 0.48090361399617193
const C1: u64 = 0xbfe7_1547_6526_017e; // -0.7213475204044213
const C0: u64 = 0x3ff7_1547_652a_af92; // 1.4426950408769454
const E2: u64 = 0x3fac_6b19_3968_3018; // 0.05550459695595594
const E1: u64 = 0x3fce_bfd1_b232_e085; // 0.24022885514364503
const E0: u64 = 0x3fe6_2e42_fef4_c3ce; // 0.6931471805202081

// Measured reciprocal-bin thresholds over the top 11 fraction bits.
const RECIPROCAL_THRESHOLDS: [u16; 128] = [
    0x004, 0x00c, 0x014, 0x01d, 0x025, 0x02d, 0x035, 0x03e, 0x046, 0x04f, 0x058, 0x060, 0x069,
    0x072, 0x07b, 0x084, 0x08d, 0x096, 0x0a0, 0x0a9, 0x0b2, 0x0bc, 0x0c5, 0x0cf, 0x0d9, 0x0e3,
    0x0ed, 0x0f7, 0x101, 0x10b, 0x115, 0x120, 0x12a, 0x135, 0x13f, 0x14a, 0x155, 0x160, 0x16b,
    0x176, 0x181, 0x18c, 0x198, 0x1a3, 0x1af, 0x1bb, 0x1c7, 0x1d3, 0x1df, 0x1eb, 0x1f7, 0x204,
    0x211, 0x21d, 0x22a, 0x237, 0x244, 0x251, 0x25f, 0x26c, 0x27a, 0x288, 0x296, 0x2a4, 0x2b2,
    0x2c0, 0x2cf, 0x2de, 0x2ec, 0x2fb, 0x30b, 0x31a, 0x329, 0x339, 0x349, 0x359, 0x369, 0x379,
    0x38a, 0x39b, 0x3ac, 0x3bd, 0x3ce, 0x3e0, 0x3f1, 0x403, 0x415, 0x428, 0x43a, 0x44d, 0x460,
    0x473, 0x487, 0x49b, 0x4af, 0x4c3, 0x4d7, 0x4ec, 0x501, 0x516, 0x52c, 0x542, 0x558, 0x56e,
    0x585, 0x59c, 0x5b3, 0x5cb, 0x5e3, 0x5fb, 0x614, 0x62d, 0x646, 0x660, 0x67a, 0x694, 0x6af,
    0x6ca, 0x6e5, 0x701, 0x71e, 0x73b, 0x758, 0x775, 0x793, 0x7b2, 0x7d1, 0x7f1,
];

// Correctly rounded binary64 values of -119 - log2(128 + i), i = 0..=128,
// generated with 100 significant digits and rounded once.
const LOG2_OFFSETS: [u64; 129] = [
    0xc05f800000000000,
    0xc05f80b7f285b778,
    0xc05f816e79685c2d,
    0xc05f82239a3aa267,
    0xc05f82d75a6eb1e0,
    0xc05f8389bf572155,
    0xc05f843ace27e8a8,
    0xc05f84ea8bf749fc,
    0xc05f8598fdbeb245,
    0xc05f8646285b918d,
    0xc05f86f210902b6b,
    0xc05f879cbb045fe9,
    0xc05f88462c466d3d,
    0xc05f88ee68cbaa96,
    0xc05f899574f13c57,
    0xc05f8a3b54fcc1fc,
    0xc05f8ae00d1cfdeb,
    0xc05f8b83a16a7781,
    0xc05f8c2615e81782,
    0xc05f8cc76e83bf38,
    0xc05f8d67af16da76,
    0xc05f8e06db66eca7,
    0xc05f8ea4f726192d,
    0xc05f8f4205f3a735,
    0xc05f8fde0b5c8134,
    0xc05f90790adbb030,
    0xc05f911307dad30b,
    0xc05f91ac05b291f0,
    0xc05f924407ab0e07,
    0xc05f92db10fc4d9b,
    0xc05f937124cea4ce,
    0xc05f9406463b1b04,
    0xc05f949a784bcd1c,
    0xc05f952dbdfc4c97,
    0xc05f95c01a39fbd7,
    0xc05f96518fe4677c,
    0xc05f96e221cd9d0d,
    0xc05f9771d2ba7efb,
    0xc05f9800a563161c,
    0xc05f988e9c72e0b2,
    0xc05f991bba891f17,
    0xc05f99a802391e23,
    0xc05f9a33760a7f60,
    0xc05f9abe18797f1f,
    0xc05f9b47ebf73883,
    0xc05f9bd0f2e9e790,
    0xc05f9c592fad295b,
    0xc05f9ce0a4923a58,
    0xc05f9d6753e032ea,
    0xc05f9ded3fd44236,
    0xc05f9e726aa1e755,
    0xc05f9ef6d67328e2,
    0xc05f9f7a8568cb07,
    0xc05f9ffd799a8400,
    0xc05fa07fb5172f33,
    0xc05fa10139e4fee0,
    0xc05fa1820a01ac75,
    0xc05fa2022762a792,
    0xc05fa28193f543cb,
    0xc05fa300519ee52f,
    0xc05fa37e623d2ba0,
    0xc05fa3fbc7a61d02,
    0xc05fa47883a84e50,
    0xc05fa4f4980b0b98,
    0xc05fa570068e7ef6,
    0xc05fa5ead0ebd67e,
    0xc05fa664f8d56939,
    0xc05fa6de7ff6db23,
    0xc05fa75767f54043,
    0xc05fa7cfb26f3ee0,
    0xc05fa84760fd30d5,
    0xc05fa8be7531440e,
    0xc05fa934f0979a37,
    0xc05fa9aad4b6679e,
    0xc05faa20230e1152,
    0xc05faa94dd194a87,
    0xc05fab09044d313a,
    0xc05fab7c9a196a28,
    0xc05fabef9fe83c13,
    0xc05fac62171eaa61,
    0xc05facd4011c8f12,
    0xc05fad455f3cb41e,
    0xc05fadb632d4ec33,
    0xc05fae267d362ad9,
    0xc05fae963fac9c0f,
    0xc05faf057b7fbb4d,
    0xc05faf7431f26a06,
    0xc05fafe26443059e,
    0xc05fb05013ab7ce1,
    0xc05fb0bd416164f6,
    0xc05fb129ee960ddf,
    0xc05fb1961c769677,
    0xc05fb201cc2c0006,
    0xc05fb26cfedb4156,
    0xc05fb2d7b5a5596c,
    0xc05fb341f1a761c1,
    0xc05fb3abb3faa021,
    0xc05fb414fdb49822,
    0xc05fb47dcfe71c30,
    0xc05fb4e62ba05e42,
    0xc05fb54e11eb002a,
    0xc05fb5b583ce2390,
    0xc05fb61c824d7991,
    0xc05fb6830e695201,
    0xc05fb6e9291eaa66,
    0xc05fb74ed3673c93,
    0xc05fb7b40e398cfd,
    0xc05fb818da88f8bc,
    0xc05fb87d3945c341,
    0xc05fb8e12b5d23c4,
    0xc05fb944b1b95266,
    0xc05fb9a7cd419512,
    0xc05fba0a7eda4c11,
    0xc05fba6cc764fe64,
    0xc05fbacea7c065d4,
    0xc05fbb3020c87acc,
    0xc05fbb9133567feb,
    0xc05fbbf1e0410d5e,
    0xc05fbc52285c1c03,
    0xc05fbcb20c791046,
    0xc05fbd118d66c4d5,
    0xc05fbd70abf19512,
    0xc05fbdcf68e36753,
    0xc05fbe2dc503b6ec,
    0xc05fbe8bc1179e0d,
    0xc05fbee95de1df5f,
    0xc05fbf469c22ef84,
    0xc05fbfa37c98fe56,
    0xc05fc00000000000,
];

// Correctly rounded binary64 values of 2^(i/32).
const EXP2_FRACTIONS: [u64; 32] = [
    0x3ff0000000000000,
    0x3ff059b0d3158574,
    0x3ff0b5586cf9890f,
    0x3ff11301d0125b51,
    0x3ff172b83c7d517b,
    0x3ff1d4873168b9aa,
    0x3ff2387a6e756238,
    0x3ff29e9df51fdee1,
    0x3ff306fe0a31b715,
    0x3ff371a7373aa9cb,
    0x3ff3dea64c123422,
    0x3ff44e086061892d,
    0x3ff4bfdad5362a27,
    0x3ff5342b569d4f82,
    0x3ff5ab07dd485429,
    0x3ff6247eb03a5585,
    0x3ff6a09e667f3bcd,
    0x3ff71f75e8ec5f74,
    0x3ff7a11473eb0187,
    0x3ff82589994cce13,
    0x3ff8ace5422aa0db,
    0x3ff93737b0cdc5e5,
    0x3ff9c49182a3f090,
    0x3ffa5503b23e255d,
    0x3ffae89f995ad3ad,
    0x3ffb7f76f2fb5e47,
    0x3ffc199bdd85529c,
    0x3ffcb720dcef9069,
    0x3ffd5818dcfba487,
    0x3ffdfc97337b9b5f,
    0x3ffea4afa2a490da,
    0x3fff50765b6e4540,
];

#[cfg(test)]
mod tests {
    use super::*;

    const TWO_THIRDS: f32 = 2.0 / 3.0;

    #[test]
    fn exponent_encodings() {
        assert_eq!(TWO_THIRDS.to_bits(), 0x3f2a_aaab);
        assert_eq!((5.0f32 / 3.0).to_bits(), 0x3fd5_5555);
    }

    #[test]
    fn reproduces_native_power_pairs() {
        // Radius, legacy power and l9 power on rows where the two differ.
        for (radius, legacy, l9) in [
            (0x428e553b, 0x418962a3, 0x418962a4),
            (0x426942c3, 0x41709b55, 0x41709b56),
            (0x4214ff24, 0x413274b8, 0x413274b9),
            (0x421708d3, 0x41341454, 0x41341455),
            (0x42552ae7, 0x41629544, 0x41629545),
            (0x425d6c1f, 0x4168653d, 0x4168653e),
            (0x424d3ccf, 0x415ceda0, 0x415ceda1),
            (0x40e53a18, 0x406dd324, 0x406dd325),
            (0x42443021, 0x415662a2, 0x415662a3),
            (0x3727c723, 0x39f35bc0, 0x39f35bc1),
        ] {
            let r = f32::from_bits(radius);
            assert_eq!(
                powf_legacy(r, TWO_THIRDS).to_bits(),
                legacy,
                "legacy {radius:#x}"
            );
            assert_eq!(powf_l9(r, TWO_THIRDS).to_bits(), l9, "l9 {radius:#x}");
        }
    }

    #[test]
    fn l9_is_within_one_step_of_legacy() {
        let mut differ = 0u32;
        let mut total = 0u32;
        let mut bits = 1.0e-5f32.to_bits();
        while bits <= 1000.0f32.to_bits() {
            let r = f32::from_bits(bits);
            let a = powf_l9(r, TWO_THIRDS).to_bits();
            let b = powf_legacy(r, TWO_THIRDS).to_bits();
            assert!(a.abs_diff(b) <= 1, "{bits:#x}");
            differ += u32::from(a != b);
            total += 1;
            bits += 211;
        }
        // About 0.093 % of radii differ natively.
        let share = f64::from(differ) / f64::from(total);
        assert!((0.0005..0.0015).contains(&share), "{share}");
    }

    #[test]
    fn special_inputs() {
        assert_eq!(powf_l9(0.0, TWO_THIRDS).to_bits(), 0);
        assert_eq!(powf_l9(f32::INFINITY, TWO_THIRDS), f32::INFINITY);
        assert!(powf_l9(f32::NAN, TWO_THIRDS).is_nan());
        assert_eq!(powf_l9(1.0, TWO_THIRDS), 1.0);
        assert_eq!(powf_l9(8.0, TWO_THIRDS), 4.0);
    }
}
