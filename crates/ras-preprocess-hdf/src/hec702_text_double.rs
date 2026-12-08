//! Invariant decimal conversion for HEC-RAS 7.0.2 authored text.
//!
//! Integer port of the x86 Windows NumberToDouble routine in .NET CoreCLR
//! v2.2.0, src/vm/i386/fptext.asm. Copyright (c) .NET Foundation and Contributors.
//! Used under the MIT license. See THIRD_PARTY_NOTICES.md.
//!
//! The legacy parser takes at most 18 significant digits, scales in two
//! steps with binary80 powers of ten, and stores the result as binary64.

use std::fmt;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TextDoubleError {
    Syntax,
    Overflow,
}

impl fmt::Display for TextDoubleError {
    fn fmt(&self, writer: &mut fmt::Formatter<'_>) -> fmt::Result {
        writer.write_str(match self {
            Self::Syntax => "invalid HEC-RAS decimal",
            Self::Overflow => "HEC-RAS decimal exceeds the finite double range",
        })
    }
}
impl std::error::Error for TextDoubleError {}

#[derive(Clone, Copy)]
struct Extended {
    significand: u64,
    // Unbiased exponent of the high (explicit) bit.
    exponent: i32,
}

impl Extended {
    const fn new(significand: u64, exponent: i32) -> Self {
        Self {
            significand,
            exponent,
        }
    }

    fn from_integer(value: u64) -> Self {
        let shift = value.leading_zeros();
        Self::new(value << shift, 63 - shift as i32)
    }

    fn round_normalized(value: u128, exponent: i32) -> Self {
        if value == 1_u128 << 64 {
            Self::new(1_u64 << 63, exponent + 1)
        } else {
            Self::new(value as u64, exponent)
        }
    }

    fn mul(self, rhs: Self) -> Self {
        let value = u128::from(self.significand) * u128::from(rhs.significand);
        let high = u32::from(value >> 127 != 0);
        Self::round_normalized(
            round_shift(value, 63 + high),
            self.exponent + rhs.exponent + high as i32,
        )
    }

    fn div(self, rhs: Self) -> Self {
        let low = u32::from(self.significand < rhs.significand);
        let value = u128::from(self.significand) << (63 + low);
        Self::round_normalized(
            round_quotient(value, u128::from(rhs.significand)),
            self.exponent - rhs.exponent - low as i32,
        )
    }

    fn as_binary64(self, negative: bool) -> Result<f64, TextDoubleError> {
        let exponent = self.exponent;
        let bits = if exponent < -1022 {
            let shift = (-exponent - 1011) as u32;
            round_shift(u128::from(self.significand), shift) as u64
        } else {
            let rounded = round_shift(u128::from(self.significand), 11) as u64;
            // The explicit leading bit supplies the final bias increment.
            // Addition also carries a rounded significand into the next exponent.
            (((exponent + 1022) as u64) << 52) + rounded
        };
        const INFINITY: u64 = 0x7ff0_0000_0000_0000;
        if exponent > 1023 || bits >= INFINITY {
            return Err(TextDoubleError::Overflow);
        }
        // Framework's NumberBufferToDouble canonicalizes a zero result.
        let sign = u64::from(bits != 0 && negative) << 63;
        Ok(f64::from_bits(bits | sign))
    }
}

fn round_quotient(n: u128, d: u128) -> u128 {
    let q = n / d;
    let r = n % d;
    q + u128::from(r > d - r || (r == d - r && q & 1 != 0))
}

fn round_shift(value: u128, shift: u32) -> u128 {
    if shift >= 128 {
        return 0;
    }
    let half = 1_u128 << (shift - 1);
    let fraction = value & ((half << 1) - 1);
    let high = value >> shift;
    high + u128::from(fraction > half || (fraction == half && high & 1 != 0))
}

// Exact decimal powers normalized and rounded to a 64-bit significand.
const POW10: [Extended; 15] = [
    Extended::new(0xa000000000000000, 3),
    Extended::new(0xc800000000000000, 6),
    Extended::new(0xfa00000000000000, 9),
    Extended::new(0x9c40000000000000, 13),
    Extended::new(0xc350000000000000, 16),
    Extended::new(0xf424000000000000, 19),
    Extended::new(0x9896800000000000, 23),
    Extended::new(0xbebc200000000000, 26),
    Extended::new(0xee6b280000000000, 29),
    Extended::new(0x9502f90000000000, 33),
    Extended::new(0xba43b74000000000, 36),
    Extended::new(0xe8d4a51000000000, 39),
    Extended::new(0x9184e72a00000000, 43),
    Extended::new(0xb5e620f480000000, 46),
    Extended::new(0xe35fa931a0000000, 49),
];

const POW10_BY16: [Extended; 21] = [
    Extended::new(0x8e1bc9bf04000000, 53),
    Extended::new(0x9dc5ada82b70b59e, 106),
    Extended::new(0xaf298d050e4395d7, 159),
    Extended::new(0xc2781f49ffcfa6d5, 212),
    Extended::new(0xd7e77a8f87daf7fc, 265),
    Extended::new(0xefb3ab16c59b14a3, 318),
    Extended::new(0x850fadc09923329e, 372),
    Extended::new(0x93ba47c980e98ce0, 425),
    Extended::new(0xa402b9c5a8d3a6e7, 478),
    Extended::new(0xb616a12b7fe617aa, 531),
    Extended::new(0xca28a291859bbf93, 584),
    Extended::new(0xe070f78d3927556b, 637),
    Extended::new(0xf92e0c3537826146, 690),
    Extended::new(0x8a5296ffe33cc930, 744),
    Extended::new(0x9991a6f3d6bf1766, 797),
    Extended::new(0xaa7eebfb9df9de8e, 850),
    Extended::new(0xbd49d14aa79dbc82, 903),
    Extended::new(0xd226fc195c6a2f8c, 956),
    Extended::new(0xe950df20247c83fd, 1009),
    Extended::new(0x81842f29f2cce376, 1063),
    Extended::new(0x8fcac257558ee4e6, 1116),
];

/// Parse a decimal token using the Windows x86 conversion used by HEC-RAS 7.0.2.
///
/// The grammar permits an optional sign and base-10 exponent. Overflow or
/// malformed coordinates are errors. This is independent of the host FPU.
pub fn parse_hec702_f64(text: &str) -> Result<f64, TextDoubleError> {
    let (negative, text) = sign(text.trim());
    let (digits, exponent) = match text.split_once(['e', 'E']) {
        Some((digits, exponent)) => (digits, decimal_exponent(exponent)?),
        None => (text, 0),
    };
    let mut has_digits = false;
    let mut fractional = false;
    let mut mantissa = 0_u64;
    let mut count = 0_i32;
    let mut significant = 0_i32;
    let mut last_nonzero = 0_i32;
    let mut scale = exponent;
    for byte in digits.bytes() {
        match byte {
            b'0'..=b'9' => {
                has_digits = true;
                if !fractional && (mantissa != 0 || byte != b'0') {
                    scale = scale.saturating_add(1);
                }
                if mantissa == 0 && byte == b'0' {
                    if fractional {
                        scale = scale.saturating_sub(1);
                    }
                } else {
                    // The managed NumberBuffer retains at most 50 significant digits.
                    if significant < 50 {
                        significant += 1;
                        if byte != b'0' {
                            last_nonzero = significant;
                        }
                    }
                    if count < 18 {
                        mantissa = mantissa * 10 + u64::from(byte - b'0');
                        count += 1;
                    }
                }
            }
            b'.' if !fractional => fractional = true,
            _ => return Err(TextDoubleError::Syntax),
        }
    }
    if !has_digits {
        return Err(TextDoubleError::Syntax);
    }
    if mantissa == 0 {
        return Ok(0.0);
    }
    if scale >= 310 {
        return Err(TextDoubleError::Overflow);
    }
    if scale <= -330 {
        return Ok(0.0);
    }
    // Trailing zeros in the retained NumberBuffer do not participate
    // in conversion. A nonzero digit past the cutoff keeps the scale split.
    let retained = count.min(last_nonzero);
    for _ in retained..count {
        mantissa /= 10;
    }
    count = retained;
    let shift = scale - count;
    let mut value = Extended::from_integer(mantissa);
    let abs = shift.unsigned_abs() as usize;
    for (index, table) in [
        (abs & 15, POW10.as_slice()),
        (abs >> 4, POW10_BY16.as_slice()),
    ] {
        if index != 0 {
            value = if shift < 0 {
                value.div(table[index - 1])
            } else {
                value.mul(table[index - 1])
            };
        }
    }
    value.as_binary64(negative)
}

fn sign(input: &str) -> (bool, &str) {
    match input.as_bytes().first() {
        Some(b'-') => (true, &input[1..]),
        Some(b'+') => (false, &input[1..]),
        _ => (false, input),
    }
}

fn decimal_exponent(input: &str) -> Result<i32, TextDoubleError> {
    let (negative, digits) = sign(input);
    if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
        return Err(TextDoubleError::Syntax);
    }
    let exp = digits.bytes().fold(0_i32, |value, byte| {
        let next = value * 10 + i32::from(byte - b'0');
        if next > 1000 { 9999 } else { next }
    });
    Ok(if negative { -exp } else { exp })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stock_decimal_rounding_edges() {
        for (token, bits) in [
            ("413818.78591839", 0x4119_41eb_24c7_ca5a),
            ("0.89408099929182", 0x3fec_9c4f_c17d_de22),
            ("0.02537302499821", 0x3f99_fb62_e245_8836),
            ("1925924.83198386", 0x413d_6324_d4fc_e4ee),
            ("352491.669920499", 0x4115_83ae_adff_a3a8),
            ("2022292.69146894", 0x413e_db94_b104_1bc4),
            ("334299.809587664", 0x4114_676f_3d04_8c70),
            ("2070318.81193738", 0x413f_972e_cfdb_20ce),
            ("367767.038402184", 0x4116_725c_2752_e6f2),
            ("348265.694364297", 0x4115_41a6_c707_6f2c),
            ("2059342.1259479", 0x413f_6c4e_203e_1f20),
            ("409870.786106132", 0x4119_043b_24f9_0180),
            ("410015.654951687", 0x4119_067e_9eab_a7b0),
            ("5192734.72210585", 0x4153_cf07_ae36_fb74),
            ("1732819.72981592", 0x413a_70d3_bad5_3754),
            ("1695743.32168542", 0x4139_dfff_5259_f9c6),
            ("1609509.30714592", 0x4138_8f25_4ea1_1d72),
        ] {
            let got = parse_hec702_f64(token).unwrap().to_bits();
            assert_eq!(got, bits, "{token}");
            assert_eq!(got.abs_diff(token.parse::<f64>().unwrap().to_bits()), 1);
        }
    }

    #[test]
    fn subnormal_zero_and_overflow() {
        assert_eq!(parse_hec702_f64("-1e-345").unwrap().to_bits(), 0);
        assert_eq!(parse_hec702_f64("-0.0").unwrap().to_bits(), 0);
        assert_eq!(parse_hec702_f64("3e-324").unwrap().to_bits(), 1);
        assert_eq!(
            parse_hec702_f64("-3e-324").unwrap().to_bits(),
            (1 << 63) | 1
        );
        assert_eq!(parse_hec702_f64("1.7976931348623157e308"), Ok(f64::MAX));
        assert_eq!(
            parse_hec702_f64("1.7976931348623159e308"),
            Err(TextDoubleError::Overflow)
        );
        assert_eq!(parse_hec702_f64("1e"), Err(TextDoubleError::Syntax));
    }
}
