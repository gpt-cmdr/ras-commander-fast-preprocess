//! The 8-character text round trip of the `.x##` run file.
//!
//! Ras.exe writes the geometry it hands to the preprocessor as fixed-width
//! text: every station, elevation and HTAB parameter takes 8 characters. The
//! preprocessor parses that text back to binary32. A value that is not a
//! short decimal (a computed HTAB start, a merged inline profile point) is
//! therefore changed on the way.
//!
//! The writer.
//! For a binary32 value x and the field width 8:
//!
//! 1. The binary32 maximum (3.4028235e38, a blank value) is written as 8
//!    blanks.
//! 2. Otherwise the text is VB `Str$` of the binary32, left-trimmed: the OLE
//!    conversion with seven significant digits, rounded half away from zero,
//!    trailing zeros and a bare point stripped, the leading zero of a
//!    magnitude below one dropped (`.5`, `-.91`). It is fixed-point when the
//!    rounded value is below 10⁷ and its digits fit in seven decimal places,
//!    and otherwise E notation with a two-digit exponent (`1.234568E+07`,
//!    `1.23456E-03`; but `.0001234`, `.0000012`).
//! 3. Longer than 8 characters, fixed-point text is cut to its first 8
//!    characters (`-.3200001` → `-.320000`; a cut, not a rounding), and
//!    E notation keeps its first 4 characters and its last 4
//!    (`-9.99999E-03` → `-9.9E-03`, `1.234568E+07` → `1.23E+07`).
//!
//! The round trip is the identity for every short decimal, which is every
//! station and elevation in the retained native corpus (1,320,356 fields).

const WIDTH: usize = 8;
const DIGITS: usize = 7;

/// The exact decimal digits of a finite nonzero binary32 magnitude and the
/// decimal exponent of the first digit (`value = 0.d1d2… × 10^(exp + 1)`).
fn exact(value: f32) -> (Vec<u8>, i32) {
    // Every binary32 is exactly a binary64 whose expansion ends within 160
    // fraction digits.
    let text = format!("{:.160}", f64::from(value.abs()));
    let (int, frac) = text.split_once('.').expect("fixed-point text");
    let all: Vec<u8> = int.bytes().chain(frac.bytes()).map(|b| b - b'0').collect();
    let first = all.iter().position(|&d| d != 0).expect("nonzero value");
    let exponent = int.len() as i32 - 1 - first as i32;
    let mut digits = all[first..].to_vec();
    while digits.last() == Some(&0) {
        digits.pop();
    }
    (digits, exponent)
}

/// Round digits to `n` significant digits, half away from zero. Returns the
/// digits and the possibly incremented exponent.
fn round_significant(digits: &[u8], exponent: i32, n: usize) -> (Vec<u8>, i32) {
    let mut kept: Vec<u8> = digits.iter().copied().take(n).collect();
    kept.resize(n, 0);
    if digits.get(n).is_some_and(|&d| d >= 5) {
        let mut i = n;
        loop {
            if i == 0 {
                kept.insert(0, 1);
                kept.pop();
                return (kept, exponent + 1);
            }
            i -= 1;
            if kept[i] == 9 {
                kept[i] = 0;
            } else {
                kept[i] += 1;
                break;
            }
        }
    }
    (kept, exponent)
}

/// Fixed-point text of d0.d1d2… × 10^exponent, without the leading zero of a
/// magnitude below one and without trailing fraction zeros.
fn fixed(digits: &[u8], exponent: i32) -> String {
    let char_of = |d: &u8| char::from(b'0' + d);
    let (int, frac): (String, String) = if exponent >= 0 {
        let n = exponent as usize + 1;
        let int = (0..n).map(|i| digits.get(i).map_or('0', char_of)).collect();
        (int, digits.iter().skip(n).map(char_of).collect())
    } else {
        let zeros = "0".repeat((-exponent - 1) as usize);
        (
            String::new(),
            zeros + &digits.iter().map(char_of).collect::<String>(),
        )
    };
    let frac = frac.trim_end_matches('0');
    match (int.is_empty(), frac.is_empty()) {
        (true, true) => "0".into(),
        (false, true) => int,
        _ => format!("{int}.{frac}"),
    }
}

/// VB `Str$` of a finite nonzero binary32, left-trimmed.
fn str_dollar(value: f32) -> String {
    let (digits, exponent) = exact(value);
    let (mut rounded, exponent) = round_significant(&digits, exponent, DIGITS);
    while rounded.last() == Some(&0) {
        rounded.pop();
    }
    let sign = if value < 0.0 { "-" } else { "" };
    // Decimal places the digits need in fixed-point notation.
    let places = rounded.len() as i32 - 1 - exponent;
    if exponent < DIGITS as i32 && places <= DIGITS as i32 {
        return format!("{sign}{}", fixed(&rounded, exponent));
    }
    let char_of = |d: &u8| char::from(b'0' + d);
    let mantissa: String = rounded.iter().skip(1).map(char_of).collect();
    let point = if mantissa.is_empty() { "" } else { "." };
    let exp_sign = if exponent < 0 { '-' } else { '+' };
    format!(
        "{sign}{}{point}{mantissa}E{exp_sign}{:02}",
        char_of(&rounded[0]),
        exponent.abs()
    )
}

/// The 8-character text Ras.exe writes for `value` (left-trimmed), or `None`
/// for a non-finite value. The binary32 maximum, a blank value, is written as
/// 8 blanks.
pub fn x_text(value: f32) -> Option<String> {
    if !value.is_finite() {
        return None;
    }
    if value == f32::MAX {
        return Some(" ".repeat(WIDTH));
    }
    if value == 0.0 {
        return Some("0".into());
    }
    let text = str_dollar(value);
    if text.len() <= WIDTH {
        return Some(text);
    }
    Some(if text.contains('E') {
        format!("{}{}", &text[..WIDTH - 4], &text[text.len() - 4..])
    } else {
        text[..WIDTH].to_owned()
    })
}

/// `value` after the `.x##` text round trip, or `None` for a non-finite
/// value or a blank field.
pub fn x_round_trip(value: f32) -> Option<f32> {
    x_text(value)?.trim().parse::<f32>().ok()
}

/// `value` after the text round trip; non-finite values and the blank value
/// (3.4e38) pass through unchanged.
pub(crate) fn x_value(value: f32) -> f32 {
    x_round_trip(value).unwrap_or(value)
}

#[cfg(test)]
#[allow(clippy::excessive_precision)]
mod tests {
    use super::*;

    #[test]
    fn eight_character_text_matches_the_run_files() {
        // Round 5, 2.1: the attribute 1.89 + 0.5 is written `2.39`.
        let start = 1.89f32 + 0.5;
        assert_eq!(start.to_bits(), 2.3899999f32.to_bits());
        assert_eq!(x_text(start).as_deref(), Some("2.39"));
        assert_eq!(x_round_trip(start), Some(2.39));
        // Round 5, 1.2: Overflow's crossing 4.8600006 is
        // `4.860001`, read back as 4.8600011.
        assert_eq!(4.8600006f32.to_bits(), 0x409b_8520);
        assert_eq!(x_text(4.8600006).as_deref(), Some("4.860001"));
        assert_eq!(x_round_trip(4.8600006).map(f32::to_bits), Some(0x409b_8521));
        // Bridge round 4, Q2.
        assert_eq!(x_text(1813.89929).as_deref(), Some("1813.899"));
        assert_eq!(
            x_round_trip(1813.89929).map(f32::to_bits),
            Some(0x44e2_bcc5)
        );
        assert_eq!(x_text(379.937592).as_deref(), Some("379.9376"));
        // Short decimals, integers and the pilot line.
        assert_eq!(x_text(18.5).as_deref(), Some("18.5"));
        assert_eq!(x_text(0.02).as_deref(), Some(".02"));
        assert_eq!(x_text(1.0).as_deref(), Some("1"));
        assert_eq!(x_text(0.0).as_deref(), Some("0"));
        assert_eq!(x_text(-938.8).as_deref(), Some("-938.8"));
        assert_eq!(x_text(-0.5).as_deref(), Some("-.5"));
        assert_eq!(x_text(140.889).as_deref(), Some("140.889"));
        assert_eq!(x_text(1_234_567.0).as_deref(), Some("1234567"));
        // Round 6, 6.1: the OLE E-notation switch and the E-notation cut.
        assert_eq!(x_text(12_345_678.0).as_deref(), Some("1.23E+07"));
        assert_eq!(x_round_trip(12_345_678.0), Some(12_300_000.0));
        assert_eq!(x_text(10_000_000.0).as_deref(), Some("1E+07"));
        assert_eq!(x_text(1_234_566.5).as_deref(), Some("1234567"));
        assert_eq!(x_text(-1234.568).as_deref(), Some("-1234.56"));
        assert_eq!(x_text(-0.001234567).as_deref(), Some("-1.2E-03"));
        assert_eq!(x_text(0.0001234).as_deref(), Some(".0001234"));
        assert_eq!(x_text(0.00123456).as_deref(), Some("1.23E-03"));
        assert_eq!(x_text(0.0123456).as_deref(), Some(".0123456"));
        assert_eq!(x_text(0.01234567).as_deref(), Some("1.23E-02"));
        assert_eq!(x_text(0.0000012).as_deref(), Some(".0000012"));
        assert_eq!(x_text(f32::MAX).as_deref(), Some("        "));
        assert_eq!(x_round_trip(f32::MAX), None);
        assert_eq!(x_value(f32::MAX), f32::MAX);
        // Canal's computed starts in the native `.x01`: truncation at 8
        // characters from 0.1 up, E notation below.
        assert_eq!(x_text(-0.3200001).as_deref(), Some("-.320000"));
        assert_eq!(x_text(-0.1900001).as_deref(), Some("-.190000"));
        assert_eq!(x_text(-0.9299999).as_deref(), Some("-.929999"));
        assert_eq!(x_text(-0.00999999).as_deref(), Some("-9.9E-03"));
        assert_eq!(x_text(-0.03999996).as_deref(), Some("-3.9E-02"));
        assert_eq!(x_text(0.06999999).as_deref(), Some("6.99E-02"));
        assert_eq!(x_round_trip(-0.00999999), Some(-0.0099));
        assert_eq!(x_round_trip(0.06999999), Some(0.0699));
        assert_eq!(x_round_trip(-0.9299999), Some(-0.929999));
    }
}
