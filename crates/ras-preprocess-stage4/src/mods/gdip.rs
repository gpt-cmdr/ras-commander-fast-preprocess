//! Software emulation of the GDI+ `Matrix` arithmetic that RAS Mapper's ellipse code calls
//! through `System.Drawing.Drawing2D.Matrix`.
//!
//! GDI+ evaluates `RotateAt`, `Rotate` and the native routine in binary32 with every multiply and
//! add rounded toward negative infinity (RD), and floors its sine and cosine to binary32 too.
//! The rounding is emulated here exactly, in software: no floating-point environment (FPU or
//! MXCSR rounding mode) is changed.
//!
//! - A product of two binary32 values is exact in binary64, so RD of it is a floor of the exact
//!   double ([`rd`]).
//! - A sum of two binary32 values may need more than 53 bits, so its rounding direction comes
//!   from an error-free transformation (TwoSum, [`rd_add`]).

/// `float32(pi / 180)`, bits `0x3C8EFA35`.
pub const DEG_TO_RAD_F32: f32 = f32::from_bits(0x3C8E_FA35);

/// Below this `|sin|` (about 0.034 degrees from a multiple of 180), the native routine ignores the
/// off-diagonal elements and treats the diagonal as exactly ±1.
pub const NEAR_AXIS_SNAP: f32 = 6e-4;

/// The largest binary32 strictly below `f` (finite `f`).
fn step_down(f: f32) -> f32 {
    if f.is_nan() || f == f32::NEG_INFINITY {
        return f;
    }
    if f == 0.0 {
        return -f32::from_bits(1);
    }
    let b = f.to_bits();
    f32::from_bits(if f > 0.0 { b - 1 } else { b + 1 })
}

/// RD of a binary64 value to binary32: the largest binary32 `<= x`.
pub fn rd(x: f64) -> f32 {
    let f = x as f32;
    if (f as f64) > x { step_down(f) } else { f }
}

/// RD of the exact binary32 product `a × b`.
pub fn rd_mul(a: f32, b: f32) -> f32 {
    rd(a as f64 * b as f64)
}

/// RD of the exact binary32 sum `a + b`.
pub fn rd_add(a: f32, b: f32) -> f32 {
    let (a, b) = (a as f64, b as f64);
    let s = a + b;
    // TwoSum: s + err == a + b exactly.
    let bb = s - a;
    let err = (a - (s - bb)) + (b - bb);
    if s == 0.0 && err == 0.0 {
        // An exact zero sum is -0 under round-toward-negative, unless both operands are +0.
        let both_pos_zero = a.to_bits() == 0 && b.to_bits() == 0;
        return if both_pos_zero { 0.0 } else { -0.0 };
    }
    let f = s as f32;
    let fd = f as f64;
    if fd > s || (fd == s && err < 0.0) {
        step_down(f)
    } else {
        f
    }
}

/// `(C, S)` of a GDI+ rotation by `angle` degrees: `RD(cos(r))`, `RD(sin(r))` with
/// `r = RD(angle × float32(pi/180))`.
pub fn rotation(angle: f32) -> (f32, f32) {
    let r = rd_mul(angle, DEG_TO_RAD_F32) as f64;
    (rd(r.cos()), rd(r.sin()))
}

/// A GDI+ `Matrix` `[m11 m12; m21 m22; dx dy]` (row-vector convention).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GdiMatrix {
    pub m: [f32; 6],
}

impl GdiMatrix {
    /// `new Matrix(); Rotate(angle, MatrixOrder.Append)`: a rotation only (dx = dy = 0).
    pub fn rotate(angle: f32) -> Self {
        let (c, s) = rotation(angle);
        Self {
            m: [c, s, -s, c, 0.0, 0.0],
        }
    }

    /// `new Matrix(); RotateAt(angle, PointF(cx, cy))` (default order Prepend): translate(+c),
    /// rotate(angle), translate(-c), each prepended. The translation is
    /// `dx = RD(RD(RD(-cx·m11) + RD(-cy·m21)) + cx)`, `dy = RD(RD(RD(-cx·m12) + RD(-cy·m22)) + cy)`.
    pub fn rotate_at(angle: f32, cx: f32, cy: f32) -> Self {
        let (c, s) = rotation(angle);
        let (m11, m12, m21, m22) = (c, s, -s, c);
        let dx = rd_add(rd_add(rd_mul(-cx, m11), rd_mul(-cy, m21)), cx);
        let dy = rd_add(rd_add(rd_mul(-cx, m12), rd_mul(-cy, m22)), cy);
        Self {
            m: [m11, m12, m21, m22, dx, dy],
        }
    }

    /// the native routine on one point.
    pub fn apply(&self, x: f32, y: f32) -> (f32, f32) {
        let [m11, m12, m21, m22, dx, dy] = self.m;
        if m12.abs() < NEAR_AXIS_SNAP && m21.abs() < NEAR_AXIS_SNAP {
            // Near-axis snap: the diagonal is exactly ±1 with the sign of m11; dx, dy as built.
            let sx = if m11 < 0.0 { -x } else { x };
            let sy = if m11 < 0.0 { -y } else { y };
            return (rd_add(sx, dx), rd_add(sy, dy));
        }
        (
            rd_add(rd_add(rd_mul(x, m11), rd_mul(y, m21)), dx),
            rd_add(rd_add(rd_mul(x, m12), rd_mul(y, m22)), dy),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rd_rounds_down() {
        assert_eq!(rd(1.0), 1.0);
        let third = 1.0f64 / 3.0;
        assert!((rd(third) as f64) <= third);
        assert_eq!(rd(third), step_down(third as f32).max(rd(third)));
        assert!((rd(-third) as f64) <= -third);
        // 1 + 2^-30 is not a binary32; RD gives 1, round-to-nearest gives 1 too, but 1 - 2^-30
        // must go below 1.
        assert_eq!(rd_add(1.0, -(2f32.powi(-30))), step_down(1.0));
        assert_eq!(rd_add(1.0, 2f32.powi(-30)), 1.0);
        assert_eq!(rd_add(2.0, -2.0).to_bits(), (-0.0f32).to_bits());
    }

    /// sin 90 = 0.99999994, cos 90 = +7.5e-8, sin(-30) = -0.50000006, sin 30 = 0.49999994.
    #[test]
    fn floored_trig() {
        let (c90, s90) = rotation(90.0);
        assert_eq!(s90, 0.99999994);
        assert!(c90 > 0.0 && (c90 - 7.5e-8).abs() < 1e-9, "{c90}");
        assert_eq!(rotation(30.0).1, 0.49999994);
        assert_eq!(rotation(-30.0).1, -0.50000006);
        assert_eq!(rotation(30.0).0, 0.8660254);
        assert_eq!(rotation(0.0), (1.0, 0.0));
    }

    /// Example A: the RotateAt matrix and the rotated extended endpoints.
    #[test]
    fn example_a_matrix_and_points() {
        let m = GdiMatrix::rotate_at(30.0, 1000.5, 2000.25);
        assert_eq!(m.m[0], 0.8660254);
        assert_eq!(m.m[3], 0.8660254);
        assert_eq!(m.m[1], 0.49999994);
        assert_eq!(m.m[2], -0.49999994);
        assert_eq!(m.m[4], 1134.16638);
        assert_eq!(m.m[5], -232.267334);
        let a = m.apply(920.85054348350263f64 as f32, 1960.4252717417514f64 as f32);
        let b = m.apply(1089.1494565164974f64 as f32, 2044.5747282582486f64 as f32);
        assert_eq!(a, (951.4337, 1925.93579));
        assert_eq!(b, (1055.11011, 2082.96069));
    }

    /// Example B: RD gives m12 0.49999994 and dx 603672.1875 (round-to-nearest:
    /// 0.5 and 603672.375).
    #[test]
    fn example_b_matrix() {
        let m = GdiMatrix::rotate_at(30.0, 1234567.5, 876543.25);
        assert_eq!(m.m[1], 0.49999994);
        assert_eq!(m.m[4], 603672.1875);
        assert_eq!(m.m[5], -499849.25);
    }

    #[test]
    fn near_axis_snap() {
        // Angle 0: identity, exact.
        let m = GdiMatrix::rotate_at(0.0, 1234567.5, 876543.25);
        assert_eq!(m.apply(1234500.125, 876600.5), (1234500.125, 876600.5));
        // 0.033 degrees snaps, 0.035 does not.
        let s = GdiMatrix::rotate(0.033);
        assert_eq!(s.apply(1000.0, 10.0), (1000.0, 10.0));
        let n = GdiMatrix::rotate(0.035);
        assert_ne!(n.apply(1000.0, 10.0), (1000.0, 10.0));
        // 180: diagonal -1.
        let h = GdiMatrix::rotate(180.0);
        assert_eq!(h.apply(3.5, -2.25), (-3.5, 2.25));
    }
}
