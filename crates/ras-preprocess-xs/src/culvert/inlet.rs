use anyhow::{Context, Result, ensure};

use super::Barrel;
use crate::native_powf;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Form {
    CriticalHead,
    PowerLaw,
}

#[derive(Clone, Copy, Debug)]
pub struct Coefficients {
    pub form: Form,
    pub k: f32,
    pub m: f32,
    pub c: f32,
    pub y: f32,
    pub slope_factor: f32,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Correction {
    Chart1Scale2,
    Chart11Scale1,
    Chart11Scale3,
    Chart13Scale3,
    Chart58Scale1,
    Chart59Scale1,
    /// Full-barrel friction literal 29.1672573 is 2g / k^2 with
    /// g = 32.2, while velocity heads use the runtime 2g = 64.348
    /// The correction uses 2g / k^2 with the runtime constants.
    FullFlowGravity,
    /// The bracket update of branch B3 of the roadway bracket routine
    /// is called with the weir-discharge scratch in place of the
    /// energy lower bound, which is therefore never raised.
    /// The correction passes the lower bound.
    RoadwayBracketUpdate,
    /// The group solver's initial split weights groups by per-barrel
    /// capacity or area and ignores the barrel count. The
    /// correction multiplies each weight by the group's barrel count.
    GroupSplitBarrelCount,
}

impl Correction {
    pub fn id(self) -> &'static str {
        match self {
            Self::Chart1Scale2 => "culvert-chart-1-scale-2",
            Self::Chart11Scale1 => "culvert-chart-11-scale-1",
            Self::Chart11Scale3 => "culvert-chart-11-scale-3",
            Self::Chart13Scale3 => "culvert-chart-13-scale-3",
            Self::Chart58Scale1 => "culvert-chart-58-scale-1",
            Self::Chart59Scale1 => "culvert-chart-59-scale-1",
            Self::FullFlowGravity => "culvert-full-flow-gravity",
            Self::RoadwayBracketUpdate => "culvert-roadway-bracket-update",
            Self::GroupSplitBarrelCount => "culvert-group-split-barrel-count",
        }
    }
}

// HDS-5 Tables A.1 and A.2 and the native overrides measured on HEC-RAS 7.0.2.
type Row = (u16, u8, f32, f32, f32, f32);

const FORM_1: &[Row] = &[
    (1, 1, 0.0098, 2.0, 0.0398, 0.67),
    (1, 2, 0.0078, 2.0, 0.0292, 0.74),
    (1, 3, 0.0045, 2.0, 0.0317, 0.69),
    (2, 1, 0.0078, 2.0, 0.0379, 0.69),
    (2, 2, 0.0210, 1.33, 0.0463, 0.75),
    (2, 3, 0.0340, 1.50, 0.0553, 0.54),
    (3, 1, 0.0018, 2.50, 0.0300, 0.74),
    (3, 2, 0.0018, 2.50, 0.0243, 0.83),
    (8, 1, 0.026, 1.0, 0.0347, 0.81),
    (8, 2, 0.061, 0.75, 0.0400, 0.80),
    (8, 3, 0.061, 0.75, 0.0423, 0.82),
    (16, 1, 0.0083, 2.0, 0.0379, 0.69),
    (16, 2, 0.0145, 1.75, 0.0419, 0.64),
    (16, 3, 0.0340, 1.5, 0.0496, 0.57),
    (29, 1, 0.0100, 2.0, 0.0398, 0.67),
    (29, 2, 0.0018, 2.5, 0.0292, 0.74),
    (29, 3, 0.0045, 2.0, 0.0317, 0.69),
    (30, 1, 0.0100, 2.0, 0.0398, 0.67),
    (30, 2, 0.0018, 2.5, 0.0292, 0.74),
    (30, 3, 0.0095, 2.0, 0.0317, 0.69),
    (34, 1, 0.0083, 2.0, 0.0379, 0.69),
    (34, 2, 0.0300, 1.0, 0.0463, 0.75),
    (34, 3, 0.0340, 1.5, 0.0496, 0.57),
    (35, 1, 0.0300, 1.5, 0.0496, 0.57),
    (35, 2, 0.0088, 2.0, 0.0368, 0.68),
    (35, 3, 0.0030, 2.0, 0.0269, 0.77),
    (41, 1, 0.0083, 2.0, 0.0379, 0.69),
    (41, 2, 0.0300, 1.0, 0.0463, 0.75),
    (41, 3, 0.0340, 1.5, 0.0496, 0.57),
];

const FORM_2: &[Row] = &[
    (9, 1, 0.510, 0.667, 0.0309, 0.80),
    (9, 2, 0.486, 0.667, 0.0249, 0.83),
    (10, 1, 0.515, 0.667, 0.0375, 0.79),
    (10, 2, 0.495, 0.667, 0.0314, 0.82),
    (10, 3, 0.486, 0.667, 0.0252, 0.865),
    (11, 1, 0.545, 0.667, 0.04505, 0.68),
    (11, 2, 0.533, 0.667, 0.0425, 0.705),
    (11, 3, 0.522, 0.667, 0.0402, 0.73),
    (11, 4, 0.498, 0.667, 0.0327, 0.75),
    (12, 1, 0.497, 0.667, 0.0339, 0.803),
    (12, 2, 0.493, 0.667, 0.0361, 0.806),
    (12, 3, 0.495, 0.667, 0.0386, 0.71),
    (13, 1, 0.497, 0.667, 0.0302, 0.835),
    (13, 2, 0.495, 0.667, 0.0252, 0.881),
    (13, 3, 0.493, 0.667, 0.0227, 0.897),
    (55, 1, 0.534, 0.555, 0.0196, 0.90),
    (55, 2, 0.519, 0.64, 0.0210, 0.90),
    (56, 1, 0.536, 0.622, 0.0368, 0.83),
    (56, 2, 0.5035, 0.719, 0.0478, 0.80),
    (56, 3, 0.547, 0.80, 0.0598, 0.75),
    (57, 1, 0.475, 0.667, 0.0179, 0.97),
    (58, 1, 0.56, 0.667, 0.0466, 0.85),
    (58, 2, 0.56, 0.667, 0.0378, 0.87),
    (59, 1, 0.50, 0.667, 0.0466, 0.65),
    (59, 2, 0.50, 0.667, 0.0378, 0.71),
];

/// HDS-5 physical chart and scale numbers. A correction is reported only
/// when its coefficient row is selected.
pub fn coefficients(
    chart: u16,
    scale: u8,
    requested: &[Correction],
) -> Result<(Coefficients, Option<Correction>)> {
    let canonical = match chart {
        16..=19 => 16,
        36 => 35,
        41..=43 => 41,
        _ => chart,
    };
    let row = |table: &'static [Row]| {
        table
            .iter()
            .find(|row| (row.0, row.1) == (canonical, scale))
    };
    let (form, entry) = if let Some(entry) = row(FORM_1) {
        (Form::CriticalHead, entry)
    } else {
        (
            Form::PowerLaw,
            row(FORM_2)
                .with_context(|| format!("unsupported inlet chart {chart}, scale {scale}"))?,
        )
    };
    let &(_, _, mut k, m, mut c, mut y) = entry;
    let slope_factor = match (form, canonical, scale) {
        (Form::PowerLaw, _, _) => 0.0,
        (_, 2 | 34 | 41, 2) => 0.7,
        // Chart 36 scale 3 uses a +0.7 slope factor, while chart 35 scale 3 uses -0.5.
        _ if chart == 36 && scale == 3 => 0.7,
        _ => -0.5,
    };
    let correction = match (chart, scale) {
        (1, 2) => Some(Correction::Chart1Scale2),
        (11, 1) => Some(Correction::Chart11Scale1),
        (11, 3) => Some(Correction::Chart11Scale3),
        (13, 3) => Some(Correction::Chart13Scale3),
        (58, 1) => Some(Correction::Chart58Scale1),
        (59, 1) => Some(Correction::Chart59Scale1),
        _ => None,
    }
    .filter(|value| requested.contains(value));
    match correction {
        Some(Correction::Chart1Scale2) => k = 0.0018,
        Some(Correction::Chart11Scale1) => y = 0.73,
        Some(Correction::Chart11Scale3) => y = 0.68,
        Some(Correction::Chart13Scale3) => y = 0.887,
        Some(Correction::Chart58Scale1 | Correction::Chart59Scale1) => c = 0.0446,
        Some(
            Correction::FullFlowGravity
            | Correction::RoadwayBracketUpdate
            | Correction::GroupSplitBarrelCount,
        )
        | None => {}
    }
    Ok((
        Coefficients {
            form,
            k,
            m,
            c,
            y,
            slope_factor,
        },
        correction,
    ))
}

#[derive(Clone, Copy, Debug)]
pub struct InletHead {
    pub critical_depth: f32,
    pub equation_head: f32,
    pub entrance_head: f32,
    pub head: f32,
}

/// Inlet-control head above the upstream invert for one barrel, in US customary units.
pub fn inlet_head(
    barrel: &Barrel,
    flow: f32,
    slope: f32,
    entrance_loss: f32,
    coefficients: Coefficients,
) -> Result<InletHead> {
    ensure!(flow.is_finite() && flow >= 0.0, "invalid barrel discharge");
    ensure!(
        slope.is_finite() && entrance_loss.is_finite() && entrance_loss >= 0.0,
        "invalid inlet slope or entrance loss"
    );
    if flow == 0.0 {
        return Ok(InletHead {
            critical_depth: 0.0,
            equation_head: 0.0,
            entrance_head: 0.0,
            head: 0.0,
        });
    }
    let rise = barrel.rise();
    // the native routine: full-depth properties, Qn = q / (sqrt(D) * A_full).
    let x = flow / (rise.sqrt() * barrel.at(rise).area);
    let critical_depth = barrel.critical_depth(flow)?;
    let velocity = flow / barrel.at(critical_depth).area;
    let velocity_head = (velocity * velocity) / super::shape::TWO_G;
    let critical_head = critical_depth + velocity_head;
    let slope_term = coefficients.slope_factor * slope;
    let unsubmerged = || {
        let power = native_powf(x, coefficients.m) * coefficients.k;
        match coefficients.form {
            // (((-0.5 S) + Qn^M K) D + y_c) + h_v,c.
            Form::CriticalHead => ((slope_term + power) * rise + critical_depth) + velocity_head,
            Form::PowerLaw => power * rise,
        }
    };
    // (c Qn) Qn + Y is formed first, then the slope term.
    let submerged = || (slope_term + ((coefficients.c * x) * x + coefficients.y)) * rise;
    let equation_head = if x <= 3.5 {
        unsubmerged()
    } else if x < 4.0 {
        interpolate(3.5, unsubmerged(), 4.0, submerged(), x)
    } else {
        submerged()
    };
    let entrance_head = critical_head + entrance_loss * velocity_head;
    Ok(InletHead {
        critical_depth,
        equation_head,
        entrance_head,
        head: equation_head,
    })
}

/// The native two-point interpolator:
/// (x - x0) * ((y1 - y0) / (x1 - x0)) + y0.
pub(super) fn interpolate(x0: f32, y0: f32, x1: f32, y1: f32, x: f32) -> f32 {
    if x1 == x0 {
        return (y0 + y1) / 2.0;
    }
    ((y1 - y0) * (x1 - x)) / (x0 - x1) + y1
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn each_correction_changes_just_its_own_row() {
        use Correction::*;
        let rows = [
            (
                1,
                2,
                Chart1Scale2,
                [0.0078, 0.0292, 0.74],
                [0.0018, 0.0292, 0.74],
            ),
            (
                11,
                1,
                Chart11Scale1,
                [0.545, 0.04505, 0.68],
                [0.545, 0.04505, 0.73],
            ),
            (
                11,
                3,
                Chart11Scale3,
                [0.522, 0.0402, 0.73],
                [0.522, 0.0402, 0.68],
            ),
            (
                13,
                3,
                Chart13Scale3,
                [0.493, 0.0227, 0.897],
                [0.493, 0.0227, 0.887],
            ),
            (
                58,
                1,
                Chart58Scale1,
                [0.56, 0.0466, 0.85],
                [0.56, 0.0446, 0.85],
            ),
            (
                59,
                1,
                Chart59Scale1,
                [0.50, 0.0466, 0.65],
                [0.50, 0.0446, 0.65],
            ),
        ];
        for (chart, scale, correction, expected_default, expected_corrected) in rows {
            let (value, applied) = coefficients(chart, scale, &[]).unwrap();
            assert_eq!(
                ([value.k, value.c, value.y], applied),
                (expected_default, None)
            );
            let (value, applied) = coefficients(chart, scale, &[correction]).unwrap();
            assert_eq!(
                ([value.k, value.c, value.y], applied),
                (expected_corrected, Some(correction))
            );
            let others: Vec<_> = rows
                .iter()
                .map(|r| r.2)
                .filter(|&c| c != correction)
                .collect();
            let (value, applied) = coefficients(chart, scale, &others).unwrap();
            assert_eq!(
                ([value.k, value.c, value.y], applied),
                (expected_default, None)
            );
        }
    }

    #[test]
    fn inlet_table_matches_native_chart_16_36_and_41_rows() {
        let (c41, _) = coefficients(41, 2, &[]).unwrap();
        assert_eq!(c41.c, 0.0463);

        let (c36, _) = coefficients(36, 3, &[]).unwrap();
        assert_eq!(c36.slope_factor, 0.7);
        let (c35, _) = coefficients(35, 3, &[]).unwrap();
        assert_eq!(c35.slope_factor, -0.5);

        let (c16_1, _) = coefficients(16, 1, &[]).unwrap();
        let (c16_2, _) = coefficients(16, 2, &[]).unwrap();
        let (c16_3, _) = coefficients(16, 3, &[]).unwrap();
        assert_eq!(c16_1.c, 0.0379);
        assert_eq!(c16_2.c, 0.0419);
        assert_eq!(c16_3.c, 0.0496);
        assert!(coefficients(16, 5, &[]).is_err());
    }

    #[test]
    fn inlet_head_returns_unsubmerged_at_exact_transition_lower_bound() {
        crate::set_power_body(crate::PowerBody::L9);
        let barrel = Barrel::new(super::super::Shape::Box, 3.0625, 1.0).unwrap();
        let flow = 2401.0_f32 / 128.0_f32;
        let (coeffs, _) = coefficients(8, 1, &[]).unwrap();
        let rise = barrel.rise();
        let x = flow / (rise.sqrt() * barrel.at(rise).area);
        assert_eq!(x, 3.5_f32);

        let yc = barrel.critical_depth(flow).unwrap();
        let v = flow / barrel.at(yc).area;
        let hv = (v * v) / super::super::shape::TWO_G;
        let mut saw_interp_ulp_diff = false;
        for step in 0..16 {
            let slope = 2.35_f32 + (step as f32) * 0.005_f32;
            let result = inlet_head(&barrel, flow, slope, 0.5, coeffs).unwrap();
            let slope_term = coeffs.slope_factor * slope;
            let unsub = ((slope_term + native_powf(x, coeffs.m) * coeffs.k) * rise + yc) + hv;
            let sub = (slope_term + ((coeffs.c * x) * x + coeffs.y)) * rise;
            let interp = interpolate(3.5, unsub, 4.0, sub, x);
            if unsub.to_bits() != interp.to_bits() {
                saw_interp_ulp_diff = true;
            }
            assert_eq!(result.equation_head.to_bits(), unsub.to_bits());
        }
        assert!(saw_interp_ulp_diff);
    }
}
