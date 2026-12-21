//! Yarnell pier loss (bridge-methods specification Sections 14 and 18; the
//! structures report Section 13.3 gives the equation and its constants):
//! dH = 2K (K + 10w - 0.6) (a + 15a^4) V^2 / 2g, in binary32 with 2g = 64.348.
//! The specification does not state which section supplies V and w or the
//! operand grouping, so those readings are switches checked against native
//! steady output.

use anyhow::{Result, ensure};

use super::BridgeGeometry;
use crate::{PreparedSection, VALUE_COLUMNS};

const TWICE_GRAVITY: f32 = 64.348;

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct YarnellReading {
    /// Include alpha in the downstream velocity head used for w.
    pub alpha: bool,
    /// Include alpha in the velocity head that multiplies the loss.
    pub alpha_head: bool,
    /// Depth and area for w from gross (including ineffective) area.
    pub gross: bool,
    /// w uses the hydraulic depth A/T rather than stage minus invert.
    pub hydraulic_depth: bool,
    /// Pier ratio from the upstream face rather than the downstream face.
    pub upstream_face: bool,
    /// Pier ratio a = Ap / (Ap + An) rather than Ap / A_open.
    pub sum_denominator: bool,
    /// a^4 through the native power routine rather than repeated products.
    pub power: bool,
    /// Group 2K (K + 10w - 0.6) (a + 15a^4) hv left to right rather than
    /// 2K ((K + 10w - 0.6) ((a + 15a^4) hv)).
    pub left_to_right: bool,
}

impl YarnellReading {
    /// Bitwise on every low-flow steady point of Bald Eagle 58780 (6 of 6):
    /// w = (alpha V^2 / 2g) / (A / T) at section 1, the loss multiplies the
    /// plain V^2 / 2g, and a = Ap / A_open on the upstream face at the
    /// downstream stage, with the products grouped right to left.
    pub const NATIVE: Self = Self {
        alpha: true,
        alpha_head: false,
        gross: false,
        hydraulic_depth: true,
        upstream_face: true,
        sum_denominator: false,
        power: false,
        left_to_right: false,
    };

    /// Comma-separated switches applied to an all-false reading; `native`
    /// selects `NATIVE`.
    pub fn parse(text: &str) -> Result<Self> {
        if text == "native" {
            return Ok(Self::NATIVE);
        }
        let mut r = Self::default();
        for key in text.split(',').filter(|s| !s.is_empty()) {
            match key {
                "alpha" => r.alpha = true,
                "alphah" => r.alpha_head = true,
                "gross" => r.gross = true,
                "hdepth" => r.hydraulic_depth = true,
                "usface" => r.upstream_face = true,
                "sum" => r.sum_denominator = true,
                "power" => r.power = true,
                "ltr" => r.left_to_right = true,
                _ => anyhow::bail!("unknown Yarnell reading {key}"),
            }
        }
        Ok(r)
    }
}

fn area(row: &[f32; VALUE_COLUMNS]) -> f32 {
    row[1] + row[2] + row[3]
}

/// Yarnell result with the energies used by the end-of-bridge check.
#[derive(Clone, Copy, Debug)]
pub struct YarnellResult {
    pub stage: f32,
    pub loss: f32,
    /// Energy at section 4 evaluated at `stage`.
    pub upstream_energy: f32,
    /// Energy at section 1 at the downstream stage.
    pub downstream_energy: f32,
    /// True when the Yarnell stage did not exceed upstream critical depth.
    pub critical_invalid: bool,
    /// True when Yarnell's internal Class-A/B momentum check exceeds full-bridge momentum.
    pub momentum_check_exceeded: bool,
}

/// Upstream stage from a downstream stage at section 1.
pub fn yarnell_stage(
    bridge: &BridgeGeometry,
    flow: f32,
    downstream: f32,
    k: f32,
    reading: YarnellReading,
) -> Result<YarnellResult> {
    let sections = bridge.sections();
    let section = PreparedSection::new(&sections[0])?;
    let row = section.at_unpacked(downstream);
    let total = area(&row);
    ensure!(total > 0.0, "dry downstream section");
    let velocity = flow / total;
    let plain = (velocity * velocity) / TWICE_GRAVITY;
    let with_alpha = ((velocity * velocity) * row[20]) / TWICE_GRAVITY;
    let w_head = if reading.alpha { with_alpha } else { plain };
    let head = if reading.alpha_head {
        with_alpha
    } else {
        plain
    };
    let depth_area = if reading.gross {
        row[4] + row[5] + row[6]
    } else {
        total
    };
    let depth = if reading.hydraulic_depth {
        depth_area / row[16]
    } else {
        downstream - sections[0].invert()
    };
    let w = w_head / depth;

    let face = usize::from(reading.upstream_face);
    let with_piers = area(&PreparedSection::new(&sections[1 + face])?.at_unpacked(downstream));
    let open = area(&PreparedSection::new(&bridge.open_faces()[face])?.at_unpacked(downstream));
    let piers = open - with_piers;
    let a = if reading.sum_denominator {
        piers / (piers + with_piers)
    } else {
        piers / open
    };
    let a4 = if reading.power {
        crate::power::native_powf(a, 4.0)
    } else {
        ((a * a) * a) * a
    };
    let shape = (10.0 * w + k) - 0.6;
    let blockage = ((((15.0 * a) * a) * a) * a) + a;
    let loss = if reading.left_to_right {
        ((shape * (2.0 * k)) * blockage) * head
    } else {
        let blk = if reading.power {
            a + 15.0 * a4
        } else {
            blockage
        };
        ((shape * (2.0 * k)) * blk) * head
    };
    let stage = downstream + loss;
    let energy = |section: &crate::Section, stage: f32| -> Result<f32> {
        let row = PreparedSection::new(section)?.at_unpacked(stage);
        let v = flow / area(&row);
        Ok(stage + ((v * v) * row[20]) / TWICE_GRAVITY)
    };
    Ok(YarnellResult {
        stage,
        loss,
        upstream_energy: energy(&sections[3], stage)?,
        downstream_energy: downstream + with_alpha,
        critical_invalid: false,
        momentum_check_exceeded: false,
    })
}

/// HTAB Yarnell: V and w from exact
/// downstream-section geometry at the downstream stage; pier ratio
/// P / (A_face + P) with P from the upstream-face pier table and A_face from
/// the upstream face's property table; the stage raised to the upstream
/// section's critical stage; upstream energy on the table path.
pub fn yarnell_htab(
    bridge: &BridgeGeometry,
    energy: &mut super::EnergyBridge<'_>,
    flow: f32,
    downstream: f32,
    k: f32,
) -> Result<YarnellResult> {
    let sections = bridge.sections();
    let floor = energy.critical(3, flow).stage;
    let row = PreparedSection::new(&sections[0])?.at_unpacked(downstream);
    let total = area(&row);
    ensure!(total > 0.0, "dry downstream section");
    let velocity = flow / total;
    let plain = (velocity * velocity) / TWICE_GRAVITY;
    let with_alpha = ((velocity * velocity) * row[20]) / TWICE_GRAVITY;
    let w = with_alpha / (total / row[16]);
    let piers = energy
        .pier_area(1, downstream)
        .ok_or_else(|| anyhow::anyhow!("no pier tables"))?;
    let face = energy.path_area(2, downstream)?;
    let a = piers / (face + piers);
    let shape = (10.0 * w + k) - 0.6;
    let blockage = ((((15.0 * a) * a) * a) * a) + a;
    let loss = ((shape * (2.0 * k)) * blockage) * plain;
    let mut stage = downstream + loss;
    if stage < floor {
        stage = floor;
    }
    let critical_invalid = floor >= stage;
    let momentum_check_exceeded = super::momentum::yarnell_class_b(bridge, energy, flow, stage, k)?;
    Ok(YarnellResult {
        stage,
        loss,
        upstream_energy: energy.path_energy(3, stage, flow)?,
        downstream_energy: downstream + with_alpha,
        critical_invalid,
        momentum_check_exceeded,
    })
}
