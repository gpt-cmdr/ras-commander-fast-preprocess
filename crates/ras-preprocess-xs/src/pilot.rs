//! Pilot channels.
//!
//! A section with `Pilot Channel=` (HDF `PC Invert`, `PC Width`, `PC Mann`)
//! gets one extra HTAB row. Its elevation column is the ordinary grid with
//! one more step. Row 1 holds the values at the pilot top (`Top of Pilot
//! Channel` = bed minimum + 0.01) and, from row 2, row k holds the values at
//! the elevation of row k − 1, which looks like a native off-by-one.
//!
//! After each evaluation the preprocessor adds the slot below the bed, a
//! rectangle of the pilot width from the pilot invert up to the bed minimum,
//! in two independent parts ([`add_pilot`]). Alpha and Beta are those of the
//! ordinary evaluation, and row 1 stores 1.0 for both.

use anyhow::{Context, Result, ensure};

use crate::hydraulic::{PreparedSection, sum_f32};
use crate::{Pilot, Section, VALUE_COLUMNS};

const MANNING_US: f32 = 1.48592;
const TWO_THIRDS: f32 = 2.0 / 3.0;
/// Zone values at or above this are missing and count as zero.
const MISSING: f32 = 1.0e38;

/// How the value columns of a pilot section's rows are placed.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum PilotLag {
    /// As native HEC-RAS 7.0.2 stores them: from row 2 on, row k holds the
    /// values at the elevation of row k − 1.
    #[default]
    Native,
    /// Opt-in correction of the probable native defect: row k holds the
    /// values at its own elevation.
    Corrected,
}

/// The HTAB rows of a pilot section.
#[derive(Clone, Debug)]
pub struct PilotRows {
    /// Every row: elevation (column 0) and values.
    pub rows: Vec<[f32; VALUE_COLUMNS]>,
}

/// `Top of Pilot Channel`: binary32(bed minimum + binary32(0.01)).
pub(crate) fn pilot_top(section: &Section) -> f32 {
    section.invert() + 0.01
}

/// Add the pilot slot to an ordinary HTAB row evaluated at `water`
/// `bed` is the section's bed minimum.
///
/// The slot is the rectangle A_p = b × y, y = min(W, bed) − invert, with
/// K_p = powf(R_p, 2/3) × ((1.48592 / n_p) × A_p). From the ordinary zone
/// values (effective areas, conveyances, perimeters; missing values as 0):
///
/// - the area term applies while the total area A_t < 2 A_p: the channel
///   area takes (A_p + 0.5 A_t) − A_t;
/// - the conveyance and perimeter term applies while the total conveyance
///   K_t < 2 K_p, independently: the channel conveyance takes
///   (K_p + 0.5 K_t) − K_t and the channel perimeter
///   ((2y × f) + P_t) − P_t, with f = 1 − K_t / 2K_p clamped to [0, 1].
///
/// Gross areas, top widths, storage, n, Alpha and Beta are unchanged.
pub fn add_pilot(row: &mut [f32; VALUE_COLUMNS], water: f32, bed: f32, pilot: Pilot) {
    let y = water.min(bed) - pilot.invert;
    if y <= 0.0 {
        return;
    }
    let area = pilot.width * y;
    let radius = area / ((2.0 * y) + pilot.width);
    let conveyance = crate::power::powf(radius, TWO_THIRDS) * ((MANNING_US / pilot.mann) * area);
    let clean = |x: f32| if x < MISSING { x } else { 0.0 };
    let total = |first: usize| sum_f32((first..first + 3).map(|c| clean(row[c])));
    let (a_t, k_t, p_t) = (total(1), total(7), total(10));
    if a_t > 0.0 && a_t < 2.0 * area {
        let a_new = area + 0.5 * a_t;
        row[2] = clean(row[2]) + (a_new - a_t);
    }
    if k_t > 0.0 && k_t < 2.0 * conveyance {
        let f = (1.0 - k_t / (2.0 * conveyance)).clamp(0.0, 1.0);
        let k_new = conveyance + 0.5 * k_t;
        row[8] = clean(row[8]) + (k_new - k_t);
        let p_new = ((2.0 * y) * f) + p_t;
        row[11] = clean(row[11]) + (p_new - p_t);
    }
}

/// The elevations at which a pilot section's rows 1, 2, … are evaluated.
pub(crate) fn pilot_waters(section: &Section, lag: PilotLag) -> Result<Vec<f32>> {
    let elevations = pilot_elevations(section)?;
    Ok(match lag {
        PilotLag::Native => std::iter::once(pilot_top(section))
            .chain(elevations[1..elevations.len() - 1].iter().copied())
            .collect(),
        PilotLag::Corrected => elevations[1..].to_vec(),
    })
}

/// The elevation column of a pilot section: the ordinary grid plus one step.
pub(crate) fn pilot_elevations(section: &Section) -> Result<Vec<f32>> {
    let mut elevations = section.elevations()?;
    let last = *elevations.last().context("empty grid")?;
    elevations.push(last + section.grid.increment);
    Ok(elevations)
}

/// The HTAB rows of a pilot section.
pub fn pilot_rows(section: &Section, lag: PilotLag) -> Result<PilotRows> {
    let pilot = section.pilot.context("no pilot channel")?;
    ensure!(
        section.unsupported.is_empty(),
        "{}: {}",
        section.id,
        section.unsupported.join(", ")
    );
    ensure!(
        [pilot.invert, pilot.width, pilot.mann]
            .iter()
            .all(|v| v.is_finite())
            && pilot.width > 0.0
            && pilot.mann > 0.0,
        "{}: invalid pilot channel",
        section.id
    );
    let elevations = pilot_elevations(section)?;
    let waters = pilot_waters(section, lag)?;
    let bed = section.invert();
    let prepared = PreparedSection::new(section)?;
    let mut rows = Vec::with_capacity(elevations.len());
    let mut first = [0.0; VALUE_COLUMNS];
    first[0] = elevations[0];
    first[20] = 1.0;
    first[22] = 1.0;
    rows.push(first);
    for (index, (&z, &water)) in elevations[1..].iter().zip(&waters).enumerate() {
        let mut row = prepared.at(water);
        add_pilot(&mut row, water, bed, pilot);
        row[0] = z;
        if index == 0 {
            row[20] = 1.0;
            row[22] = 1.0;
        }
        rows.push(row);
    }
    if let Some(reason) = prepared.unresolved() {
        anyhow::bail!("{}: {reason} requires native preprocessing", section.id);
    }
    Ok(PilotRows { rows })
}
