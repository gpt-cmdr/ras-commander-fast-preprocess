use anyhow::{Result, ensure};

use crate::hydraulic::{PreparedSection, WET_ELEVATION_TOLERANCE, sum_f32};
use crate::{Geometry, Section};

/// Native missing-value threshold for evaluated areas.
const MISSING: f32 = 1.0e38;
/// The width native reports for a section that is dry at the water surface.
const DRY_WIDTH: f32 = 3.4e38;

/// A reach-cell grid starts at the lowest processed bed at either endpoint,
/// including overbanks isolated by levees. An inline auxiliary endpoint
/// uses its prescribed invert, and a pilot channel can lower the starting
/// elevation further.
fn endpoint_bottom(section: &Section) -> f32 {
    let bed = if section.inline_auxiliary {
        section.invert()
    } else {
        section
            .elevation_profile()
            .iter()
            .map(|point| point[1])
            .fold(f32::INFINITY, f32::min)
    };
    section.pilot.map_or(bed, |pilot| pilot.invert.min(bed))
}

/// The HTAB row a reach cell reads at `water`. When the ordinary evaluation
/// of a pilot section stores no effective area (dry, or a sliver whose
/// negligible conveyance is dropped), the preprocessor returns the bare pilot
/// rectangle b × y, y = min(W, bed) − invert, as the channel's gross area
///
/// Otherwise the cell reads the
/// ordinary gross areas, which the slot does not change (cell 69 at
/// 16.095669, 0.0057 ft above 605168.*'s bed), so the volume can fall from
/// one row to the next; native stores a negative surface area there.
fn endpoint_row(
    section: &Section,
    prepared: &PreparedSection<'_>,
    bottom: f32,
    water: f32,
) -> [f32; 23] {
    let depth = water - bottom;
    if section.pilot.is_none() && 0.0 < depth && depth < WET_ELEVATION_TOLERANCE {
        // A single shallow wet vertex contributes no reach-cell storage.
        // A shallow flat bottom still contributes its wetted area.
        let profile = section.elevation_profile();
        let mut wet = profile.iter().enumerate().filter(|(_, p)| p[1] < water);
        if let Some((index, _)) = wet.next()
            && index > 0
            && index + 1 < profile.len()
            && wet.next().is_none()
        {
            return [0.0; 23];
        }
    }
    let row = prepared.at(water);
    match section.pilot {
        Some(pilot) if sum_f32(row[1..4].iter().copied()) == 0.0 => {
            let mut bare = [0.0; 23];
            let y = water.min(section.invert()) - pilot.invert;
            if y > 0.0 {
                bare[5] = pilot.width * y;
            }
            bare
        }
        _ => row,
    }
}

/// Upper limit of one reach-cell endpoint.
///
/// The tabulated top is the HTAB start plus the evaluated-row count times the
/// increment. It is capped by the processed section maximum: the highest bed
/// point, any present levee crest and any nonpermanent ineffective crest.
/// Permanent ineffective crests do not raise the processed maximum.
/// A pilot section's HTAB has one row more than its grid, and the count
/// includes it (Canal 605200 to 605150).
fn endpoint_limit(section: &Section) -> Result<f32> {
    let rows = crate::cross_section_grid(section)?.len();
    let start = section.grid_start();
    let evaluated = (rows - 1) as f32;
    let tabulated = start + evaluated * section.grid.increment;
    let processed = section
        .points
        .iter()
        .map(|p| p[1])
        .chain(
            section
                .levees
                .iter()
                .flatten()
                .map(|levee| levee.elevation)
                .filter(|z| z.is_finite()),
        )
        .chain(
            section
                .ineffective
                .iter()
                .filter(|block| !block.permanent)
                .map(|block| block.elevation),
        )
        .chain(
            section
                .obstructions
                .iter()
                .map(|block| block.elevation)
                .filter(|z| z.is_finite()),
        )
        // A lidded section's pieces include the lid's chords; the high chord
        // lies above the slot table on Orleans, so the cap does not bind.
        .chain(
            section
                .lid
                .iter()
                .flat_map(|lid| lid.low.iter().chain(&lid.high))
                .map(|p| p[1]),
        )
        .fold(f32::NEG_INFINITY, f32::max);
    Ok(tabulated.min(processed))
}

/// Native reach-cell row count for a span and increment.
///
/// The quotient rounds to binary32 and truncates. One row is added when the
/// rounded product falls short of the span.
pub(crate) fn cell_row_count(span: f32, increment: f32) -> Result<usize> {
    let quotient = (span / increment).trunc();
    ensure!(
        quotient.is_finite() && (0.0..i32::MAX as f32).contains(&quotient),
        "invalid reach-cell row count"
    );
    let mut count = quotient as usize;
    if (quotient * increment) < span {
        count += 1;
    }
    Ok(count)
}

/// Compute reach-cell rows for adjacent sections in one reach.
///
/// Gross areas are averaged at the two ends and multiplied by the separate
/// left overbank, channel and right overbank reach lengths of the upstream
/// section. Each nonterminal surface area is the forward volume increment
/// divided by the increment. The terminal row uses the weighted endpoint
/// widths.
pub fn reach_cell_rows(upstream: &Section, downstream: &Section) -> Result<Vec<[f32; 3]>> {
    cell_rows(upstream, downstream, upstream.lengths)
}

/// One reach cell: its two endpoint sections and the reach lengths (left
/// overbank, channel, right overbank) that weight it.
#[derive(Clone, Copy, Debug)]
pub struct CellPair<'a> {
    pub upstream: &'a Section,
    pub downstream: &'a Section,
    pub lengths: [f32; 3],
}

/// The reach cells of a geometry in `Cell Info` order.
///
/// Adjacent sections of one reach form a cell with the upstream section's
/// lengths. An inline structure between U and D replaces (U, D) in place with
/// (U, inline) and (inline, D), both weighted by half of U's lengths, blank
/// lengths read as 0.
pub fn reach_cell_pairs(geometry: &Geometry) -> Vec<CellPair<'_>> {
    let sections = &geometry.sections;
    let mut pairs = Vec::with_capacity(sections.len() + geometry.inline.len());
    for i in 1..sections.len() {
        let (u, d) = (&sections[i - 1], &sections[i]);
        if u.reach != d.reach {
            continue;
        }
        if let Some(inline) = geometry.inline.iter().find(|s| s.upstream == i - 1) {
            let half = inline.section.lengths;
            pairs.push(CellPair {
                upstream: u,
                downstream: &inline.section,
                lengths: half,
            });
            pairs.push(CellPair {
                upstream: &inline.section,
                downstream: d,
                lengths: half,
            });
        } else {
            pairs.push(CellPair {
                upstream: u,
                downstream: d,
                lengths: u.lengths,
            });
        }
    }
    pairs
}

/// The rows of one reach cell.
pub fn cell_pair_rows(pair: &CellPair<'_>) -> Result<Vec<[f32; 3]>> {
    cell_rows(pair.upstream, pair.downstream, pair.lengths)
}

fn cell_rows(upstream: &Section, downstream: &Section, lengths: [f32; 3]) -> Result<Vec<[f32; 3]>> {
    ensure!(
        upstream.unsupported.is_empty() && downstream.unsupported.is_empty(),
        "cell has an unsupported endpoint cross section"
    );
    ensure!(
        upstream.reach == downstream.reach,
        "cell endpoints must be in one reach"
    );
    ensure!(
        lengths.iter().all(|x| x.is_finite() && *x >= 0.0),
        "cell reach lengths must be finite and nonnegative"
    );
    let up = PreparedSection::new(upstream)?;
    let down = PreparedSection::new(downstream)?;
    let increment = upstream.grid.increment.min(downstream.grid.increment);
    ensure!(
        increment.is_finite() && increment > 0.0,
        "invalid cell elevation increment"
    );
    let upstream_bottom = endpoint_bottom(upstream);
    let downstream_bottom = endpoint_bottom(downstream);
    let bottom = upstream_bottom.min(downstream_bottom);
    let top = endpoint_limit(upstream)?.max(endpoint_limit(downstream)?);
    let span = (top - bottom).max(3.0 * increment);
    let count = cell_row_count(span, increment)?;
    ensure!(count > 0, "reach cell has no rows");

    // Each zone adds ((upstream + downstream) * 0.5) * length, in LOB,
    // channel and ROB order. Areas at the missing-value threshold count as zero.
    let weighted = |a: [f32; 23], b: [f32; 23], first: usize| {
        sum_f32((0..3).map(|zone| {
            let clean = |x: f32| if x > MISSING { 0.0 } else { x };
            ((clean(a[first + zone]) + clean(b[first + zone])) * 0.5) * lengths[zone]
        }))
    };
    let volume = |w: f32| {
        weighted(
            endpoint_row(upstream, &up, upstream_bottom, w),
            endpoint_row(downstream, &down, downstream_bottom, w),
            4,
        )
    };
    // The terminal surface area uses the endpoint gross widths without that
    // sanitising: an endpoint dry at the last row (water below its row 0)
    // contributes the missing-value marker, which can overflow to +inf.
    let terminal = |w: f32| {
        let widths = |section: &Section, prepared: &PreparedSection<'_>| {
            if w < section.invert() {
                [DRY_WIDTH; 3]
            } else {
                let row = prepared.at(w);
                [row[17], row[18], row[19]]
            }
        };
        let (a, b) = (widths(upstream, &up), widths(downstream, &down));
        sum_f32((0..3).map(|zone| ((a[zone] + b[zone]) * 0.5) * lengths[zone]))
    };

    let mut rows = Vec::with_capacity(count);
    let mut elevation = bottom;
    let mut v = 0.0;
    for row in 0..count {
        if row + 1 == count {
            let area = terminal(elevation);
            rows.push([elevation, v, area]);
            break;
        }
        let next = elevation + increment;
        ensure!(
            next > elevation,
            "cell increment does not advance at {elevation}"
        );
        let next_volume = volume(next);
        rows.push([elevation, v, (next_volume - v) / increment]);
        elevation = next;
        v = next_volume;
    }
    for prepared in [&up, &down] {
        if let Some(reason) = prepared.unresolved() {
            anyhow::bail!("reach cell: {reason} requires native preprocessing");
        }
    }
    Ok(rows)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{ElevationGrid, ObstructionBlock};

    #[test]
    fn isolated_wet_vertex_and_flat_bed_have_different_storage_at_shallow_depth() {
        let mut section = Section {
            id: "shallow endpoint".into(),
            reach: ["River".into(), "Reach".into()],
            rs: "1".into(),
            points: vec![[0.0, 1.0], [20.0, 0.0], [40.0, 1.0]],
            manning: vec![[0.0, 0.04]],
            banks: [0.0, 40.0],
            flow_slices: [1, 1, 1],
            levees: [None, None],
            grid: ElevationGrid {
                start: 0.0,
                increment: 1.0,
                count: 2,
            },
            lengths: [10.0; 3],
            ineffective: Vec::new(),
            obstructions: Vec::new(),
            unsupported: Vec::new(),
            manning_irregular: None,
            pilot: None,
            inline_auxiliary: false,
            lid: None,
            walls_above_both_ends: false,
        };
        let shallow = WET_ELEVATION_TOLERANCE.next_down();
        let pointed = PreparedSection::new(&section).unwrap();
        assert!(pointed.at(shallow)[5] > 0.0);
        assert_eq!(endpoint_row(&section, &pointed, 0.0, shallow)[5], 0.0);
        assert!(endpoint_row(&section, &pointed, 0.0, WET_ELEVATION_TOLERANCE)[5] > 0.0);

        section.points.insert(2, [21.0, 0.0]);
        let flat = PreparedSection::new(&section).unwrap();
        assert!(endpoint_row(&section, &flat, 0.0, shallow)[5] > 0.0);
    }

    #[test]
    fn obstruction_elevation_raises_cell_endpoint_limit() {
        let mut s = Section {
            id: "obstr".into(),
            reach: ["River".into(), "Reach".into()],
            points: vec![
                [0.0, 500.0],
                [100.0, 480.0],
                [200.0, 440.0],
                [300.0, 480.0],
                [400.0, 500.0],
            ],
            manning: vec![[0.0, 0.04]],
            banks: [100.0, 300.0],
            flow_slices: [1, 1, 1],
            levees: [None, None],
            grid: ElevationGrid {
                start: 440.5,
                increment: 1.0,
                count: 61,
            },
            lengths: [100.0; 3],
            ineffective: Vec::new(),
            obstructions: Vec::new(),
            unsupported: Vec::new(),
            manning_irregular: None,
            pilot: None,
            rs: "1".into(),
            inline_auxiliary: false,
            lid: None,
            walls_above_both_ends: false,
        };
        assert_eq!(endpoint_limit(&s).unwrap(), 500.0);
        s.obstructions.push(ObstructionBlock {
            left: 0.0,
            right: 100.0,
            elevation: 999.0,
        });
        // Tabulated top (440.5 + 62 * 1.0 = 502.5) is no longer capped at 500.0.
        assert_eq!(endpoint_limit(&s).unwrap(), 502.5);
    }
}
