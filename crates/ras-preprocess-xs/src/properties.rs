use crate::Section;
use crate::hydraulic::{PreparedSection, bed_at, crest, stamp_obstructions};
use crate::pilot::pilot_top;

/// The native missing value.
const MISSING_VALUE: f32 = 3.4e38;

fn slot(section: &Section) -> Option<[f32; 2]> {
    section.lid.as_ref()?;
    crate::lid::lid_table(section).ok()?.slot
}

/// Section-level properties computed directly from the authored HDF inputs.
pub fn float_properties(sections: &[Section]) -> [(&'static str, Vec<f32>); 8] {
    // A blank (NaN) reach length is a blank `.x##` field, which the
    // preprocessor reads as 0.
    // This also covers the absent lengths of a reach's last section.
    let (channel_lengths, overbank_lengths) = sections
        .iter()
        .map(|section| {
            let [left, channel, right] = section.lengths.map(|l| if l.is_nan() { 0.0 } else { l });
            (channel, (left + right) * 0.5)
        })
        .unzip();
    [
        // A pilot section stores its pilot invert.
        (
            "ZMN",
            sections
                .iter()
                .map(|s| s.pilot.map_or(s.effective_minimum() + 0.01, |p| p.invert))
                .collect(),
        ),
        ("ZSTRT", sections.iter().map(Section::grid_start).collect()),
        ("ZINC", sections.iter().map(|s| s.grid.increment).collect()),
        ("SLGCH", channel_lengths),
        ("SLGV", overbank_lengths),
        // With the slot flag a lidded section stores its slot.
        (
            "Priessman Elevation",
            sections
                .iter()
                .map(|s| slot(s).map_or(3.4e38, |v| v[0]))
                .collect(),
        ),
        (
            "Priessman Width",
            sections
                .iter()
                .map(|s| slot(s).map_or(0.0, |v| v[1]))
                .collect(),
        ),
        (
            "Top of Pilot Channel",
            sections
                .iter()
                .map(|s| s.pilot.map_or(MISSING_VALUE, |_| pilot_top(s)))
                .collect(),
        ),
    ]
}

/// The profile `Z_OB_Store` is taken on: the authored profile cut at each
/// levee strictly inside its station range. A left levee at L
/// drops the points left of L and starts the profile with its crest (L, c)
/// and then the ground (L, g), interpolated on its authored pair; a right
/// levee drops the points right of R and ends it with (R, g), then (R, c).
/// A levee without a crest uses the ground for both.
fn levee_profile(section: &Section) -> Vec<[f32; 2]> {
    let points = &section.points;
    let (first, last) = (points[0][0], points[points.len() - 1][0]);
    let ground = |station: f32| {
        let i = points.partition_point(|p| p[0] < station);
        let right = points[i];
        if right[0] == station {
            right[1]
        } else {
            let left = points[i - 1];
            right[1] + (station - right[0]) * (left[1] - right[1]) / (left[0] - right[0])
        }
    };
    let [left, right] = section
        .levees
        .map(|levee| levee.filter(|l| first < l.station && l.station < last));
    let mut profile = Vec::with_capacity(points.len() + 4);
    if let Some(levee) = left {
        let g = ground(levee.station);
        let crest = if levee.elevation.is_nan() {
            g
        } else {
            levee.elevation
        };
        profile.extend([[levee.station, crest], [levee.station, g]]);
    }
    profile.extend(points.iter().filter(|p| {
        left.is_none_or(|l| p[0] >= l.station) && right.is_none_or(|r| p[0] <= r.station)
    }));
    if let Some(levee) = right {
        let g = ground(levee.station);
        let crest = if levee.elevation.is_nan() {
            g
        } else {
            levee.elevation
        };
        profile.extend([[levee.station, g], [levee.station, crest]]);
    }
    profile
}

/// `Z_OB_Store`, the lowest overbank bed elevation.
///
/// It is taken on the levee-processed profile ([`levee_profile`]). The left
/// overbank runs from its start through the first point at or right of the
/// left bank station, and the right overbank from the last point at or left
/// of the right bank station to its end, so a vertical face on a bank
/// belongs to the channel. An overbank whose bank station is at or beyond the
/// authored profile's end station is empty; when both are empty the value is
/// the missing value 3.4e38. Ineffective blocks play no part.
pub fn overbank_storage_elevation(section: &Section) -> Option<f32> {
    let [left, right] = section.banks;
    let points = &section.points;
    let (first, last) = (points.first()?[0], points.last()?[0]);
    let left_empty = left <= first;
    let right_empty = right >= last;
    if left_empty && right_empty {
        return Some(MISSING_VALUE);
    }
    let profile = overbank_profile(section)?;
    let left_points = if left_empty {
        &profile[..0]
    } else {
        let end = profile.partition_point(|p| p[0] < left);
        &profile[..(end + 1).min(profile.len())]
    };
    let right_points = if right_empty {
        &profile[profile.len()..]
    } else {
        let start = profile.partition_point(|p| p[0] <= right);
        &profile[start.saturating_sub(1)..]
    };
    left_points
        .iter()
        .chain(right_points)
        .map(|p| p[1])
        .reduce(f32::min)
}

fn overbank_profile(section: &Section) -> Option<Vec<[f32; 2]>> {
    if section.obstructions.is_empty() {
        return Some(levee_profile(section));
    }
    Some(
        stamp_obstructions(&section.points, &section.obstructions)
            .ok()?
            .unwrap_or_else(|| levee_profile(section)),
    )
}

/// Lowest overbank elevation that can convey when the ineffective blocks
/// are permanent. Ground behind a block can first convey at its crest.
fn overbank_conveyance_floor(section: &Section) -> Option<f32> {
    let profile = overbank_profile(section)?;
    let first = profile.first()?[0];
    let last = profile.last()?[0];
    let [left, right] = section.banks;
    let mut minimum = f32::INFINITY;
    for (low, high) in [(first, left.min(last)), (right.max(first), last)] {
        if low >= high {
            continue;
        }
        let mut cuts = vec![low, high];
        cuts.extend(
            profile
                .iter()
                .map(|p| p[0])
                .filter(|&x| low < x && x < high),
        );
        cuts.extend(
            section
                .ineffective
                .iter()
                .flat_map(|block| [block.left, block.right])
                .filter(|&x| low < x && x < high),
        );
        cuts.sort_by(f32::total_cmp);
        cuts.dedup();
        for pair in cuts.windows(2) {
            let [start, end] = [pair[0], pair[1]];
            let ground = bed_at(&profile, start, true).min(bed_at(&profile, end, false));
            let floor = section
                .ineffective
                .iter()
                .find(|block| block.left <= start && end <= block.right)
                .map_or(ground, |block| ground.max(crest(block)));
            minimum = minimum.min(floor);
        }
    }
    (minimum < f32::MAX).then_some(minimum)
}

/// Storage threshold properties for supported cross sections.
pub fn storage_properties(section: &Section) -> Option<[f32; 2]> {
    if !section.unsupported.is_empty() {
        return None;
    }
    let store = overbank_storage_elevation(section)?;
    let prepared = PreparedSection::new(section).ok()?;
    // Use the row before the overbanks begin conveying. The overbanks can
    // already hold water in ineffective areas at that elevation. The rows
    // are the HTAB evaluation elevations; for a pilot section the pilot top
    // comes first (Canal 605250 stores 19.01).
    let mut elv = store + 0.01;
    for (index, elevation) in crate::flow_waters(section).ok()?.into_iter().enumerate() {
        let row = prepared.at(elevation);
        if row[7] > 0.0 || row[9] > 0.0 {
            // With no preceding dry row, the first possible conveyance
            // comes from the effective overbank floor.
            if index == 0
                && !section.ineffective.is_empty()
                && section.ineffective.iter().all(|block| block.permanent)
                && let Some(floor) = overbank_conveyance_floor(section)
            {
                elv = floor + 0.01;
            }
            break;
        }
        elv = elevation;
    }
    Some([elv, store])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{ElevationGrid, IneffectiveBlock, Levee};

    fn section(points: &[[f32; 2]], banks: [f32; 2]) -> Section {
        Section {
            id: "constructed".into(),
            reach: ["R".into(), "R".into()],
            rs: "1".into(),
            points: points.to_vec(),
            manning: vec![[points[0][0], 0.05]],
            banks,
            flow_slices: [1, 1, 1],
            levees: [None, None],
            grid: ElevationGrid {
                start: 0.0,
                increment: 1.0,
                count: 10,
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
        }
    }

    // Round 5, 2.2: an overbank whose bank is on (or beyond) the end station
    // is empty; both empty give the missing value.
    #[test]
    fn zero_width_overbanks_store_nothing() {
        let walls = [[0.0, 5.0], [0.0, 0.0], [10.0, 0.0], [10.0, 5.0]];
        let s = section(&walls, [0.0, 10.0]);
        assert_eq!(overbank_storage_elevation(&s), Some(3.4e38));
        // Left bank on the first station: only the right overbank counts.
        let s = section(
            &[[0.0, 2.0], [5.0, 0.0], [8.0, 1.5], [12.0, 3.0]],
            [0.0, 8.0],
        );
        assert_eq!(overbank_storage_elevation(&s), Some(1.5));
    }

    // Round 6, 4.1 (Ohio River −955): a left levee inside the channel starts
    // the processed profile at its crest, which alone forms the left
    // overbank; a right levee ends the profile at the ground then the crest.
    #[test]
    fn z_ob_store_is_taken_on_the_levee_profile() {
        let mut s = section(
            &[[0.0, 330.0], [20.0, 321.0], [40.0, 300.0], [60.0, 325.0]],
            [10.0, 60.0],
        );
        s.levees[0] = Some(Levee {
            station: 15.0,
            elevation: 322.11,
        });
        assert_eq!(overbank_storage_elevation(&s), Some(322.11));
        // A right levee: the ground at its station counts, the points right
        // of it do not.
        let mut s = section(
            &[
                [0.0, 330.0],
                [20.0, 310.0],
                [40.0, 300.0],
                [60.0, 290.0],
                [80.0, 320.0],
            ],
            [20.0, 40.0],
        );
        s.levees[1] = Some(Levee {
            station: 50.0,
            elevation: 331.0,
        });
        assert_eq!(overbank_storage_elevation(&s), Some(295.0));
    }

    // Round 5, section 3: row 0 is the minimum bed inside the levees.
    #[test]
    fn row_zero_is_the_minimum_inside_the_levees() {
        let mut s = section(
            &[
                [0.0, 1.0],
                [5.0, 6.0],
                [10.0, 4.0],
                [15.0, 3.0],
                [20.0, 9.0],
            ],
            [5.0, 15.0],
        );
        assert_eq!(s.invert(), 1.0);
        s.levees[0] = Some(Levee {
            station: 5.0,
            elevation: 8.0,
        });
        assert_eq!(s.invert(), 3.0);
        assert_eq!(s.profile_minimum(), 1.0);
    }

    // ZMN and the grid start use the effective minimum: points strictly
    // inside an ineffective block are excluded and the ground at each block
    // edge is included (Nittany River 41.76: ZMN −17.076574, not −17.36).
    #[test]
    fn zmn_uses_the_minimum_outside_ineffective_blocks() {
        let mut s = section(
            &[
                [121.0, -4.37],
                [153.0, -15.67],
                [166.0, -17.37],
                [347.0, -14.67],
                [480.0, -14.17],
            ],
            [121.0, 480.0],
        );
        s.ineffective.push(IneffectiveBlock {
            left: 121.0,
            right: 185.0,
            elevation: 9.5,
            permanent: false,
        });
        assert_eq!(s.invert(), -17.37);
        let zmn = float_properties(std::slice::from_ref(&s))[0].1[0];
        assert_eq!(zmn.to_bits(), (-17.076574f32).to_bits());
        // A request at or below ZMN is raised to ZMN + 0.05; row 0 stays the
        // lowest bed.
        s.grid.start = -17.2;
        assert_eq!(s.grid_start(), zmn + 0.05);
        assert_eq!(s.elevations().unwrap()[0], -17.37);
    }

    #[test]
    fn first_wet_row_uses_exposed_ground_or_the_permanent_crest() {
        let mut s = section(
            &[[0.0, 1.0], [5.0, 3.0], [10.0, 0.0], [20.0, 4.0]],
            [5.0, 20.0],
        );
        s.grid.start = 5.0;
        s.ineffective.push(IneffectiveBlock {
            left: 0.0,
            right: 2.5,
            elevation: 2.5,
            permanent: true,
        });
        assert_eq!(storage_properties(&s), Some([2.0 + 0.01, 1.0]));

        s.ineffective[0].elevation = 1.5;
        assert_eq!(storage_properties(&s), Some([1.5 + 0.01, 1.0]));

        s.ineffective[0].elevation = 2.5;
        s.grid.start = 1.0;
        assert_eq!(storage_properties(&s), Some([2.0, 1.0]));
    }

    #[test]
    fn z_ob_store_uses_obstruction_stamped_overbank_profile() {
        let mut s = section(
            &[
                [0.0, 500.0],
                [50.0, 455.0],
                [100.0, 480.0],
                [150.0, 460.0],
                [200.0, 440.0],
                [250.0, 460.0],
                [300.0, 500.0],
            ],
            [150.0, 250.0],
        );
        assert_eq!(overbank_storage_elevation(&s), Some(455.0));
        s.obstructions.push(crate::ObstructionBlock {
            left: 0.0,
            right: 100.0,
            elevation: 999.0,
        });
        assert_eq!(overbank_storage_elevation(&s), Some(460.0));
    }
}
