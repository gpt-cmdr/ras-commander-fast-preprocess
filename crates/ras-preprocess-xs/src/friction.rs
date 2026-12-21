use hdf5_reader::Hdf5File;

use crate::geometry::{XS, ranges, slice};

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum FrictionMode {
    Manning,
    Height,
    VerticalFlow,
    VerticalElevation,
    Other,
}

impl FrictionMode {
    pub(crate) fn from_label(label: &str) -> Self {
        match label {
            "Basic Mann n" | "Horiz Mann n" => Self::Manning,
            "Roughness Height K" => Self::Height,
            "Mann n by Flow" => Self::VerticalFlow,
            "Mann n by Elev" => Self::VerticalElevation,
            _ => {
                let label = label.to_ascii_lowercase();
                if matches!(
                    label.as_str(),
                    "friction height" | "friction ht" | "horiz friction height"
                ) {
                    Self::Height
                } else if label.starts_with("vert")
                    && (label.contains("flow") || label.ends_with(" q"))
                {
                    Self::VerticalFlow
                } else if label.starts_with("vert")
                    && (label.contains("elev") || label.ends_with(" ws"))
                {
                    Self::VerticalElevation
                } else {
                    Self::Other
                }
            }
        }
    }
}

fn packed_values(file: &Hdf5File, section_count: usize, section: usize, name: &str) -> Vec<f32> {
    let read = || {
        let [start, count] = ranges(file, &format!("{name} Info"), section_count).ok()?[section];
        let values = file.dataset(&format!("{XS}/{name} Values")).ok()?;
        if !matches!(values.shape(), [_] | [_, 1]) {
            return None;
        }
        let (values, _) = values.read_array::<f32>().ok()?.into_raw_vec_and_offset();
        Some(slice(&values, [start, count]).ok()?.to_vec())
    };
    read().unwrap_or_default()
}

#[derive(Default)]
struct VerticalTable {
    stations: Vec<f32>,
    levels: Vec<f32>,
    coefficients: Vec<f32>,
}

impl VerticalTable {
    fn read(
        file: &Hdf5File,
        section_count: usize,
        section: usize,
        id: &str,
        mode: FrictionMode,
    ) -> Self {
        // The index stores the section ID in its Dataset Name field. The named
        // dataset holds the coefficients, with both axes attached as attributes.
        if let Ok(dataset) = file.dataset(&format!("{XS}/Vertical Mannings Data/{id}")) {
            let axis = |name| {
                dataset
                    .attribute(name)
                    .and_then(|attr| attr.read_1d::<f32>())
                    .unwrap_or_default()
            };
            return Self {
                stations: axis("Stations"),
                levels: axis(if mode == FrictionMode::VerticalFlow {
                    "Flows"
                } else {
                    "Elevations"
                }),
                coefficients: dataset
                    .read_array::<f32>()
                    .map(|values| values.into_raw_vec_and_offset().0)
                    .unwrap_or_default(),
            };
        }

        let read = |name| packed_values(file, section_count, section, name);
        Self {
            stations: read("Vertical Variation Stations"),
            levels: read(if mode == FrictionMode::VerticalFlow {
                "Vertical Variation Flow"
            } else {
                "Vertical Variation Elevation"
            }),
            coefficients: read("Vertical Variation Manning's n"),
        }
    }

    fn check(&self, mode: FrictionMode, first_ground: f32, reasons: &mut Vec<&'static str>) {
        let missing = |values: &[f32]| values.is_empty() || values.iter().copied().any(is_blank);
        if missing(&self.levels) {
            reasons.push(match mode {
                FrictionMode::VerticalFlow => "missing vertical-variation flow table",
                _ => "missing vertical-variation elevation table",
            });
        }
        if missing(&self.stations) {
            reasons.push("missing vertical-variation station table");
        }
        if missing(&self.coefficients)
            || !self.levels.is_empty()
                && !self.stations.is_empty()
                && self.levels.len().checked_mul(self.stations.len())
                    != Some(self.coefficients.len())
        {
            reasons.push("missing or mismatched vertical-variation Manning's n table");
        }
        if self.stations.first().is_some_and(|&station| {
            !is_blank(station) && !is_blank(first_ground) && station != first_ground
        }) {
            reasons.push("vertical-variation table must start at the first ground station");
        }
    }
}

pub(crate) fn is_blank(value: f32) -> bool {
    !value.is_finite() || value == f32::MAX
}

pub(crate) fn usable_roughness_stations(rows: &[[f32; 2]], first: f32, last: f32) -> Vec<f32> {
    let mut stations: Vec<_> = rows
        .iter()
        .filter(|&&[station, coefficient]| {
            !is_blank(station) && station <= last && !is_blank(coefficient) && coefficient > 0.0
        })
        .map(|[station, _]| station.max(first))
        .collect();
    // Stations at or below the first ground point share the first slot.
    stations.sort_unstable_by(f32::total_cmp);
    stations.dedup();
    stations
}

pub(crate) fn check_authored_friction(
    file: &Hdf5File,
    section: (usize, usize, &str),
    label: &str,
    roughness: &[[f32; 2]],
    ground: &[[f32; 2]],
    reasons: &mut Vec<&'static str>,
) {
    let mode = FrictionMode::from_label(label);
    if mode == FrictionMode::Manning {
        return;
    }

    // Table diagnostics do not qualify an unsupported friction mode.
    reasons.push("Manning's n friction mode");
    let (count, index, id) = section;
    let first = ground.first().map_or(f32::NAN, |point| point[0]);
    match mode {
        FrictionMode::Height => {
            // The editor stores k in the same pairs used for Manning's n.
            let heights = height_values(file, count, index);
            check_heights(heights.as_deref().unwrap_or(roughness), ground, reasons);
        }
        FrictionMode::VerticalFlow | FrictionMode::VerticalElevation => {
            VerticalTable::read(file, count, index, id, mode).check(mode, first, reasons);
        }
        _ => {}
    }
}

fn height_values(file: &Hdf5File, count: usize, section: usize) -> Option<Vec<[f32; 2]>> {
    let range = ranges(file, "Friction Height Info", count).ok()?[section];
    let values = crate::geometry::pairs(file, "Friction Height Values").ok()?;
    Some(slice(&values, range).ok()?.to_vec())
}

fn check_heights(heights: &[[f32; 2]], ground: &[[f32; 2]], reasons: &mut Vec<&'static str>) {
    let (Some(first), Some(last)) = (ground.first(), ground.last()) else {
        return;
    };
    let stations = usable_roughness_stations(heights, first[0], last[0]);
    match stations.first() {
        None => reasons.push("missing Manning's n and friction-height data"),
        Some(&start) if start != first[0] => {
            reasons.push("friction-height table must start at the first ground station");
        }
        _ => {}
    }
    if stations.len() > 20 {
        reasons.push("more than 20 authored friction-height rows is a data error");
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn height_validation_distinguishes_onset_and_editor_cap() {
        let ground = [[0.0, 10.0], [10.0, 2.0], [30.0, 10.0]];
        let check = |heights: &[[f32; 2]]| {
            let mut reasons = Vec::new();
            check_heights(heights, &ground, &mut reasons);
            reasons
        };
        let rows: Vec<_> = (0..20).map(|i| [i as f32, 0.2]).collect();
        assert!(check(&rows).is_empty());
        let mut rows = rows;
        rows.push([30.0, 0.0]);
        assert!(check(&rows).is_empty());
        rows[20][1] = 0.2;
        assert_eq!(
            check(&rows),
            ["more than 20 authored friction-height rows is a data error"]
        );
        rows[0][1] = 0.0;
        assert_eq!(
            check(&rows),
            ["friction-height table must start at the first ground station"],
        );
    }

    #[test]
    fn vertical_variation_reports_each_incomplete_table() {
        for (mode, missing_level) in [
            (
                FrictionMode::VerticalFlow,
                "missing vertical-variation flow table",
            ),
            (
                FrictionMode::VerticalElevation,
                "missing vertical-variation elevation table",
            ),
        ] {
            let control = || VerticalTable {
                stations: vec![0.0, 20.0, 80.0],
                levels: vec![2.0, 5.0],
                coefficients: vec![0.04; 6],
            };
            let check = |table: VerticalTable, first| {
                let mut reasons = Vec::new();
                table.check(mode, first, &mut reasons);
                reasons
            };
            assert!(check(control(), 0.0).is_empty());
            assert_eq!(
                check(
                    VerticalTable {
                        levels: Vec::new(),
                        ..control()
                    },
                    0.0
                ),
                [missing_level],
            );
            assert_eq!(
                check(
                    VerticalTable {
                        stations: Vec::new(),
                        ..control()
                    },
                    0.0
                ),
                ["missing vertical-variation station table"],
            );
            for count in [0, 5] {
                assert_eq!(
                    check(
                        VerticalTable {
                            coefficients: vec![0.04; count],
                            ..control()
                        },
                        0.0
                    ),
                    ["missing or mismatched vertical-variation Manning's n table"],
                );
            }
            for first in [1.0, 12_340_000.0] {
                assert_eq!(
                    check(
                        VerticalTable {
                            stations: vec![first + 1.0, 20.0, 80.0],
                            ..control()
                        },
                        first
                    ),
                    ["vertical-variation table must start at the first ground station"],
                );
            }
        }
    }
}
