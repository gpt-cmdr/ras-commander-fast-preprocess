//! Stage-discharge families for a box culvert between quiescent storage areas.

use anyhow::{Result, ensure};

use super::{Boundary, DownstreamForce, Group, pack, submerged_tailwaters};
use crate::{bridge::pressure::Roadway, native_powf};

const FREE_POINTS: usize = 50;
const SUBMERGED_CURVES: usize = 50;
const SUBMERGED_POINTS: usize = 20;
const STAGE_TOLERANCE: f32 = 0.001;

/// Authored hydraulics of a storage-area connection (optional box culvert plus overflow weir).
pub struct StorageRatingInput {
    pub culvert: Option<Group>,
    pub weir: Roadway,
    pub lower: f32,
    pub maximum_stage: f32,
}

/// Packed stage-discharge family. Each value row holds discharge and headwater.
pub struct StorageRatingFamily {
    pub info: Vec<[i32; 2]>,
    pub values: Vec<[f32; 2]>,
}

impl StorageRatingInput {
    pub fn compute(&self) -> Result<StorageRatingFamily> {
        let lower = self.lower;
        if let Some(culvert) = &self.culvert {
            let run = &culvert.run;
            ensure!(
                culvert.barrels == 1
                    && lower == run.inlet_invert
                    && lower == run.outlet_invert
                    && lower.is_finite()
                    && self.maximum_stage.is_finite()
                    && self.maximum_stage > lower + 0.5,
                "invalid storage culvert rating range"
            );
        } else {
            ensure!(
                lower.is_finite()
                    && self.maximum_stage.is_finite()
                    && self.maximum_stage > lower + 0.5,
                "invalid storage weir rating range"
            );
        }

        let mut free = vec![[0.0, lower]];
        for hw in submerged_tailwaters(lower, self.maximum_stage, (FREE_POINTS - 1) as u32, true)? {
            free.push(self.point(lower - 1.0, hw)?);
        }

        let mut tails =
            submerged_tailwaters(lower, self.maximum_stage, SUBMERGED_CURVES as u32, true)?;
        *tails.last_mut().expect("fixed submerged curve count") = self.maximum_stage - 0.1;
        let weir_only = self.culvert.is_none();
        let mut solved = Vec::with_capacity(tails.len());
        for tw in tails {
            let upper = (lower + (tw - lower) / 0.75).min(self.maximum_stage);
            let spacing = native_powf((upper - tw).max(0.5), 0.25);
            let mut curve = Vec::with_capacity(SUBMERGED_POINTS);
            for i in 0..SUBMERGED_POINTS {
                let x = f64::from((i as f32 * spacing) / (SUBMERGED_POINTS - 1) as f32);
                let square = x * x;
                let hw = tw + (square * square) as f32;
                if curve.last().is_none_or(|p: &[f32; 2]| p[1] != hw) {
                    let pt = self.point(tw, hw)?;
                    if !weir_only || i == 0 || pt[0] > 0.0 {
                        curve.push(pt);
                    }
                }
            }
            solved.push(curve);
        }

        // The packer can carry one endpoint from the preceding tailwater.
        let curves = pack(solved, &free, self.maximum_stage, SUBMERGED_POINTS + 1);
        let mut info = Vec::with_capacity(curves.len() + 1);
        let mut values = Vec::new();
        for curve in std::iter::once(free).chain(curves) {
            info.push([i32::try_from(values.len())?, i32::try_from(curve.len())?]);
            values.extend(curve);
        }
        Ok(StorageRatingFamily { info, values })
    }

    fn point(&self, tw: f32, hw: f32) -> Result<[f32; 2]> {
        if hw <= tw {
            return Ok([0.0, hw]);
        }
        let culvert_q = match &self.culvert {
            Some(culvert) => Self::discharge(culvert, tw, hw)?,
            None => 0.0,
        };
        let q = culvert_q + self.weir.flow(hw, tw, tw).total;
        ensure!(
            q.is_finite() && q >= 0.0,
            "invalid storage rating discharge"
        );
        Ok([q, hw])
    }

    fn seeds(culvert: &Group, tw: f32, hw: f32) -> (f32, f32) {
        let run = &culvert.run;
        let c = culvert.coefficients;
        let rise = run.barrel.rise();
        let depth = hw - run.inlet_invert;
        let area = run.barrel.at(depth).area;
        let outlet = ((0.7 * 8.02) * area) * native_powf(hw - tw, 0.5);
        let normalizer = area * native_powf(rise, 0.5);
        let mut inlet_upper = native_powf(depth / (c.k * rise), 1.0 / c.m) * normalizer;
        let mut inlet_lower = native_powf(((depth / rise - c.y) / c.c).abs() * rise, 0.5) * area;
        let mut ratio = inlet_lower / normalizer;
        if ratio >= 4.0 {
            inlet_upper = inlet_lower;
        } else {
            ratio = inlet_upper / normalizer;
            if ratio <= 3.5 {
                inlet_lower = inlet_upper;
            } else {
                let average = (inlet_lower + inlet_upper) * 0.5;
                inlet_upper = inlet_lower.max(inlet_upper);
                inlet_lower = average;
            }
        }

        let first = if ratio >= 3.5 && tw >= rise + run.outlet_invert {
            outlet
        } else {
            outlet.min(inlet_lower)
        };
        (first, outlet.max(inlet_upper))
    }

    fn discharge(culvert: &Group, tw: f32, hw: f32) -> Result<f32> {
        let run = &culvert.run;
        let boundary = Boundary {
            stage: tw,
            energy: tw,
            velocity_head: 0.0,
            // A receiving pool imposes no momentum restriction on the barrel.
            force: DownstreamForce {
                value: 3.0e30,
                exact: true,
            },
        };
        let head = |q| -> Result<f32> {
            let trial = run.evaluate(q, boundary, culvert.coefficients, None)?;
            Ok(trial.inlet.max(trial.outlet))
        };

        let (mut q, upper_seed) = Self::seeds(culvert, tw, hw);
        let mut bracket = StageBracket::new();
        let stage = head(q)?;
        if (hw - stage).abs() <= STAGE_TOLERANCE {
            return Ok(q);
        }
        if bracket.add(hw, q, stage) {
            q = upper_seed;
            if bracket.add(hw, q, head(q)?) {
                for _ in 0..6 {
                    q *= 2.0;
                    if !bracket.add(hw, q, head(q)?) {
                        break;
                    }
                }
            }
        }

        if bracket.upper[0] > 3.0 * bracket.lower[0] {
            q *= 0.6;
            let mut divisor = 2.0;
            for _ in 0..6 {
                bracket.add(hw, q, head(q)?);
                if 3.5 * bracket.lower[0] >= bracket.upper[0] {
                    break;
                }
                q /= divisor;
                divisor *= 1.2;
            }
        }

        ensure!(
            bracket.lower[1] > -3.4e38
                && bracket.lower[1] < hw
                && bracket.upper[1] >= hw
                && bracket.upper[0] < 3.4e38,
            "could not bracket storage culvert discharge"
        );
        for i in 0..20 {
            q = bracket.trial(hw, i);
            let stage = head(q)?;
            bracket.add(hw, q, stage);
            if (hw - stage).abs() <= STAGE_TOLERANCE {
                break;
            }
        }
        Ok(q)
    }
}

struct StageBracket {
    lower: [f32; 2],
    upper: [f32; 2],
}

impl StageBracket {
    fn new() -> Self {
        Self {
            lower: [0.0, -3.4e38],
            upper: [3.4e38, 3.4e38],
        }
    }

    fn add(&mut self, target: f32, q: f32, head: f32) -> bool {
        if head < target {
            if q > self.lower[0] {
                self.lower = [q, head];
            }
            true
        } else {
            if q < self.upper[0] {
                self.upper = [q, head];
            }
            false
        }
    }

    fn trial(&self, target: f32, i: usize) -> f32 {
        let ([ql, hl], [qh, hh]) = (self.lower, self.upper);
        if i.is_multiple_of(2) && hh != hl {
            ((ql - qh) * (hl - target)) / (hh - hl) + ql
        } else {
            (qh + ql) * 0.5
        }
    }
}

/// Validate the authored inputs of a single storage-to-storage rating family.
/// Generated HDF tables are intentionally outside the input contract.
pub struct StorageRatingRequest {
    pub name: String,
    pub edited: String,
    pub structure_node: i32,
    pub hydraulics: StorageRatingInput,
}

impl StorageRatingRequest {
    pub fn read(
        hdf: &ras_commander_fast_preprocess_hdf::GeometryHdf,
        index: usize,
    ) -> Result<Self> {
        use crate::bridge::pressure::Span;
        use crate::geometry::{floats, integer, records, text};
        use anyhow::Context;

        let root = hdf.root_attributes()?;
        ensure!(
            root.is_us_customary() == Some(true)
                && root.file_version.as_deref()
                    == Some(ras_commander_fast_preprocess_hdf::one_d_writeback::FILE_VERSION),
            "storage culvert families require US customary HEC-RAS 7.0.2 geometry"
        );

        let file = hdf.file();
        let rows = records(&file.dataset("Geometry/Structures/Attributes")?)?;
        let row = rows.get(index).context("missing connection attributes")?;
        let culvert_groups = integer(row, "Culvert Groups")?;
        ensure!(
            text(row, "Type")? == "Connection"
                && text(row, "Mode")? == "Weir/Gate/Culverts"
                && text(row, "US Type")? == "SA"
                && text(row, "DS Type")? == "SA"
                && text(row, "US SA/2D")? != text(row, "DS SA/2D")?
                && integer(row, "Use RC Family")? == 1
                && matches!(culvert_groups, 0 | 1)
                && text(row, "Weir Shape")? == "Broad Crested"
                && floats(row, "Weir Max Submergence")? == 0.98
                && integer(row, "Use WS for Weir Reference")? == 1
                && floats(row, "Weir Skew")? == 0.0,
            "expected a broad-crested storage-to-storage weir or single-culvert connection"
        );
        for field in [
            "Gate Groups",
            "Culverts Flap Gates",
            "Use Velocity into 2D",
            "Use Override HW Connectivity",
            "Use Override TW Connectivity",
            "Use Override HTabIBCurves",
        ] {
            ensure!(integer(row, field)? == 0, "unsupported {field}");
        }
        if culvert_groups == 1 {
            ensure!(
                integer(row, "Use 2D for Overflow")? == 0,
                "unsupported Use 2D for Overflow"
            );
        } else {
            ensure!(
                matches!(integer(row, "Use 2D for Overflow")?, 0 | 1),
                "unsupported Use 2D for Overflow"
            );
        }
        ensure!(
            integer(row, "HTAB FF Points")? == FREE_POINTS as i32
                && integer(row, "HTAB RC Count")? == SUBMERGED_CURVES as i32
                && integer(row, "HTAB RC Points")? == SUBMERGED_POINTS as i32,
            "unsupported storage rating table dimensions"
        );

        let maximum_stage = floats(row, "HTAB HW Max")?;
        ensure!(
            maximum_stage.is_finite() && maximum_stage == floats(row, "HTAB TW Max")?,
            "unsupported storage rating stage limits"
        );

        let table_info = records(&file.dataset("Geometry/Structures/Table Info")?)?;
        let table = table_info
            .get(index)
            .context("missing connection profile range")?;
        let start = usize::try_from(integer(table, "Centerline Profile (Index)")?)?;
        let count = usize::try_from(integer(table, "Centerline Profile (Count)")?)?;
        let profile = file.dataset("Geometry/Structures/Profile Data")?;
        ensure!(
            matches!(profile.shape(), [_, 2]),
            "unexpected connection profile shape"
        );
        let points = profile.read_array::<f32>()?.into_raw_vec_and_offset().0;
        let slice = points
            .get(start * 2..(start + count) * 2)
            .context("storage connection crest lies outside the profile table")?;
        let profile_pts: Vec<[f32; 2]> = slice.chunks_exact(2).map(|c| [c[0], c[1]]).collect();
        let coefficient = floats(row, "Weir Coef")?;
        ensure!(
            coefficient.is_finite() && coefficient > 0.0,
            "unsupported weir coefficient"
        );

        let (culvert, lower, weir) = if culvert_groups == 1 {
            let groups = records(&file.dataset("Geometry/Structures/Culvert Groups/Attributes")?)?;
            let structure_id = i32::try_from(index)?;
            let mut matching = groups
                .iter()
                .filter(|r| integer(r, "Structure ID").ok() == Some(structure_id));
            let barrel = matching.next().context("missing storage culvert group")?;
            ensure!(
                matching.next().is_none()
                    && integer(barrel, "Shape")? == 2
                    && integer(barrel, "Chart")? == 8
                    && integer(barrel, "Scale")? == 1
                    && integer(barrel, "Barrels")? == 1
                    && integer(barrel, "Use Momentum")? == 0
                    && floats(barrel, "Depth Blocked")? == 0.0
                    && floats(barrel, "Depth for Bottom Mann")? == 0.0
                    && floats(barrel, "Mann Bottom")? == floats(barrel, "Mann Top")?,
                "expected one unobstructed box barrel with uniform roughness"
            );
            let (culvert, _) = super::geometry::read_group(barrel, &[])?;
            let lower = culvert.run.inlet_invert;
            ensure!(
                lower.is_finite()
                    && lower == culvert.run.outlet_invert
                    && maximum_stage > lower + culvert.run.barrel.rise(),
                "unsupported storage culvert inverts or stage limits"
            );
            ensure!(count == 2, "expected a level two-point overflow crest");
            let [[left, crest], [right, end]] = [profile_pts[0], profile_pts[1]];
            ensure!(
                left.is_finite()
                    && right.is_finite()
                    && left < right
                    && crest == end
                    && crest > lower
                    && crest < maximum_stage,
                "unsupported overflow crest"
            );
            let weir = Roadway {
                spans: vec![Span {
                    left,
                    right,
                    crest_left: crest,
                    crest_right: crest,
                }],
                coefficient,
                shape: crate::bridge::pressure::WeirShape::BroadCrested,
                banks: [left, right],
                section: None,
            };
            (Some(culvert), lower, weir)
        } else {
            ensure!(
                count >= 2
                    && profile_pts.iter().flatten().all(|v| v.is_finite())
                    && profile_pts.windows(2).all(|w| w[0][0] <= w[1][0]),
                "unsupported storage weir profile"
            );
            let min_crest = profile_pts
                .iter()
                .map(|p| p[1])
                .fold(f32::INFINITY, f32::min);
            let lower = min_crest + 0.01;
            ensure!(
                lower.is_finite() && maximum_stage > lower + 0.5,
                "unsupported storage weir stage limits"
            );
            let spans: Vec<Span> = profile_pts
                .windows(2)
                .filter(|w| w[0][0] < w[1][0])
                .map(|w| Span {
                    left: w[0][0],
                    right: w[1][0],
                    crest_left: w[0][1],
                    crest_right: w[1][1],
                })
                .collect();
            ensure!(!spans.is_empty(), "degenerate storage weir profile");
            let weir = Roadway {
                spans,
                coefficient,
                shape: crate::bridge::pressure::WeirShape::BroadCrested,
                banks: [profile_pts[0][0], profile_pts[profile_pts.len() - 1][0]],
                section: None,
            };
            (None, lower, weir)
        };
        let name = text(row, "Connection")?;
        let edited = text(row, "Last Edited")?;
        let structure_node = integer(row, "SNN ID")?;
        ensure!(
            !name.is_empty()
                && !name.contains(|c: char| c.is_control() || "/\\:*?\"<>|".contains(c))
                && !matches!(name, "." | "..")
                && edited.len() == 18
                && edited.is_ascii()
                && structure_node > 0,
            "invalid storage connection identity"
        );
        Ok(Self {
            name: name.to_owned(),
            edited: edited.to_owned(),
            structure_node,
            hydraulics: StorageRatingInput {
                culvert,
                weir,
                lower,
                maximum_stage,
            },
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bridge::pressure::{Roadway, Span};

    #[test]
    fn weir_only_storage_rating_family_produces_packed_51_curves() {
        let input = StorageRatingInput {
            culvert: None,
            weir: Roadway {
                spans: vec![
                    Span {
                        left: 0.0,
                        right: 100.0,
                        crest_left: 300.0,
                        crest_right: 298.0,
                    },
                    Span {
                        left: 100.0,
                        right: 200.0,
                        crest_left: 298.0,
                        crest_right: 305.0,
                    },
                ],
                coefficient: 2.0,
                shape: crate::bridge::pressure::WeirShape::BroadCrested,
                banks: [0.0, 200.0],
                section: None,
            },
            lower: 298.01,
            maximum_stage: 340.0,
        };
        let family = input.compute().unwrap();
        assert_eq!(family.info.len(), 51);
        assert_eq!(family.info[0], [0, 50]);
        assert_eq!(family.values[0], [0.0, 298.01]);
        assert!(
            family
                .values
                .iter()
                .all(|p| p[0].is_finite() && p[0] >= 0.0)
        );
        // Every submerged curve begins at Q = 0 and has strictly increasing stages.
        for &[start, count] in &family.info[1..] {
            let curve = &family.values[start as usize..(start + count) as usize];
            assert!(count >= 2);
            assert_eq!(curve[0][0], 0.0);
            assert!(curve[1..].iter().all(|p| p[0] > 0.0));
            assert!(curve.windows(2).all(|w| w[0][1] < w[1][1]));
        }
    }
}
