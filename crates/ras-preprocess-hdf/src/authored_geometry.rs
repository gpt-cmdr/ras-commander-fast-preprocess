//! Authored records used to compile the carrier-free 2D scaffold.

mod connection;
pub mod river;
pub mod storage_area;
pub use connection::{Connection, GateGroup};

use std::{collections::BTreeSet, fs, path::Path};

use anyhow::{Context, Result, ensure};

use crate::{
    Component,
    features::parse_text,
    hec702_text_double::parse_hec702_f64,
    regions::{TextLandCover, parse_land_cover_text_strict},
};

const NET_NAN: f32 = f32::from_bits(0xffc0_0000);

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Units {
    UsCustomary,
    Si,
}

impl Units {
    pub fn hdf_name(self) -> &'static str {
        match self {
            Self::UsCustomary => "US Customary",
            Self::Si => "SI Units",
        }
    }
}

#[derive(Debug)]
pub struct Project {
    pub title: String,
    pub units: Units,
    pub geometry_files: BTreeSet<String>,
}

impl Project {
    pub fn read(path: &Path) -> Result<Self> {
        let contents = authored_text(path)?;
        let mut english = false;
        let mut si = false;
        let mut title = None;
        let mut geometry_files = BTreeSet::new();
        for line in contents.lines().map(str::trim) {
            match line {
                "English Units" => english = true,
                "SI Units" => si = true,
                _ => {
                    if let Some(value) = line.strip_prefix("Proj Title=") {
                        title = Some(value.trim().to_string());
                    } else if let Some(value) = line.strip_prefix("Geom File=") {
                        geometry_files.insert(value.trim().to_ascii_lowercase());
                    }
                }
            }
        }
        ensure!(
            english != si,
            "expected exactly one unit system in {}",
            path.display()
        );
        Ok(Self {
            title: title
                .filter(|v| !v.is_empty())
                .context("missing Proj Title")?,
            units: if si { Units::Si } else { Units::UsCustomary },
            geometry_files,
        })
    }
}

#[derive(Debug)]
pub struct Geometry {
    pub title: String,
    pub viewing_extents: [f64; 4],
    pub program_version: String,
    pub areas: Vec<FlowArea>,
    pub breaklines: Vec<Breakline>,
    pub boundary_lines: Vec<BoundaryLine>,
    pub connections: Vec<Connection>,
    pub land_cover: TextLandCover,
    pub components: Vec<Component>,
}

#[derive(Debug)]
pub struct FlowArea {
    pub name: String,
    pub perimeter_time: String,
    pub perimeter: Vec<[f64; 2]>,
    pub cell_points: Option<Vec<[f64; 2]>>,
    pub spacing: [f32; 2],
    pub shift: [f32; 2],
    pub tolerances: [f32; 6],
    pub manning: f32,
    pub multiple_face_manning: bool,
    pub composite_land_cover: bool,
    pub locked: bool,
}

#[derive(Debug)]
pub struct Breakline {
    pub name: String,
    pub near_spacing: f32,
    pub far_spacing: f32,
    pub near_repeats: i32,
    pub protection_radius: bool,
    pub points: Vec<[f64; 2]>,
}

#[derive(Debug)]
pub struct BoundaryLine {
    pub name: String,
    pub area: String,
    pub points: Vec<[f64; 2]>,
}

impl Geometry {
    pub fn read(path: &Path, units: Units) -> Result<Self> {
        let text = authored_text(path)?;
        Self::parse(&text, units).with_context(|| format!("parsing {}", path.display()))
    }

    pub fn parse(text: &str, units: Units) -> Result<Self> {
        Self::parse_with_storage(text, units, None)
    }

    /// Parse a geometry with one separately validated storage area.
    pub fn parse_with_storage(text: &str, units: Units, storage: Option<&str>) -> Result<Self> {
        Self::parse_for_release(text, units, storage, false)
    }

    /// Read the 6.6 gated same-area weir layout in addition to ordinary
    /// weir and storage connections. Keep the 7.x parser's scope separate.
    pub fn parse_legacy_66(text: &str, units: Units, storage: Option<&str>) -> Result<Self> {
        Self::parse_for_release(text, units, storage, true)
    }

    fn parse_for_release(
        text: &str,
        units: Units,
        storage: Option<&str>,
        legacy: bool,
    ) -> Result<Self> {
        let lines: Vec<_> = text.lines().collect();
        let title = required(&lines, "Geom Title=")?.to_string();
        let [xmin, xmax, ymax, ymin] =
            fields::<4>(required(&lines, "Viewing Rectangle=")?)?.map(parse_hec702_f64);
        let [xmin, xmax, ymax, ymin] = [xmin?, xmax?, ymax?, ymin?];
        ensure!(
            [xmin, xmax, ymin, ymax].iter().all(|x| x.is_finite()) && xmin <= xmax && ymin <= ymax,
            "invalid Viewing Rectangle"
        );
        ensure!(
            !lines
                .iter()
                .filter_map(|line| line.split_once('='))
                .any(|(key, _)| {
                    let key = key.trim().to_ascii_lowercase();
                    key.starts_with("refine region") || key.starts_with("refinement region")
                }),
            "authored mesh refinement regions are outside the qualified scope"
        );
        let mut areas = Vec::new();
        let mut breaklines = Vec::new();
        let mut boundary_lines = Vec::new();
        let mut connections = Vec::new();
        for (i, line) in lines.iter().enumerate() {
            if let Some(name) = line.strip_prefix("Storage Area=") {
                let block = section(&lines, i);
                if field(&block, "Storage Area Is2D=") == Some("-1") {
                    areas.push(FlowArea::parse(&block, name, units)?);
                }
            } else if let Some(name) = line.strip_prefix("BreakLine Name=") {
                breaklines.push(Breakline::parse(&section(&lines, i), name)?);
            } else if let Some(name) = line.strip_prefix("Connection=") {
                connections.push(Connection::parse_with_storage(
                    &section(&lines, i),
                    name,
                    storage,
                    legacy,
                )?);
            } else if let Some(name) = line.strip_prefix("BC Line Name=") {
                boundary_lines.push(BoundaryLine::parse(&section(&lines, i), name)?);
            }
        }
        let names: BTreeSet<_> = areas.iter().map(|area| area.name.clone()).collect();
        ensure!(
            names.len() == areas.len(),
            "duplicate authored 2D area names"
        );
        for line in &boundary_lines {
            ensure!(
                names.contains(&line.area),
                "boundary line {:?} names unknown 2D area {:?}",
                line.name,
                line.area
            );
        }
        let components = parse_text(text, &names).counts.into_keys().collect();
        let land_cover = parse_land_cover_text_strict(text)?;
        ensure!(
            land_cover.regions.iter().all(|r| !r.name.is_empty()
                && r.polygon.len() >= 3
                && r.polygon.iter().flatten().all(|v| v.is_finite())),
            "invalid land-cover calibration region"
        );
        Ok(Self {
            title,
            program_version: required(&lines, "Program Version=")?.to_string(),
            viewing_extents: [xmin, xmax, ymin, ymax],
            areas,
            breaklines,
            boundary_lines,
            connections,
            land_cover,
            components,
        })
    }
}

impl FlowArea {
    fn parse(lines: &[&str], label: &str, units: Units) -> Result<Self> {
        let name = label.split(',').next().unwrap_or_default().trim();
        ensure!(
            !name.is_empty() && !name.contains('/'),
            "invalid 2D area name {name:?}"
        );
        let point_number = |s: &str| if s.is_empty() { Ok(NET_NAN) } else { number(s) };
        let generation = required(lines, "Storage Area Point Generation Data=")?;
        let [sx, sy, dx, dy] = fields(generation)?;
        let shift = [point_number(sx)?, point_number(sy)?];
        let spacing = [number(dx)?, number(dy)?];
        ensure!(
            spacing.iter().all(|&v| v > 0.0),
            "nonpositive cell spacing in {name}"
        );
        let laminar = if units == Units::Si { 0.06 } else { 0.20 };
        let tolerances = [
            optional(lines, "2D Cell Volume Filter Tolerance=", 0.003)?,
            optional(lines, "2D Cell Minimum Area Fraction=", 0.01)?,
            optional(lines, "2D Face Profile Filter Tolerance=", 0.003)?,
            optional(
                lines,
                "2D Face Area Elevation Profile Filter Tolerance=",
                0.003,
            )?,
            optional(lines, "2D Face Area Elevation Conveyance Ratio=", 0.02)?,
            optional(lines, "2D Face Area Laminar Depth=", laminar)?,
        ];
        let manning = number(required(lines, "Storage Area Mannings=")?)?;
        ensure!(
            manning > 0.0 && tolerances.iter().all(|&v| v > 0.0),
            "invalid hydraulic controls in {name}"
        );
        let perimeter = coords(lines, "Storage Area Surface Line=", 3)?;
        let cell_points = optional_coords(lines, "Storage Area 2D Points=")?;
        Ok(Self {
            name: name.to_string(),
            perimeter_time: required(lines, "Storage Area 2D PointsPerimeterTime=")?.to_string(),
            perimeter,
            cell_points,
            spacing,
            shift,
            tolerances,
            manning,
            multiple_face_manning: flag(lines, "2D Multiple Face Mann n=")?,
            composite_land_cover: flag(lines, "2D Composite LC=")?,
            locked: flag(lines, "2D Locked=")?,
        })
    }
}

impl Breakline {
    fn parse(lines: &[&str], name: &str) -> Result<Self> {
        Ok(Self {
            name: name.trim().to_string(),
            near_spacing: optional(lines, "BreakLine CellSize Min=", NET_NAN)?,
            far_spacing: optional(lines, "BreakLine CellSize Max=", NET_NAN)?,
            near_repeats: field(lines, "BreakLine Near Repeats=")
                .filter(|s| !s.is_empty())
                .map(str::parse)
                .transpose()?
                .unwrap_or_default(),
            protection_radius: flag(lines, "BreakLine Protection Radius=")?,
            points: coords(lines, "BreakLine Polyline=", 2)?,
        })
    }
}

impl BoundaryLine {
    fn parse(lines: &[&str], name: &str) -> Result<Self> {
        Ok(Self {
            name: name.trim().to_string(),
            area: required(lines, "BC Line Storage Area=")?.to_string(),
            points: coords(lines, "BC Line Arc=", 2)?,
        })
    }
}

/// Read an authored HEC-RAS text file, stripping its leading UTF-8 BOM.
pub fn authored_text(path: &Path) -> Result<String> {
    let contents =
        fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    Ok(contents.trim_start_matches('\u{feff}').to_string())
}

/// Validate an English HEC-RAS timestamp and return its canonical month spelling.
pub fn native_timestamp_month(value: &str) -> Result<&'static str> {
    ensure!(
        value.is_ascii() && value.len() == 18,
        "invalid native timestamp"
    );
    let parse = |range: std::ops::Range<usize>| -> Result<u64> {
        let digits = &value[range];
        ensure!(
            digits.bytes().all(|b| b.is_ascii_digit()),
            "invalid native timestamp"
        );
        Ok(digits.parse()?)
    };
    let day = parse(0..2)?;
    let year = parse(5..9)?;
    let month = month_days(year)
        .into_iter()
        .find(|(month, _)| month.eq_ignore_ascii_case(&value[2..5]))
        .context("invalid native timestamp month")?;
    ensure!(
        year > 0
            && (1..=month.1).contains(&day)
            && value.as_bytes()[9] == b' '
            && value.as_bytes()[12] == b':'
            && value.as_bytes()[15] == b':'
            && parse(10..12)? < 24
            && parse(13..15)? < 60
            && parse(16..18)? < 60,
        "invalid native timestamp"
    );
    Ok(month.0)
}

fn is_leap(year: u64) -> bool {
    year.is_multiple_of(4) && (!year.is_multiple_of(100) || year.is_multiple_of(400))
}

/// Gregorian month lengths for a HEC-RAS timestamp year.
pub fn month_days(year: u64) -> [(&'static str, u64); 12] {
    [
        ("Jan", 31),
        ("Feb", 28 + u64::from(is_leap(year))),
        ("Mar", 31),
        ("Apr", 30),
        ("May", 31),
        ("Jun", 30),
        ("Jul", 31),
        ("Aug", 31),
        ("Sep", 30),
        ("Oct", 31),
        ("Nov", 30),
        ("Dec", 31),
    ]
}

fn section<'a>(lines: &[&'a str], row: usize) -> Vec<&'a str> {
    lines[row + 1..]
        .iter()
        .copied()
        .take_while(|line| {
            ![
                "Storage Area=",
                "BreakLine Name=",
                "BC Line Name=",
                "Connection=",
                "LCMann Time=",
                "River Reach=",
                "Junct Name=",
                "Pump Station=",
            ]
            .iter()
            .any(|key| line.starts_with(key))
        })
        .collect()
}

fn field<'a>(lines: &[&'a str], key: &str) -> Option<&'a str> {
    lines
        .iter()
        .find_map(|line| line.strip_prefix(key).map(str::trim))
}

fn required<'a>(lines: &[&'a str], key: &str) -> Result<&'a str> {
    field(lines, key)
        .filter(|s| !s.is_empty())
        .with_context(|| format!("missing {key}"))
}

fn fields<const N: usize>(value: &str) -> Result<[&str; N]> {
    value
        .split(',')
        .map(str::trim)
        .collect::<Vec<_>>()
        .try_into()
        .map_err(|_| anyhow::anyhow!("expected {N} comma-separated fields, got {value:?}"))
}

fn csv<T: std::str::FromStr, const N: usize>(value: &str) -> Result<[T; N]>
where
    T::Err: std::error::Error + Send + Sync + 'static,
{
    let values: Vec<T> = fields::<N>(value)?
        .into_iter()
        .map(str::parse)
        .collect::<Result<_, _>>()?;
    values
        .try_into()
        .map_err(|_| anyhow::anyhow!("expected {N} values"))
}

fn number(value: &str) -> Result<f32> {
    let n: f32 = value
        .parse()
        .with_context(|| format!("invalid number {value:?}"))?;
    ensure!(n.is_finite(), "non-finite number {value:?}");
    Ok(n)
}

fn optional(lines: &[&str], key: &str, default: f32) -> Result<f32> {
    field(lines, key)
        .filter(|s| !s.is_empty())
        .map(number)
        .transpose()
        .map(|v| v.unwrap_or(default))
}

fn flag(lines: &[&str], key: &str) -> Result<bool> {
    let mut parsed: Option<bool> = None;
    for value in lines
        .iter()
        .filter_map(|line| line.strip_prefix(key).map(str::trim))
    {
        let current = match value.to_ascii_lowercase().as_str() {
            "0" | "false" => false,
            "-1" | "1" | "true" => true,
            _ => anyhow::bail!("invalid Boolean {key}{value}"),
        };
        if let Some(previous) = parsed {
            ensure!(previous == current, "contradictory duplicate {key} values");
        }
        parsed = Some(current);
    }
    Ok(parsed.unwrap_or(false))
}

fn coords(lines: &[&str], key: &str, minimum: usize) -> Result<Vec<[f64; 2]>> {
    let (row, count) = lines
        .iter()
        .enumerate()
        .find_map(|(i, line)| line.strip_prefix(key).map(|count| (i, count.trim())))
        .with_context(|| format!("missing {key}"))?;
    let count: usize = count
        .parse()
        .with_context(|| format!("invalid {key} point count"))?;
    ensure!(
        count >= minimum && count <= lines.len().saturating_mul(2),
        "invalid {key} point count {count}"
    );
    parse_coords_at(lines, row, key, count)
}

fn optional_coords(lines: &[&str], key: &str) -> Result<Option<Vec<[f64; 2]>>> {
    let mut headers = lines
        .iter()
        .enumerate()
        .filter_map(|(i, line)| line.strip_prefix(key).map(|count| (i, count.trim())));
    let Some((row, count)) = headers.next() else {
        return Ok(None);
    };
    ensure!(headers.next().is_none(), "duplicate {key} section");
    let count: usize = count
        .parse()
        .with_context(|| format!("invalid {key} point count"))?;
    if count == 0 {
        return Ok(None);
    }
    ensure!(
        count <= lines.len().saturating_mul(2),
        "invalid {key} point count {count}"
    );
    Ok(Some(parse_coords_at(lines, row, key, count)?))
}

fn parse_coords_at(lines: &[&str], row: usize, key: &str, count: usize) -> Result<Vec<[f64; 2]>> {
    let mut points = Vec::with_capacity(count);
    for line in lines[row + 1..]
        .iter()
        .filter(|line| !line.trim().is_empty())
    {
        ensure!(line.is_ascii(), "{key}: non-ASCII coordinate row");
        let values: Vec<f64> = line
            .as_bytes()
            .chunks(16)
            .map(|chunk| std::str::from_utf8(chunk).unwrap_or_default().trim())
            .filter(|s| !s.is_empty())
            .map(parse_hec702_f64)
            .collect::<Result<_, _>>()
            .with_context(|| format!("{key}: invalid fixed-width coordinate"))?;
        ensure!(
            values.len().is_multiple_of(2) && values.iter().all(|v| v.is_finite()),
            "{key}: incomplete or non-finite coordinate row"
        );
        points.extend(values.as_chunks::<2>().0);
        ensure!(points.len() <= count, "{key}: too many coordinates");
        if points.len() == count {
            return Ok(points);
        }
    }
    anyhow::bail!(
        "{key}: expected {count} coordinates, found {}",
        points.len()
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn minimal_2d_geometry_text(extra_area_line: &str) -> String {
        format!(
            "\
Geom Title=SampleGeom
Program Version=7.0.2
Viewing Rectangle= 0 , 10 , 10 , 0
Storage Area=AreaA          ,5,5
Storage Area Is2D=-1
Storage Area 2D PointsPerimeterTime=01Jan2026 00:00:00
Storage Area Point Generation Data= , , 10, 10
Storage Area Mannings=0.04
{extra_area_line}
Storage Area Surface Line= 5
               0               0              10               0
              10              10               0              10
               0               0
"
        )
    }

    #[test]
    fn flow_area_reads_native_2d_locked_key() {
        let locked = Geometry::parse(
            &minimal_2d_geometry_text("2D Locked=-1"),
            Units::UsCustomary,
        )
        .unwrap();
        assert!(locked.areas[0].locked);

        let unlocked =
            Geometry::parse(&minimal_2d_geometry_text("2D Locked=0"), Units::UsCustomary).unwrap();
        assert!(!unlocked.areas[0].locked);

        let omitted = Geometry::parse(&minimal_2d_geometry_text(""), Units::UsCustomary).unwrap();
        assert!(!omitted.areas[0].locked);
        assert!(omitted.areas[0].cell_points.is_none());
    }

    #[test]
    fn flow_area_refuses_contradictory_or_invalid_duplicate_2d_locked() {
        let same_unlocked = Geometry::parse(
            &minimal_2d_geometry_text("2D Locked=0\n2D Locked=false"),
            Units::UsCustomary,
        )
        .unwrap();
        assert!(!same_unlocked.areas[0].locked);

        let same_locked = Geometry::parse(
            &minimal_2d_geometry_text("2D Locked=-1\n2D Locked=1"),
            Units::UsCustomary,
        )
        .unwrap();
        assert!(same_locked.areas[0].locked);

        for bad in [
            "2D Locked=0\n2D Locked=-1",
            "2D Locked=-1\n2D Locked=0",
            "2D Locked=0\n2D Locked=2",
        ] {
            let err = Geometry::parse(&minimal_2d_geometry_text(bad), Units::UsCustomary)
                .unwrap_err()
                .to_string();
            assert!(
                err.contains("2D Locked="),
                "expected 2D Locked= error for {bad:?}, got {err}"
            );
        }
    }

    #[test]
    fn flow_area_parses_optional_storage_area_2d_points() {
        let with_points = Geometry::parse(
            &minimal_2d_geometry_text(
                "Storage Area 2D Points= 3 \n               5               5              15               5\n              25               5",
            ),
            Units::UsCustomary,
        )
        .unwrap();
        assert_eq!(
            with_points.areas[0].cell_points.as_deref(),
            Some(&[[5.0, 5.0], [15.0, 5.0], [25.0, 5.0]][..])
        );

        let zero_points = Geometry::parse(
            &minimal_2d_geometry_text("Storage Area 2D Points= 0"),
            Units::UsCustomary,
        )
        .unwrap();
        assert!(zero_points.areas[0].cell_points.is_none());

        let dup_err = Geometry::parse(
            &minimal_2d_geometry_text(
                "Storage Area 2D Points= 1\n               5               5\nStorage Area 2D Points= 1\n               5               5",
            ),
            Units::UsCustomary,
        )
        .unwrap_err()
        .to_string();
        assert!(dup_err.contains("duplicate Storage Area 2D Points="));
    }
}
