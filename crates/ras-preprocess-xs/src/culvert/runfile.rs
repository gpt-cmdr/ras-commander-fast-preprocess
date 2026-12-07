//! The run file `.x##` that Ras.exe writes before preprocessing: the
//! preprocessor's plain-text input. RasProcess starts the
//! geometry preprocessor with the plan's `.p##.tmp.hdf` and the run-file
//! extension; the preprocessor never opens the `.g##` text.
//!
//! The culvert generator reads from it:
//! - **Job Control field 2**, the plan's `UNET WFX` (weir flow submergence
//!   decay exponent). It is weir-record word 9, applied as `s <- s^p` only
//!   when `1 < p < 1e38`.
//! - **The culvert internal sections** that Ras.exe has already built from
//!   the deck and the bounding sections: points, Manning stations, banks and
//!   ineffective areas. Fields are 8-character fixed-width
//!   values, read to binary32 as the preprocessor's own reader does.
//!
//! Every value is parsed from the fixed-width fields. A layout this reader
//! does not know (levees, a blocked-ineffective option, a short line) is
//! refused rather than guessed.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail, ensure};

use crate::IneffectiveBlock;

/// One section record of the run file (a cross section or a culvert
/// internal section).
#[derive(Clone, Debug)]
pub struct RunSection {
    pub points: Vec<[f32; 2]>,
    /// (station, n) pairs.
    pub manning: Vec<[f32; 2]>,
    pub banks: [f32; 2],
    pub ineffective: Vec<IneffectiveBlock>,
}

/// A culvert node: its upstream and downstream internal sections.
#[derive(Clone, Debug)]
pub struct RunCulvert {
    pub river: String,
    pub reach: String,
    pub station: String,
    pub internal: [RunSection; 2],
}

#[derive(Clone, Debug)]
pub struct RunFile {
    pub path: PathBuf,
    /// The Job Control fields, as written.
    pub job_control: Vec<String>,
    /// Culvert nodes keyed by (river, reach, river station), trimmed.
    pub culverts: HashMap<(String, String, String), RunCulvert>,
}

/// The run file beside a geometry HDF (`X.g01.hdf` -> `X.x##`), when exactly
/// one exists. The run file belongs to a plan, not to the geometry; when a
/// folder holds several, the caller must name it.
pub fn sibling(hdf_path: &Path) -> Result<Option<PathBuf>> {
    let Some(name) = hdf_path.file_name().and_then(|n| n.to_str()) else {
        return Ok(None);
    };
    let Some(project) = name.split('.').next() else {
        return Ok(None);
    };
    let dir = hdf_path.parent().unwrap_or(Path::new("."));
    let mut found = Vec::new();
    for entry in std::fs::read_dir(dir)? {
        let path = entry?.path();
        let Some(file) = path.file_name().and_then(|n| n.to_str()) else {
            continue;
        };
        let Some((stem, ext)) = file.rsplit_once('.') else {
            continue;
        };
        let ext = ext.as_bytes();
        if stem.eq_ignore_ascii_case(project)
            && ext.len() == 3
            && ext[0].eq_ignore_ascii_case(&b'x')
            && ext[1].is_ascii_digit()
            && ext[2].is_ascii_digit()
        {
            found.push(path);
        }
    }
    found.sort();
    match found.len() {
        0 => Ok(None),
        1 => Ok(found.pop()),
        _ => bail!(
            "{} run files beside {}; name the plan's run file",
            found.len(),
            hdf_path.display()
        ),
    }
}

/// `count` 8-character fields, 10 per line.
fn fields(lines: &mut std::slice::Iter<'_, &str>, count: usize) -> Result<Vec<f32>> {
    let mut out = Vec::with_capacity(count);
    while out.len() < count {
        let line = lines.next().context("run file ends inside a value list")?;
        for k in 0..10 {
            if out.len() == count {
                break;
            }
            let field = field(line, k);
            ensure!(
                !field.is_empty(),
                "blank field in a run-file value list: {line:?}"
            );
            out.push(
                field
                    .parse()
                    .with_context(|| format!("run-file value {field:?}"))?,
            );
        }
    }
    Ok(out)
}

/// Field `k` (0-based) of an 8-character fixed-width line, trimmed.
fn field(line: &str, k: usize) -> &str {
    let bytes = line.as_bytes();
    let a = (k * 8).min(bytes.len());
    let b = (k * 8 + 8).min(bytes.len());
    line.get(a..b).unwrap_or("").trim()
}

fn flag(text: &str) -> Result<bool> {
    match text {
        "T" => Ok(true),
        "F" => Ok(false),
        other => bail!("run-file flag {other:?}"),
    }
}

/// One section record, from its "1 F" line to the line after its
/// ineffective areas.
fn section(lines: &mut std::slice::Iter<'_, &str>) -> Result<RunSection> {
    let head = lines.next().context("run file ends before a section")?;
    ensure!(
        head.split_whitespace().collect::<Vec<_>>() == ["1", "F"],
        "unexpected section header {head:?}"
    );
    let count: usize = lines.next().context("point count")?.trim().parse()?;
    let values = fields(lines, 2 * count)?;
    let points = values.chunks(2).map(|p| [p[0], p[1]]).collect();
    let marker = lines.next().context("Manning marker")?;
    ensure!(
        marker.trim_end() == "Section - XS Manning's/Roughness Data",
        "unexpected line {marker:?}"
    );
    let header = lines.next().context("Manning header")?;
    let tokens: Vec<&str> = header.split_whitespace().collect();
    ensure!(
        tokens.len() == 4 && tokens[1] == "F" && tokens[2] == "F" && tokens[3] == "0",
        "Manning header {header:?} (only plain horizontal n is read)"
    );
    let n: usize = tokens[0].parse()?;
    let values = fields(lines, 2 * n)?;
    let manning = values.chunks(2).map(|p| [p[0], p[1]]).collect();
    let banks_line = lines.next().context("bank line")?;
    let banks = [field(banks_line, 6).parse()?, field(banks_line, 7).parse()?];
    let levees = lines.next().context("levee line")?;
    ensure!(
        levees.split_whitespace().collect::<Vec<_>>() == ["0", "0", "F"],
        "run-file section with levees ({levees:?})"
    );
    let ineffective_head = lines.next().context("ineffective header")?;
    let tokens: Vec<&str> = ineffective_head.split_whitespace().collect();
    ensure!(
        tokens.len() == 2 && tokens[1] == "F",
        "ineffective header {ineffective_head:?} (blocked ineffective areas are not read)"
    );
    let blocks: usize = tokens[0].parse()?;
    let mut ineffective = Vec::with_capacity(blocks);
    for _ in 0..blocks {
        let line = lines.next().context("ineffective area")?;
        ineffective.push(IneffectiveBlock {
            left: field(line, 0).parse()?,
            right: field(line, 1).parse()?,
            elevation: field(line, 2).parse()?,
            permanent: flag(field(line, 3))?,
        });
    }
    // The section's trailer (three values).
    let trailer = lines.next().context("section trailer")?;
    ensure!(
        trailer.split_whitespace().count() == 3,
        "section trailer {trailer:?}"
    );
    Ok(RunSection {
        points,
        manning,
        banks,
        ineffective,
    })
}

impl RunFile {
    pub fn read(path: &Path) -> Result<Self> {
        let text =
            std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
        let mut out = Self::parse(&text).with_context(|| format!("parsing {}", path.display()))?;
        out.path = path.to_path_buf();
        Ok(out)
    }

    pub fn parse(text: &str) -> Result<Self> {
        let all: Vec<&str> = text.lines().collect();
        ensure!(
            all.first().is_some_and(|l| l.starts_with("HEC-RAS 7.0.2")),
            "run file is not from HEC-RAS 7.0.2"
        );
        let mut job_control = None;
        // Node ranges of each river (Reach Boundaries).
        let mut rivers: Vec<(usize, usize, String)> = Vec::new();
        let mut culverts = HashMap::new();
        let mut node = 0usize;
        let mut lines = all.iter();
        let mut section_name = "";
        while let Some(line) = lines.next() {
            if let Some(name) = line.strip_prefix("Section - ") {
                section_name = name.trim_end();
                if section_name == "Job Control" {
                    let values = lines.next().context("Job Control line")?;
                    job_control = Some(
                        values
                            .split_whitespace()
                            .map(str::to_string)
                            .collect::<Vec<_>>(),
                    );
                }
                continue;
            }
            if section_name == "Reach Boundaries" {
                let tokens: Vec<&str> = line.split_whitespace().collect();
                if tokens.len() >= 6
                    && matches!(tokens[0], "T" | "F")
                    && matches!(tokens[1], "T" | "F")
                    && line.len() > 48
                {
                    let first: usize = tokens[2].parse()?;
                    let last: usize = tokens[3].parse()?;
                    let trimmed = line.trim_end();
                    let name = trimmed
                        .get(32..trimmed.len().saturating_sub(16))
                        .context("reach boundary name")?
                        .trim()
                        .to_string();
                    rivers.push((first, last, name));
                }
                continue;
            }
            if let Some(rest) = line.strip_prefix("NODE") {
                node += 1;
                let kind = rest.get(0..4).context("node type")?.trim();
                if kind != "2" {
                    continue;
                }
                let reach = rest.get(4..20).context("node reach")?.trim().to_string();
                let station = rest
                    .get(20..)
                    .and_then(|s| s.split_whitespace().next())
                    .context("node station")?
                    .to_string();
                let river = rivers
                    .iter()
                    .find(|(a, b, _)| *a <= node && node <= *b)
                    .map(|(_, _, name)| name.clone())
                    .with_context(|| format!("node {node} lies in no reach"))?;
                // Two header lines, then the two internal sections.
                lines.next().context("culvert header")?;
                let flags = lines.next().context("culvert flags")?;
                ensure!(
                    flags.split_whitespace().count() == 4,
                    "culvert flags {flags:?}"
                );
                let upstream = section(&mut lines)
                    .with_context(|| format!("culvert {reach} {station} upstream"))?;
                let downstream = section(&mut lines)
                    .with_context(|| format!("culvert {reach} {station} downstream"))?;
                let key = (river.clone(), reach.clone(), station.clone());
                ensure!(
                    !culverts.contains_key(&key),
                    "duplicate culvert node {key:?}"
                );
                culverts.insert(
                    key,
                    RunCulvert {
                        river,
                        reach,
                        station,
                        internal: [upstream, downstream],
                    },
                );
            }
        }
        Ok(Self {
            path: PathBuf::new(),
            job_control: job_control.context("run file has no Job Control")?,
            culverts,
        })
    }

    /// Job Control field 2: the plan's `UNET WFX`, weir-record word 9.
    pub fn weir_exponent(&self) -> Result<f32> {
        let field = self
            .job_control
            .get(1)
            .context("Job Control has no field 2")?;
        field
            .parse()
            .with_context(|| format!("Job Control field 2 {field:?}"))
    }

    /// The plan file that wrote this run file (`X.x01` -> `X.p01`), if it is
    /// beside it.
    pub fn plan_text(&self) -> Option<PathBuf> {
        let name = self.path.file_name()?.to_str()?;
        let (stem, ext) = name.rsplit_once('.')?;
        let digits = ext.get(1..)?;
        let dir = self.path.parent()?;
        [format!("{stem}.p{digits}"), format!("{stem}.P{digits}")]
            .into_iter()
            .map(|f| dir.join(f))
            .find(|p| p.is_file())
    }

    /// Weir-record word 9 for the culvert weir. The run file holds what
    /// Ras.exe wrote; when the plan text is beside it, its `UNET WFX` must
    /// equal it (a different value means a stale run file). A plan without
    /// the key behaves as `UNET WFX= 1`: Ras.exe writes field 2 = 1.
    pub fn checked_weir_exponent(&self) -> Result<f32> {
        let p = self.weir_exponent()?;
        if let Some(plan) = self.plan_text() {
            let text = std::fs::read_to_string(&plan)
                .with_context(|| format!("reading {}", plan.display()))?;
            let value = plan_weir_exponent(&text)?;
            ensure!(
                value == p,
                "{}: UNET WFX {value} but the run file holds {p} (stale run file?)",
                plan.display()
            );
        }
        Ok(p)
    }
}

pub(super) fn plan_weir_exponent(text: &str) -> Result<f32> {
    match text.lines().find_map(|line| line.strip_prefix("UNET WFX=")) {
        Some(value) => value.trim().parse().context("UNET WFX"),
        None => Ok(1.0),
    }
}
