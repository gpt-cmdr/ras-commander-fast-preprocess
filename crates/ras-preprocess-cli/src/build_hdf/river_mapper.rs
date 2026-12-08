//! River banks, edges, and cross-section interpolation surfaces from authored cuts.

#[cfg(test)]
use std::{env, fs, path::PathBuf};

use anyhow::{Context, Result, ensure};
#[cfg(test)]
use ras_commander_fast_preprocess_hdf::authored_geometry::authored_text;
use ras_commander_fast_preprocess_hdf::authored_geometry::river::River;
#[cfg(test)]
use ras_commander_fast_preprocess_stage4::h5write;
use ras_commander_fast_preprocess_stage4::h5write::{Attr, Dataset, File, H5Type, Storage};

#[cfg(test)]
use super::storage;
use super::{lc_hash::NativeHash, products::column};

mod banks;
mod curved;
mod laplace;
mod triangulation;

use triangulation::{Strip, xy};

type XY = [f64; 2];
type Section = [XY; 3];

struct Reach {
    centerline: Vec<XY>,
    sections: Vec<Cut>,
}

struct Cut {
    line: Vec<XY>,
    // Left bank, right bank, first profile station, last profile station.
    stations: [f32; 4],
}

impl Reach {
    fn from_river(river: &River) -> Self {
        let sections = river
            .sections
            .iter()
            .map(|section| {
                let [left, right] = section.banks;
                Cut {
                    line: section.cut_line.clone(),
                    stations: [
                        left,
                        right,
                        section.profile[0][0],
                        section.profile[section.profile.len() - 1][0],
                    ],
                }
            })
            .collect();
        Self {
            centerline: river.centerline.clone(),
            sections,
        }
    }

    #[cfg(test)]
    fn parse(text: &str) -> Result<Self> {
        Self::parse_sections(text, false)
    }

    #[cfg(test)]
    fn parse_sections(text: &str, lines_only: bool) -> Result<Self> {
        let lines = text.lines().collect::<Vec<_>>();
        ensure!(
            lines
                .iter()
                .filter(|line| line.starts_with("River Reach="))
                .count()
                == 1
                && lines.iter().all(|line| !line.starts_with("Junct Name=")),
            "schematic ribbon requires one reach without junctions"
        );
        let centerline = points(&lines, "Reach XY=")?;
        let mut nodes = lines
            .iter()
            .enumerate()
            .filter_map(|(i, line)| {
                let (key, data) = line.split_once('=')?;
                (key.trim_end() == "Type RM Length L Ch R").then_some((i, data))
            })
            .peekable();
        let mut sections = Vec::new();
        while let Some((begin, header)) = nodes.next() {
            if header.split(',').next().map(str::trim) != Some("1") {
                ensure!(lines_only, "ribbon witness accepts only cut records");
                continue;
            }
            let end = nodes.peek().map_or(lines.len(), |item| item.0);
            let block = &lines[begin + 1..end];
            let line = points(block, "XS GIS Cut Line=")?;
            let profile = pairs::<8, f32>(block, "#Sta/Elev=", |token| Ok(token.parse()?))?;
            let [left, right] = block
                .iter()
                .find_map(|line| line.strip_prefix("Bank Sta="))
                .context("missing bank stations")?
                .split(',')
                .map(|value| value.trim().parse())
                .collect::<Result<Vec<f32>, _>>()?
                .try_into()
                .map_err(|_| anyhow::anyhow!("expected two bank stations"))?;
            sections.push(Cut {
                line,
                stations: [
                    left,
                    right,
                    profile.first().context("empty profile")?[0],
                    profile.last().context("empty profile")?[0],
                ],
            });
        }
        Ok(Self {
            centerline,
            sections,
        })
    }
}

#[cfg(test)]
fn points(lines: &[&str], key: &str) -> Result<Vec<XY>> {
    let points = pairs::<16, f64>(lines, key, |token| {
        Ok(ras_commander_fast_preprocess_hdf::hec702_text_double::parse_hec702_f64(token)?)
    })?;
    ensure!(
        points.iter().flatten().all(|x| x.is_finite()),
        "nonfinite {key} coordinate"
    );
    Ok(points)
}

#[cfg(test)]
fn pairs<const WIDTH: usize, T>(
    lines: &[&str],
    key: &str,
    parse: impl Fn(&str) -> Result<T>,
) -> Result<Vec<[T; 2]>> {
    let (index, count) = lines
        .iter()
        .enumerate()
        .find_map(|(i, line)| line.strip_prefix(key).map(|s| (i, s)))
        .with_context(|| format!("missing {key}"))?;
    let count: usize = count.trim().parse()?;
    let mut out = Vec::new();
    for line in &lines[index + 1..] {
        if out.len() == count {
            break;
        }
        let data = line.trim_end().as_bytes();
        ensure!(
            data.len() % (2 * WIDTH) == 0,
            "invalid fixed-width {key} row"
        );
        for row in data.chunks_exact(2 * WIDTH) {
            let (a, b) = row.split_at(WIDTH);
            out.push([
                parse(str::from_utf8(a)?.trim())?,
                parse(str::from_utf8(b)?.trim())?,
            ]);
        }
    }
    ensure!(out.len() == count && count >= 2, "wrong {key} pair count");
    Ok(out)
}

const BANK: &str = "Geometry/River Bank Lines";
const EDGE: &str = "Geometry/River Edge Lines";
const SURFACE: &str = "Geometry/Cross Section Interpolation Surfaces";
const I32: H5Type = H5Type::Int {
    size: 4,
    signed: true,
};
const F32: H5Type = H5Type::Float { size: 4 };
const F64: H5Type = H5Type::Float { size: 8 };
const MISSING: [u8; 8] = 0xfff8_0000_0000_0000_u64.to_le_bytes();

fn delta(a: XY, b: XY) -> XY {
    [a[0] - b[0], a[1] - b[1]]
}

fn cross(a: XY, b: XY) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn distance(a: XY, b: XY) -> f64 {
    let [dx, dy] = delta(a, b);
    (dx * dx + dy * dy).sqrt()
}

fn intersect(a: XY, b: XY, c: XY, d: XY) -> Option<(f64, XY)> {
    let stream = delta(b, a);
    let cut = delta(d, c);
    let det = cross(stream, cut);
    if det == 0.0 {
        return None;
    }
    let from_stream = delta(c, a);
    let t = cross(from_stream, cut) / det;
    let u = cross(from_stream, stream) / det;
    if !(0.0..=1.0).contains(&t) || !(-1.0e-6..1.0 + 1.0e-6).contains(&u) {
        return None;
    }
    Some((t, [a[0] + t * stream[0], a[1] + t * stream[1]]))
}

fn ribbons(river: &Reach) -> Result<Vec<Section>> {
    let [a, b] = *river.centerline.as_slice() else {
        anyhow::bail!("schematic ribbon requires a two-vertex centerline");
    };
    let mut last_t = -1.0;
    let mut sections = Vec::new();
    for xs in &river.sections {
        let [left_bank, right_bank, low, high] = xs.stations;
        ensure!(
            low < high && left_bank == low && right_bank == high,
            "schematic ribbon requires banks at the cut-line ends"
        );
        let mut cut = xs.line.clone();
        cut.dedup();
        let [left, middle, right] = *cut.as_slice() else {
            anyhow::bail!("schematic ribbon requires one interior cut vertex");
        };
        let (t, center) = intersect(a, b, left, middle)
            .or_else(|| intersect(a, b, middle, right))
            .context("missing cut intersection")?;
        let width = distance(left, right);
        ensure!(
            width.is_finite()
                && width > 0.0
                && t > last_t
                && distance(center, middle) <= width * 1.0e-6
                && distance(left, center) > width * 1.0e-6
                && distance(right, center) > width * 1.0e-6,
            "schematic ribbon requires ordered cuts with a middle vertex on the centerline"
        );
        last_t = t;
        sections.push([left, center, right]);
    }
    ensure!(
        sections.len() >= 2,
        "schematic ribbon requires adjacent cuts"
    );
    Ok(sections)
}

fn triangles(up: &Section, down: &Section) -> [[i32; 3]; 4] {
    let (mut i, mut j) = (0, 0);
    std::array::from_fn(|_| {
        let edge = [i as i32, 3 + j as i32];
        let third =
            if j == 2 || (i < 2 && distance(up[i], down[j + 1]) > distance(down[j], up[i + 1])) {
                i += 1;
                i as i32
            } else {
                j += 1;
                3 + j as i32
            };
        [edge[0], edge[1], third]
    })
}

fn table(
    path: &str,
    name: &str,
    dtype: H5Type,
    shape: Vec<u64>,
    data: Vec<u8>,
    attrs: Vec<Attr>,
) -> Dataset {
    let fill = match dtype {
        I32 => i32::MIN.to_le_bytes().to_vec(),
        F64 => MISSING.to_vec(),
        _ => Vec::new(),
    };
    Dataset {
        name: format!("{path}/{name}"),
        dtype,
        shape: Some(shape),
        max_shape: None,
        data,
        fill,
        storage: Storage::default(),
        attrs,
    }
}

fn line_layers(path: &str, sides: &[Vec<XY>; 2]) -> Result<[Dataset; 3]> {
    let [left, right] = sides;
    let (nl, nr) = (i32::try_from(left.len())?, i32::try_from(right.len())?);
    let data = sides
        .iter()
        .flatten()
        .flatten()
        .flat_map(|x| x.to_le_bytes())
        .collect();
    Ok([
        table(
            path,
            "Polyline Info",
            I32,
            vec![2, 4],
            [0, nl, 0, 1, nl, nr, 1, 1]
                .into_iter()
                .flat_map(i32::to_le_bytes)
                .collect(),
            vec![
                column(
                    "Column",
                    &[
                        "Point Starting Index",
                        "Point Count",
                        "Part Starting Index",
                        "Part Count",
                    ],
                ),
                Attr::text("Feature Type", "Polyline"),
                Attr::text("Row", "Feature"),
            ],
        ),
        table(
            path,
            "Polyline Parts",
            I32,
            vec![2, 2],
            [0, nl, 0, nr]
                .into_iter()
                .flat_map(i32::to_le_bytes)
                .collect(),
            vec![
                column("Column", &["Point Starting Index", "Point Count"]),
                Attr::text("Row", "Part"),
            ],
        ),
        table(
            path,
            "Polyline Points",
            F64,
            vec![left.len() as u64 + right.len() as u64, 2],
            data,
            vec![column("Column", &["X", "Y"]), Attr::text("Row", "Points")],
        ),
    ])
}

fn tin_tables(sections: &[Section]) -> Result<[Dataset; 4]> {
    let strips = sections
        .windows(2)
        .map(|pair| {
            let [up, down] = [&pair[0], &pair[1]];
            let points = up
                .iter()
                .chain(down)
                .enumerate()
                .map(|(i, &[x, y])| [x, y, if i < 3 { 1.0 } else { 0.0 }, (i % 3) as f64 - 1.0])
                .collect();
            let triangles = triangles(up, down)
                .into_iter()
                .map(|t| t.map(|v| v as usize))
                .collect();
            (points, triangles)
        })
        .collect::<Vec<_>>();
    pack_tin(strips)
}

fn pack_tin(strips: Vec<Strip>) -> Result<[Dataset; 4]> {
    let (mut info, mut points, mut indices, mut areas) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let rows = strips.len() as u64;
    let (mut point_count, mut triangle_count) = (0_i32, 0_i32);
    for (vertices, triangles) in strips {
        let area: f64 = triangles
            .iter()
            .map(|&[a, b, c]| {
                let [a, b, c] = [xy(vertices[a]), xy(vertices[b]), xy(vertices[c])];
                cross(delta(b, a), delta(c, a)).abs() * 0.5
            })
            .sum();
        let area = area as f32;
        ensure!(
            area.is_finite() && area > 0.0,
            "invalid interpolation ribbon area"
        );
        let (pn, tn) = (
            i32::try_from(vertices.len())?,
            i32::try_from(triangles.len())?,
        );
        info.extend(
            [point_count, pn, triangle_count, tn]
                .into_iter()
                .flat_map(i32::to_le_bytes),
        );
        point_count = point_count
            .checked_add(pn)
            .context("packed TIN point count overflows")?;
        triangle_count = triangle_count
            .checked_add(tn)
            .context("packed triangle count overflows")?;
        points.extend(vertices.into_iter().flatten().flat_map(f64::to_le_bytes));
        for v in triangles.into_iter().flatten() {
            indices.extend(i32::try_from(v)?.to_le_bytes());
        }
        areas.extend(area.to_le_bytes());
    }
    Ok([
        table(
            SURFACE,
            "TIN Info",
            I32,
            vec![rows, 4],
            info,
            vec![
                column(
                    "Column",
                    &[
                        "Point Starting Index",
                        "Point Count",
                        "Triangle Starting Index",
                        "Triangle Count",
                    ],
                ),
                Attr::text("Feature Type", "TIN"),
                Attr::text("Row", "Feature"),
            ],
        ),
        table(
            SURFACE,
            "TIN Points",
            F64,
            vec![point_count as u64, 4],
            points,
            vec![
                column("Column", &["X", "Y", "Z", "M"]),
                Attr::text("Row", "Points"),
            ],
        ),
        table(
            SURFACE,
            "TIN Triangles",
            I32,
            vec![triangle_count as u64, 3],
            indices,
            vec![
                column("Column", &["Index0", "Index1", "Index2"]),
                Attr::text("Row", "Row"),
            ],
        ),
        table(SURFACE, "Areas", F32, vec![rows], areas, vec![]),
    ])
}

fn append_xy_hash(hash: &mut NativeHash, points: &[XY]) {
    let bytes = points
        .iter()
        .flat_map(|[x, y]| {
            x.to_le_bytes()
                .into_iter()
                .chain(y.to_le_bytes())
                .chain(MISSING)
                .chain(MISSING)
        })
        .collect::<Vec<_>>();
    hash.append(&bytes);
}

fn append_sections_hash(hash: &mut NativeHash, river: &Reach) {
    for section in &river.sections {
        append_xy_hash(hash, &section.line);
    }
    for field in 0..4 {
        let bytes = river
            .sections
            .iter()
            // Mapper stores profile-relative stations in the digest.
            .flat_map(|section| (section.stations[field] - section.stations[2]).to_le_bytes())
            .collect::<Vec<_>>();
        hash.append(&bytes);
    }
}

fn source_hashes(river: &Reach, banks: &[Vec<XY>; 2], edges: &[Vec<XY>; 2]) -> [[u8; 32]; 2] {
    let mut edge = NativeHash::default();
    let mut surface = NativeHash::default();
    append_sections_hash(&mut edge, river);
    append_xy_hash(&mut surface, &river.centerline);
    for line in banks.iter().chain(edges) {
        append_xy_hash(&mut surface, line);
    }
    append_sections_hash(&mut surface, river);
    surface.append(b"1.2");
    [edge.finish(), surface.finish()]
}

fn append_endpoint_ribbon(out: &mut File, river: &Reach) -> Result<()> {
    let sections = ribbons(river)?;
    let sides: [Vec<XY>; 2] = [
        sections.iter().map(|p| p[0]).collect(),
        sections.iter().map(|p| p[2]).collect(),
    ];
    // In the endpoint-bank layout the edge follows the bank. Use the
    // incoming bank segment's intersection with the cut rather than copying
    // its endpoint. That operation can change the last coordinate bit.
    let edges = [
        banks::edges_at_cut(&sides[0], river)?,
        banks::edges_at_cut(&sides[1], river)?,
    ];
    let [edge_hash, surface_hash] = source_hashes(river, &sides, &edges);
    let attrs = |hash: [u8; 32]| {
        vec![Attr::numbers(
            "Source Data Hash",
            H5Type::Bitfield8,
            hash.len(),
            hash.to_vec(),
        )]
    };
    out.group_attrs.extend([
        (EDGE.into(), attrs(edge_hash)),
        (SURFACE.into(), attrs(surface_hash)),
    ]);
    out.datasets.extend(line_layers(BANK, &sides)?);
    out.datasets.extend(line_layers(EDGE, &edges)?);
    out.datasets.extend(tin_tables(&sections)?);
    Ok(())
}

/// The endpoint-bank layout is also used by older schematic 1D projects.
pub(super) fn append_schematic(file: &mut File, river: &River) -> Result<()> {
    let reach = Reach::from_river(river);
    append_endpoint_ribbon(file, &reach)
}

#[test]
fn ribbon_triangle_order_and_area() -> Result<()> {
    let up = [[0.0, 1.0], [1.0, 1.0], [2.0, 1.0]];
    let down = [[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]];
    assert_eq!(
        triangles(&up, &down),
        [[0, 3, 4], [0, 4, 1], [1, 4, 5], [1, 5, 2]]
    );
    let [info, points, indices, areas] = tin_tables(&[up, down])?;
    assert_eq!(info.shape, Some(vec![1, 4]));
    assert_eq!(points.shape, Some(vec![6, 4]));
    assert_eq!(indices.shape, Some(vec![4, 3]));
    assert_eq!(areas.data, 2.0_f32.to_le_bytes());
    assert_eq!(
        intersect([1.0, 2.0], [1.0, -1.0], up[0], up[1]),
        Some((1.0 / 3.0, up[1]))
    );
    assert!(intersect([1.0, 2.0], [1.0, -1.0], [0.0, 1.0], [0.0, 0.0]).is_none());
    Ok(())
}

/// The English-unit geometry needs the fixed Mapper filter tolerance used
/// by the qualified kernels. Native uses the extent's diagonal.
fn check_extent(reach: &Reach) -> Result<()> {
    let mut min = [f64::INFINITY; 2];
    let mut max = [f64::NEG_INFINITY; 2];
    for p in reach
        .centerline
        .iter()
        .chain(reach.sections.iter().flat_map(|xs| &xs.line))
    {
        for axis in 0..2 {
            min[axis] = min[axis].min(p[axis]);
            max[axis] = max[axis].max(p[axis]);
        }
    }
    let nominal_length = distance(max, min);
    ensure!(
        nominal_length.is_finite() && nominal_length * 0.0001 >= 0.1,
        "authored cut and reach extents are below the qualified Mapper tolerance"
    );
    Ok(())
}

pub(super) fn append(file: &mut File, river: &River) -> Result<()> {
    let reach = Reach::from_river(river);
    check_extent(&reach)?;
    append_layers(file, &reach, true, true)
}

fn append_layers(
    file: &mut File,
    reach: &Reach,
    include_edges: bool,
    include_tin: bool,
) -> Result<()> {
    let sides = banks::compile(reach)?;
    file.datasets.extend(line_layers(BANK, &sides)?);
    if include_edges || include_tin {
        let edges = banks::compile_edges(reach, &sides)?;
        if include_tin {
            file.datasets
                .extend(pack_tin(curved::compile(reach, &sides, &edges)?)?);
        }
        let [edge, surface] = source_hashes(reach, &sides, &edges);
        file.datasets.extend(line_layers(EDGE, &edges)?);
        for (path, hash) in [(EDGE, edge), (SURFACE, surface)] {
            file.group_attrs.push((
                path.into(),
                vec![Attr::numbers(
                    "Source Data Hash",
                    H5Type::Bitfield8,
                    hash.len(),
                    hash.to_vec(),
                )],
            ));
        }
    }
    Ok(())
}

#[test]
fn write_authored_ribbon_witness() -> Result<()> {
    let Some(geom) = env::var_os("RAS_PREPROCESS_C3_RIBBON_GEOMETRY").map(PathBuf::from) else {
        return Ok(());
    };
    let out = PathBuf::from(
        env::var_os("RAS_PREPROCESS_C3_RIBBON_OUTPUT").context("missing ribbon output path")?,
    );
    let lines_only = env::var_os("RAS_PREPROCESS_C3_BANKS_ONLY").is_some();
    let river = Reach::parse_sections(&authored_text(&geom)?, lines_only)?;
    let candidate = if lines_only {
        let mut candidate = File::default();
        append_layers(
            &mut candidate,
            &river,
            env::var_os("RAS_PREPROCESS_C3_WITH_EDGES").is_some(),
            false,
        )?;
        storage::apply(&mut candidate)?;
        candidate
    } else {
        let mut candidate = File::default();
        append_endpoint_ribbon(&mut candidate, &river)?;
        storage::apply(&mut candidate)?;
        candidate
    };
    let data = h5write::encode_native_geometry(&candidate)?;
    use std::io::Write as _;
    fs::File::create_new(out)?.write_all(&data)?;
    Ok(())
}

#[test]
fn source_hash_is_invariant_to_profile_station_origin() {
    let line = vec![[0.0, 1.0], [3.0, 1.0]];
    let reach = |stations| Reach {
        centerline: vec![[1.5, 2.0], [1.5, 0.0]],
        sections: vec![Cut {
            line: line.clone(),
            stations,
        }],
    };
    let lines = [vec![[0.0, 1.0], [0.0, 0.0]], vec![[3.0, 1.0], [3.0, 0.0]]];
    assert_eq!(
        source_hashes(&reach([32.0, 48.0, 16.0, 64.0]), &lines, &lines),
        source_hashes(&reach([16.0, 32.0, 0.0, 48.0]), &lines, &lines),
    );
}

#[test]
fn pinned_mapper_source_hashes() -> Result<()> {
    let Some(geom) = env::var_os("RAS_PREPROCESS_C3_HASH_GEOMETRY") else {
        return Ok(());
    };
    let reference =
        env::var_os("RAS_PREPROCESS_C3_HASH_REFERENCE").context("missing source hash reference")?;
    let river = Reach::parse(&authored_text(&PathBuf::from(geom))?)?;
    let hdf = ras_commander_fast_preprocess_hdf::GeometryHdf::open(PathBuf::from(reference))?;
    let read_lines = |path: &str| -> Result<[Vec<XY>; 2]> {
        let group = hdf.file().group(path)?;
        let features = group.dataset("Polyline Info")?.read_array::<i32>()?;
        let points = group.dataset("Polyline Points")?.read_array::<f64>()?;
        ensure!(
            features.shape() == [2, 4] && points.shape().get(1) == Some(&2),
            "invalid line layout"
        );
        let packed = points
            .as_slice()
            .context("line vertices must be contiguous")?
            .as_chunks::<2>()
            .0;
        let feature = |index| -> Result<Vec<XY>> {
            let start = usize::try_from(features[[index, 0]])?;
            let count = usize::try_from(features[[index, 1]])?;
            Ok(packed
                .get(start..start.checked_add(count).context("line range overflow")?)
                .context("line range outside point table")?
                .to_vec())
        };
        Ok([feature(0)?, feature(1)?])
    };
    // The edge digest depends only on authored cross sections. Pinned bank
    // and edge features isolate the serialization of the separate surface digest.
    let hashes = source_hashes(&river, &read_lines(BANK)?, &read_lines(EDGE)?);
    for (path, actual) in [EDGE, SURFACE].into_iter().zip(hashes) {
        let attributes = hdf.file().group(path)?.attributes()?;
        let expected = attributes
            .iter()
            .find(|attribute| attribute.name == "Source Data Hash")
            .context("missing pinned Source Data Hash")?;
        assert_eq!(actual.as_slice(), expected.raw_data.as_slice(), "{path}");
    }
    Ok(())
}
