mod complete;
mod dates;
mod lc_hash;
mod mixed;
mod placeholder;
mod products;
mod sa_scaffold;
mod storage;

mod one_d;
mod river_mapper;

#[cfg(test)]
mod sa_witness;

// Carrier-free geometry preparation from authored inputs and a validated mesh.

use std::path::{Path, PathBuf};

use anyhow::{Context, Result, ensure};
use clap::{Args as ClapArgs, Parser};
use jiff::{Timestamp, tz::TimeZone};
use ras_commander_fast_preprocess_hdf::{
    GeometryHdf,
    authored_geometry::{Geometry, Project, storage_area::StorageArea},
    mapper::{Layer, LayerKind, MapperProject},
    mesh_handoff::MeshHdf,
    resolve_reference,
};
use ras_commander_fast_preprocess_stage4::{
    h5write::{self, Attr, File},
    scaffold,
};
use serde_json::json;

use crate::{Common, all, scope};

/// The topology input is independent of the hydraulic output layout.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, clap::ValueEnum)]
enum Target {
    #[value(name = "6.6")]
    Legacy66,
    #[default]
    #[value(name = "7.0.2")]
    V702,
}

#[derive(Debug, Clone, ClapArgs)]
pub struct Args {
    /// Authored HEC-RAS project file.
    #[arg(long)]
    prj: PathBuf,
    /// Authored text geometry file.
    #[arg(long)]
    geom: PathBuf,
    /// RAS Mapper project and its layer declarations. Required for 2D.
    #[arg(long)]
    rasmap: Option<PathBuf>,
    /// HEC-RAS 7.0.2 mesh-only handoff. Required for 2D.
    #[arg(long)]
    mesh_hdf: Option<PathBuf>,
    /// Target geometry format. 6.6 supports qualified US Customary 2D geometries only.
    #[arg(long, value_enum, default_value = "7.0.2")]
    target_ras_version: Target,
    /// New geometry HDF file.
    #[arg(long)]
    out_hdf: PathBuf,
    /// Terrain layer name or filename declared in the RAS Mapper project.
    #[arg(long)]
    terrain: Option<String>,
    /// Land-cover layer name or filename declared in the RAS Mapper project.
    #[arg(long)]
    land_cover: Option<String>,
    /// Infiltration layer name or filename declared in the RAS Mapper project.
    /// When both `--infiltration` and `--no-infiltration` are omitted, a single
    /// infiltration layer declared in the project `.rasmap` is auto-discovered
    /// even if this specific geometry does not use it (pass `--no-infiltration`
    /// to omit).
    #[arg(long, conflicts_with = "no_infiltration")]
    infiltration: Option<String>,
    /// Disable automatic infiltration layer discovery from `.rasmap` so a
    /// geometry can be built without infiltration even when `.rasmap` declares one.
    #[arg(long, conflicts_with = "infiltration")]
    no_infiltration: bool,
    /// Percent-impervious layer name or filename declared in RAS Mapper.
    #[arg(long)]
    percent_impervious: Option<String>,
    /// Sediment bed material layer name or filename declared in RAS Mapper.
    #[arg(long)]
    sediment_bed: Option<String>,
    /// Soil layer name or filename declared in RAS Mapper.
    #[arg(long)]
    soil: Option<String>,
    /// IANA zone for local timestamps. Defaults to the host time zone.
    #[arg(long, value_name = "IANA_ZONE")]
    local_tz: Option<String>,
    /// Override generated date fields, including raster file dates (DDMMMYYYY HH:MM:SS).
    #[arg(long)]
    timestamp: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct AutoDiscoveredInfiltration {
    pub(super) name: String,
    pub(super) filename: String,
}

/// A preview of the intermediate geometry always stays in memory.
struct Input {
    hdf: File,
    calibration_hashes: Vec<[u8; 32]>,
    geometry: Geometry,
    units: ras_commander_fast_preprocess_hdf::authored_geometry::Units,
    auto_discovered_infiltration: Option<AutoDiscoveredInfiltration>,
}

fn refusal(message: String) -> anyhow::Error {
    scope::Refused {
        message: format!("refused: {message} (nothing was written)"),
        report: json!({
            "status": "refused",
            "command": "build-hdf",
            "wrote": false,
            "refused": { "reason": message },
        }),
    }
    .into()
}

fn directory(path: &Path) -> &Path {
    path.parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."))
}

fn anchor_path(path: &Path, cwd: &Path) -> PathBuf {
    if path.is_absolute() {
        path.to_path_buf()
    } else {
        cwd.join(path)
    }
}

impl Args {
    /// Anchor relative input and output CLI paths against the current working
    /// directory so parent-relative (`../`) references inside `.rasmap` and
    /// layer HDFs resolve reliably even for bare filenames like `Model.rasmap`.
    fn anchored_to_cwd(&self) -> Result<Self> {
        let cwd = std::env::current_dir().context("reading current working directory")?;
        Ok(self.anchored_with_cwd(&cwd))
    }

    fn anchored_with_cwd(&self, cwd: &Path) -> Self {
        let mut anchored = self.clone();
        anchored.prj = anchor_path(&self.prj, cwd);
        anchored.geom = anchor_path(&self.geom, cwd);
        anchored.rasmap = self.rasmap.as_deref().map(|p| anchor_path(p, cwd));
        anchored.mesh_hdf = self.mesh_hdf.as_deref().map(|p| anchor_path(p, cwd));
        anchored.out_hdf = anchor_path(&self.out_hdf, cwd);
        anchored
    }
}

fn project_geometry(project: &Project, geom: &Path) -> Result<()> {
    let geom_ext = geom
        .extension()
        .and_then(|e| e.to_str())
        .context("missing geometry number")?;
    ensure!(
        project
            .geometry_files
            .contains(&geom_ext.to_ascii_lowercase()),
        "geometry {} is not listed in the authored project",
        geom.display()
    );
    Ok(())
}

fn mapper_geometry(mapper: &MapperProject, geom: &Path) -> Result<()> {
    let expected_hdf = format!(
        "{}.hdf",
        geom.file_name()
            .context("missing geometry filename")?
            .to_string_lossy()
    );
    ensure!(
        mapper.geometry_files.iter().any(|f| f
            .rsplit(['/', '\\'])
            .next()
            .is_some_and(|filename| filename.eq_ignore_ascii_case(&expected_hdf))),
        "geometry is not listed in the RAS Mapper project"
    );
    Ok(())
}

fn prepare_geometry(
    args: &Args,
    authored: &str,
    storage_area: Option<StorageArea>,
    mixed_river: bool,
    zone: &TimeZone,
    now: Timestamp,
) -> Result<Input> {
    let mesh_hdf = args
        .mesh_hdf
        .as_deref()
        .context("2D build-hdf requires --mesh-hdf")?;
    let rasmap = args
        .rasmap
        .as_deref()
        .context("2D build-hdf requires --rasmap")?;
    let project = Project::read(&args.prj)?;
    project_geometry(&project, &args.geom)?;
    let legacy = args.target_ras_version == Target::Legacy66;
    if legacy {
        ensure!(
            project.units != ras_commander_fast_preprocess_hdf::authored_geometry::Units::Si,
            "HEC-RAS 6.6 cold builds require US Customary units"
        );
    }
    let storage_name = storage_area.as_ref().map(|area| area.name.as_str());
    let mut geometry = if legacy {
        Geometry::parse_legacy_66(authored, project.units, storage_name)
    } else {
        Geometry::parse_with_storage(authored, project.units, storage_name)
    }
    .with_context(|| format!("parsing {}", args.geom.display()))?;
    let mapper = if mixed_river {
        MapperProject::read_mixed_river(rasmap)?
    } else {
        MapperProject::read(rasmap)?
    };
    if mixed_river {
        ensure!(
            geometry.areas.len() == 1 && geometry.connections.is_empty(),
            "mixed geometry requires exactly one 2D area and no SA/2D connections"
        );
        ensure!(
            crate::storage_associations::projected_sampling_units(
                Some(project.units.hdf_name()),
                mapper.projection.as_deref(),
                false,
            ),
            "mixed geometry requires a projected US survey foot coordinate system"
        );
    }
    if storage_area.is_some() {
        ensure!(
            crate::storage_associations::projected_sampling_units(
                Some("US Customary"),
                mapper.projection.as_deref(),
                false,
            ),
            "storage areas require a projected US survey foot geometry"
        );
        ensure!(
            geometry.areas.len() == 1,
            "storage areas require one qualified 2D flow area"
        );
        // The same-area weir layout also carries Manning regions on the 2D mesh.
        // Storage-area association tables still go through the storage scope checks.
        ensure!(
            geometry
                .connections
                .iter()
                .any(|c| c.upstream == c.downstream)
                || (geometry.land_cover.regions.is_empty() && geometry.land_cover.base.is_empty()),
            "storage-area land-cover calibration overrides are unqualified"
        );
    }
    mapper_geometry(&mapper, &args.geom)?;
    let area_names = geometry
        .areas
        .iter()
        .map(|a| a.name.clone())
        .collect::<Vec<_>>();
    let mesh = MeshHdf::open_native_702(mesh_hdf, &area_names)?;
    let mut hdf = if legacy {
        scaffold::compile_legacy_66(&project, &geometry, &mesh, mapper.projection.as_deref())?
    } else {
        scaffold::compile(&project, &geometry, &mesh, mapper.projection.as_deref())?
    };
    ensure!(
        storage_area.is_some() || geometry.connections.len() <= 1,
        "multiple connections require the qualified storage-area layout"
    );
    let primary_storage = storage_area.as_ref().map(|area| area.name.clone());
    if let Some(area) = storage_area {
        sa_scaffold::append(&mut hdf, area)?;
    }
    if !geometry.connections.is_empty() {
        use ras_commander_fast_preprocess_stage4::connection_hdf;

        let modified = dates::file_mtime(&args.geom)?;
        for connection in &mut geometry.connections {
            dates::clamp_structure_edit(&mut connection.edited, modified, zone, now)?;
            ensure!(
                area_names.contains(&connection.downstream)
                    && (primary_storage.as_ref() == Some(&connection.upstream)
                        || area_names.contains(&connection.upstream)),
                "connection endpoints must name authored areas"
            );
        }
        let node = i32::try_from(area_names.len() + 1 + usize::from(primary_storage.is_some()))?;
        connection_hdf::append_many(
            &mut hdf,
            &geometry.connections,
            node,
            primary_storage.as_deref(),
        )?;
        if !legacy {
            add_weir_connectivity(&mut hdf, &args.geom)?;
        }
    }
    let auto_discovered_infiltration = add_bindings(&mut hdf, &mapper, args)?;
    let layer_classes = bound_layer(&hdf, "Land Cover")
        .map(|reference| {
            let path = resolve_reference(directory(&args.out_hdf), reference)?;
            let layer = ras_commander_fast_preprocess_terrain::stage2::PlainLayer::open(&path)?;
            Ok::<_, anyhow::Error>(layer.layer.classification.names)
        })
        .transpose()?;
    if !geometry.land_cover.regions.is_empty() {
        let source = GeometryHdf::from_bytes(&args.out_hdf, &h5write::encode(&hdf))?;
        let regions =
            ras_commander_fast_preprocess_terrain::regions::compute_land_cover_regions_from_text(
                &source,
                &geometry.land_cover,
            )?
            .context("authored calibration regions were not compiled")?;
        products::add_authored_regions(&mut hdf, &regions)?;
    }
    // A bound 6.6 material layer includes its calibration table even when
    // every class inherits its unmodified roughness from the layer.
    let base_table = (legacy || primary_storage.is_some()) && layer_classes.is_some();
    if geometry.land_cover.regions.is_empty()
        && (base_table || !geometry.land_cover.base.is_empty())
    {
        let mut classes = if let Some(names) = &layer_classes {
            names.clone()
        } else {
            std::iter::once(String::new())
                .chain(
                    geometry
                        .land_cover
                        .base
                        .iter()
                        .filter(|(name, _)| !name.is_empty())
                        .map(|(name, _)| name.clone()),
                )
                .collect()
        };
        for (name, _) in &geometry.land_cover.base {
            if !classes.contains(name) {
                classes.push(name.clone());
            }
        }
        products::add_base_calibration(&mut hdf, &geometry.land_cover.base, &classes)?;
    }
    let calibration_hashes = if let Some(classes) = layer_classes.as_deref() {
        lc_hashes(&hdf, &geometry, classes)?
    } else {
        Vec::new()
    };
    Ok(Input {
        hdf,
        calibration_hashes,
        geometry,
        units: project.units,
        auto_discovered_infiltration,
    })
}

fn lc_hashes(file: &File, geometry: &Geometry, classes: &[String]) -> Result<Vec<[u8; 32]>> {
    // When upgrading 5.0x text, 6.6 hashes the class names with an
    // unspecified base array even when the final calibration table contains
    // saved values. This affects completion metadata, never Manning's n.
    if scaffold::is_legacy_66(file) && geometry.program_version.starts_with("5.0") {
        let hash = lc_hash::calibration_hash(file, &geometry.land_cover, classes, false)?;
        return Ok(vec![hash; geometry.areas.len()]);
    }
    let saved = lc_hash::calibration_hash(file, &geometry.land_cover, classes, true)?;
    if geometry.areas.len() == 1 {
        return Ok(vec![saved]);
    }
    let unspecified = lc_hash::calibration_hash(file, &geometry.land_cover, classes, false)?;
    if saved == unspecified {
        return Ok(vec![saved; geometry.areas.len()]);
    }
    // For the qualified two-area gated-weir layout the first area uses the
    // authored base calibration. The following area hashes the class names
    // with an unspecified base array. This affects completion metadata only.
    ensure!(
        geometry.areas.len() == 2
            && geometry.connections.len() == 1
            && geometry.land_cover.regions.is_empty()
            && geometry
                .areas
                .iter()
                .all(|area| !area.composite_land_cover && !area.multiple_face_manning),
        "land-cover completion hashes are unqualified for this multi-area layout"
    );
    Ok(vec![saved, unspecified])
}

fn bound_layer<'a>(file: &'a File, label: &str) -> Option<&'a str> {
    let attribute = format!("{label} Filename");
    file.group_attrs
        .iter()
        .find(|(path, _)| path == "Geometry")?
        .1
        .iter()
        .find_map(|a| {
            if a.name == attribute
                && let h5write::Values::Bytes(bytes) = &a.values
            {
                return std::str::from_utf8(bytes).ok().filter(|s| !s.is_empty());
            }
            None
        })
}

fn explicit_layer<'a>(
    mapper: &'a MapperProject,
    label: &str,
    kind: LayerKind,
    value: &str,
) -> Result<&'a Layer> {
    let mut matches = mapper
        .layers
        .iter()
        .filter(|l| l.kind == kind && (l.name == value || l.filename == value));
    let result = matches
        .next()
        .with_context(|| format!("{label} layer {value:?} is not declared in RAS Mapper"))?;
    ensure!(
        matches.next().is_none(),
        "{label} layer {value:?} is ambiguous"
    );
    Ok(result)
}

/// Remove a Windows verbatim path prefix (`\\?\` or `\\?\UNC\`) so extended
/// device syntax never leaks into stored HDF `* Filename` attributes.
fn strip_verbatim_prefix(path: &str) -> std::borrow::Cow<'_, str> {
    if let Some(unc) = path.strip_prefix(r"\\?\UNC\") {
        std::borrow::Cow::Owned(format!(r"\\{unc}"))
    } else if let Some(rest) = path.strip_prefix(r"\\?\") {
        std::borrow::Cow::Borrowed(rest)
    } else {
        std::borrow::Cow::Borrowed(path)
    }
}

fn is_absolute_reference(raw: &str) -> bool {
    let bytes = raw.as_bytes();
    raw.starts_with('/')
        || raw.starts_with(r"\\")
        || (bytes.len() >= 3
            && bytes[0].is_ascii_alphabetic()
            && bytes[1] == b':'
            && matches!(bytes[2], b'\\' | b'/'))
}

fn canonical_clean(path: &Path) -> Result<PathBuf> {
    let canonical = std::fs::canonicalize(path)?;
    match canonical.to_str() {
        Some(text) => Ok(PathBuf::from(strip_verbatim_prefix(text).into_owned())),
        None => Ok(canonical),
    }
}

fn same_canonical_path(left: &Path, right: &Path) -> bool {
    #[cfg(windows)]
    {
        match (left.to_str(), right.to_str()) {
            (Some(a), Some(b)) => a.eq_ignore_ascii_case(b),
            _ => left == right,
        }
    }
    #[cfg(not(windows))]
    {
        left == right
    }
}

fn component_eq(left: &std::path::Component<'_>, right: &std::path::Component<'_>) -> bool {
    #[cfg(windows)]
    {
        match (left.as_os_str().to_str(), right.as_os_str().to_str()) {
            (Some(a), Some(b)) => a.eq_ignore_ascii_case(b),
            _ => left == right,
        }
    }
    #[cfg(not(windows))]
    {
        left == right
    }
}

/// Compute a HEC-RAS backslash-separated relative path from `base_dir` to
/// `target`. Returns `None` if the two paths live on different filesystem roots
/// (e.g., distinct drive letters or UNC shares) or contain non-UTF-8 segments.
fn relative_windows_path(base_dir: &Path, target: &Path) -> Option<String> {
    use std::path::Component;

    let base_parts: Vec<Component<'_>> = base_dir
        .components()
        .filter(|c| !matches!(c, Component::CurDir))
        .collect();
    let target_parts: Vec<Component<'_>> = target
        .components()
        .filter(|c| !matches!(c, Component::CurDir))
        .collect();

    let mut common = 0usize;
    while common < base_parts.len()
        && common < target_parts.len()
        && component_eq(&base_parts[common], &target_parts[common])
    {
        common += 1;
    }

    // Any unmatched Prefix or RootDir means the two paths do not share a root.
    let has_root_or_prefix =
        |c: &Component<'_>| matches!(c, Component::Prefix(_) | Component::RootDir);
    if base_parts[common..].iter().any(has_root_or_prefix)
        || target_parts[common..].iter().any(has_root_or_prefix)
    {
        return None;
    }

    let mut segments: Vec<String> = Vec::new();
    let mut went_up = false;
    for comp in &base_parts[common..] {
        match comp {
            Component::Normal(_) => {
                segments.push("..".to_string());
                went_up = true;
            }
            Component::ParentDir => return None,
            Component::CurDir | Component::RootDir | Component::Prefix(_) => {}
        }
    }
    if !went_up {
        segments.push(".".to_string());
    }
    for comp in &target_parts[common..] {
        match comp {
            Component::Normal(part) => segments.push(part.to_str()?.to_string()),
            Component::ParentDir => segments.push("..".to_string()),
            Component::CurDir | Component::RootDir | Component::Prefix(_) => {}
        }
    }
    Some(segments.join(r"\"))
}

/// Choose the `* Filename` attribute stored inside `--out-hdf`, then verify
/// before writing that resolving that stored reference from `--out-hdf`'s
/// parent directory as typed round-trips to the exact same canonical file.
///
/// - When `.rasmap` and `--out-hdf` share the same directory (or when `.rasmap`
///   uses an absolute reference), keep the `.rasmap` spelling verbatim (minus any
///   Windows `\\?\` verbatim prefix).
/// - When `.rasmap` lives in a different directory than `--out-hdf`, rebase
///   relative paths cleanly against `--out-hdf`'s parent directory so the written
///   geometry HDF resolves every raster relative to itself, refusing fail-closed
///   if the two directories do not share a filesystem root or if a symlinked /
///   junctioned output directory would cause lexical `..` resolution to open a
///   different or missing file.
fn stored_binding_reference(
    label: &str,
    raw_filename: &str,
    map_dir: &Path,
    out_dir: &Path,
    resolved_source: &Path,
) -> Result<String> {
    let raw = strip_verbatim_prefix(raw_filename);
    let canon_source = canonical_clean(resolved_source)
        .with_context(|| format!("resolving {label} file {}", resolved_source.display()))?;
    let reference = if is_absolute_reference(&raw) {
        raw.into_owned()
    } else {
        let canon_map = canonical_clean(map_dir)
            .with_context(|| format!("resolving .rasmap directory {}", map_dir.display()))?;
        let canon_out = canonical_clean(out_dir)
            .with_context(|| format!("output directory {} does not exist", out_dir.display()))?;
        if same_canonical_path(&canon_map, &canon_out) {
            raw.into_owned()
        } else {
            relative_windows_path(&canon_out, &canon_source).with_context(|| {
                format!(
                    "cannot rebase {label} relative path {raw:?} from {} to output directory {} on a different filesystem root; write --out-hdf on the same volume or use an absolute path in .rasmap",
                    canon_map.display(),
                    canon_out.display()
                )
            })?
        }
    };
    let round_trip = resolve_reference(out_dir, &reference)?;
    let canon_round_trip = canonical_clean(&round_trip).with_context(|| {
        format!(
            "{label} binding {reference:?} does not resolve from output directory {} to {}",
            out_dir.display(),
            canon_source.display()
        )
    })?;
    ensure!(
        same_canonical_path(&canon_round_trip, &canon_source),
        "{label} binding {reference:?} resolves from output directory {} to {} instead of selected source {}",
        out_dir.display(),
        canon_round_trip.display(),
        canon_source.display()
    );
    Ok(reference)
}

/// Read only a RAS Mapper classification layer's root `LC Type` attribute without
/// decoding or validating its datasets, keeping HDF read errors distinct from a
/// valid file that omits `LC Type`.
fn classification_lc_type(path: &Path) -> Result<Option<String>> {
    ras_commander_fast_preprocess_hdf::landcover::ClassificationLayerFile::read_lc_type(path)
        .map_err(Into::into)
}

fn layer_filename_stem(layer: &Layer) -> &str {
    let base = layer
        .filename
        .trim()
        .rsplit(['/', '\\'])
        .next()
        .unwrap_or("");
    Path::new(base)
        .file_stem()
        .and_then(|s| s.to_str())
        .map(str::trim)
        .unwrap_or("")
}

fn has_infiltration_name(layer: &Layer) -> bool {
    layer.name.to_ascii_lowercase().contains("infiltration")
        || layer_filename_stem(layer)
            .to_ascii_lowercase()
            .contains("infiltration")
}

/// Plain `Soils` virtual-dependency layers are excluded when ruling out missing
/// classification files during infiltration auto-discovery.
fn is_plain_soils_layer(layer: &Layer) -> bool {
    if has_infiltration_name(layer) {
        return false;
    }
    let is_soils = |s: &str| {
        let trimmed = s.trim();
        trimmed.eq_ignore_ascii_case("soils") || trimmed.eq_ignore_ascii_case("soil")
    };
    is_soils(&layer.name) || is_soils(layer_filename_stem(layer))
}

/// Identify whether a RAS Mapper classification layer is an infiltration layer
/// (by root HDF `LC Type` when the file is readable, or by name/filename stem when
/// `LC Type` is absent). Missing or unreadable/corrupt declared classification files
/// that cannot be ruled out as plain `Soils` (and are not already selected for another
/// binding) fail closed so custom-named infiltration layers are never silently skipped.
fn is_infiltration_candidate(map_dir: &Path, layer: &Layer) -> Result<bool> {
    let source = resolve_reference(map_dir, &layer.filename)?;
    if source.is_file() {
        return match classification_lc_type(&source) {
            Ok(Some(lc_type)) => Ok(lc_type.to_ascii_lowercase().starts_with("infiltration")),
            Ok(None) => Ok(has_infiltration_name(layer)),
            Err(_) if is_plain_soils_layer(layer) => Ok(false),
            Err(error) => {
                if has_infiltration_name(layer) {
                    Ok(true)
                } else {
                    Err(error).with_context(|| {
                        format!(
                            "reading classification layer {:?} at {}; cannot determine whether it is an infiltration layer without --infiltration",
                            layer.name,
                            source.display()
                        )
                    })
                }
            }
        };
    }
    if has_infiltration_name(layer) {
        return Ok(true);
    }
    if is_plain_soils_layer(layer) {
        return Ok(false);
    }
    anyhow::bail!(
        "Classification layer {:?} is missing at {}; cannot determine whether it is an infiltration layer without --infiltration",
        layer.name,
        source.display()
    );
}

fn add_bindings(
    hdf: &mut File,
    mapper: &MapperProject,
    args: &Args,
) -> Result<Option<AutoDiscoveredInfiltration>> {
    let terrains = mapper
        .layers
        .iter()
        .filter(|l| l.kind == LayerKind::Terrain)
        .collect::<Vec<_>>();
    let terrain = match args.terrain.as_deref() {
        Some(value) => explicit_layer(mapper, "Terrain", LayerKind::Terrain, value)?,
        None => match terrains.as_slice() {
            [layer] => layer,
            _ => anyhow::bail!("choose an unambiguous terrain with --terrain"),
        },
    };
    let mut bindings = vec![("Terrain", terrain)];
    let map_dir = directory(
        args.rasmap
            .as_deref()
            .context("raster bindings require --rasmap")?,
    );
    let land_cover = if let Some(value) = args.land_cover.as_deref() {
        Some(explicit_layer(
            mapper,
            "Land Cover",
            LayerKind::Classification,
            value,
        )?)
    } else {
        let candidates = mapper
            .layers
            .iter()
            .filter(|l| {
                l.kind == LayerKind::Classification
                    // Older RAS Mapper land-cover layers advertise their Manning parameter
                    // by name; other classified materials require explicit bindings.
                    && (l.name.eq_ignore_ascii_case("LandCover")
                        || l.name.eq_ignore_ascii_case("Mannings_n"))
            })
            .collect::<Vec<_>>();
        match candidates.as_slice() {
            [] => None,
            [layer] => Some(*layer),
            _ => anyhow::bail!("choose an unambiguous land-cover layer with --land-cover"),
        }
    };
    if let Some(layer) = land_cover {
        bindings.push(("Land Cover", layer));
    }
    let mut explicit_other_bindings = Vec::new();
    for (label, value) in [
        ("Percent Impervious", args.percent_impervious.as_deref()),
        ("Sediment Bed Material", args.sediment_bed.as_deref()),
        ("Soil", args.soil.as_deref()),
    ] {
        if let Some(value) = value {
            explicit_other_bindings.push((
                label,
                explicit_layer(mapper, label, LayerKind::Classification, value)?,
            ));
        }
    }
    let mut infiltration_auto_discovered = false;
    let infiltration = if args.no_infiltration {
        None
    } else if let Some(value) = args.infiltration.as_deref() {
        Some(explicit_layer(
            mapper,
            "Infiltration",
            LayerKind::Classification,
            value,
        )?)
    } else {
        let mut candidates = Vec::new();
        for layer in mapper
            .layers
            .iter()
            .filter(|l| l.kind == LayerKind::Classification)
        {
            if land_cover.is_some_and(|lc| std::ptr::eq(lc, layer))
                || explicit_other_bindings
                    .iter()
                    .any(|(_, other)| std::ptr::eq(*other, layer))
            {
                continue;
            }
            if is_infiltration_candidate(map_dir, layer)? {
                candidates.push(layer);
            }
        }
        match candidates.as_slice() {
            [] => None,
            [layer] => {
                infiltration_auto_discovered = true;
                Some(*layer)
            }
            _ => anyhow::bail!(
                "choose an unambiguous infiltration layer with --infiltration (or pass --no-infiltration to omit)"
            ),
        }
    };
    if let Some(layer) = infiltration {
        bindings.push(("Infiltration", layer));
    }
    bindings.extend(explicit_other_bindings);
    let out_dir = directory(&args.out_hdf);
    let mut auto_discovered_infiltration = None;
    for (label, layer) in bindings {
        let source = resolve_reference(map_dir, &layer.filename)?;
        ensure!(
            source.is_file(),
            "{label} layer file is missing at {}",
            source.display()
        );
        if label == "Infiltration" {
            let layer_file =
                ras_commander_fast_preprocess_hdf::landcover::ClassificationLayerFile::open(
                    &source,
                )?;
            if !layer_file.properties.is_empty() {
                let mut all = Vec::new();
                let width = layer_file
                    .properties
                    .iter()
                    .map(|(name, _)| name.len())
                    .max()
                    .unwrap_or(1);
                for (name, value) in &layer_file.properties {
                    ensure!(name.is_ascii(), "invalid infiltration property name");
                    all.extend_from_slice(name.as_bytes());
                    all.resize(all.len() + width - name.len(), 0);
                    all.extend(value.to_le_bytes());
                }
                let len = u32::try_from(width)?;
                let fields = vec![
                    h5write::Field {
                        name: "Name".to_string(),
                        offset: 0,
                        dtype: h5write::H5Type::Str { len },
                    },
                    h5write::Field {
                        name: "Value".to_string(),
                        offset: len,
                        dtype: h5write::H5Type::Float { size: 4 },
                    },
                ];
                for (group, _) in hdf
                    .group_attrs
                    .iter()
                    .filter(|(group, _)| group.starts_with("Geometry/2D Flow Areas/"))
                {
                    hdf.datasets.push(placeholder::raw(
                        format!("{group}/Infiltration/Properties"),
                        h5write::H5Type::Compound {
                            size: len + 4,
                            fields: fields.clone(),
                        },
                        vec![layer_file.properties.len() as u64],
                        all.clone(),
                    ));
                }
            }
        }
        let reference =
            stored_binding_reference(label, &layer.filename, map_dir, out_dir, &source)?;
        if label == "Infiltration" && infiltration_auto_discovered {
            auto_discovered_infiltration = Some(AutoDiscoveredInfiltration {
                name: layer.name.clone(),
                filename: reference.clone(),
            });
        }
        for (path, attrs) in &mut hdf.group_attrs {
            if path == "Geometry" || path.starts_with("Geometry/2D Flow Areas/") {
                attrs.push(Attr::text(&format!("{label} Filename"), &reference));
                if path == "Geometry" || label != "Terrain" {
                    attrs.push(Attr::text(&format!("{label} Layername"), &layer.name));
                }
            }
        }
    }
    Ok(auto_discovered_infiltration)
}

#[derive(Parser)]
struct PipelineArgs {
    #[command(flatten)]
    all: all::Args,
}

fn stages(input: &Input, args: &Args, common: &Common, bundle: &Path) -> Result<()> {
    let pipeline = PipelineArgs::try_parse_from([
        std::ffi::OsStr::new("all"),
        args.out_hdf.as_os_str(),
        std::ffi::OsStr::new("--text-geometry"),
        args.geom.as_os_str(),
        std::ffi::OsStr::new("--out"),
        bundle.as_os_str(),
    ])?;
    let bytes = h5write::encode(&input.hdf);
    let geometry = GeometryHdf::from_bytes(&args.out_hdf, &bytes)?;
    all::run_with_geometry(&pipeline.all, common, geometry, &input.geometry.land_cover)
}

pub fn run(args: &Args, common: &Common) -> Result<()> {
    complete::run(args, common)
}

fn add_weir_connectivity(file: &mut File, geometry: &Path) -> Result<()> {
    use ras_commander_fast_preprocess_structures as structures;
    let snapshot = GeometryHdf::from_bytes(geometry, &h5write::encode(file))?;
    let input =
        structures::input::Input::read(snapshot.file())?.context("no compiled connection")?;
    let mut rows = Vec::new();
    for map in structures::weir::build(&input) {
        ensure!(
            map.refused.is_none() && map.stations_refused.is_none(),
            "connection {:?}: unsupported face walk",
            map.name
        );
        rows.extend(map.rows);
    }
    let product =
        structures::output::weir_product(&rows).context("no default weir connectivity")?;
    append_weir_product(file, product);
    Ok(())
}

fn append_weir_product(
    file: &mut File,
    product: ras_commander_fast_preprocess_structures::output::Dataset,
) {
    use ras_commander_fast_preprocess_stage4::h5write::{Field, H5Type};
    let fields = [
        (
            "SID",
            0,
            H5Type::Int {
                size: 4,
                signed: true,
            },
        ),
        ("HW/TW", 4, H5Type::Str { len: 2 }),
        ("RS/FP", 6, H5Type::Str { len: 10 }),
        ("Station", 16, H5Type::Float { size: 4 }),
    ]
    .into_iter()
    .map(|(name, offset, dtype)| Field {
        name: name.to_string(),
        offset,
        dtype,
    })
    .collect();
    file.datasets.push(placeholder::raw(
        "Geometry/Structures/Default Weir Connectivity".to_string(),
        H5Type::Compound { size: 20, fields },
        product.shape.into_iter().map(|n| n as u64).collect(),
        product.bytes,
    ));
}

#[cfg(test)]
mod tests {
    use std::fs;

    use super::*;

    pub(super) fn build_args(dir: &Path, geom: PathBuf) -> Args {
        Args {
            prj: dir.join("Model.prj"),
            geom,
            rasmap: Some(dir.join("Model.rasmap")),
            mesh_hdf: Some(dir.join("Model.mesh.hdf")),
            target_ras_version: Target::V702,
            out_hdf: dir.join("Model.g01.hdf"),
            terrain: None,
            land_cover: None,
            infiltration: None,
            no_infiltration: false,
            percent_impervious: None,
            sediment_bed: None,
            soil: None,
            local_tz: None,
            timestamp: None,
        }
    }

    #[test]
    fn prepares_the_captured_text_after_the_authored_path_disappears() -> Result<()> {
        use ras_commander_fast_preprocess_hdf::authored_geometry::authored_text;

        let dir = tempfile::tempdir()?;
        let geom = dir.path().join("Model.g01");
        let args = build_args(dir.path(), geom.clone());
        fs::write(
            &args.prj,
            "Proj Title=Model\nEnglish Units\nGeom File=g01\n",
        )?;
        fs::write(&geom, "\u{feff}Geom Title=Captured\n")?;
        let text = authored_text(&geom)?;
        assert_eq!(text, "Geom Title=Captured\n");
        fs::remove_file(&geom)?;

        let Err(error) =
            prepare_geometry(&args, &text, None, false, &TimeZone::UTC, Timestamp::now())
        else {
            panic!("accepted incomplete geometry");
        };
        assert!(format!("{error:#}").contains("Viewing Rectangle"));
        Ok(())
    }

    #[test]
    fn strip_verbatim_prefix_removes_windows_extended_prefixes() {
        assert_eq!(
            strip_verbatim_prefix(r"\\?\X:\work\Terrain\Terrain50.hdf"),
            r"X:\work\Terrain\Terrain50.hdf"
        );
        assert_eq!(
            strip_verbatim_prefix(r"\\?\UNC\server\share\Terrain\Terrain50.hdf"),
            r"\\server\share\Terrain\Terrain50.hdf"
        );
        assert_eq!(
            strip_verbatim_prefix(r".\Terrain\Terrain50.hdf"),
            r".\Terrain\Terrain50.hdf"
        );
    }

    #[test]
    fn add_bindings_rebases_rasmap_relative_paths_when_out_hdf_is_elsewhere() -> Result<()> {
        let root = tempfile::tempdir()?;
        let staged = root.path().join("staged");
        let out_dir = root.path().join("out");
        fs::create_dir_all(staged.join("Terrain"))?;
        fs::create_dir_all(staged.join("Land Classification"))?;
        fs::create_dir_all(staged.join("Soils Data"))?;
        fs::create_dir_all(&out_dir)?;

        fs::write(staged.join("Terrain").join("Terrain50.hdf"), b"")?;
        fs::write(
            staged.join("Land Classification").join("LandCover.hdf"),
            b"",
        )?;
        let infil_path = staged.join("Soils Data").join("Infiltration.hdf");
        fs::write(
            &infil_path,
            h5write::encode(&File {
                group_attrs: vec![("".into(), vec![])],
                ..File::default()
            }),
        )?;

        let mut args = build_args(&staged, staged.join("Model.g01"));
        args.out_hdf = out_dir.join("Model.g01.hdf");
        args.terrain = Some("Terrain50".into());
        args.land_cover = Some("LandCover".into());
        args.infiltration = Some("Infiltration".into());
        args.percent_impervious = Some("LandCover".into());

        let mapper = MapperProject {
            projection: None,
            layers: vec![
                Layer {
                    kind: LayerKind::Terrain,
                    name: "Terrain50".into(),
                    filename: r".\Terrain\Terrain50.hdf".into(),
                },
                Layer {
                    kind: LayerKind::Classification,
                    name: "LandCover".into(),
                    filename: r".\Land Classification\LandCover.hdf".into(),
                },
                Layer {
                    kind: LayerKind::Classification,
                    name: "Infiltration".into(),
                    filename: r".\Soils Data\Infiltration.hdf".into(),
                },
            ],
            geometry_files: Vec::new(),
        };

        let mut hdf = File {
            group_attrs: vec![
                ("Geometry".into(), vec![]),
                ("Geometry/2D Flow Areas/Area1".into(), vec![]),
                ("Geometry/2D Flow Areas/Area1/Infiltration".into(), vec![]),
                (
                    "Geometry/2D Flow Areas/Area1/Percent Impervious".into(),
                    vec![],
                ),
            ],
            ..File::default()
        };
        let auto = add_bindings(&mut hdf, &mapper, &args)?;
        assert_eq!(auto, None);

        let attr_str = |group: &str, name: &str| -> String {
            hdf.group_attrs
                .iter()
                .find(|(path, _)| path == group)
                .unwrap()
                .1
                .iter()
                .find_map(|a| match &a.values {
                    h5write::Values::Bytes(b) if a.name == name => {
                        Some(std::str::from_utf8(b).unwrap().to_string())
                    }
                    _ => None,
                })
                .unwrap()
        };
        for group in ["Geometry", "Geometry/2D Flow Areas/Area1"] {
            assert_eq!(
                attr_str(group, "Terrain Filename"),
                r"..\staged\Terrain\Terrain50.hdf"
            );
            assert_eq!(
                attr_str(group, "Land Cover Filename"),
                r"..\staged\Land Classification\LandCover.hdf"
            );
            assert_eq!(
                attr_str(group, "Infiltration Filename"),
                r"..\staged\Soils Data\Infiltration.hdf"
            );
            assert_eq!(
                attr_str(group, "Percent Impervious Filename"),
                r"..\staged\Land Classification\LandCover.hdf"
            );
        }
        assert_eq!(
            attr_str(
                "Geometry/2D Flow Areas/Area1/Infiltration",
                "Infiltration Filename"
            ),
            r"..\staged\Soils Data\Infiltration.hdf"
        );
        assert_eq!(
            attr_str(
                "Geometry/2D Flow Areas/Area1/Percent Impervious",
                "Percent Impervious Filename"
            ),
            r"..\staged\Land Classification\LandCover.hdf"
        );
        for (_, attrs) in &hdf.group_attrs {
            for attr in attrs {
                if let h5write::Values::Bytes(bytes) = &attr.values
                    && let Ok(text) = std::str::from_utf8(bytes)
                {
                    assert!(!text.starts_with(r"\\?\"), "verbatim prefix leaked: {text}");
                }
            }
        }
        // Rebased relative paths resolve directly against `--out-hdf` itself.
        assert!(resolve_reference(&out_dir, &attr_str("Geometry", "Terrain Filename"))?.is_file());
        let dates = dates::RasterDates::read(&hdf, &args.out_hdf, &TimeZone::UTC, false)?;
        assert!(dates.get("Terrain").is_some());
        assert!(dates.get("Land Cover").is_some());
        assert!(dates.get("Infiltration").is_some());
        assert!(dates.get("Percent Impervious").is_some());
        Ok(())
    }

    #[test]
    fn relative_windows_path_rebases_and_refuses_distinct_roots() {
        assert_eq!(
            relative_windows_path(
                Path::new("/work/out"),
                Path::new("/work/staged/Terrain/Terrain50.hdf"),
            )
            .as_deref(),
            Some(r"..\staged\Terrain\Terrain50.hdf")
        );
        assert_eq!(
            relative_windows_path(
                Path::new("/work"),
                Path::new("/work/staged/Terrain/Terrain50.hdf"),
            )
            .as_deref(),
            Some(r".\staged\Terrain\Terrain50.hdf")
        );
        #[cfg(windows)]
        {
            assert_eq!(
                relative_windows_path(
                    Path::new(r"C:\work\out"),
                    Path::new(r"D:\work\staged\Terrain\Terrain50.hdf"),
                ),
                None
            );
            assert_eq!(
                relative_windows_path(
                    Path::new(r"C:\work\out"),
                    Path::new(r"c:\work\staged\Terrain\Terrain50.hdf"),
                )
                .as_deref(),
                Some(r"..\staged\Terrain\Terrain50.hdf")
            );
        }
    }

    fn link_dir(target: &Path, link: &Path) -> Result<()> {
        #[cfg(unix)]
        {
            std::os::unix::fs::symlink(target, link)?;
            Ok(())
        }
        #[cfg(windows)]
        {
            if std::os::windows::fs::symlink_dir(target, link).is_ok() {
                return Ok(());
            }
            let status = std::process::Command::new("cmd")
                .args(["/C", "mklink", "/J"])
                .arg(link)
                .arg(target)
                .status()?;
            ensure!(status.success(), "mklink /J failed");
            Ok(())
        }
    }

    #[test]
    fn add_bindings_refuses_symlink_or_junction_out_dir_that_mispoints_binding() -> Result<()> {
        let root = tempfile::tempdir()?;
        let data_dir = root.path().join("data");
        let data_child = data_dir.join("child");
        let work_dir = root.path().join("work");
        let work_out = work_dir.join("out");

        fs::create_dir_all(data_dir.join("Terrain"))?;
        fs::create_dir_all(&data_child)?;
        fs::create_dir_all(work_dir.join("Terrain"))?;

        fs::write(data_dir.join("Terrain").join("T.hdf"), b"selected-terrain")?;
        fs::write(work_dir.join("Terrain").join("T.hdf"), b"wrong-terrain")?;
        link_dir(&data_child, &work_out)?;

        let mut args = build_args(&data_dir, data_dir.join("Model.g01"));
        args.out_hdf = work_out.join("Model.g01.hdf");
        args.terrain = Some("T".into());
        args.no_infiltration = true;

        let mapper = MapperProject {
            projection: None,
            layers: vec![Layer {
                kind: LayerKind::Terrain,
                name: "T".into(),
                filename: r".\Terrain\T.hdf".into(),
            }],
            geometry_files: Vec::new(),
        };

        // Rebasing against canonical `data/child` produces `..\Terrain\T.hdf`, which
        // resolves lexically from `work/out` to `work/Terrain/T.hdf` (the wrong file).
        // Pre-publish round-trip verification must refuse fail-closed.
        let mut hdf = empty_area_hdf();
        let err = add_bindings(&mut hdf, &mapper, &args)
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("instead of selected source"),
            "expected mispointed round-trip refusal, got: {err}"
        );

        // Removing `work/Terrain/T.hdf` must also refuse fail-closed (missing round-trip target).
        fs::remove_file(work_dir.join("Terrain").join("T.hdf"))?;
        let mut hdf2 = empty_area_hdf();
        let err2 = add_bindings(&mut hdf2, &mapper, &args)
            .unwrap_err()
            .to_string();
        assert!(
            err2.contains("does not resolve from output directory"),
            "expected unresolved round-trip refusal, got: {err2}"
        );
        Ok(())
    }

    fn write_classification_hdf(path: &Path, lc_type: &str) -> Result<()> {
        let mut attrs = Vec::new();
        if !lc_type.is_empty() {
            attrs.push(Attr::text("LC Type", lc_type));
        }
        fs::write(
            path,
            h5write::encode(&File {
                attrs,
                group_attrs: vec![("".into(), vec![])],
                ..File::default()
            }),
        )?;
        Ok(())
    }

    fn empty_area_hdf() -> File {
        File {
            group_attrs: vec![
                ("Geometry".into(), vec![]),
                ("Geometry/2D Flow Areas/Area1".into(), vec![]),
            ],
            ..File::default()
        }
    }

    #[test]
    fn add_bindings_auto_discovers_single_infiltration_layer_and_ignores_plain_soils() -> Result<()>
    {
        let root = tempfile::tempdir()?;
        let staged = root.path();
        fs::create_dir_all(staged.join("Terrain"))?;
        fs::create_dir_all(staged.join("Land Classification"))?;

        fs::write(staged.join("Terrain").join("Terrain50.hdf"), b"")?;
        write_classification_hdf(
            &staged.join("Land Classification").join("LandCover.hdf"),
            "LandCover",
        )?;
        write_classification_hdf(
            &staged.join("Land Classification").join("Soils.hdf"),
            "Soils",
        )?;
        write_classification_hdf(
            &staged.join("Land Classification").join("SCS_CN.hdf"),
            "InfiltrationSCSCurveNumber",
        )?;

        let args = build_args(staged, staged.join("Model.g01"));
        let mapper = MapperProject {
            projection: None,
            layers: vec![
                Layer {
                    kind: LayerKind::Terrain,
                    name: "Terrain50".into(),
                    filename: r".\Terrain\Terrain50.hdf".into(),
                },
                Layer {
                    kind: LayerKind::Classification,
                    name: "LandCover".into(),
                    filename: r".\Land Classification\LandCover.hdf".into(),
                },
                Layer {
                    kind: LayerKind::Classification,
                    name: "Soils".into(),
                    filename: r".\Land Classification\Soils.hdf".into(),
                },
                Layer {
                    kind: LayerKind::Classification,
                    name: "SCS_CN".into(),
                    filename: r".\Land Classification\SCS_CN.hdf".into(),
                },
            ],
            geometry_files: Vec::new(),
        };

        let mut hdf = empty_area_hdf();
        let auto = add_bindings(&mut hdf, &mapper, &args)?;
        assert_eq!(
            auto,
            Some(AutoDiscoveredInfiltration {
                name: "SCS_CN".into(),
                filename: r".\Land Classification\SCS_CN.hdf".into(),
            })
        );
        let attr_str = |group: &str, name: &str| -> Option<String> {
            hdf.group_attrs
                .iter()
                .find(|(path, _)| path == group)?
                .1
                .iter()
                .find_map(|a| match &a.values {
                    h5write::Values::Bytes(b) if a.name == name => {
                        Some(std::str::from_utf8(b).unwrap().to_string())
                    }
                    _ => None,
                })
        };
        assert_eq!(
            attr_str("Geometry", "Infiltration Filename").as_deref(),
            Some(r".\Land Classification\SCS_CN.hdf")
        );
        assert_eq!(
            attr_str("Geometry", "Infiltration Layername").as_deref(),
            Some("SCS_CN")
        );
        assert_eq!(
            attr_str("Geometry/2D Flow Areas/Area1", "Infiltration Filename").as_deref(),
            Some(r".\Land Classification\SCS_CN.hdf")
        );
        assert_eq!(attr_str("Geometry", "Soil Filename"), None);

        // `--no-infiltration` explicitly opts out of auto-discovery without error.
        let mut opt_out_args = build_args(staged, staged.join("Model.g01"));
        opt_out_args.no_infiltration = true;
        let mut hdf_no_infil = empty_area_hdf();
        let auto_opt_out = add_bindings(&mut hdf_no_infil, &mapper, &opt_out_args)?;
        assert_eq!(auto_opt_out, None);
        assert_eq!(bound_layer(&hdf_no_infil, "Infiltration"), None);
        Ok(())
    }

    #[test]
    fn add_bindings_refuses_missing_or_ambiguous_infiltration_without_flag() -> Result<()> {
        let root = tempfile::tempdir()?;
        let staged = root.path();
        fs::create_dir_all(staged.join("Terrain"))?;
        fs::create_dir_all(staged.join("Land Classification"))?;
        fs::write(staged.join("Terrain").join("Terrain50.hdf"), b"")?;

        // Missing referenced Infiltration.hdf must refuse instead of silently omitting.
        let args = build_args(staged, staged.join("Model.g01"));
        let missing_mapper = MapperProject {
            projection: None,
            layers: vec![
                Layer {
                    kind: LayerKind::Terrain,
                    name: "Terrain50".into(),
                    filename: r".\Terrain\Terrain50.hdf".into(),
                },
                Layer {
                    kind: LayerKind::Classification,
                    name: "Infiltration".into(),
                    filename: r".\Land Classification\Infiltration.hdf".into(),
                },
            ],
            geometry_files: Vec::new(),
        };
        let mut hdf = empty_area_hdf();
        let err = add_bindings(&mut hdf, &missing_mapper, &args)
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("Infiltration layer file is missing"),
            "unexpected err: {err}"
        );

        // Multiple infiltration layers without --infiltration must refuse ambiguously.
        write_classification_hdf(
            &staged.join("Land Classification").join("InfilA.hdf"),
            "InfiltrationSCSCurveNumber",
        )?;
        write_classification_hdf(
            &staged.join("Land Classification").join("InfilB.hdf"),
            "InfiltrationGreenAmpt",
        )?;
        let ambig_mapper = MapperProject {
            projection: None,
            layers: vec![
                Layer {
                    kind: LayerKind::Terrain,
                    name: "Terrain50".into(),
                    filename: r".\Terrain\Terrain50.hdf".into(),
                },
                Layer {
                    kind: LayerKind::Classification,
                    name: "InfilA".into(),
                    filename: r".\Land Classification\InfilA.hdf".into(),
                },
                Layer {
                    kind: LayerKind::Classification,
                    name: "InfilB".into(),
                    filename: r".\Land Classification\InfilB.hdf".into(),
                },
            ],
            geometry_files: Vec::new(),
        };
        let mut hdf = empty_area_hdf();
        let err = add_bindings(&mut hdf, &ambig_mapper, &args)
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("choose an unambiguous infiltration layer with --infiltration"),
            "unexpected err: {err}"
        );

        // Explicit --infiltration disambiguates cleanly (not marked auto-discovered).
        let mut explicit_args = build_args(staged, staged.join("Model.g01"));
        explicit_args.infiltration = Some("InfilB".into());
        let mut hdf = empty_area_hdf();
        assert_eq!(add_bindings(&mut hdf, &ambig_mapper, &explicit_args)?, None);
        assert_eq!(
            bound_layer(&hdf, "Infiltration"),
            Some(r".\Land Classification\InfilB.hdf")
        );

        // Explicit --no-infiltration opts out cleanly even when multiple infiltration layers exist.
        let mut opt_out_args = build_args(staged, staged.join("Model.g01"));
        opt_out_args.no_infiltration = true;
        let mut hdf = empty_area_hdf();
        assert_eq!(add_bindings(&mut hdf, &ambig_mapper, &opt_out_args)?, None);
        assert_eq!(bound_layer(&hdf, "Infiltration"), None);
        Ok(())
    }

    #[test]
    fn add_bindings_omits_infiltration_when_mapper_declares_none() -> Result<()> {
        let root = tempfile::tempdir()?;
        let staged = root.path();
        fs::create_dir_all(staged.join("Terrain"))?;
        fs::create_dir_all(staged.join("Land Classification"))?;
        fs::write(staged.join("Terrain").join("Terrain50.hdf"), b"")?;
        write_classification_hdf(
            &staged.join("Land Classification").join("LandCover.hdf"),
            "LandCover",
        )?;
        write_classification_hdf(
            &staged.join("Land Classification").join("Soils.hdf"),
            "Soils",
        )?;

        let args = build_args(staged, staged.join("Model.g01"));
        let mapper = MapperProject {
            projection: None,
            layers: vec![
                Layer {
                    kind: LayerKind::Terrain,
                    name: "Terrain50".into(),
                    filename: r".\Terrain\Terrain50.hdf".into(),
                },
                Layer {
                    kind: LayerKind::Classification,
                    name: "LandCover".into(),
                    filename: r".\Land Classification\LandCover.hdf".into(),
                },
                Layer {
                    kind: LayerKind::Classification,
                    name: "Soils".into(),
                    filename: r".\Land Classification\Soils.hdf".into(),
                },
            ],
            geometry_files: Vec::new(),
        };
        let mut hdf = empty_area_hdf();
        add_bindings(&mut hdf, &mapper, &args)?;
        assert_eq!(bound_layer(&hdf, "Infiltration"), None);

        // A missing plain Soils layer must still be excluded when no infiltration exists.
        fs::remove_file(staged.join("Land Classification").join("Soils.hdf"))?;
        let mut hdf = empty_area_hdf();
        add_bindings(&mut hdf, &mapper, &args)?;
        assert_eq!(bound_layer(&hdf, "Infiltration"), None);
        Ok(())
    }

    #[test]
    fn add_bindings_refuses_missing_non_infiltration_named_classification_and_broken_infiltration()
    -> Result<()> {
        let root = tempfile::tempdir()?;
        let staged = root.path();
        fs::create_dir_all(staged.join("Terrain"))?;
        fs::create_dir_all(staged.join("Land Classification"))?;
        fs::write(staged.join("Terrain").join("Terrain50.hdf"), b"")?;
        write_classification_hdf(
            &staged.join("Land Classification").join("LandCover.hdf"),
            "LandCover",
        )?;

        // Missing SCS_CN classification file (non-"infiltration" name, not plain Soils)
        // must fail closed when --infiltration is omitted.
        let args = build_args(staged, staged.join("Model.g01"));
        let scs_mapper = MapperProject {
            projection: None,
            layers: vec![
                Layer {
                    kind: LayerKind::Terrain,
                    name: "Terrain50".into(),
                    filename: r".\Terrain\Terrain50.hdf".into(),
                },
                Layer {
                    kind: LayerKind::Classification,
                    name: "LandCover".into(),
                    filename: r".\Land Classification\LandCover.hdf".into(),
                },
                Layer {
                    kind: LayerKind::Classification,
                    name: "Soils".into(),
                    filename: r".\Land Classification\Soils.hdf".into(),
                },
                Layer {
                    kind: LayerKind::Classification,
                    name: "SCS_CN".into(),
                    filename: r".\Land Classification\SCS_CN.hdf".into(),
                },
            ],
            geometry_files: Vec::new(),
        };
        let mut hdf = empty_area_hdf();
        let err = add_bindings(&mut hdf, &scs_mapper, &args)
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("SCS_CN") && err.contains("missing"),
            "unexpected err: {err}"
        );

        // Explicit --infiltration SCS_CN still refuses with the missing infiltration message.
        let mut explicit_args = build_args(staged, staged.join("Model.g01"));
        explicit_args.infiltration = Some("SCS_CN".into());
        let mut hdf = empty_area_hdf();
        let err = add_bindings(&mut hdf, &scs_mapper, &explicit_args)
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("Infiltration layer file is missing"),
            "unexpected err: {err}"
        );

        // Present SCS_CN with valid root LC Type = "InfiltrationSCSCurveNumber" but broken
        // Variables schema must still be selected via root LC Type and refused by validation.
        let broken_variables = placeholder::raw(
            "Variables".into(),
            h5write::H5Type::Compound {
                size: 12,
                fields: vec![
                    h5write::Field {
                        name: "Name".into(),
                        offset: 0,
                        dtype: h5write::H5Type::Str { len: 8 },
                    },
                    h5write::Field {
                        name: "Curve Number".into(),
                        offset: 8,
                        dtype: h5write::H5Type::Int {
                            size: 4,
                            signed: true,
                        },
                    },
                ],
            },
            vec![1],
            vec![0; 12],
        );
        fs::write(
            staged.join("Land Classification").join("SCS_CN.hdf"),
            h5write::encode(&File {
                attrs: vec![Attr::text("LC Type", "InfiltrationSCSCurveNumber")],
                datasets: vec![broken_variables.clone()],
                group_attrs: vec![("".into(), vec![])],
            }),
        )?;
        let mut hdf = empty_area_hdf();
        let err = add_bindings(&mut hdf, &scs_mapper, &args)
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("Variables") && err.contains("Float32"),
            "unexpected err: {err}"
        );

        // A broken unrelated Soils layer (root LC Type = "Soils") is NOT a candidate, so
        // fixing SCS_CN lets auto-discovery succeed without refusing over Soils.
        fs::write(
            staged.join("Land Classification").join("Soils.hdf"),
            h5write::encode(&File {
                attrs: vec![Attr::text("LC Type", "Soils")],
                datasets: vec![broken_variables],
                group_attrs: vec![("".into(), vec![])],
            }),
        )?;
        write_classification_hdf(
            &staged.join("Land Classification").join("SCS_CN.hdf"),
            "InfiltrationSCSCurveNumber",
        )?;
        // Corrupt/unreadable custom-named HDF (SCS_CN.hdf) must fail closed instead of
        // silently falling back to filename heuristics and skipping infiltration.
        fs::write(
            staged.join("Land Classification").join("SCS_CN.hdf"),
            b"not-an-hdf5-file",
        )?;
        let mut hdf = empty_area_hdf();
        let err = add_bindings(&mut hdf, &scs_mapper, &args)
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("SCS_CN"),
            "expected corrupt SCS_CN refusal, got: {err}"
        );

        // A corrupt/unreadable plain Soils layer remains a non-candidate when SCS_CN is valid.
        fs::write(
            staged.join("Land Classification").join("Soils.hdf"),
            b"not-an-hdf5-file",
        )?;
        write_classification_hdf(
            &staged.join("Land Classification").join("SCS_CN.hdf"),
            "InfiltrationSCSCurveNumber",
        )?;
        let mut hdf = empty_area_hdf();
        add_bindings(&mut hdf, &scs_mapper, &args)?;
        assert_eq!(
            bound_layer(&hdf, "Infiltration"),
            Some(r".\Land Classification\SCS_CN.hdf")
        );
        Ok(())
    }

    #[test]
    fn anchored_relative_args_resolve_multi_parent_rasmap_references() -> Result<()> {
        let root = tempfile::tempdir()?;
        let shared = root.path().join("full");
        let model_dir = root.path().join("runs").join("sub").join("case");
        fs::create_dir_all(shared.join("Terrain"))?;
        fs::create_dir_all(shared.join("Land Classification"))?;
        fs::create_dir_all(&model_dir)?;

        fs::write(shared.join("Terrain").join("Terrain50.hdf"), b"")?;
        write_classification_hdf(
            &shared.join("Land Classification").join("LandCover.hdf"),
            "LandCover",
        )?;
        write_classification_hdf(
            &shared.join("Land Classification").join("Infiltration.hdf"),
            "InfiltrationSCSCurveNumber",
        )?;

        let relative_args = Args {
            prj: PathBuf::from("Model.prj"),
            geom: PathBuf::from("Model.g01"),
            rasmap: Some(PathBuf::from("Model.rasmap")),
            mesh_hdf: Some(PathBuf::from("mesh.hdf")),
            target_ras_version: Target::V702,
            out_hdf: PathBuf::from("Model.g01.hdf"),
            terrain: None,
            land_cover: None,
            infiltration: None,
            no_infiltration: false,
            percent_impervious: None,
            sediment_bed: None,
            soil: None,
            local_tz: None,
            timestamp: None,
        };
        let anchored = relative_args.anchored_with_cwd(&model_dir);
        assert_eq!(anchored.prj, model_dir.join("Model.prj"));
        assert_eq!(anchored.geom, model_dir.join("Model.g01"));
        assert_eq!(
            anchored.rasmap.as_deref(),
            Some(model_dir.join("Model.rasmap").as_path())
        );
        assert_eq!(
            anchored.mesh_hdf.as_deref(),
            Some(model_dir.join("mesh.hdf").as_path())
        );
        assert_eq!(anchored.out_hdf, model_dir.join("Model.g01.hdf"));

        let mapper = MapperProject {
            projection: None,
            layers: vec![
                Layer {
                    kind: LayerKind::Terrain,
                    name: "Terrain50".into(),
                    filename: r"..\..\..\full\Terrain\Terrain50.hdf".into(),
                },
                Layer {
                    kind: LayerKind::Classification,
                    name: "LandCover".into(),
                    filename: r"..\..\..\full\Land Classification\LandCover.hdf".into(),
                },
                Layer {
                    kind: LayerKind::Classification,
                    name: "Infiltration".into(),
                    filename: r"..\..\..\full\Land Classification\Infiltration.hdf".into(),
                },
            ],
            geometry_files: Vec::new(),
        };
        let mut hdf = empty_area_hdf();
        let auto = add_bindings(&mut hdf, &mapper, &anchored)?;
        assert_eq!(
            auto,
            Some(AutoDiscoveredInfiltration {
                name: "Infiltration".into(),
                filename: r"..\..\..\full\Land Classification\Infiltration.hdf".into(),
            })
        );
        assert_eq!(
            bound_layer(&hdf, "Terrain"),
            Some(r"..\..\..\full\Terrain\Terrain50.hdf")
        );
        assert_eq!(
            bound_layer(&hdf, "Land Cover"),
            Some(r"..\..\..\full\Land Classification\LandCover.hdf")
        );
        assert_eq!(
            bound_layer(&hdf, "Infiltration"),
            Some(r"..\..\..\full\Land Classification\Infiltration.hdf")
        );
        let dates = dates::RasterDates::read(&hdf, &anchored.out_hdf, &TimeZone::UTC, false)?;
        assert!(dates.get("Terrain").is_some());
        assert!(dates.get("Land Cover").is_some());
        assert!(dates.get("Infiltration").is_some());
        Ok(())
    }
}

#[cfg(test)]
mod target_tests {
    use super::*;

    #[derive(Parser)]
    struct Command {
        #[command(flatten)]
        build: Args,
    }

    #[test]
    fn build_target_defaults_to_702_and_requires_an_explicit_66() {
        let parse = |extra: &[&str]| {
            Command::try_parse_from(
                [
                    "build-hdf",
                    "--prj",
                    "P.prj",
                    "--geom",
                    "P.g01",
                    "--out-hdf",
                    "new.hdf",
                ]
                .into_iter()
                .chain(extra.iter().copied()),
            )
        };
        assert_eq!(parse(&[]).unwrap().build.target_ras_version, Target::V702);
        assert!(!parse(&[]).unwrap().build.no_infiltration);
        assert!(parse(&["--no-infiltration"]).unwrap().build.no_infiltration);
        assert!(
            parse(&["--infiltration", "Infil", "--no-infiltration"]).is_err(),
            "--infiltration and --no-infiltration must be mutually exclusive"
        );
        assert_eq!(
            parse(&["--target-ras-version", "6.6"])
                .unwrap()
                .build
                .target_ras_version,
            Target::Legacy66
        );
        for v in ["6.3", "6.4.1", "6.5", "6.6.1", "7.0.1"] {
            assert!(parse(&["--target-ras-version", v]).is_err());
        }
    }
}
