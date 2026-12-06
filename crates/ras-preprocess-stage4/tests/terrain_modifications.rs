//! Terrain modifications are refused, not ignored, unless every layer has a traced form
//! (workstreams J, K and L).
//!
//! HEC-RAS stores vector terrain modifications in the terrain HDF's root `/Modifications` group
//! and applies them to every terrain sample. Before workstream J, `Terrain::open` looked only at
//! `/Terrain` children, so a terrain with root modifications was opened and sampled without them.
//! These tests build minimal terrain HDFs with the crate's HDF5 writer; the refusal must happen
//! before any raster source is opened.

use ras_commander_fast_preprocess_stage4::h5write::{Attr, Dataset, File, H5Type, Storage, encode};
use ras_commander_fast_preprocess_stage4::terrain::{Terrain, TerrainError};

fn ds(name: &str, rows: u64) -> Dataset {
    Dataset {
        name: name.into(),
        dtype: H5Type::Int {
            size: 4,
            signed: true,
        },
        shape: Some(vec![rows, 2]),
        max_shape: None,
        data: vec![0; (rows * 2 * 4) as usize],
        fill: vec![0; 4],
        storage: Storage::default(),
        attrs: Vec::new(),
    }
}

fn write(
    name: &str,
    datasets: Vec<Dataset>,
    group_attrs: Vec<(String, Vec<Attr>)>,
) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "ras-preprocess-terrain-mods-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join(name);
    let f = File {
        attrs: Vec::new(),
        datasets,
        group_attrs,
    };
    std::fs::write(&path, encode(&f)).unwrap();
    path
}

fn unsupported_message(path: &std::path::Path) -> String {
    match Terrain::open(path, 1 << 20) {
        Err(TerrainError::UnsupportedModification(m)) => m,
        Err(e) => panic!("expected Unsupported, got {e}"),
        Ok(_) => panic!("terrain with modifications was opened"),
    }
}

#[test]
fn root_modifications_group_is_refused() {
    let path = write(
        "root-mods.hdf",
        vec![
            ds("Terrain/Stitch TIN Points", 1),
            ds("Modifications/Channels/Polyline Info", 3),
            ds("Modifications/ElevRectangles/Polygon Info", 1),
        ],
        Vec::new(),
    );
    // Neither layer group carries a Type the reader knows, so both are refused by name and form.
    let m = unsupported_message(&path);
    assert!(
        m.contains("have unsupported or unavailable native HEC-RAS inputs"),
        "{m}"
    );
    assert!(
        m.contains("Channels (") && m.contains("ElevRectangles ("),
        "{m}"
    );
    assert!(m.contains("form not supported"), "{m}");
}

#[test]
fn modification_named_group_without_file_is_refused() {
    let path = write(
        "terrain-child-mods.hdf",
        vec![
            ds("Terrain/Stitch TIN Points", 1),
            ds("Terrain/Modifications/Polygon Info", 1),
        ],
        Vec::new(),
    );
    let m = unsupported_message(&path);
    assert!(m.contains("Terrain/Modifications"), "{m}");
}

#[test]
fn raster_source_named_like_a_modification_is_not_refused_for_its_name() {
    // A source group with a `File` attribute is a raster, whatever its name. Its file is absent
    // here, so opening fails later with a TIFF error, not with the modification refusal.
    let path = write(
        "source-named-mods.hdf",
        vec![
            ds("Terrain/Stitch TIN Points", 1),
            ds("Terrain/T.WF_Terrain_Modifications/Dummy", 1),
        ],
        vec![(
            "Terrain/T.WF_Terrain_Modifications".into(),
            vec![Attr::text("File", ".\\absent.tif")],
        )],
    );
    match Terrain::open(&path, 1 << 20) {
        Err(TerrainError::UnsupportedModification(m)) => panic!("refused by name: {m}"),
        Err(_) => {}
        Ok(_) => panic!("absent raster opened"),
    }
}

#[test]
fn empty_modifications_group_is_accepted_up_to_the_sources() {
    // An empty `/Modifications` group carries no modification. Represent it by a group with only
    // an attribute (the writer creates groups for attributes too).
    let path = write(
        "empty-mods.hdf",
        vec![ds("Terrain/Stitch TIN Points", 1)],
        vec![("Modifications".into(), vec![Attr::text("Note", "none")])],
    );
    match Terrain::open(&path, 1 << 20) {
        Err(TerrainError::UnsupportedModification(m)) => {
            panic!("empty /Modifications refused: {m}")
        }
        Err(_) => {} // "no raster sources"
        Ok(_) => panic!("terrain without sources opened"),
    }
}

#[test]
fn unknown_layer_type_is_refused_with_its_form() {
    let path = write(
        "typed-mods.hdf",
        vec![
            ds("Terrain/Stitch TIN Points", 1),
            ds("Modifications/Fill/Dummy", 1),
        ],
        vec![(
            "Modifications/Fill".into(),
            vec![
                Attr::text("Type", "FillSurface"),
                Attr::text("Subtype", "Whatever"),
            ],
        )],
    );
    let m = unsupported_message(&path);
    assert!(
        m.contains(r#"Fill (Type="FillSurface" Subtype="Whatever": form not supported)"#),
        "{m}"
    );
}

#[test]
fn phase3_layers_in_a_mixed_stack_are_refused() {
    // Each qualified Phase 3 form is a singleton modification layer.
    let path = write(
        "untraced-mods.hdf",
        vec![
            ds("Terrain/Stitch TIN Points", 1),
            ds("Modifications/Enc/Dummy", 1),
            ds("Modifications/L1/Dummy", 1),
        ],
        vec![
            (
                "Modifications/Enc".into(),
                vec![Attr::text("Type", "Encroachment Polygon")],
            ),
            (
                "Modifications/L1".into(),
                vec![Attr::text("Type", "Levee1"), Attr::text("Subtype", "Levee")],
            ),
        ],
    );
    let m = unsupported_message(&path);
    for l in ["Enc (", "L1 ("] {
        assert!(m.contains(l), "{l}: {m}");
    }
    assert_eq!(m.matches("a single modification layer").count(), 2, "{m}");
}

#[test]
fn unsupported_polygon_phase2_subforms_are_refused() {
    use ras_commander_fast_preprocess_stage4::mods::fm::{
        ElevationType, LengthUnits, MapError, Polygon, polygon_tin,
    };

    // Single-part shape-file-Z polygon with missing vertex_z must be refused.
    let no_z = Polygon {
        elevation_type: ElevationType::SetValue,
        elevation: 100.0,
        rings: vec![vec![
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
            [0.0, 0.0],
        ]],
        generate_boundary: false,
        use_shape_z: true,
        profile: Vec::new(),
        vertex_z: Vec::new(),
        elev_pt_tolerance: 20.0,
    };
    match polygon_tin(&no_z, &[], LengthUnits::Feet, "NoZ", false) {
        Err(MapError::Unsupported(m)) => {
            assert!(m.contains("NoZ") && m.contains("vertex_z"), "{m}");
        }
        other => panic!("expected Unsupported for missing shape-file Z, got {other:?}"),
    }

    // Single-part shape-file-Z polygon with non-finite (NaN) vertex_z must be refused.
    let nan_z = Polygon {
        vertex_z: vec![10.0, f64::NAN, 12.0, 11.0, 10.0],
        ..no_z
    };
    match polygon_tin(&nan_z, &[], LengthUnits::Feet, "NanZ", false) {
        Err(MapError::Unsupported(m)) => {
            assert!(m.contains("NanZ") && m.contains("finite"), "{m}");
        }
        other => panic!("expected Unsupported for NaN shape-file Z, got {other:?}"),
    }

    // Multi-part polygon with `use_shape_z = true` must be refused (both with and without
    // `generate_boundary`).
    for gen_b in [false, true] {
        let mp_z = Polygon {
            elevation_type: ElevationType::SetValue,
            elevation: 100.0,
            rings: vec![
                vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 0.0]],
                vec![[20.0, 0.0], [30.0, 0.0], [30.0, 10.0], [20.0, 0.0]],
            ],
            generate_boundary: gen_b,
            use_shape_z: true,
            profile: Vec::new(),
            vertex_z: vec![10.0; 8],
            elev_pt_tolerance: 20.0,
        };
        match polygon_tin(&mp_z, &[], LengthUnits::Feet, "MpShapeZ", false) {
            Err(MapError::Unsupported(m)) => {
                assert!(m.contains("MpShapeZ") && m.contains("multi-part"), "{m}");
            }
            other => {
                panic!(
                    "expected Unsupported for multi-part shape-file Z (gen_b={gen_b}), got {other:?}"
                )
            }
        }
    }
}
