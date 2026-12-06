//! Terrain modifications in native HEC-RAS 7.0.1 geometry preprocessing (workstream L): the
//! Stage 1 obstruction of face profiles (modifications crossing faces) and the Stage 4
//! evaluation per sub-grid pixel, for polygons (constant, control points, boundary
//! elevations), ground lines (any centreline, profile-less, control points, systems) and
//! ellipses (rotated or not).
pub mod affine;
pub(crate) mod buffer;
pub(crate) mod clipper;
pub mod contain;
pub mod ellipse;
pub mod fm;
pub mod gdip;
pub mod model;
pub mod order;
pub mod quadtree;
pub mod splice;
pub mod tin;
pub mod tincut;

pub use affine::{PierCap, PierShape, RectangleShape, TreeShape, TreeTrunk, TriangleShape};
pub use ellipse::{EllipseCrossingRule, EllipseSection, EllipseShape, EllipseTangent};
pub use model::{
    GroundLineSystemFix, Modifications, RawModifications, Stage1LayerPlan, TerrainSampler,
};

/// Union clockwise integer-grid polygon rings using the shared Clipper implementation.
pub fn integer_polygon_union(rings: &[Vec<[i64; 2]>]) -> Result<Vec<Vec<[i64; 2]>>, String> {
    use clipper::{ClipType, Clipper, IntPoint, PolyFillType, PolyType};
    let mut clipper = Clipper::new();
    for ring in rings {
        let path = ring
            .iter()
            .map(|&[x, y]| IntPoint::new(x, y))
            .collect::<Vec<_>>();
        if path.len() >= 3 {
            clipper
                .add_path(&path, PolyType::Subject, true)
                .map_err(|err| err.to_string())?;
        }
    }
    let mut result = Vec::new();
    clipper
        .execute(
            ClipType::Union,
            &mut result,
            PolyFillType::NonZero,
            PolyFillType::NonZero,
        )
        .map_err(|err| err.to_string())?;
    Ok(result
        .into_iter()
        .map(|ring| ring.into_iter().map(|p| [p.x, p.y]).collect())
        .collect())
}
