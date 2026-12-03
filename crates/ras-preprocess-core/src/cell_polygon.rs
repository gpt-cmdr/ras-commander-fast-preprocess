//! Cell polygons in native vertex order (the native routine).
//!
//! A real cell's ring walks its faces in `Cells Face and Orientation` order. A face the cell
//! owns as `Cell 0` (`Faces Cell Indexes` column 0) is walked forwards (face point A, the
//! face's curved interior points, face point B); any other face backwards. Only the first face
//! contributes its starting face point; each face then ends at the next face's start. The whole
//! ring is reversed at the end and closed by the polygon type. A ghost cell (one face) is the
//! degenerate ring A, interior points, B, interior points reversed (not reversed afterwards).
//!
//! The vertex order matters for parity: the polygon area sums trapezoids in this order and the
//! rasterizer's tie rules depend on vertex neighbours.

/// Mesh topology borrowed from the geometry HDF datasets.
#[derive(Clone, Copy, Debug)]
pub struct MeshTopology<'a> {
    /// `Cells Face and Orientation Info` (`[start, count]` per cell).
    pub cell_face_info: &'a [[i32; 2]],
    /// `Cells Face and Orientation Values` (`[face, orientation]`).
    pub cell_face_values: &'a [[i32; 2]],
    /// `Faces FacePoint Indexes` (`[A, B]`).
    pub face_facepoints: &'a [[i32; 2]],
    /// `Faces Cell Indexes` (`[cell 0, cell 1]`).
    pub face_cells: &'a [[i32; 2]],
    /// `FacePoints Coordinate`.
    pub facepoint_xy: &'a [[f64; 2]],
    /// `Faces Perimeter Info` (`[start, count]` per face), when any face is curved.
    pub face_perimeter_info: Option<&'a [[i32; 2]]>,
    /// `Faces Perimeter Values` (`[x, y]`).
    pub face_perimeter_values: Option<&'a [[f64; 2]]>,
}

#[derive(Debug, Clone, PartialEq)]
pub enum TopologyError {
    CellOutOfRange(usize),
    BadIndex { what: &'static str, index: i64 },
}

impl std::error::Error for TopologyError {}

impl std::fmt::Display for TopologyError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::CellOutOfRange(c) => write!(f, "cell {c} is out of range"),
            Self::BadIndex { what, index } => write!(f, "invalid {what} index {index}"),
        }
    }
}

impl<'a> MeshTopology<'a> {
    pub fn cell_count(&self) -> usize {
        self.cell_face_info.len()
    }

    /// The faces of a cell, in stored order.
    pub fn cell_faces(&self, cell: usize) -> Result<&'a [[i32; 2]], TopologyError> {
        let [start, count] = *self
            .cell_face_info
            .get(cell)
            .ok_or(TopologyError::CellOutOfRange(cell))?;
        let (s, n) = (start as usize, count.max(0) as usize);
        self.cell_face_values
            .get(s..s + n)
            .ok_or(TopologyError::BadIndex {
                what: "cell face",
                index: start as i64,
            })
    }

    /// A ghost (virtual) cell has exactly one face.
    pub fn is_ghost(&self, cell: usize) -> bool {
        self.cell_face_info.get(cell).is_some_and(|i| i[1] == 1)
    }

    fn facepoint(&self, fp: i32) -> Result<[f64; 2], TopologyError> {
        usize::try_from(fp)
            .ok()
            .and_then(|i| self.facepoint_xy.get(i).copied())
            .ok_or(TopologyError::BadIndex {
                what: "face point",
                index: fp as i64,
            })
    }

    fn interior(&self, face: usize) -> &'a [[f64; 2]] {
        let (Some(info), Some(values)) = (self.face_perimeter_info, self.face_perimeter_values)
        else {
            return &[];
        };
        match info.get(face) {
            Some(&[start, count]) if count > 0 => values
                .get(start as usize..(start + count) as usize)
                .unwrap_or(&[]),
            _ => &[],
        }
    }

    /// The cell's ring (not yet closed) into `out`, in native order. Empty for a cell without
    /// faces.
    pub fn cell_ring(&self, cell: usize, out: &mut Vec<[f64; 2]>) -> Result<(), TopologyError> {
        out.clear();
        let faces = self.cell_faces(cell)?;
        if faces.is_empty() {
            return Ok(());
        }
        let face_of = |f: i32| -> Result<usize, TopologyError> {
            usize::try_from(f)
                .ok()
                .filter(|&i| i < self.face_facepoints.len() && i < self.face_cells.len())
                .ok_or(TopologyError::BadIndex {
                    what: "face",
                    index: f as i64,
                })
        };
        if faces.len() == 1 {
            let f = face_of(faces[0][0])?;
            let [a, b] = self.face_facepoints[f];
            let interior = self.interior(f);
            out.push(self.facepoint(a)?);
            out.extend_from_slice(interior);
            out.push(self.facepoint(b)?);
            out.extend(interior.iter().rev());
            return Ok(());
        }
        for (i, fo) in faces.iter().enumerate() {
            let f = face_of(fo[0])?;
            let [a, b] = self.face_facepoints[f];
            let interior = self.interior(f);
            if cell as i64 == self.face_cells[f][0] as i64 {
                if i == 0 {
                    out.push(self.facepoint(a)?);
                }
                out.extend_from_slice(interior);
                out.push(self.facepoint(b)?);
                continue;
            }
            if i == 0 {
                if b == -1 {
                    continue;
                }
                out.push(self.facepoint(b)?);
            }
            out.extend(interior.iter().rev());
            if a != -1 {
                out.push(self.facepoint(a)?);
            }
        }
        out.reverse();
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::polygon_raster::Polygon;

    #[test]
    fn two_triangle_mesh_rings_are_clockwise() {
        // Face points: 0 (0,0), 1 (1,0), 2 (1,1), 3 (0,1). Cells 0 (lower-right triangle),
        // 1 (upper-left triangle) share the diagonal face 0 (0 -> 2).
        let fp = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        let faces = [[0, 2], [0, 1], [1, 2], [2, 3], [3, 0]];
        let face_cells = [[1, 0], [0, -1], [0, -1], [1, -1], [1, -1]];
        // Faces of cell 0 counter-clockwise: 1 (0->1), 2 (1->2), 0 (2->0, reversed).
        let info = [[0, 3], [3, 3]];
        let values = [[1, 1], [2, 1], [0, -1], [0, 1], [3, 1], [4, 1]];
        let topo = MeshTopology {
            cell_face_info: &info,
            cell_face_values: &values,
            face_facepoints: &faces,
            face_cells: &face_cells,
            facepoint_xy: &fp,
            face_perimeter_info: None,
            face_perimeter_values: None,
        };
        let mut ring = Vec::new();
        topo.cell_ring(0, &mut ring).unwrap();
        let p = Polygon::new(ring.clone());
        assert!(p.area() > 0.0, "{ring:?}");
        assert!((p.area() - 0.5).abs() < 1e-12);
        topo.cell_ring(1, &mut ring).unwrap();
        let p = Polygon::new(ring.clone());
        assert!((p.area() - 0.5).abs() < 1e-12, "{ring:?}");
    }
}
