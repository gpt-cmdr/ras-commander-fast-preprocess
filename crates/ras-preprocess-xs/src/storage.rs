//! Storage-area products (workstream S2).
//!
//! `Geometry/Storage Areas/Polygon Area` is the only computed storage-area dataset of a
//! HEC-RAS 7.0.2 geometry without area associations: the elevation-volume curves
//! (`Volume Elevation Info` and `Values`) are authored inputs, copied through unchanged,
//! and compute never re-derives them from the terrain. Each area is the polygon's signed
//! area on the stored (counter-clockwise) ring, in float64:
//!
//! - `minY` is the minimum Y over every point of the polygon;
//! - for each part, a running float64 sum starts at zero and adds
//!   `((A.y - minY) + (B.y - minY)) * (B.x - A.x)` for each consecutive point pair, in
//!   that operation order and with plain sequential addition; the part sum times 0.5 is
//!   added to the total;
//! - a polygon with no points, fewer than four points when its first point equals its
//!   last, or fewer than three otherwise has area 0.
//!
//! Study: `2026-12-01-1d-inline-lateral-storage-connections-7.0.2.md` section 3.2.

use anyhow::{Context, Result, ensure};
use ras_commander_fast_preprocess_hdf::GeometryHdf;

use crate::topology::Product;

pub const STORAGE_AREAS: &str = "Geometry/Storage Areas";

fn int_rows<const N: usize>(hdf: &GeometryHdf, name: &str) -> Result<Vec<[i32; N]>> {
    let ds = hdf.file().dataset(&format!("{STORAGE_AREAS}/{name}"))?;
    ensure!(
        matches!(ds.shape(), [_, n] if *n as usize == N),
        "{name}: expected {N} columns, found {:?}",
        ds.shape()
    );
    Ok(ds
        .read_array::<i32>()?
        .into_raw_vec_and_offset()
        .0
        .chunks_exact(N)
        .map(|r| std::array::from_fn(|i| r[i]))
        .collect())
}

fn range<T>(values: &[T], start: i32, count: i32) -> Result<&[T]> {
    let start = usize::try_from(start)?;
    let count = usize::try_from(count)?;
    values
        .get(start..start.checked_add(count).context("polygon index overflow")?)
        .context("polygon range outside its values")
}

/// Signed area of one stored polygon (all parts), or 0 for an invalid polygon.
pub fn polygon_area(points: &[[f64; 2]], parts: &[[i32; 2]]) -> Result<f64> {
    let n = points.len();
    let closed = n > 0 && points[0] == points[n - 1];
    if n == 0 || (closed && n < 4) || n < 3 {
        return Ok(0.0);
    }
    let min_y = points.iter().map(|p| p[1]).fold(f64::INFINITY, f64::min);
    let mut total = 0.0f64;
    for &[start, count] in parts {
        let ring = range(points, start, count)?;
        let mut sum = 0.0f64;
        for pair in ring.windows(2) {
            let (a, b) = (pair[0], pair[1]);
            sum += ((a[1] - min_y) + (b[1] - min_y)) * (b[0] - a[0]);
        }
        total += sum * 0.5;
    }
    Ok(total)
}

/// `Polygon Area` of every storage area, in feature order, or `None` when the geometry
/// has no storage areas.
pub fn polygon_areas(hdf: &GeometryHdf) -> Result<Option<Product>> {
    let file = hdf.file();
    let Ok(attributes) = file.dataset(&format!("{STORAGE_AREAS}/Attributes")) else {
        return Ok(None);
    };
    let count = attributes.shape().first().copied().unwrap_or(0) as usize;
    if count == 0 {
        return Ok(None);
    }
    let info = int_rows::<4>(hdf, "Polygon Info")?;
    let parts = int_rows::<2>(hdf, "Polygon Parts")?;
    ensure!(
        info.len() == count,
        "Polygon Info does not have one row per storage area"
    );
    let points: Vec<[f64; 2]> = file
        .dataset(&format!("{STORAGE_AREAS}/Polygon Points"))?
        .read_array::<f64>()?
        .into_raw_vec_and_offset()
        .0
        .chunks_exact(2)
        .map(|r| [r[0], r[1]])
        .collect();
    let mut areas = Vec::with_capacity(count);
    for [point_start, point_count, part_start, part_count] in info {
        let polygon = range(&points, point_start, point_count)?;
        let polygon_parts = range(&parts, part_start, part_count)?;
        areas.push(polygon_area(polygon, polygon_parts)?);
    }
    Ok(Some(Product::f64(
        format!("{STORAGE_AREAS}/Polygon Area"),
        &areas,
    )))
}

/// Canonical SHA-256 digest of the authored storage-area polygon inputs
/// (`Polygon Info`, `Polygon Parts`, `Polygon Points`), matching
/// `scripts/hdf_writeback.py`'s staleness guard. Returns `None` when
/// `Geometry/Storage Areas/Attributes` is absent or empty.
pub fn polygon_inputs_sha256(hdf: &GeometryHdf) -> Result<Option<String>> {
    let file = hdf.file();
    let Ok(attributes) = file.dataset(&format!("{STORAGE_AREAS}/Attributes")) else {
        return Ok(None);
    };
    let count = attributes.shape().first().copied().unwrap_or(0) as usize;
    if count == 0 {
        return Ok(None);
    }
    let mut h = Sha256::new();
    for (name, dtype_str) in [
        ("Polygon Info", "<i4"),
        ("Polygon Parts", "<i4"),
        ("Polygon Points", "<f8"),
    ] {
        let path = format!("{STORAGE_AREAS}/{name}");
        let ds = file.dataset(&path)?;
        let shape_csv = ds
            .shape()
            .iter()
            .map(u64::to_string)
            .collect::<Vec<_>>()
            .join(",");
        h.update(format!("{path}:{shape_csv}:{dtype_str}\n").as_bytes());
        if dtype_str == "<i4" {
            let vals = ds.read_array::<i32>()?.into_raw_vec_and_offset().0;
            for v in vals {
                h.update(&v.to_le_bytes());
            }
        } else {
            let vals = ds.read_array::<f64>()?.into_raw_vec_and_offset().0;
            for v in vals {
                h.update(&v.to_le_bytes());
            }
        }
    }
    Ok(Some(h.finalize_hex()))
}

/// Minimal FIPS 180-4 SHA-256 hasher (avoids adding an external dependency for one small digest).
struct Sha256 {
    state: [u32; 8],
    buf: [u8; 64],
    buf_len: usize,
    total_len: u64,
}

impl Sha256 {
    const K: [u32; 64] = [
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4,
        0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe,
        0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f,
        0x4a7484aa, 0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7,
        0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc,
        0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b,
        0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070, 0x19a4c116,
        0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
        0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7,
        0xc67178f2,
    ];

    fn new() -> Self {
        Self {
            state: [
                0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab,
                0x5be0cd19,
            ],
            buf: [0; 64],
            buf_len: 0,
            total_len: 0,
        }
    }

    fn compress(&mut self, block: &[u8; 64]) {
        let mut w = [0u32; 64];
        for (i, chunk) in block.as_chunks::<4>().0.iter().enumerate() {
            w[i] = u32::from_be_bytes(*chunk);
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16]
                .wrapping_add(s0)
                .wrapping_add(w[i - 7])
                .wrapping_add(s1);
        }
        let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut h] = self.state;
        for (&k, &wi) in Self::K.iter().zip(&w) {
            let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
            let ch = (e & f) ^ ((!e) & g);
            let t1 = h
                .wrapping_add(s1)
                .wrapping_add(ch)
                .wrapping_add(k)
                .wrapping_add(wi);
            let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
            let maj = (a & b) ^ (a & c) ^ (b & c);
            let t2 = s0.wrapping_add(maj);
            h = g;
            g = f;
            f = e;
            e = d.wrapping_add(t1);
            d = c;
            c = b;
            b = a;
            a = t1.wrapping_add(t2);
        }
        for (s, v) in self.state.iter_mut().zip([a, b, c, d, e, f, g, h]) {
            *s = s.wrapping_add(v);
        }
    }

    fn update(&mut self, mut data: &[u8]) {
        self.total_len = self.total_len.wrapping_add(data.len() as u64);
        if self.buf_len > 0 {
            let take = (64 - self.buf_len).min(data.len());
            self.buf[self.buf_len..self.buf_len + take].copy_from_slice(&data[..take]);
            self.buf_len += take;
            data = &data[take..];
            if self.buf_len == 64 {
                let block = self.buf;
                self.compress(&block);
                self.buf_len = 0;
            }
        }
        let (chunks, rem) = data.as_chunks::<64>();
        for chunk in chunks {
            self.compress(chunk);
        }
        if !rem.is_empty() {
            self.buf[..rem.len()].copy_from_slice(rem);
            self.buf_len = rem.len();
        }
    }

    fn finalize_hex(mut self) -> String {
        let bit_len = self.total_len.wrapping_mul(8);
        self.update(&[0x80]);
        if self.buf_len > 56 {
            self.buf[self.buf_len..64].fill(0);
            let block = self.buf;
            self.compress(&block);
            self.buf_len = 0;
        }
        self.buf[self.buf_len..56].fill(0);
        self.buf[56..64].copy_from_slice(&bit_len.to_be_bytes());
        let block = self.buf;
        self.compress(&block);
        let mut hex = String::with_capacity(64);
        for word in self.state {
            use std::fmt::Write;
            let _ = write!(&mut hex, "{word:08x}");
        }
        hex
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The native sum is positive for a ring that runs clockwise in x-right, y-up axes,
    /// the orientation native stores (it reverses rings of the other orientation).
    #[test]
    fn stored_ring_orientation_gives_a_positive_area() {
        let stored = [[0.0, 0.0], [0.0, 3.0], [2.0, 3.0], [2.0, 0.0], [0.0, 0.0]];
        assert_eq!(polygon_area(&stored, &[[0, 5]]).unwrap(), 6.0);
        let reversed = [[0.0, 0.0], [2.0, 0.0], [2.0, 3.0], [0.0, 3.0], [0.0, 0.0]];
        assert_eq!(polygon_area(&reversed, &[[0, 5]]).unwrap(), -6.0);
    }

    #[test]
    fn storage_area_polygon_subtracts_the_signed_hole_without_connecting_rings() {
        let rings = [
            [0.0, 0.0],
            [0.0, 10.0],
            [10.0, 10.0],
            [10.0, 0.0],
            [0.0, 0.0],
            [3.0, 3.0],
            [7.0, 3.0],
            [7.0, 7.0],
            [3.0, 7.0],
            [3.0, 3.0],
        ];
        let area = polygon_area(&rings, &[[0, 5], [5, 5]]).unwrap();
        assert_eq!(area, 84.0);
    }

    #[test]
    fn degenerate_polygons_are_zero() {
        let closed = [[0.0, 0.0], [1.0, 1.0], [0.0, 0.0]];
        assert_eq!(polygon_area(&closed, &[[0, 3]]).unwrap(), 0.0);
        assert_eq!(
            polygon_area(&[[0.0, 0.0], [1.0, 0.0]], &[[0, 2]]).unwrap(),
            0.0
        );
        assert_eq!(polygon_area(&[], &[]).unwrap(), 0.0);
    }

    #[test]
    fn sha256_matches_nist_vectors() {
        let empty = Sha256::new().finalize_hex();
        assert_eq!(
            empty,
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
        );
        let mut abc = Sha256::new();
        abc.update(b"abc");
        assert_eq!(
            abc.finalize_hex(),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        );
        let mut two_block = Sha256::new();
        two_block.update(b"abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq");
        assert_eq!(
            two_block.finalize_hex(),
            "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1"
        );
    }
}
