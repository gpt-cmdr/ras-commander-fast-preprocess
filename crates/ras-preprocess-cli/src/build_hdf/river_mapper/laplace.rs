//! Ordered sparse interpolation for 1D strip qualification.

#[cfg(test)]
use std::path::Path;
use std::{collections::BTreeMap, io};

fn invalid(message: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

type Point = [f64; 2];
type Triangle = [usize; 3];
type Neighbors = Vec<(usize, f64)>;

pub(super) struct Stiffness {
    neighbors: Vec<Neighbors>,
    #[cfg(test)]
    perimeter: Vec<bool>,
}

impl Stiffness {
    pub(super) fn new(points: &[Point], triangles: &[Triangle]) -> io::Result<Self> {
        let mut neighbors = vec![Vec::new(); points.len()];
        let mut edge_counts = BTreeMap::<_, usize>::new();
        for &[a, b, c] in triangles {
            if a == b || b == c || c == a || [a, b, c].iter().any(|&i| i >= points.len()) {
                return Err(invalid("invalid triangle vertices"));
            }
            for [from, to] in [[a, b], [b, c], [c, a]] {
                *edge_counts.entry([from.min(to), from.max(to)]).or_default() += 1;
            }
            let [[x0, y0], [x1, y1], [x2, y2]] = [points[a], points[b], points[c]];
            let area = ((x1 - x0) * (y2 - y0) - (y1 - y0) * (x2 - x0)).abs() * 0.5;
            if area == 0.0 || !area.is_finite() {
                return Err(invalid("degenerate triangle"));
            }
            let y = [y1 - y2, y2 - y0, y0 - y1];
            let x = [x1 - x2, x2 - x0, x0 - x1];
            let triangle = [a, b, c];
            for (u, &i) in triangle.iter().enumerate() {
                for (v, &j) in triangle.iter().enumerate() {
                    if i != j {
                        let row: &mut Neighbors = &mut neighbors[i];
                        let w = (y[u] * y[v] + x[u] * x[v]) / (area * 0.5);
                        // Preserve the first occurrence of each neighbor in stored triangle order.
                        if let Some((_, total)) = row.iter_mut().find(|(other, _)| *other == j) {
                            *total += w;
                        } else {
                            row.push((j, w));
                        }
                    }
                }
            }
        }
        if edge_counts.values().any(|&count| count > 2) {
            return Err(invalid(
                "triangle edge has more than two incident triangles",
            ));
        }
        #[cfg(test)]
        let perimeter = {
            let mut perimeter = vec![false; points.len()];
            for ([i, j], count) in edge_counts {
                if count == 1 {
                    perimeter[i] = true;
                    perimeter[j] = true;
                }
            }
            perimeter
        };
        Ok(Self {
            neighbors,
            #[cfg(test)]
            perimeter,
        })
    }

    pub(super) fn solve(&self, prescribed: &[Option<f64>]) -> io::Result<Vec<f64>> {
        if prescribed.len() != self.neighbors.len()
            || prescribed.iter().flatten().any(|v| !v.is_finite())
        {
            return Err(invalid("invalid Dirichlet input"));
        }
        let (minimum, maximum) = prescribed
            .iter()
            .flatten()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), &value| {
                (low.min(value), high.max(value))
            });
        if !minimum.is_finite() || !maximum.is_finite() {
            return Err(invalid("no prescribed triangle values"));
        }
        let midpoint = (minimum + maximum) * 0.5;
        let mut matrix = Vec::with_capacity(self.neighbors.len());
        let mut rhs = Vec::with_capacity(self.neighbors.len());
        let mut values = Vec::with_capacity(self.neighbors.len());
        for (row, fixed) in self.neighbors.iter().zip(prescribed) {
            if let Some(value) = fixed {
                matrix.push((1.0, &[][..]));
                rhs.push(*value);
                values.push(*value);
            } else if row.is_empty() {
                matrix.push((1.0, &[][..]));
                rhs.push(0.0);
                values.push(0.0);
            } else {
                let sum = row.iter().fold(0.0, |total, (_, weight)| total + weight);
                let diagonal = 0.0 - sum;
                if diagonal == 0.0 || !diagonal.is_finite() {
                    return Err(invalid("invalid stiffness matrix diagonal"));
                }
                matrix.push((diagonal, row.as_slice()));
                rhs.push(0.0);
                values.push(midpoint);
            }
        }
        let tolerance = if maximum == minimum {
            1.0e-6
        } else {
            (maximum - minimum) * 1.0e-6
        };
        bicg(&matrix, &rhs, &mut values, tolerance)?;
        for (value, fixed) in values.iter_mut().zip(prescribed) {
            *value = fixed.unwrap_or_else(|| value.clamp(minimum, maximum));
        }
        Ok(values)
    }
}

type Row<'a> = (f64, &'a [(usize, f64)]);

fn inner_product(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).fold(0.0, |sum, (a, b)| sum + a * b)
}

fn diagonal_scale(matrix: &[Row<'_>], values: &[f64]) -> Vec<f64> {
    matrix
        .iter()
        .zip(values)
        .map(|((diagonal, _), v)| v / diagonal)
        .collect()
}

fn multiply(matrix: &[Row<'_>], values: &[f64]) -> Vec<f64> {
    matrix
        .iter()
        .zip(values)
        .map(|((d, row), v)| {
            row.iter()
                .fold(d * v, |sum, (j, weight)| sum + weight * values[*j])
        })
        .collect()
}

fn multiply_transpose(matrix: &[Row<'_>], values: &[f64]) -> Vec<f64> {
    let mut output = matrix
        .iter()
        .zip(values)
        .map(|((d, _), v)| d * v)
        .collect::<Vec<_>>();
    for ((_, row), v) in matrix.iter().zip(values) {
        for &(j, weight) in *row {
            output[j] += weight * v;
        }
    }
    output
}

fn bicg(matrix: &[Row<'_>], rhs: &[f64], values: &mut [f64], tolerance: f64) -> io::Result<()> {
    let norm_rhs = inner_product(rhs, rhs).sqrt();
    if norm_rhs == 0.0 {
        return Ok(());
    }
    let mut residual = rhs
        .iter()
        .zip(multiply(matrix, values))
        .map(|(b, v)| b - v)
        .collect::<Vec<_>>();
    if inner_product(&residual, &residual) == 0.0 {
        return Ok(());
    }
    let mut conjugate_residual = residual.clone();
    let mut search = vec![0.0; values.len()];
    let mut conjugate_search = search.clone();
    let mut rho_previous = 1.0;
    for iteration in 0..values.len() {
        let z = diagonal_scale(matrix, &residual);
        let zt = diagonal_scale(matrix, &conjugate_residual);
        let rho = inner_product(&z, &conjugate_residual);
        if iteration == 0 {
            search = z;
            conjugate_search = zt;
        } else {
            let beta = rho / rho_previous;
            for i in 0..values.len() {
                search[i] = beta * search[i] + z[i];
                conjugate_search[i] = beta * conjugate_search[i] + zt[i];
            }
        }
        let product = multiply(matrix, &search);
        let product_transpose = multiply_transpose(matrix, &conjugate_search);
        let denominator = inner_product(&product, &conjugate_search);
        let alpha = rho / denominator;
        if !alpha.is_finite() {
            return Err(invalid("bi-conjugate gradient step broke down"));
        }
        for i in 0..values.len() {
            values[i] += alpha * search[i];
            residual[i] -= alpha * product[i];
            conjugate_residual[i] -= alpha * product_transpose[i];
        }
        if inner_product(&residual, &residual).sqrt() / norm_rhs < tolerance {
            return Ok(());
        }
        rho_previous = rho;
    }
    Err(invalid("bi-conjugate gradient solve did not converge"))
}

#[test]
fn affine_field_is_preserved_at_interior_vertex() -> io::Result<()> {
    let xy = [[0., 0.], [2., 0.], [2., 2.], [0., 2.], [0.5, 1.]];
    let triangles = [[0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]];
    let system = Stiffness::new(&xy, &triangles)?;
    assert_eq!(system.perimeter, [true, true, true, true, false]);
    let values = system.solve(&[Some(0.), Some(4.), Some(6.), Some(2.), None])?;
    assert_eq!(&values[..4], &[0., 4., 6., 2.]);
    assert!((values[4] - 2.0).abs() < 1.0e-12);
    Ok(())
}

#[test]
fn pinned_tin_laplace_replay() -> Result<(), Box<dyn std::error::Error>> {
    let Some(path) = std::env::var_os("RAS_PREPROCESS_C3_LAPLACE_REFERENCE") else {
        return Ok(());
    };
    let hdf = ras_commander_fast_preprocess_hdf::GeometryHdf::open(Path::new(&path))?;
    let group = hdf
        .file()
        .group("/Geometry/Cross Section Interpolation Surfaces")?;
    let info = group.dataset("TIN Info")?.read_array::<i32>()?;
    let points = group.dataset("TIN Points")?.read_array::<f64>()?;
    let triangles = group.dataset("TIN Triangles")?.read_array::<i32>()?;
    assert_eq!(info.shape().get(1), Some(&4));
    assert_eq!(points.shape().get(1), Some(&4));
    assert_eq!(triangles.shape().get(1), Some(&3));
    let rows = info
        .as_slice()
        .ok_or("TIN Info must be contiguous")?
        .as_chunks::<4>()
        .0;
    let points = points
        .as_slice()
        .ok_or("TIN Points must be contiguous")?
        .as_chunks::<4>()
        .0;
    let triangles = triangles
        .as_slice()
        .ok_or("TIN Triangles must be contiguous")?
        .as_chunks::<3>()
        .0;
    let mut counts = [0; 2];
    for (strip, &[ps, pn, ts, tn]) in rows.iter().enumerate() {
        let (ps, pn, ts, tn) = (
            usize::try_from(ps)?,
            usize::try_from(pn)?,
            usize::try_from(ts)?,
            usize::try_from(tn)?,
        );
        let xy = points[ps..ps + pn]
            .iter()
            .map(|&[x, y, _, _]| [x, y])
            .collect::<Vec<_>>();
        let local_triangles = triangles[ts..ts + tn]
            .iter()
            .map(|&[a, b, c]| {
                Ok::<_, std::num::TryFromIntError>([
                    usize::try_from(a)?,
                    usize::try_from(b)?,
                    usize::try_from(c)?,
                ])
            })
            .collect::<Result<Vec<_>, _>>()?;
        let system = Stiffness::new(&xy, &local_triangles)?;
        let source = &points[ps..ps + pn];
        let inferred_z_on_cut = |z| z == 0.0 || z == 1.0;
        // The pinned topology and prescribed data isolate the numerical solve.
        // The first strip has no independently prescribed Z on the outer edge.
        // In other strips, boundary splits can carry additional prescribed Z.
        for axis in 2..4 {
            if axis == 2 && strip != 0 {
                continue;
            }
            let prescribed = source
                .iter()
                .enumerate()
                .map(|(i, &[_, _, z, m])| {
                    let fixed = if axis == 2 {
                        inferred_z_on_cut(z) || m == 0.0
                    } else {
                        inferred_z_on_cut(z)
                            || system.perimeter[i]
                            || matches!(m, -2.0 | -1.0 | 0.0 | 1.0 | 2.0)
                    };
                    fixed.then_some(source[i][axis])
                })
                .collect::<Vec<_>>();
            let actual = system.solve(&prescribed)?;
            for (i, result) in actual.iter().enumerate() {
                if prescribed[i].is_none() {
                    counts[axis - 2] += 1;
                    assert_eq!(
                        result.to_bits(),
                        source[i][axis].to_bits(),
                        "strip {strip}, point {i}, dimension {axis}"
                    );
                }
            }
        }
    }
    assert!(
        counts.iter().all(|&n| n > 0),
        "reference must have unknown Z and M values"
    );
    println!(
        "{} strips, {} unknown Z and {} unknown M values bitwise",
        rows.len(),
        counts[0],
        counts[1]
    );
    Ok(())
}
