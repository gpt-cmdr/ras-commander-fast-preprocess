// A bounds hierarchy over contiguous polygon edges. Reading leaves in ring order
// preserves the original tie order when hits have equal face stations.
type EdgeBounds = (f64, f64, f64, f64);

struct EdgeNode {
    bounds: EdgeBounds,
    right: usize,
}

pub(crate) struct PolygonEdges {
    edges: Vec<([[f64; 2]; 2], bool)>,
    nodes: Vec<EdgeNode>,
}

impl PolygonEdges {
    const LEAF_SIZE: usize = 16;

    pub(crate) fn new(rings: &[Vec<[f64; 2]>]) -> Self {
        let mut edges = Vec::new();
        for ring in rings {
            for w in ring.windows(2) {
                edges.push(([w[0], w[1]], ring.len() >= 3));
            }
            if ring.len() > 2 && ring[0] != ring[ring.len() - 1] {
                edges.push(([ring[ring.len() - 1], ring[0]], true));
            }
        }
        let mut nodes = Vec::new();
        if !edges.is_empty() {
            Self::build(&edges, &mut nodes);
        }
        Self { edges, nodes }
    }

    fn edge_bounds([a, b]: [[f64; 2]; 2]) -> EdgeBounds {
        (
            a[0].min(b[0]),
            a[0].max(b[0]),
            a[1].min(b[1]),
            a[1].max(b[1]),
        )
    }

    fn union(a: EdgeBounds, b: EdgeBounds) -> EdgeBounds {
        (a.0.min(b.0), a.1.max(b.1), a.2.min(b.2), a.3.max(b.3))
    }

    fn build(edges: &[([[f64; 2]; 2], bool)], nodes: &mut Vec<EdgeNode>) -> EdgeBounds {
        let at = nodes.len();
        let first = Self::edge_bounds(edges[0].0);
        nodes.push(EdgeNode {
            bounds: first,
            right: 0,
        });
        let bounds = if edges.len() <= Self::LEAF_SIZE {
            edges[1..]
                .iter()
                .fold(first, |b, &(e, _)| Self::union(b, Self::edge_bounds(e)))
        } else {
            let (left, right) = edges.split_at(edges.len() / 2);
            let left_bounds = Self::build(left, nodes);
            nodes[at].right = nodes.len();
            Self::union(left_bounds, Self::build(right, nodes))
        };
        nodes[at].bounds = bounds;
        bounds
    }

    pub(crate) fn visit(
        &self,
        bounds: EdgeBounds,
        epsilon: f64,
        mut visit: impl FnMut([[f64; 2]; 2], bool),
    ) {
        let intersects = |a: EdgeBounds| {
            !(a.1 + epsilon < bounds.0
                || a.0 - epsilon > bounds.1
                || a.3 + epsilon < bounds.2
                || a.2 - epsilon > bounds.3)
        };
        fn walk(
            nodes: &[EdgeNode],
            node: usize,
            edges: &[([[f64; 2]; 2], bool)],
            intersects: &impl Fn(EdgeBounds) -> bool,
            visit: &mut impl FnMut([[f64; 2]; 2], bool),
        ) {
            let current = &nodes[node];
            if !intersects(current.bounds) {
                return;
            }
            if current.right == 0 {
                for &(edge, in_ring) in edges {
                    if intersects(PolygonEdges::edge_bounds(edge)) {
                        visit(edge, in_ring);
                    }
                }
            } else {
                let (left, right) = edges.split_at(edges.len() / 2);
                walk(nodes, node + 1, left, intersects, visit);
                walk(nodes, current.right, right, intersects, visit);
            }
        }
        if !self.nodes.is_empty() {
            walk(&self.nodes, 0, &self.edges, &intersects, &mut visit);
        }
    }

    pub(crate) fn contains(
        &self,
        [min_x, max_x, min_y, max_y]: [f64; 4],
        [x, y]: [f64; 2],
    ) -> bool {
        if !(x >= min_x && x <= max_x && y >= min_y && y <= max_y) {
            return false;
        }
        let mut inside = false;
        // Even-odd evaluates each edge in reverse ring order of its endpoints. Keep
        // that arithmetic, including strict comparisons at vertices and edges.
        self.visit(
            (f64::NEG_INFINITY, f64::INFINITY, y, y),
            0.0,
            |[b, a], in_ring| {
                if in_ring && (a[1] > y) != (b[1] > y) {
                    let xi = a[0] + (y - a[1]) * (b[0] - a[0]) / (b[1] - a[1]);
                    inside ^= x < xi;
                }
            },
        );
        inside
    }
}

#[cfg(test)]
mod tests {
    use super::PolygonEdges;
    use crate::landcover::RegionPolygon;

    #[test]
    fn indexed_queries_keep_ring_order_and_boundary_arithmetic() {
        let mut ring: Vec<_> = (0..50).map(|i| [f64::from(i), 0.0]).collect();
        ring.extend((0..50).rev().map(|i| [f64::from(i), 5.0]));
        let polygon = RegionPolygon::new(vec![ring]);
        let edges = PolygonEdges::new(polygon.stored_rings());
        for x in [-1.0, 0.0, f64::EPSILON, 0.5, 49.0, 50.0] {
            for y in [-1.0, 0.0, f64::EPSILON, 2.5, 5.0, 6.0] {
                assert_eq!(
                    edges.contains(polygon.bounds(), [x, y]),
                    polygon.contains_stored(x, y),
                    "point [{x}, {y}]"
                );
            }
        }
        let mut visits = Vec::new();
        edges.visit((2.5, 3.5, 0.0, 5.0), 0.0, |edge, _| visits.push(edge));
        assert_eq!(
            visits,
            vec![
                [[2.0, 0.0], [3.0, 0.0]],
                [[3.0, 0.0], [4.0, 0.0]],
                [[4.0, 5.0], [3.0, 5.0]],
                [[3.0, 5.0], [2.0, 5.0]],
            ]
        );
    }
}
