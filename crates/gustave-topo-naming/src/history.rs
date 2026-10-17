//! Topological history of an operation and geometric descriptors of named entities.

use crate::id::{EdgeId, TopoId, VertexId};
use gustave_math::{Point3, Vec3};
use serde::{Deserialize, Serialize};

/// Topological changes made by one operation.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct TopoHistory {
    /// Names created by the operation from non-face entities (sketch segments, edges…).
    pub generated: Vec<TopoId>,
    /// `(input name, output name)` pairs. One input may map to several outputs (split)
    /// and several inputs to one output (merge).
    pub modified: Vec<(TopoId, TopoId)>,
    /// Input names that no longer exist in the output.
    pub deleted: Vec<TopoId>,
}

impl TopoHistory {
    /// Direct successors of `id` in this history.
    pub fn successors<'a>(&'a self, id: &'a TopoId) -> impl Iterator<Item = &'a TopoId> + 'a {
        self.modified
            .iter()
            .filter(move |(from, _)| from == id)
            .map(|(_, to)| to)
    }

    /// Returns `true` if `id` was explicitly deleted.
    pub fn is_deleted(&self, id: &TopoId) -> bool {
        self.deleted.contains(id)
    }

    /// Appends another history (a later operation) to this one.
    pub fn extend(&mut self, later: TopoHistory) {
        self.generated.extend(later.generated);
        self.modified.extend(later.modified);
        self.deleted.extend(later.deleted);
    }
}

/// Geometric summary of a face, used for geometric matching and diagnostics.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FaceDescriptor {
    /// Persistent name.
    pub id: TopoId,
    /// Area-weighted mean unit normal (may be near zero for closed curved faces).
    pub normal: Vec3,
    /// Area centroid.
    pub centroid: Point3,
    /// Area.
    pub area: f64,
}

/// Geometric summary of a named edge (one piece of the boundary between two faces).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EdgeDescriptor {
    /// Persistent name.
    pub id: EdgeId,
    /// Polyline of the edge, from its start vertex to its end vertex (for a closed
    /// edge, the first point is repeated at the end).
    pub points: Vec<Point3>,
    /// `true` for a closed edge (no end vertices, e.g. the rim of a cylinder).
    pub closed: bool,
    /// Length of the polyline.
    pub length: f64,
    /// Point at half the length along the polyline.
    pub midpoint: Point3,
    /// Start vertex (`None` for a closed edge).
    pub start: Option<VertexId>,
    /// End vertex (`None` for a closed edge).
    pub end: Option<VertexId>,
    /// `Some(true)` when the solid is convex along the whole edge, `Some(false)` when
    /// concave along the whole edge, `None` when mixed or flat.
    pub convex: Option<bool>,
}

impl EdgeDescriptor {
    /// Unit vector from the first to the last point (`None` for a closed edge).
    pub fn direction(&self) -> Option<Vec3> {
        if self.closed {
            return None;
        }
        let (a, b) = (self.points.first()?, self.points.last()?);
        (*b - *a).normalized()
    }

    /// `true` if every point lies within `tol` of the chord (always `false` when
    /// closed).
    pub fn is_straight(&self, tol: f64) -> bool {
        let Some(d) = self.direction() else {
            return false;
        };
        let a = self.points[0];
        self.points.iter().all(|p| {
            let v = *p - a;
            (v - d * v.dot(d)).length() <= tol
        })
    }

    /// Distance from `p` to the polyline.
    pub fn distance_to(&self, p: Point3) -> f64 {
        if self.points.len() == 1 {
            return self.points[0].distance(p);
        }
        self.points
            .windows(2)
            .map(|w| segment_distance(w[0], w[1], p))
            .fold(f64::INFINITY, f64::min)
    }
}

fn segment_distance(a: Point3, b: Point3, p: Point3) -> f64 {
    let d = b - a;
    let l2 = d.length_squared();
    if l2 <= 0.0 {
        return a.distance(p);
    }
    let t = ((p - a).dot(d) / l2).clamp(0.0, 1.0);
    (a + d * t).distance(p)
}

/// Geometric summary of a named vertex.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VertexDescriptor {
    /// Persistent name.
    pub id: VertexId,
    /// Position.
    pub position: Point3,
}
