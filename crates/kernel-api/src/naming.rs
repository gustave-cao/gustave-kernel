//! Persistent topological naming.
//!
//! Faces are named by their *origin* — the feature that created them and the role of
//! the generating entity — never by an index. Every kernel operation returns a
//! [`TopoHistory`] describing which names were generated, modified (possibly split) or
//! deleted, and [`resolve`] finds the current face for a stored reference with the
//! priority: exact origin → descendant → geometric match → explicit failure.

use gustave_math::{Point3, Vec3};
use serde::{Deserialize, Serialize};
use std::collections::{HashSet, VecDeque};
use std::fmt;

/// The role of a face with respect to the feature that produced it.
#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum FaceRole {
    /// Cap lying on the sketch-plane side of an extrusion (or the start of a partial
    /// revolution).
    StartCap,
    /// Cap at the far end of an extrusion (or the end of a partial revolution).
    EndCap,
    /// Lateral face swept by a profile segment during an extrusion.
    Side {
        /// Tag of the profile loop (see [`crate::ProfileLoop::tag`]).
        loop_index: u32,
        /// Tag of the profile segment (see [`crate::ProfileSegment::tag`]).
        segment_index: u32,
    },
    /// Face swept by a profile segment during a revolution.
    Revolved {
        /// Tag of the profile loop.
        loop_index: u32,
        /// Tag of the profile segment.
        segment_index: u32,
    },
    /// Face inherited from operand `input` of a combining operation (boolean…).
    FromInput {
        /// Operand index (0 = first/target, 1 = second/tool).
        input: u32,
        /// Name of the face in that operand.
        original: Box<TopoId>,
    },
    /// Face of an imported shape without construction history (e.g. an STL facet group).
    Imported {
        /// Index of the face group in the imported file.
        index: u32,
    },
}

/// A persistent face name: the creating feature plus the face's role in it.
#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct TopoId {
    /// Identifier of the creating feature (e.g. `"Extrude1"`).
    pub feature: String,
    /// Role of the face in that feature.
    pub role: FaceRole,
}

impl TopoId {
    /// Creates a name.
    pub fn new(feature: impl Into<String>, role: FaceRole) -> Self {
        Self {
            feature: feature.into(),
            role,
        }
    }

    /// Wraps `original` as coming from operand `input` of `feature`.
    pub fn from_input(feature: impl Into<String>, input: u32, original: TopoId) -> Self {
        Self::new(
            feature,
            FaceRole::FromInput {
                input,
                original: Box::new(original),
            },
        )
    }

    /// Returns `true` if `ancestor` is this name or appears in its chain of
    /// [`FaceRole::FromInput`] originals.
    pub fn descends_from(&self, ancestor: &TopoId) -> bool {
        let mut cur = self;
        loop {
            if cur == ancestor {
                return true;
            }
            match &cur.role {
                FaceRole::FromInput { original, .. } => cur = original,
                _ => return false,
            }
        }
    }

    /// The innermost original name (strips all [`FaceRole::FromInput`] wrappers).
    pub fn root(&self) -> &TopoId {
        let mut cur = self;
        while let FaceRole::FromInput { original, .. } = &cur.role {
            cur = original;
        }
        cur
    }
}

impl fmt::Display for TopoId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}/", self.feature)?;
        match &self.role {
            FaceRole::StartCap => write!(f, "start"),
            FaceRole::EndCap => write!(f, "end"),
            FaceRole::Side {
                loop_index,
                segment_index,
            } => write!(f, "side[{loop_index}:{segment_index}]"),
            FaceRole::Revolved {
                loop_index,
                segment_index,
            } => write!(f, "rev[{loop_index}:{segment_index}]"),
            FaceRole::FromInput { input, original } => write!(f, "in{input}({original})"),
            FaceRole::Imported { index } => write!(f, "imported[{index}]"),
        }
    }
}

/// A persistent reference to an edge, named by its two adjacent faces.
#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct EdgeRef {
    /// First adjacent face.
    pub a: TopoId,
    /// Second adjacent face.
    pub b: TopoId,
}

/// Topological changes made by one operation.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct TopoHistory {
    /// Names created by the operation from non-face entities (sketch segments…).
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

/// A stored reference to a face: its name plus an optional geometric signature
/// captured when the reference was made (enables the geometric fallback).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FaceRef {
    /// Persistent name at the time of reference.
    pub id: TopoId,
    /// Normal at the time of reference.
    pub normal: Option<Vec3>,
    /// Centroid at the time of reference.
    pub centroid: Option<Point3>,
}

impl FaceRef {
    /// Reference by name only.
    pub fn by_id(id: TopoId) -> Self {
        Self {
            id,
            normal: None,
            centroid: None,
        }
    }

    /// Reference capturing the geometric signature of a face.
    pub fn from_descriptor(d: &FaceDescriptor) -> Self {
        Self {
            id: d.id.clone(),
            normal: Some(d.normal),
            centroid: Some(d.centroid),
        }
    }
}

/// Tolerances for the geometric fallback of [`resolve`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct MatchTolerance {
    /// Maximum angle between normals (radians).
    pub angle: f64,
    /// Maximum centroid distance (model units).
    pub distance: f64,
}

impl Default for MatchTolerance {
    fn default() -> Self {
        Self {
            angle: 1e-3,
            distance: 1e-3,
        }
    }
}

/// How a reference was resolved.
#[derive(Debug, Clone, PartialEq)]
pub enum Resolution {
    /// A face with exactly the same origin exists.
    Exact(TopoId),
    /// The face was modified/split: these current faces descend from it.
    Descendants(Vec<TopoId>),
    /// No name matches, but a face with the same normal and a close centroid exists.
    Geometric(TopoId),
    /// Nothing matches: the dependent feature must be repaired by the user.
    Failed(String),
}

impl Resolution {
    /// The resolved faces (empty on failure).
    pub fn faces(&self) -> Vec<TopoId> {
        match self {
            Resolution::Exact(id) | Resolution::Geometric(id) => vec![id.clone()],
            Resolution::Descendants(ids) => ids.clone(),
            Resolution::Failed(_) => Vec::new(),
        }
    }

    /// Returns `true` unless the resolution failed.
    pub fn is_resolved(&self) -> bool {
        !matches!(self, Resolution::Failed(_))
    }
}

/// Resolves a face reference against the faces of the current shape.
///
/// `histories` are the histories of the operations applied since the reference was
/// made, in order; descendants are found both through these histories and through
/// [`FaceRole::FromInput`] wrapping of names.
pub fn resolve(
    reference: &FaceRef,
    current: &[FaceDescriptor],
    histories: &[&TopoHistory],
    tol: &MatchTolerance,
) -> Resolution {
    // (a) exact origin.
    if let Some(f) = current.iter().find(|f| f.id == reference.id) {
        return Resolution::Exact(f.id.clone());
    }
    // (b) descendants through histories (transitively) and FromInput wrapping.
    let mut reachable: HashSet<TopoId> = HashSet::new();
    let mut queue = VecDeque::from([reference.id.clone()]);
    reachable.insert(reference.id.clone());
    while let Some(id) = queue.pop_front() {
        for h in histories {
            for next in h.successors(&id) {
                if reachable.insert(next.clone()) {
                    queue.push_back(next.clone());
                }
            }
        }
    }
    let mut desc: Vec<TopoId> = current
        .iter()
        .filter(|f| reachable.iter().any(|r| f.id.descends_from(r)))
        .map(|f| f.id.clone())
        .collect();
    desc.dedup();
    if !desc.is_empty() {
        return Resolution::Descendants(desc);
    }
    // (c) geometric match.
    if let (Some(n), Some(c)) = (reference.normal, reference.centroid) {
        let best = current
            .iter()
            .filter(|f| {
                let ang = f.normal.angle_to(n);
                f.normal.length() > 0.5 && n.length() > 0.5 && ang <= tol.angle
            })
            .map(|f| (f, f.centroid.distance(c)))
            .filter(|(_, d)| *d <= tol.distance)
            .min_by(|a, b| a.1.total_cmp(&b.1));
        if let Some((f, _)) = best {
            return Resolution::Geometric(f.id.clone());
        }
    }
    // (d) explicit failure.
    Resolution::Failed(format!("face {} no longer exists", reference.id))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn side(f: &str, s: u32) -> TopoId {
        TopoId::new(
            f,
            FaceRole::Side {
                loop_index: 0,
                segment_index: s,
            },
        )
    }

    fn desc(id: TopoId, n: Vec3, c: Point3) -> FaceDescriptor {
        FaceDescriptor {
            id,
            normal: n,
            centroid: c,
            area: 1.0,
        }
    }

    #[test]
    fn exact_then_descendant_then_geometric() {
        let id = side("E1", 2);
        let wrapped = TopoId::from_input("B1", 0, id.clone());
        let cur = vec![desc(wrapped.clone(), Vec3::X, Point3::ORIGIN)];
        let r = FaceRef::by_id(id.clone());
        assert_eq!(
            resolve(&r, &cur, &[], &MatchTolerance::default()),
            Resolution::Descendants(vec![wrapped])
        );
        let cur2 = vec![desc(id.clone(), Vec3::X, Point3::ORIGIN)];
        assert_eq!(
            resolve(&r, &cur2, &[], &MatchTolerance::default()),
            Resolution::Exact(id.clone())
        );
        // Renamed with no history: geometric fallback.
        let other = side("E9", 7);
        let cur3 = vec![desc(other.clone(), Vec3::X, Point3::new(0.0, 0.0, 1e-4))];
        let rg = FaceRef {
            id: id.clone(),
            normal: Some(Vec3::X),
            centroid: Some(Point3::ORIGIN),
        };
        assert_eq!(
            resolve(&rg, &cur3, &[], &MatchTolerance::default()),
            Resolution::Geometric(other)
        );
        let cur4 = vec![desc(side("E9", 7), Vec3::Y, Point3::ORIGIN)];
        assert!(!resolve(&rg, &cur4, &[], &MatchTolerance::default()).is_resolved());
    }

    #[test]
    fn descendant_through_history() {
        let a = side("E1", 0);
        let b1 = side("S1", 10);
        let b2 = side("S1", 11);
        let h = TopoHistory {
            generated: vec![],
            modified: vec![(a.clone(), b1.clone()), (a.clone(), b2.clone())],
            deleted: vec![],
        };
        let cur = vec![
            desc(b1.clone(), Vec3::X, Point3::ORIGIN),
            desc(b2.clone(), Vec3::X, Point3::ORIGIN),
        ];
        let r = resolve(&FaceRef::by_id(a), &cur, &[&h], &MatchTolerance::default());
        assert_eq!(r, Resolution::Descendants(vec![b1, b2]));
    }

    #[test]
    fn display_and_serde() {
        let id = TopoId::from_input("B1", 1, side("E1", 3));
        assert_eq!(id.to_string(), "B1/in1(E1/side[0:3])");
        let json = serde_json::to_string(&id).expect("ser");
        let back: TopoId = serde_json::from_str(&json).expect("de");
        assert_eq!(back, id);
        assert_eq!(id.root(), &side("E1", 3));
    }
}
