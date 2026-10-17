//! Resolution of stored references against the current shape.
//!
//! Conception (français) : une référence mémorisée (nom + signature géométrique prise
//! au moment où l'utilisateur a désigné l'entité) est retrouvée en **quatre étapes** :
//!
//! 1. **nom exact** — une entité porte encore exactement ce nom ;
//! 2. **même lignée génératrice** — l'entité a été scindée, fusionnée ou reprise par une
//!    opération : on suit les historiques (`TopoHistory::modified`), l'emboîtement
//!    `in<k>(…)` des booléens et l'égalité des *générateurs* (`TopoId::root`, ce qui
//!    survit à un réordonnancement des booléens) ; pour une arête, les deux faces
//!    adjacentes doivent chacune descendre d'une face de la référence ;
//! 3. **correspondance géométrique** — normale / position / aire (face), direction /
//!    milieu / longueur (arête), position (sommet), dans les tolérances ;
//! 4. **demander à l'utilisateur** — erreur typée [`NeedsRepair`] avec les candidats
//!    les plus proches, classés, pour l'assistant de reconnexion (« état à réparer »).

use crate::history::{EdgeDescriptor, FaceDescriptor, TopoHistory, VertexDescriptor};
use crate::id::{EdgeId, EntityId, TopoId, VertexId};
use gustave_math::{Point3, Vec3};
use serde::{Deserialize, Serialize};
use std::collections::{HashSet, VecDeque};
use thiserror::Error;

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

/// Tolerances for the geometric fallback.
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

/// How a reference was resolved (result of [`resolve`]).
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

/// Names reachable from `id` through `histories` (transitively), `id` included.
fn reachable(id: &TopoId, histories: &[&TopoHistory]) -> HashSet<TopoId> {
    let mut out: HashSet<TopoId> = HashSet::from([id.clone()]);
    let mut queue = VecDeque::from([id.clone()]);
    while let Some(cur) = queue.pop_front() {
        for h in histories {
            for next in h.successors(&cur) {
                if out.insert(next.clone()) {
                    queue.push_back(next.clone());
                }
            }
        }
    }
    out
}

/// Resolves a face reference against the faces of the current shape (exact →
/// descendants through `histories` and [`crate::FaceRole::FromInput`] wrapping →
/// normal + centroid → failure). See [`Resolver`] for the edge/vertex-aware version
/// with generator lineage, area matching and repair candidates.
pub fn resolve(
    reference: &FaceRef,
    current: &[FaceDescriptor],
    histories: &[&TopoHistory],
    tol: &MatchTolerance,
) -> Resolution {
    if let Some(f) = current.iter().find(|f| f.id == reference.id) {
        return Resolution::Exact(f.id.clone());
    }
    let reach = reachable(&reference.id, histories);
    let mut desc: Vec<TopoId> = current
        .iter()
        .filter(|f| reach.iter().any(|r| f.id.descends_from(r)))
        .map(|f| f.id.clone())
        .collect();
    desc.dedup();
    if !desc.is_empty() {
        return Resolution::Descendants(desc);
    }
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
    Resolution::Failed(format!("face {} no longer exists", reference.id))
}

// ------------------------------------------------------------------ four-step resolver

/// A stored face reference with its full geometric signature.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FaceReference {
    /// Name at the time of reference.
    pub id: TopoId,
    /// Mean normal at the time of reference.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub normal: Option<Vec3>,
    /// Centroid at the time of reference.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub centroid: Option<Point3>,
    /// Area at the time of reference.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub area: Option<f64>,
}

impl FaceReference {
    /// Reference by name only (no geometric fallback).
    pub fn by_id(id: TopoId) -> Self {
        Self {
            id,
            normal: None,
            centroid: None,
            area: None,
        }
    }

    /// Reference capturing the signature of a current face.
    pub fn from_descriptor(d: &FaceDescriptor) -> Self {
        Self {
            id: d.id.clone(),
            normal: Some(d.normal),
            centroid: Some(d.centroid),
            area: Some(d.area),
        }
    }
}

impl From<&FaceRef> for FaceReference {
    fn from(r: &FaceRef) -> Self {
        Self {
            id: r.id.clone(),
            normal: r.normal,
            centroid: r.centroid,
            area: None,
        }
    }
}

/// A stored edge reference with its geometric signature.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EdgeReference {
    /// Name at the time of reference.
    pub id: EdgeId,
    /// Midpoint at the time of reference.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub midpoint: Option<Point3>,
    /// Chord direction at the time of reference (`None` for a closed edge).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub direction: Option<Vec3>,
    /// Length at the time of reference.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub length: Option<f64>,
}

impl EdgeReference {
    /// Reference by name only.
    pub fn by_id(id: EdgeId) -> Self {
        Self {
            id,
            midpoint: None,
            direction: None,
            length: None,
        }
    }

    /// Reference capturing the signature of a current edge.
    pub fn from_descriptor(d: &EdgeDescriptor) -> Self {
        Self {
            id: d.id.clone(),
            midpoint: Some(d.midpoint),
            direction: d.direction(),
            length: Some(d.length),
        }
    }
}

/// A stored vertex reference with its position.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VertexReference {
    /// Name at the time of reference.
    pub id: VertexId,
    /// Position at the time of reference.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub position: Option<Point3>,
}

impl VertexReference {
    /// Reference capturing the position of a current vertex.
    pub fn from_descriptor(d: &VertexDescriptor) -> Self {
        Self {
            id: d.id.clone(),
            position: Some(d.position),
        }
    }
}

/// Step at which a reference was resolved.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ResolutionStep {
    /// Step 1: an entity has exactly the stored name.
    Exact,
    /// Step 2: the entity was split, merged or carried through operations; these
    /// entities belong to the same generator lineage.
    Lineage,
    /// Step 3: no name matches; geometric matching found the entity.
    Geometric,
}

impl ResolutionStep {
    /// `exact`, `lineage` or `geometric`.
    pub fn as_str(self) -> &'static str {
        match self {
            ResolutionStep::Exact => "exact",
            ResolutionStep::Lineage => "lineage",
            ResolutionStep::Geometric => "geometric",
        }
    }
}

/// A successfully resolved reference.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Resolved<T> {
    /// How it was resolved.
    pub step: ResolutionStep,
    /// The current entities (several after a split).
    pub ids: Vec<T>,
}

/// A possible replacement proposed to the user for a lost reference.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RepairCandidate {
    /// The current entity.
    pub entity: EntityId,
    /// Distance between the stored position (centroid / midpoint / position) and the
    /// entity's, when known.
    pub distance: Option<f64>,
    /// Angle between the stored normal / direction and the entity's (radians), when
    /// known.
    pub angle: Option<f64>,
    /// `true` when the entity shares part of the reference's lineage (e.g. one of the
    /// two faces of a lost edge).
    pub related: bool,
}

/// Step 4: the reference cannot be resolved automatically; the user must pick a
/// replacement (the candidates are ranked, best first).
#[derive(Debug, Clone, PartialEq, Error, Serialize, Deserialize)]
#[error("needs repair: {kind} `{reference}` {reason}")]
pub struct NeedsRepair {
    /// The lost reference.
    pub reference: EntityId,
    /// `face`, `edge` or `vertex`.
    pub kind: String,
    /// Why it was lost, for the user.
    pub reason: String,
    /// Ranked replacement candidates.
    pub candidates: Vec<RepairCandidate>,
}

/// Options of the [`Resolver`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct ResolveOptions {
    /// Angle and distance tolerances of the geometric step.
    pub tolerance: MatchTolerance,
    /// Maximum ratio between the stored and current size (area for faces, length for
    /// edges) accepted by the geometric step (≥ 1).
    pub size_ratio: f64,
    /// Number of candidates returned with a [`NeedsRepair`].
    pub max_candidates: usize,
}

impl Default for ResolveOptions {
    fn default() -> Self {
        Self {
            tolerance: MatchTolerance {
                angle: 1e-2,
                distance: 0.5,
            },
            size_ratio: 2.0,
            max_candidates: 5,
        }
    }
}

/// Four-step resolver of face, edge and vertex references against a current shape.
#[derive(Debug, Clone)]
pub struct Resolver<'a> {
    faces: &'a [FaceDescriptor],
    edges: &'a [EdgeDescriptor],
    vertices: &'a [VertexDescriptor],
    histories: Vec<&'a TopoHistory>,
    options: ResolveOptions,
}

fn ratio_ok(a: f64, b: f64, max: f64) -> bool {
    if !(a.is_finite() && b.is_finite()) || a <= 0.0 || b <= 0.0 {
        return true;
    }
    let r = if a > b { a / b } else { b / a };
    r <= max.max(1.0)
}

/// Angle between two lines (direction sign ignored), in `[0, π/2]`.
fn line_angle(a: Vec3, b: Vec3) -> f64 {
    let (Some(a), Some(b)) = (a.normalized(), b.normalized()) else {
        return std::f64::consts::FRAC_PI_2;
    };
    a.dot(b).abs().clamp(0.0, 1.0).acos()
}

impl<'a> Resolver<'a> {
    /// Resolver over the current faces, edges and vertices of a shape.
    pub fn new(
        faces: &'a [FaceDescriptor],
        edges: &'a [EdgeDescriptor],
        vertices: &'a [VertexDescriptor],
    ) -> Self {
        Self {
            faces,
            edges,
            vertices,
            histories: Vec::new(),
            options: ResolveOptions::default(),
        }
    }

    /// Histories of the operations applied since the references were made, in order.
    pub fn with_histories(mut self, histories: &[&'a TopoHistory]) -> Self {
        self.histories = histories.to_vec();
        self
    }

    /// Custom options.
    pub fn with_options(mut self, options: ResolveOptions) -> Self {
        self.options = options;
        self
    }

    /// Lineage predicate of a stored face name: `f` descends from a name reachable
    /// from `id` (histories + `in<k>(…)` wrapping) or has the same generator.
    fn lineage(&self, id: &TopoId) -> impl Fn(&TopoId) -> bool + use<> {
        let reach = reachable(id, &self.histories);
        let roots: HashSet<TopoId> = reach.iter().map(|r| r.root().clone()).collect();
        move |f: &TopoId| reach.iter().any(|r| f.descends_from(r)) || roots.contains(f.root())
    }

    /// Resolves a face reference.
    pub fn resolve_face(&self, r: &FaceReference) -> Result<Resolved<TopoId>, Box<NeedsRepair>> {
        if self.faces.iter().any(|f| f.id == r.id) {
            return Ok(Resolved {
                step: ResolutionStep::Exact,
                ids: vec![r.id.clone()],
            });
        }
        let lin = self.lineage(&r.id);
        let mut ids: Vec<TopoId> = self
            .faces
            .iter()
            .filter(|f| lin(&f.id))
            .map(|f| f.id.clone())
            .collect();
        ids.dedup();
        if !ids.is_empty() {
            return Ok(Resolved {
                step: ResolutionStep::Lineage,
                ids,
            });
        }
        let tol = self.options.tolerance;
        if let (Some(n), Some(c)) = (r.normal, r.centroid) {
            let best = self
                .faces
                .iter()
                .filter(|f| {
                    f.normal.length() > 0.5 && n.length() > 0.5 && f.normal.angle_to(n) <= tol.angle
                })
                .filter(|f| {
                    r.area
                        .is_none_or(|a| ratio_ok(a, f.area, self.options.size_ratio))
                })
                .map(|f| (f, f.centroid.distance(c)))
                .filter(|(_, d)| *d <= tol.distance)
                .min_by(|a, b| a.1.total_cmp(&b.1));
            if let Some((f, _)) = best {
                return Ok(Resolved {
                    step: ResolutionStep::Geometric,
                    ids: vec![f.id.clone()],
                });
            }
        }
        let mut cands: Vec<(f64, RepairCandidate)> = self
            .faces
            .iter()
            .map(|f| {
                let distance = r.centroid.map(|c| f.centroid.distance(c));
                let angle = r.normal.map(|n| f.normal.angle_to(n));
                let related = f.id.root().feature == r.id.root().feature;
                let score = distance.unwrap_or(0.0)
                    + angle.unwrap_or(0.0) * r.area.unwrap_or(1.0).sqrt()
                    + if related { 0.0 } else { 1e6 };
                (
                    score,
                    RepairCandidate {
                        entity: EntityId::Face(f.id.clone()),
                        distance,
                        angle,
                        related,
                    },
                )
            })
            .collect();
        cands.sort_by(|a, b| a.0.total_cmp(&b.0));
        Err(Box::new(NeedsRepair {
            reference: EntityId::Face(r.id.clone()),
            kind: "face".into(),
            reason: "no longer exists and no face of the same lineage or geometry was found".into(),
            candidates: cands
                .into_iter()
                .take(self.options.max_candidates)
                .map(|c| c.1)
                .collect(),
        }))
    }

    /// Resolves an edge reference. A reference without piece rank (`index: None`)
    /// resolves to every piece after a split.
    pub fn resolve_edge(&self, r: &EdgeReference) -> Result<Resolved<EdgeId>, Box<NeedsRepair>> {
        // (1) exact name; a reference without rank also matches every piece of the
        // same face pair when the pair now meets along several pieces.
        let same_pair: Vec<&EdgeDescriptor> = self
            .edges
            .iter()
            .filter(|e| e.id.faces == r.id.faces)
            .collect();
        if let Some(e) = same_pair.iter().find(|e| e.id == r.id) {
            return Ok(Resolved {
                step: ResolutionStep::Exact,
                ids: vec![e.id.clone()],
            });
        }
        // (2) lineage: both faces descend from the reference's faces.
        let la = self.lineage(&r.id.faces[0]);
        let lb = self.lineage(&r.id.faces[1]);
        let mut lineage: Vec<&EdgeDescriptor> = self
            .edges
            .iter()
            .filter(|e| {
                let [f0, f1] = &e.id.faces;
                (la(f0) && lb(f1)) || (la(f1) && lb(f0))
            })
            .collect();
        if r.id.index.is_some() && lineage.len() > 1 {
            // A specific piece was referenced: keep the closest piece(s).
            if let Some(m) = r.midpoint {
                let best = lineage
                    .iter()
                    .map(|e| e.distance_to(m))
                    .fold(f64::INFINITY, f64::min);
                let lim = best + self.options.tolerance.distance;
                lineage.retain(|e| e.distance_to(m) <= lim);
                if lineage.len() > 1 {
                    let b = lineage
                        .iter()
                        .min_by(|a, b| a.distance_to(m).total_cmp(&b.distance_to(m)))
                        .copied();
                    lineage = b.into_iter().collect();
                }
            } else if let Some(e) = lineage.iter().find(|e| e.id.index == r.id.index).copied() {
                lineage = vec![e];
            }
        }
        if !lineage.is_empty() {
            return Ok(Resolved {
                step: ResolutionStep::Lineage,
                ids: lineage.iter().map(|e| e.id.clone()).collect(),
            });
        }
        // (3) geometry.
        let tol = self.options.tolerance;
        if let Some(m) = r.midpoint {
            let best = self
                .edges
                .iter()
                .filter(|e| match (r.direction, e.direction()) {
                    (Some(a), Some(b)) => line_angle(a, b) <= tol.angle,
                    (None, None) => true,
                    _ => false,
                })
                .filter(|e| {
                    r.length
                        .is_none_or(|l| ratio_ok(l, e.length, self.options.size_ratio))
                })
                .map(|e| (e, e.midpoint.distance(m)))
                .filter(|(_, d)| *d <= tol.distance)
                .min_by(|a, b| a.1.total_cmp(&b.1));
            if let Some((e, _)) = best {
                return Ok(Resolved {
                    step: ResolutionStep::Geometric,
                    ids: vec![e.id.clone()],
                });
            }
        }
        // (4) ask the user.
        let mut cands: Vec<(f64, RepairCandidate)> = self
            .edges
            .iter()
            .map(|e| {
                let related = e.id.faces.iter().any(|f| la(f) || lb(f));
                let distance = r.midpoint.map(|m| e.distance_to(m));
                let angle = match (r.direction, e.direction()) {
                    (Some(a), Some(b)) => Some(line_angle(a, b)),
                    _ => None,
                };
                let score = distance.unwrap_or(0.0)
                    + angle.unwrap_or(0.0) * r.length.unwrap_or(1.0)
                    + if related { 0.0 } else { 1e6 };
                (
                    score,
                    RepairCandidate {
                        entity: EntityId::Edge(e.id.clone()),
                        distance,
                        angle,
                        related,
                    },
                )
            })
            .collect();
        cands.sort_by(|a, b| a.0.total_cmp(&b.0));
        let faces_exist = [&r.id.faces[0], &r.id.faces[1]].map(|f| {
            self.faces
                .iter()
                .any(|d| d.id == *f || self.lineage(f)(&d.id))
        });
        let reason = match faces_exist {
            [true, true] => "no longer exists: its two faces still exist but no longer meet",
            [false, false] => "no longer exists: both of its faces are gone",
            _ => "no longer exists: one of its faces is gone",
        };
        Err(Box::new(NeedsRepair {
            reference: EntityId::Edge(r.id.clone()),
            kind: "edge".into(),
            reason: reason.into(),
            candidates: cands
                .into_iter()
                .take(self.options.max_candidates)
                .map(|c| c.1)
                .collect(),
        }))
    }

    /// Resolves a vertex reference.
    pub fn resolve_vertex(
        &self,
        r: &VertexReference,
    ) -> Result<Resolved<VertexId>, Box<NeedsRepair>> {
        if self.vertices.iter().any(|v| v.id == r.id) {
            return Ok(Resolved {
                step: ResolutionStep::Exact,
                ids: vec![r.id.clone()],
            });
        }
        let lins: Vec<_> = r.id.faces.iter().map(|f| self.lineage(f)).collect();
        let mut lineage: Vec<&VertexDescriptor> = self
            .vertices
            .iter()
            .filter(|v| lins.iter().all(|l| v.id.faces.iter().any(l)))
            .collect();
        if lineage.len() > 1 {
            if let Some(p) = r.position {
                if let Some(b) = lineage
                    .iter()
                    .min_by(|a, b| a.position.distance(p).total_cmp(&b.position.distance(p)))
                    .copied()
                {
                    lineage = vec![b];
                }
            }
        }
        if !lineage.is_empty() {
            return Ok(Resolved {
                step: ResolutionStep::Lineage,
                ids: lineage.iter().map(|v| v.id.clone()).collect(),
            });
        }
        if let Some(p) = r.position {
            let best = self
                .vertices
                .iter()
                .map(|v| (v, v.position.distance(p)))
                .filter(|(_, d)| *d <= self.options.tolerance.distance)
                .min_by(|a, b| a.1.total_cmp(&b.1));
            if let Some((v, _)) = best {
                return Ok(Resolved {
                    step: ResolutionStep::Geometric,
                    ids: vec![v.id.clone()],
                });
            }
        }
        let mut cands: Vec<(f64, RepairCandidate)> = self
            .vertices
            .iter()
            .map(|v| {
                let shared = lins.iter().filter(|l| v.id.faces.iter().any(l)).count();
                let distance = r.position.map(|p| v.position.distance(p));
                let score = distance.unwrap_or(0.0) + 1e6 * (lins.len() - shared) as f64;
                (
                    score,
                    RepairCandidate {
                        entity: EntityId::Vertex(v.id.clone()),
                        distance,
                        angle: None,
                        related: shared > 0,
                    },
                )
            })
            .collect();
        cands.sort_by(|a, b| a.0.total_cmp(&b.0));
        Err(Box::new(NeedsRepair {
            reference: EntityId::Vertex(r.id.clone()),
            kind: "vertex".into(),
            reason: "no longer exists and no vertex of the same lineage or position was found"
                .into(),
            candidates: cands
                .into_iter()
                .take(self.options.max_candidates)
                .map(|c| c.1)
                .collect(),
        }))
    }

    /// Edges bounding the faces resolved from `face` (selection query "edges of face
    /// X"): every current edge one of whose faces is a resolved face.
    pub fn edges_of_face(
        &self,
        face: &FaceReference,
    ) -> Result<Resolved<EdgeId>, Box<NeedsRepair>> {
        let f = self.resolve_face(face)?;
        let ids: Vec<EdgeId> = self
            .edges
            .iter()
            .filter(|e| e.id.faces.iter().any(|x| f.ids.contains(x)))
            .map(|e| e.id.clone())
            .collect();
        Ok(Resolved { step: f.step, ids })
    }
}
