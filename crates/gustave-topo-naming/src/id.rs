//! Persistent identifiers of faces, edges and vertices.
//!
//! Conception (français) : une face est nommée par son **origine** — la fonction qui l'a
//! créée et le rôle de l'entité génératrice (segment d'esquisse balayé, couvercle, face
//! héritée d'un opérande, congé d'une arête…), jamais par un indice de maillage. Une
//! arête est nommée par ses deux faces adjacentes (et un rang quand ces deux faces se
//! touchent en plusieurs morceaux), un sommet par l'ensemble de ses faces. Ces noms ne
//! dépendent donc que de l'historique de construction : changer une cote ne les change
//! pas.

use serde::{Deserialize, Serialize};
use std::fmt;

/// The role of a face with respect to the feature that produced it.
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum FaceRole {
    /// Cap lying on the sketch-plane side of an extrusion (or the start of a partial
    /// revolution).
    StartCap,
    /// Cap at the far end of an extrusion (or the end of a partial revolution).
    EndCap,
    /// Lateral face swept by a profile segment during an extrusion.
    Side {
        /// Tag of the profile loop (typically the smallest sketch entity id of the loop).
        loop_index: u32,
        /// Tag of the profile segment (typically the sketch entity id).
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
    /// Rounded face created by a fillet in place of an edge.
    Fillet {
        /// The edge that was rounded (as named before the fillet).
        edge: Box<EdgeId>,
    },
    /// Bevel face created by a chamfer in place of an edge.
    Chamfer {
        /// The edge that was bevelled (as named before the chamfer).
        edge: Box<EdgeId>,
    },
    /// Corner patch (vertex blend) created where several filleted edges meet.
    Corner {
        /// The vertex that was blended (as named before the fillet).
        vertex: Box<VertexId>,
    },
    /// Copy of a face made by a pattern or a mirror: instance `index` (1-based; the
    /// seed itself keeps its names) of `original`.
    Instance {
        /// Instance number (row-major for two-direction patterns, 1-based).
        index: u32,
        /// Name of the copied face.
        original: Box<TopoId>,
    },
    /// Face offset from `original` (inner wall of a shell).
    Offset {
        /// Name of the face it was offset from.
        original: Box<TopoId>,
    },
    /// Face of a modelled (helical) thread.
    Thread {
        /// Which part of the thread profile.
        part: ThreadPart,
    },
}

/// Part of a thread profile naming a face of a modelled thread (`Thread1/flank[+]`…).
///
/// Conception (français) : `flank[+]` est le flanc tourné vers la fin du filetage
/// (côté axial positif du profil de l'outil), `flank[-]` celui tourné vers son début ;
/// `crest` et `root` sont le sommet et le fond du filet, `runout` le filet incomplet
/// (cône d'évanouissement) et les extrémités du filet.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ThreadPart {
    /// Flank facing the end of the thread.
    FlankPlus,
    /// Flank facing the start of the thread.
    FlankMinus,
    /// Crest.
    Crest,
    /// Root.
    Root,
    /// Incomplete thread (vanishing cone) and thread ends.
    Runout,
}

impl ThreadPart {
    /// Text form used in face names.
    pub fn as_str(self) -> &'static str {
        match self {
            ThreadPart::FlankPlus => "flank[+]",
            ThreadPart::FlankMinus => "flank[-]",
            ThreadPart::Crest => "crest",
            ThreadPart::Root => "root",
            ThreadPart::Runout => "runout",
        }
    }
}

/// A persistent face name: the creating feature plus the face's role in it.
///
/// The text form (`Display` / `FromStr`) is `<feature>/<role>`, e.g. `Extrude1/end`,
/// `Extrude1/side[2:5]`, `Cut1/in0(Extrude1/side[2:5])`,
/// `Fillet1/fillet[Extrude1/end & Extrude1/side[2:5]]`.
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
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

    /// The innermost original name (strips all [`FaceRole::FromInput`] wrappers): the
    /// *generator* of the face (creating feature + generating entity).
    pub fn root(&self) -> &TopoId {
        let mut cur = self;
        while let FaceRole::FromInput { original, .. } = &cur.role {
            cur = original;
        }
        cur
    }

    /// Removes the [`FaceRole::FromInput`] wrappers added by `feature` at the top of
    /// the name (used by operations that keep the names of the faces they modify).
    pub fn unwrapped_from(&self, feature: &str) -> TopoId {
        let mut cur = self;
        while cur.feature == feature {
            match &cur.role {
                FaceRole::FromInput { original, .. } => cur = original,
                _ => break,
            }
        }
        cur.clone()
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
            FaceRole::Fillet { edge } => write!(f, "fillet[{edge}]"),
            FaceRole::Chamfer { edge } => write!(f, "chamfer[{edge}]"),
            FaceRole::Corner { vertex } => write!(f, "corner[{vertex}]"),
            FaceRole::Instance { index, original } => write!(f, "i{index}({original})"),
            FaceRole::Offset { original } => write!(f, "offset({original})"),
            FaceRole::Thread { part } => f.write_str(part.as_str()),
        }
    }
}

/// A persistent reference to an edge, named by its two adjacent faces (pair form used
/// by [`crate::EdgeId::to_edge_ref`] and the original kernel API; [`EdgeId`] also
/// distinguishes the pieces of an edge).
#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct EdgeRef {
    /// First adjacent face.
    pub a: TopoId,
    /// Second adjacent face.
    pub b: TopoId,
}

impl From<&EdgeRef> for EdgeId {
    fn from(e: &EdgeRef) -> Self {
        EdgeId::new(e.a.clone(), e.b.clone())
    }
}

/// Persistent name of an edge: the two adjacent faces (sorted) and, when these faces
/// meet along several disjoint pieces, the rank of the piece.
///
/// Pieces are ranked by the names of their end vertices (then by position for closed
/// pieces), so the rank only depends on topology in the common cases. Text form:
/// `A & B` or `A & B #k`.
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub struct EdgeId {
    /// The two adjacent faces, sorted.
    pub faces: [TopoId; 2],
    /// Rank of the piece when the faces meet along several pieces (`None`: the faces
    /// meet along a single piece, or "every piece" in a request).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub index: Option<u32>,
}

impl EdgeId {
    /// Edge between faces `a` and `b` (order does not matter), single piece.
    pub fn new(a: TopoId, b: TopoId) -> Self {
        let faces = if a <= b { [a, b] } else { [b, a] };
        Self { faces, index: None }
    }

    /// Same edge, piece `index`.
    pub fn with_index(mut self, index: Option<u32>) -> Self {
        self.index = index;
        self
    }

    /// Returns `true` if `face` is one of the two faces.
    pub fn touches(&self, face: &TopoId) -> bool {
        self.faces.iter().any(|f| f == face)
    }

    /// The other face of the edge, if `face` is one of them.
    pub fn other(&self, face: &TopoId) -> Option<&TopoId> {
        if &self.faces[0] == face {
            Some(&self.faces[1])
        } else if &self.faces[1] == face {
            Some(&self.faces[0])
        } else {
            None
        }
    }

    /// The pair form (drops the piece rank).
    pub fn to_edge_ref(&self) -> EdgeRef {
        EdgeRef {
            a: self.faces[0].clone(),
            b: self.faces[1].clone(),
        }
    }
}

impl fmt::Display for EdgeId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} & {}", self.faces[0], self.faces[1])?;
        if let Some(i) = self.index {
            write!(f, " #{i}")?;
        }
        Ok(())
    }
}

/// Persistent name of a vertex: the faces meeting there (sorted, at least three for a
/// genuine corner) and a rank when several vertices share the same faces.
///
/// Text form: `A & B & C` or `A & B & C #k`.
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub struct VertexId {
    /// The incident faces, sorted and without duplicates.
    pub faces: Vec<TopoId>,
    /// Rank among the vertices with the same faces (`None`: unique).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub index: Option<u32>,
}

impl VertexId {
    /// Vertex where `faces` meet (sorted, deduplicated).
    pub fn new(mut faces: Vec<TopoId>) -> Self {
        faces.sort();
        faces.dedup();
        Self { faces, index: None }
    }

    /// Same vertex, rank `index`.
    pub fn with_index(mut self, index: Option<u32>) -> Self {
        self.index = index;
        self
    }
}

impl fmt::Display for VertexId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for (i, face) in self.faces.iter().enumerate() {
            if i > 0 {
                f.write_str(" & ")?;
            }
            write!(f, "{face}")?;
        }
        if let Some(i) = self.index {
            write!(f, " #{i}")?;
        }
        Ok(())
    }
}

/// Any persistent topological identifier.
#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(tag = "entity", content = "id", rename_all = "snake_case")]
pub enum EntityId {
    /// A face.
    Face(TopoId),
    /// An edge.
    Edge(EdgeId),
    /// A vertex.
    Vertex(VertexId),
}

impl EntityId {
    /// `face`, `edge` or `vertex`.
    pub fn kind(&self) -> &'static str {
        match self {
            EntityId::Face(_) => "face",
            EntityId::Edge(_) => "edge",
            EntityId::Vertex(_) => "vertex",
        }
    }
}

impl fmt::Display for EntityId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            EntityId::Face(id) => write!(f, "{id}"),
            EntityId::Edge(id) => write!(f, "{id}"),
            EntityId::Vertex(id) => write!(f, "{id}"),
        }
    }
}
