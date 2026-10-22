//! Persistent topological naming (re-exported from `gustave-topo-naming`).
//!
//! Faces are named by their *origin* — the feature that created them and the role of
//! the generating entity — never by an index; edges by their two adjacent faces and
//! vertices by their incident faces. Every kernel operation returns a [`TopoHistory`]
//! and stored references are resolved with [`Resolver`] (exact → lineage → geometry →
//! [`NeedsRepair`]) or the original face-only [`resolve`].

pub use gustave_topo_naming::{
    EdgeDescriptor, EdgeId, EdgeRef, EdgeReference, EntityId, FaceDescriptor, FaceRef,
    FaceReference, FaceRole, MatchTolerance, NeedsRepair, ParseIdError, RepairCandidate,
    Resolution, ResolutionStep, ResolveOptions, Resolved, Resolver, ThreadPart, TopoHistory,
    TopoId, VertexDescriptor, VertexId, VertexReference, resolve,
};
