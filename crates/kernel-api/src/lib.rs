//! Backend-independent geometric kernel interface for the Gustave CAD suite.
//!
//! - [`Profile`]: validated planar regions (outer loop + holes of `gustave-geom` curves)
//!   placed by a sketch-plane frame, with loop detection from unordered curves.
//! - [`Kernel`]: the operations a backend provides (extrude, revolve, booleans,
//!   transforms, tessellation, mass properties, checks; fillet/chamfer/shell may be
//!   [`KernelError::Unsupported`]). Every operation returns an [`Op`] carrying a
//!   [`TopoHistory`].
//! - Persistent naming (crate `gustave-topo-naming`, re-exported): [`TopoId`] derived
//!   from the origin of each face, [`EdgeId`] / [`VertexId`] derived from the adjacent
//!   faces ([`Mesh::topology`]), and the four-step [`Resolver`] (exact → lineage →
//!   geometric → [`NeedsRepair`]).
//! - [`Mesh`]: indexed triangles with per-triangle face names and utilities.
//! - [`io`]: STL/OBJ/glTF-binary/3MF writers and an STL reader.
//!
//! Units: millimetres and radians.

mod error;
pub mod io;
mod kernel;
mod mesh;
mod naming;
mod profile;
mod topology;

pub use error::{KResult, KernelError};
pub use kernel::{
    Axis, BooleanKind, ChamferParams, ExtrudeParams, FilletParams, Kernel, MassProperties, Op,
    RevolveParams, TessellationTolerance, ValidityReport,
};
pub use mesh::{EdgeStats, Mesh, RenderBuffers, SMOOTH_CREASE_DEG, weld_map};
pub use naming::{
    EdgeDescriptor, EdgeId, EdgeRef, EdgeReference, EntityId, FaceDescriptor, FaceRef,
    FaceReference, FaceRole, MatchTolerance, NeedsRepair, ParseIdError, RepairCandidate,
    Resolution, ResolutionStep, ResolveOptions, Resolved, Resolver, ThreadPart, TopoHistory,
    TopoId, VertexDescriptor, VertexId, VertexReference, resolve,
};
pub use profile::{
    LoopDetection, LoopPolygon, Profile, ProfileLoop, ProfileSegment, detect_loops, orient_chain,
    point_in_polygon, polygon_curves, polygon_signed_area, segments_intersect,
};
pub use topology::{MeshTopology, TopoEdge, TopoVertex};

/// Re-export of the 2D geometry crate used in the public API.
pub use gustave_geom;
/// Re-export of the math crate used in the public API.
pub use gustave_math;
/// Re-export of the topological naming crate used in the public API.
pub use gustave_topo_naming;
