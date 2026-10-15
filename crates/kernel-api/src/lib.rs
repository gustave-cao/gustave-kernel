//! Backend-independent geometric kernel interface for the Gustave CAD suite.
//!
//! - [`Profile`]: validated planar regions (outer loop + holes of `gustave-geom` curves)
//!   placed by a sketch-plane frame, with loop detection from unordered curves.
//! - [`Kernel`]: the operations a backend provides (extrude, revolve, booleans,
//!   transforms, tessellation, mass properties, checks; fillet/chamfer/shell may be
//!   [`KernelError::Unsupported`]). Every operation returns an [`Op`] carrying a
//!   [`TopoHistory`].
//! - Persistent naming: [`TopoId`] derived from the origin of each face, and
//!   [`resolve`] (exact → descendant → geometric → failure).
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

pub use error::{KResult, KernelError};
pub use kernel::{
    Axis, BooleanKind, ExtrudeParams, Kernel, MassProperties, Op, RevolveParams,
    TessellationTolerance, ValidityReport,
};
pub use mesh::{EdgeStats, Mesh, RenderBuffers, weld_map};
pub use naming::{
    EdgeRef, FaceDescriptor, FaceRef, FaceRole, MatchTolerance, Resolution, TopoHistory, TopoId,
    resolve,
};
pub use profile::{
    LoopDetection, LoopPolygon, Profile, ProfileLoop, ProfileSegment, detect_loops, orient_chain,
    point_in_polygon, polygon_curves, polygon_signed_area, segments_intersect,
};

/// Re-export of the 2D geometry crate used in the public API.
pub use gustave_geom;
/// Re-export of the math crate used in the public API.
pub use gustave_math;
