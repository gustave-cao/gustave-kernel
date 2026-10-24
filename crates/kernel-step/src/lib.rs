//! STEP (ISO 10303-21 exchange structure, AP214 / AP242 schemas) for the Gustave kernel.
//!
//! - [`part21`]: lexer, lazy parser ([`StepFile`]), validation and writer of the clear
//!   text encoding (strings with `\X2\`… escapes, comments, complex instances, typed
//!   parameters), with resource [`Limits`]; never panics on malformed input.
//! - [`write_step`]: polyhedral solids (closed meshes) as `MANIFOLD_SOLID_BREP` with
//!   planar `ADVANCED_FACE`s rebuilt from coplanar triangles of a same named face, or as
//!   `FACETED_BREP`; optionally (`ExportOptions::analytic_surfaces`) curved faces
//!   recognised as cylinders become `CYLINDRICAL_SURFACE`s bounded by circles and
//!   lines; product structure, millimetre units, uncertainty, colours, assembly
//!   of several solids; AP214 or AP242 header.
//! - [`read_step`] / [`import`]: B-rep solids (`MANIFOLD_SOLID_BREP`, `FACETED_BREP`,
//!   `BREP_WITH_VOIDS`) to closed meshes. Planar faces are triangulated exactly;
//!   cylindrical, conical, spherical, toroidal and B-spline surfaces (de Boor
//!   evaluation, rational forms) are tessellated at a chordal tolerance; edges are lines,
//!   circles, ellipses, polylines or B-spline curves. Units are converted to mm;
//!   assemblies (`NEXT_ASSEMBLY_USAGE_OCCURRENCE`, `ITEM_DEFINED_TRANSFORMATION`,
//!   `MAPPED_ITEM`) give one placed solid per instance. Unsupported entities are
//!   counted and reported, never skipped silently.
//!
//! Implemented from public knowledge of the format and of the freely distributed
//! EXPRESS schemas; no text of the standard and no code of other implementations.

mod analytic;
mod error;
mod export;
pub mod geom;
mod import;
pub mod nurbs;
pub mod part21;
mod tess;

pub use error::{StepError, StepResult};
pub use export::{
    BrepKind, ExportOptions, ExportSolid, ExportStats, PolyFace, PolyFaces, Schema, planar_faces,
    utc_timestamp, write_step,
};
pub use import::{ImportOptions, ImportReport, ImportedSolid, import, read_step};
pub use part21::{Instance, Limits, Param, Record, StepFile, ValidationReport};
