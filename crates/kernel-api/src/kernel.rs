//! The backend-independent kernel trait and its parameter/result types.

use crate::error::{KResult, KernelError};
use crate::mesh::Mesh;
use crate::naming::{EdgeRef, FaceDescriptor, TopoHistory, TopoId};
use crate::profile::Profile;
use gustave_math::{BBox3, Point3, Transform3, Vec3};
use serde::{Deserialize, Serialize};

/// Result of a modelling operation: the new shape and its topological history.
#[derive(Debug, Clone)]
pub struct Op<S> {
    /// Resulting shape.
    pub shape: S,
    /// What happened to the faces (generated / modified / deleted).
    pub history: TopoHistory,
}

/// Parameters of a linear extrusion.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ExtrudeParams {
    /// Name of the feature; prefixes every generated [`TopoId`].
    pub feature: String,
    /// Extrusion length along the direction (negative = opposite direction).
    pub distance: f64,
    /// Extrude `distance / 2` on each side of the sketch plane.
    pub symmetric: bool,
    /// World direction; defaults to the profile normal. Need not be unit, must not be
    /// parallel to the sketch plane.
    pub direction: Option<Vec3>,
    /// Draft (taper) angle in radians; backends may answer
    /// [`KernelError::Unsupported`] for a non-zero value.
    pub draft_angle: Option<f64>,
}

impl ExtrudeParams {
    /// Plain extrusion along the profile normal.
    pub fn new(feature: impl Into<String>, distance: f64) -> Self {
        Self {
            feature: feature.into(),
            distance,
            symmetric: false,
            direction: None,
            draft_angle: None,
        }
    }

    /// Same, but symmetric about the sketch plane.
    pub fn symmetric(mut self) -> Self {
        self.symmetric = true;
        self
    }
}

/// A rotation axis in world coordinates.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Axis {
    /// A point on the axis.
    pub origin: Point3,
    /// Axis direction (need not be unit).
    pub direction: Vec3,
}

impl Axis {
    /// Creates an axis.
    pub fn new(origin: Point3, direction: Vec3) -> Self {
        Self { origin, direction }
    }
}

/// Parameters of a revolution.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RevolveParams {
    /// Name of the feature.
    pub feature: String,
    /// Rotation axis; must lie in the sketch plane, the profile on one side of it.
    pub axis: Axis,
    /// Sweep angle in radians, in `(0, 2π]` (right-hand rule about the axis).
    pub angle: f64,
}

/// Kind of boolean operation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum BooleanKind {
    /// `a ∪ b`.
    Union,
    /// `a − b`.
    Difference,
    /// `a ∩ b`.
    Intersection,
}

/// Mass properties of a solid (homogeneous density).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct MassProperties {
    /// Volume (mm³).
    pub volume: f64,
    /// Surface area (mm²).
    pub area: f64,
    /// Mass (`density × volume`, in density's mass unit).
    pub mass: f64,
    /// Centre of mass.
    pub centroid: Point3,
    /// Inertia tensor about the centre of mass, in world axes (mass × length²).
    pub inertia: [[f64; 3]; 3],
    /// Axis-aligned bounding box.
    pub bbox: BBox3,
}

/// Result of a validity check.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct ValidityReport {
    /// The boundary is closed (watertight).
    pub closed: bool,
    /// The boundary is a 2-manifold.
    pub manifold: bool,
    /// Faces are consistently oriented with outward normals.
    pub oriented: bool,
    /// Human-readable problems found (empty for a valid solid).
    pub issues: Vec<String>,
}

impl ValidityReport {
    /// `true` when no issue was found.
    pub fn is_valid(&self) -> bool {
        self.closed && self.manifold && self.oriented && self.issues.is_empty()
    }
}

/// Tessellation request.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct TessellationTolerance {
    /// Maximum distance between the mesh and the exact surface (chordal deviation).
    pub chordal: f64,
    /// Maximum angle between adjacent facet normals on a curved face (radians).
    pub angular: f64,
}

impl Default for TessellationTolerance {
    fn default() -> Self {
        Self {
            chordal: 0.01,
            angular: 0.5,
        }
    }
}

/// A geometric modelling kernel.
///
/// Operations are pure: they never mutate their inputs and return a new shape together
/// with its [`TopoHistory`]. Errors are typed; backends answer
/// [`KernelError::Unsupported`] for operations they do not implement, and never panic
/// on user input.
pub trait Kernel: Send + Sync {
    /// Opaque shape type of the backend.
    type Shape: Clone + Send + Sync + std::fmt::Debug;

    /// Short backend name (used in diagnostics).
    fn name(&self) -> &str;

    /// Upper bound of the geometric approximation of this backend (maximum distance
    /// between a shape and the exact surface it models); `0.0` for exact kernels.
    fn approximation_tolerance(&self) -> f64;

    /// Linear extrusion of a planar profile.
    fn extrude(&self, profile: &Profile, params: &ExtrudeParams) -> KResult<Op<Self::Shape>>;

    /// Revolution of a planar profile about an axis lying in its plane.
    fn revolve(&self, profile: &Profile, params: &RevolveParams) -> KResult<Op<Self::Shape>>;

    /// Boolean combination. Faces of the result are named
    /// [`crate::FaceRole::FromInput`] (input 0 = `a`, 1 = `b`) under `feature`.
    fn boolean(
        &self,
        a: &Self::Shape,
        b: &Self::Shape,
        kind: BooleanKind,
        feature: &str,
    ) -> KResult<Op<Self::Shape>>;

    /// Applies a rigid or affine transform. Face names are preserved (recorded as
    /// modified onto themselves).
    fn transform(&self, shape: &Self::Shape, t: &Transform3) -> KResult<Op<Self::Shape>>;

    /// Translation (default: [`Kernel::transform`]).
    fn translate(&self, shape: &Self::Shape, v: Vec3) -> KResult<Op<Self::Shape>> {
        self.transform(shape, &Transform3::translation(v))
    }

    /// Rotation about an axis by `angle` radians (default: [`Kernel::transform`]).
    fn rotate(&self, shape: &Self::Shape, axis: &Axis, angle: f64) -> KResult<Op<Self::Shape>> {
        if !angle.is_finite() {
            return Err(KernelError::InvalidParameter("angle must be finite".into()));
        }
        let dir = axis
            .direction
            .normalized()
            .ok_or_else(|| KernelError::Degenerate("zero rotation axis".into()))?;
        let o = axis.origin.to_vec();
        let t = Transform3::translation(-o)
            .then(&Transform3::rotation(dir, angle))
            .then(&Transform3::translation(o));
        self.transform(shape, &t)
    }

    /// Rounds the given edges with a constant radius.
    fn fillet(
        &self,
        shape: &Self::Shape,
        edges: &[EdgeRef],
        radius: f64,
        feature: &str,
    ) -> KResult<Op<Self::Shape>>;

    /// Bevels the given edges with a constant distance.
    fn chamfer(
        &self,
        shape: &Self::Shape,
        edges: &[EdgeRef],
        distance: f64,
        feature: &str,
    ) -> KResult<Op<Self::Shape>>;

    /// Hollows the solid, removing `open_faces`, with wall `thickness`.
    fn shell(
        &self,
        shape: &Self::Shape,
        open_faces: &[TopoId],
        thickness: f64,
        feature: &str,
    ) -> KResult<Op<Self::Shape>>;

    /// Triangulates the boundary.
    fn tessellate(&self, shape: &Self::Shape, tol: &TessellationTolerance) -> KResult<Mesh>;

    /// Mass properties for a homogeneous `density`.
    fn mass_properties(&self, shape: &Self::Shape, density: f64) -> KResult<MassProperties>;

    /// Axis-aligned bounding box.
    fn bbox(&self, shape: &Self::Shape) -> KResult<BBox3>;

    /// Checks the validity of a shape.
    fn check(&self, shape: &Self::Shape) -> ValidityReport;

    /// Named faces of the shape with their geometric signature.
    fn faces(&self, shape: &Self::Shape) -> KResult<Vec<FaceDescriptor>>;
}
