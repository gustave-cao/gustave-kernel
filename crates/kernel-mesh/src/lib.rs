//! Polyhedral backend of the Gustave kernel interface.
//!
//! Shapes are closed, consistently oriented triangle meshes ([`MeshSolid`]). This
//! backend is **approximate by design**: curved profile segments and revolutions are
//! tessellated with a configurable chordal tolerance (default 0.01 mm), so volumes and
//! areas differ from the exact values by at most about `surface area × tolerance`.
//! Within that model everything is exact: mass properties are exact for the mesh,
//! booleans (BSP-tree clipping followed by welding and re-triangulation) return closed
//! meshes, and every triangle carries a persistent face name.
//!
//! Chamfers (exact: equal distances or distance + angle) and fillets (rolling ball
//! approximated by facets within the chordal tolerance) are built on the straight
//! edges between planar faces — every edge of a polyhedral solid — as tools combined by
//! booleans, with mitred chains and spherical corners where three filleted edges meet
//! (see the `blend` module). Shells and drafted extrusions answer
//! [`KernelError::Unsupported`].

mod blend;
mod csg;
mod mass;
mod sweep;
mod triangulate;

pub use mass::mass_properties;
pub use triangulate::{TriangulationError, triangulate, triangulate_with_tolerance};

use kernel_api::gustave_math::{BBox3, Transform3};
use kernel_api::{
    BooleanKind, ChamferParams, EdgeDescriptor, EdgeId, EdgeRef, ExtrudeParams, FaceDescriptor,
    FilletParams, KResult, Kernel, KernelError, MassProperties, Mesh, Op, Profile, RevolveParams,
    TessellationTolerance, TopoHistory, TopoId, ValidityReport, VertexDescriptor,
};
use std::sync::Arc;

/// Name reported by this backend.
pub const BACKEND_NAME: &str = "mesh";

/// Options of the polyhedral backend.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MeshKernelOptions {
    /// Maximum chordal deviation used to tessellate curves and revolutions (mm).
    pub chordal_tolerance: f64,
    /// Distance under which a point is considered to lie on a splitting plane during
    /// booleans (mm).
    pub plane_epsilon: f64,
    /// Distance under which vertices are merged after booleans (mm).
    pub weld_tolerance: f64,
}

impl Default for MeshKernelOptions {
    fn default() -> Self {
        Self {
            chordal_tolerance: 0.01,
            plane_epsilon: 1e-7,
            weld_tolerance: 1e-6,
        }
    }
}

/// A closed triangle mesh solid (cheap to clone: the mesh is shared).
#[derive(Debug, Clone)]
pub struct MeshSolid {
    mesh: Arc<Mesh>,
}

impl MeshSolid {
    /// Wraps a mesh after checking that it is a closed, consistently oriented
    /// 2-manifold enclosing a positive volume.
    pub fn from_mesh(mesh: Mesh) -> KResult<Self> {
        let s = mesh.edge_stats();
        if mesh.triangles.is_empty() || !s.is_closed_manifold() {
            return Err(KernelError::InvalidShape(format!(
                "mesh is not a closed manifold ({} boundary, {} non-manifold, {} inconsistent edges)",
                s.boundary, s.non_manifold, s.inconsistent
            )));
        }
        if mesh.volume() <= 0.0 {
            return Err(KernelError::InvalidShape(
                "mesh is inside out or has no volume".into(),
            ));
        }
        Ok(Self {
            mesh: Arc::new(mesh),
        })
    }

    fn new_unchecked(mesh: Mesh) -> Self {
        Self {
            mesh: Arc::new(mesh),
        }
    }

    /// The underlying mesh.
    pub fn mesh(&self) -> &Mesh {
        &self.mesh
    }
}

/// The polyhedral kernel.
#[derive(Debug, Clone, Default)]
pub struct MeshKernel {
    options: MeshKernelOptions,
}

impl MeshKernel {
    /// Kernel with default options.
    pub fn new() -> Self {
        Self::default()
    }

    /// Kernel with custom options (non-positive or non-finite values are replaced by
    /// the defaults).
    pub fn with_options(options: MeshKernelOptions) -> Self {
        let d = MeshKernelOptions::default();
        let pick = |v: f64, dv: f64| if v.is_finite() && v > 0.0 { v } else { dv };
        Self {
            options: MeshKernelOptions {
                chordal_tolerance: pick(options.chordal_tolerance, d.chordal_tolerance),
                plane_epsilon: pick(options.plane_epsilon, d.plane_epsilon),
                weld_tolerance: pick(options.weld_tolerance, d.weld_tolerance),
            },
        }
    }

    /// Current options.
    pub fn options(&self) -> &MeshKernelOptions {
        &self.options
    }

    fn unsupported<T>(&self, what: &str) -> KResult<T> {
        Err(KernelError::unsupported(BACKEND_NAME, what))
    }

    fn csg_tolerances(&self) -> csg::CsgTolerances {
        csg::CsgTolerances {
            plane_eps: self.options.plane_epsilon,
            weld: self.options.weld_tolerance,
        }
    }

    fn blended(
        &self,
        shape: &MeshSolid,
        edges: &[EdgeId],
        how: blend::BlendShape,
        feature: &str,
    ) -> KResult<Op<MeshSolid>> {
        let (mesh, history) =
            blend::blend(shape.mesh(), edges, how, feature, self.csg_tolerances())?;
        Ok(Op {
            shape: MeshSolid::new_unchecked(mesh),
            history,
        })
    }
}

impl Kernel for MeshKernel {
    type Shape = MeshSolid;

    fn name(&self) -> &str {
        BACKEND_NAME
    }

    fn approximation_tolerance(&self) -> f64 {
        self.options.chordal_tolerance
    }

    fn extrude(&self, profile: &Profile, params: &ExtrudeParams) -> KResult<Op<MeshSolid>> {
        let (mesh, history) = sweep::extrude(profile, params, self.options.chordal_tolerance)?;
        Ok(Op {
            shape: MeshSolid::new_unchecked(mesh),
            history,
        })
    }

    fn revolve(&self, profile: &Profile, params: &RevolveParams) -> KResult<Op<MeshSolid>> {
        let (mesh, history) = sweep::revolve(profile, params, self.options.chordal_tolerance)?;
        Ok(Op {
            shape: MeshSolid::new_unchecked(mesh),
            history,
        })
    }

    fn boolean(
        &self,
        a: &MeshSolid,
        b: &MeshSolid,
        kind: BooleanKind,
        feature: &str,
    ) -> KResult<Op<MeshSolid>> {
        if feature.is_empty() {
            return Err(KernelError::InvalidParameter(
                "feature name must not be empty".into(),
            ));
        }
        let (mesh, history) =
            csg::boolean(a.mesh(), b.mesh(), kind, feature, self.csg_tolerances())?;
        Ok(Op {
            shape: MeshSolid::new_unchecked(mesh),
            history,
        })
    }

    fn transform(&self, shape: &MeshSolid, t: &Transform3) -> KResult<Op<MeshSolid>> {
        if t.m.iter().flatten().any(|v| !v.is_finite()) {
            return Err(KernelError::InvalidParameter(
                "transform has non-finite entries".into(),
            ));
        }
        let m = &t.m;
        let det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
        if det.abs() < 1e-12 {
            return Err(KernelError::Degenerate("singular transform".into()));
        }
        let mesh = shape.mesh().transformed(t);
        let history = TopoHistory {
            modified: mesh.faces.iter().map(|f| (f.clone(), f.clone())).collect(),
            ..TopoHistory::default()
        };
        Ok(Op {
            shape: MeshSolid::new_unchecked(mesh),
            history,
        })
    }

    fn fillet(
        &self,
        shape: &MeshSolid,
        edges: &[EdgeRef],
        radius: f64,
        feature: &str,
    ) -> KResult<Op<MeshSolid>> {
        let edges: Vec<EdgeId> = edges.iter().map(EdgeId::from).collect();
        self.fillet_edges(shape, &FilletParams::new(feature, edges, radius))
    }

    fn chamfer(
        &self,
        shape: &MeshSolid,
        edges: &[EdgeRef],
        distance: f64,
        feature: &str,
    ) -> KResult<Op<MeshSolid>> {
        let edges: Vec<EdgeId> = edges.iter().map(EdgeId::from).collect();
        self.chamfer_edges(shape, &ChamferParams::equal(feature, edges, distance))
    }

    fn chamfer_edges(&self, shape: &MeshSolid, p: &ChamferParams) -> KResult<Op<MeshSolid>> {
        self.blended(
            shape,
            &p.edges,
            blend::BlendShape::Chamfer {
                distance: p.distance,
                angle: p.angle,
                reference: p.reference_face.as_ref(),
            },
            &p.feature,
        )
    }

    fn fillet_edges(&self, shape: &MeshSolid, p: &FilletParams) -> KResult<Op<MeshSolid>> {
        let chordal = p
            .chordal_tolerance
            .unwrap_or(self.options.chordal_tolerance);
        if !(chordal.is_finite() && chordal > 0.0) {
            return Err(KernelError::InvalidParameter(
                "chordal tolerance must be positive".into(),
            ));
        }
        self.blended(
            shape,
            &p.edges,
            blend::BlendShape::Fillet {
                radius: p.radius,
                chordal,
            },
            &p.feature,
        )
    }

    fn edges(&self, shape: &MeshSolid) -> KResult<Vec<EdgeDescriptor>> {
        Ok(shape.mesh().topology().edge_descriptors())
    }

    fn vertices(&self, shape: &MeshSolid) -> KResult<Vec<VertexDescriptor>> {
        Ok(shape.mesh().topology().vertex_descriptors())
    }

    fn shell(
        &self,
        _shape: &MeshSolid,
        _open_faces: &[TopoId],
        _thickness: f64,
        _feature: &str,
    ) -> KResult<Op<MeshSolid>> {
        self.unsupported("shell")
    }

    fn tessellate(&self, shape: &MeshSolid, tol: &TessellationTolerance) -> KResult<Mesh> {
        if !(tol.chordal.is_finite() && tol.chordal > 0.0) {
            return Err(KernelError::InvalidParameter(
                "chordal tolerance must be positive".into(),
            ));
        }
        // The shape already is a mesh at the kernel's chordal tolerance; a finer request
        // cannot be honoured without the exact geometry.
        Ok(shape.mesh().clone())
    }

    fn mass_properties(&self, shape: &MeshSolid, density: f64) -> KResult<MassProperties> {
        mass::mass_properties(shape.mesh(), density)
    }

    fn bbox(&self, shape: &MeshSolid) -> KResult<BBox3> {
        Ok(shape.mesh().bbox())
    }

    fn check(&self, shape: &MeshSolid) -> ValidityReport {
        let m = shape.mesh();
        let s = m.edge_stats();
        let mut issues = Vec::new();
        if s.boundary > 0 {
            issues.push(format!("{} boundary edges", s.boundary));
        }
        if s.non_manifold > 0 {
            issues.push(format!("{} non-manifold edges", s.non_manifold));
        }
        if s.inconsistent > 0 {
            issues.push(format!("{} inconsistently oriented edges", s.inconsistent));
        }
        let vol = m.volume();
        if vol <= 0.0 {
            issues.push("non-positive enclosed volume".into());
        }
        ValidityReport {
            closed: s.boundary == 0 && !m.triangles.is_empty(),
            manifold: s.non_manifold == 0,
            oriented: s.inconsistent == 0 && vol > 0.0,
            issues,
        }
    }

    fn faces(&self, shape: &MeshSolid) -> KResult<Vec<FaceDescriptor>> {
        Ok(shape.mesh().face_descriptors())
    }
}
