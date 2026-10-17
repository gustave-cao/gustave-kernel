//! STEP import: B-rep solids (planar, analytic and B-spline faces) to closed meshes,
//! with units, product names, colours and assembly placements.
//!
//! Conception (français) :
//! 1. Un passage sur toutes les instances recense les solides (`MANIFOLD_SOLID_BREP`,
//!    `FACETED_BREP`, `BREP_WITH_VOIDS`), les représentations et leurs contextes (unités),
//!    les relations entre représentations (identité, ou avec transformation
//!    `ITEM_DEFINED_TRANSFORMATION`), les `MAPPED_ITEM`, la structure produit
//!    (`SHAPE_DEFINITION_REPRESENTATION` → `PRODUCT`), les occurrences d'assemblage
//!    (`NEXT_ASSEMBLY_USAGE_OCCURRENCE` via `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION`) et
//!    les couleurs (`STYLED_ITEM`).
//! 2. Les représentations liées sans transformation partagent un repère (union-find) ;
//!    les relations avec transformation forment un graphe enfant → parent. Les placements
//!    absolus d'une représentation sont tous les chemins vers une racine (une pièce
//!    utilisée trois fois donne trois solides placés).
//! 3. Chaque solide est maillé une fois : arêtes échantillonnées une seule fois (cache par
//!    `EDGE_CURVE`, d'où l'étanchéité), faces triangulées dans leur plan paramétrique
//!    (voir `tess`), soudure des sommets, réparation d'orientation, mise en millimètres.
//! 4. Tout ce qui n'est pas pris en charge est compté par type d'entité dans
//!    `ImportReport::unsupported` et décrit dans `issues` : rien n'est ignoré en silence.

use crate::error::{StepError, StepResult};
use crate::geom::{Curve, Frame, SampleTolerance, Surface};
use crate::nurbs::{NurbsCurve, NurbsSurface, expand_knots};
use crate::part21::{Instance, Limits, Param, StepFile};
use crate::tess::{Bound, FaceMesh, tessellate_face};
use kernel_api::gustave_math::{Point3, Transform3, Vec3};
use kernel_api::{FaceRole, Mesh, TopoId};
use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};
use std::rc::Rc;

/// Import options.
#[derive(Debug, Clone, PartialEq)]
pub struct ImportOptions {
    /// Maximum distance between the mesh and curved surfaces (mm).
    pub chordal_tolerance: f64,
    /// Maximum angle subtended by one segment of a circular edge (radians).
    pub angular_tolerance: f64,
    /// Vertices closer than this are merged (mm).
    pub weld_tolerance: f64,
    /// Maximum number of triangles over all solids.
    pub max_triangles: usize,
    /// Maximum number of placed solids (assembly instances).
    pub max_instances: usize,
    /// Feature name used in the face names (`<feature>/imported[i]`).
    pub feature: String,
    /// Reader limits.
    pub limits: Limits,
}

impl Default for ImportOptions {
    fn default() -> Self {
        Self {
            chordal_tolerance: 0.01,
            angular_tolerance: 0.35,
            weld_tolerance: 1e-6,
            max_triangles: 5_000_000,
            max_instances: 10_000,
            feature: "Import".into(),
            limits: Limits::default(),
        }
    }
}

/// One placed solid.
#[derive(Debug, Clone, PartialEq)]
pub struct ImportedSolid {
    /// Display name: product name, else solid name, else `Solid<n>`.
    pub name: String,
    /// Name of the product owning the solid, if any.
    pub product: Option<String>,
    /// Assembly path of this instance (occurrence names from the root, `/`-separated);
    /// empty for a non-assembled solid.
    pub occurrence: String,
    /// Id of the solid instance in the file.
    pub step_id: u64,
    /// Placed mesh, in millimetres; one face name per STEP face.
    pub mesh: Mesh,
    /// Placement applied to the solid (world ← part coordinates, mm).
    pub placement: Transform3,
    /// The mesh is closed, 2-manifold and outward oriented.
    pub closed: bool,
    /// Number of STEP faces.
    pub faces: usize,
    /// Faces that could not be tessellated (see the report issues).
    pub failed_faces: usize,
    /// Colour from a `STYLED_ITEM`, if any.
    pub colour: Option<[f64; 3]>,
}

/// Result of an import.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct ImportReport {
    /// FILE_SCHEMA identifiers.
    pub schemas: Vec<String>,
    /// Placed solids.
    pub solids: Vec<ImportedSolid>,
    /// Length unit of the (first) representation context, in mm.
    pub length_unit_mm: f64,
    /// Number of NEXT_ASSEMBLY_USAGE_OCCURRENCE instances.
    pub assembly_occurrences: usize,
    /// Entities that were met and not supported, with counts.
    pub unsupported: BTreeMap<String, usize>,
    /// Human-readable problems (approximations, skipped faces, defaults applied…).
    pub issues: Vec<String>,
}

/// Parses and imports a STEP file.
pub fn read_step(bytes: &[u8], opts: &ImportOptions) -> StepResult<ImportReport> {
    let f = StepFile::parse_with_limits(bytes, opts.limits)?;
    import(&f, opts)
}

const BREP_TYPES: &[&str] = &["MANIFOLD_SOLID_BREP", "FACETED_BREP", "BREP_WITH_VOIDS"];
const NON_SOLID_GEOMETRY: &[&str] = &[
    "SHELL_BASED_SURFACE_MODEL",
    "FACE_BASED_SURFACE_MODEL",
    "GEOMETRIC_SET",
    "GEOMETRIC_CURVE_SET",
    "EXTRUDED_AREA_SOLID",
    "REVOLVED_AREA_SOLID",
    "CSG_SOLID",
    "BOOLEAN_RESULT",
    "BLOCK",
    "RIGHT_CIRCULAR_CYLINDER",
    "SPHERE",
    "TESSELLATED_SOLID",
    "TRIANGULATED_FACE",
    "TESSELLATED_SHELL",
];

struct Dsu {
    parent: HashMap<u64, u64>,
}

impl Dsu {
    fn find(&mut self, x: u64) -> u64 {
        let mut r = x;
        let mut guard = 0;
        while let Some(&p) = self.parent.get(&r) {
            if p == r || guard > 1_000_000 {
                break;
            }
            r = p;
            guard += 1;
        }
        // Path compression.
        let mut c = x;
        while let Some(&p) = self.parent.get(&c) {
            if p == r || p == c {
                break;
            }
            self.parent.insert(c, r);
            c = p;
        }
        r
    }
    fn union(&mut self, a: u64, b: u64) {
        let (ra, rb) = (self.find(a), self.find(b));
        if ra != rb {
            self.parent.insert(ra.max(rb), ra.min(rb));
        }
    }
}

struct Edge {
    child: u64,
    parent: u64,
    transform: Transform3,
    label: String,
}

type World = Vec<(Transform3, Vec<String>)>;

struct Ctx<'a> {
    f: &'a StepFile,
    opts: &'a ImportOptions,
    unsupported: BTreeMap<String, usize>,
    issues: Vec<String>,
    units: HashMap<u64, (f64, f64)>,
}

fn real(p: Option<&Param>) -> Option<f64> {
    p.and_then(Param::as_real).filter(|x| x.is_finite())
}

impl<'a> Ctx<'a> {
    fn inst(&self, id: u64) -> Result<&'a Instance, String> {
        self.f.get(id).map_err(|e| e.to_string())
    }

    fn unsupported(&mut self, what: &str) {
        *self.unsupported.entry(what.to_string()).or_insert(0) += 1;
    }

    fn issue(&mut self, msg: String) {
        if self.issues.len() < 200 {
            self.issues.push(msg);
        } else if self.issues.len() == 200 {
            self.issues.push("… further issues omitted".into());
        }
    }

    fn ref_at(&self, inst: &Instance, i: usize, what: &str) -> Result<u64, String> {
        inst.params()
            .get(i)
            .and_then(Param::as_ref_id)
            .ok_or_else(|| format!("{}: attribute {what} is not a reference", inst.type_label()))
    }

    // --- units ---------------------------------------------------------------------

    fn unit_factor(&self, id: u64, depth: u32) -> Option<(&'static str, f64)> {
        if depth > 8 {
            return None;
        }
        let inst = self.f.get(id).ok()?;
        let kind = if inst.is("LENGTH_UNIT") {
            Some("length")
        } else if inst.is("PLANE_ANGLE_UNIT") {
            Some("angle")
        } else {
            None
        };
        if let Some(si) = inst.record("SI_UNIT") {
            let prefix = match si.params.first().and_then(Param::as_enum) {
                None => 1.0,
                Some(p) => match p {
                    "EXA" => 1e18,
                    "PETA" => 1e15,
                    "TERA" => 1e12,
                    "GIGA" => 1e9,
                    "MEGA" => 1e6,
                    "KILO" => 1e3,
                    "HECTO" => 1e2,
                    "DECA" => 1e1,
                    "DECI" => 1e-1,
                    "CENTI" => 1e-2,
                    "MILLI" => 1e-3,
                    "MICRO" => 1e-6,
                    "NANO" => 1e-9,
                    "PICO" => 1e-12,
                    "FEMTO" => 1e-15,
                    "ATTO" => 1e-18,
                    _ => 1.0,
                },
            };
            return match si.params.get(1).and_then(Param::as_enum) {
                Some("METRE") => Some(("length", prefix * 1000.0)),
                Some("RADIAN") => Some(("angle", prefix)),
                _ => None,
            };
        }
        if let Some(cb) = inst.record("CONVERSION_BASED_UNIT") {
            let m = self.f.get(cb.params.get(1)?.as_ref_id()?).ok()?;
            let rec = m
                .records()
                .iter()
                .find(|r| r.name.ends_with("MEASURE_WITH_UNIT"))?;
            let v = real(rec.params.first())?;
            let (k, base) = self.unit_factor(rec.params.get(1)?.as_ref_id()?, depth + 1)?;
            return Some((kind.unwrap_or(k), v * base));
        }
        None
    }

    /// (mm per length unit, radians per angle unit) of a representation context.
    fn context_units(&mut self, ctx: u64) -> (f64, f64) {
        if let Some(&u) = self.units.get(&ctx) {
            return u;
        }
        let mut len = None;
        let mut ang = None;
        if let Ok(inst) = self.f.get(ctx) {
            if let Some(r) = inst.record("GLOBAL_UNIT_ASSIGNED_CONTEXT") {
                for u in r.params.first().and_then(Param::as_list).unwrap_or(&[]) {
                    if let Some(id) = u.as_ref_id() {
                        match self.unit_factor(id, 0) {
                            Some(("length", f)) if f > 0.0 => len = Some(f),
                            Some(("angle", f)) if f > 0.0 => ang = Some(f),
                            _ => {}
                        }
                    }
                }
            }
        }
        if len.is_none() {
            self.issue(format!(
                "representation context #{ctx} has no length unit: millimetres assumed"
            ));
        }
        let u = (len.unwrap_or(1.0), ang.unwrap_or(1.0));
        self.units.insert(ctx, u);
        u
    }

    // --- geometry ------------------------------------------------------------------

    fn point(&self, id: u64) -> Result<Point3, String> {
        let inst = self.inst(id)?;
        if inst.simple_name() != Some("CARTESIAN_POINT") {
            return Err(format!(
                "#{id} is a {}, not a CARTESIAN_POINT",
                inst.type_label()
            ));
        }
        let c: Vec<f64> = inst
            .params()
            .get(1)
            .and_then(Param::as_list)
            .ok_or_else(|| format!("#{id}: point without coordinates"))?
            .iter()
            .map(|p| real(Some(p)))
            .collect::<Option<Vec<f64>>>()
            .ok_or_else(|| format!("#{id}: non-numeric coordinate"))?;
        match c.as_slice() {
            [x, y] => Ok(Point3::new(*x, *y, 0.0)),
            [x, y, z] => Ok(Point3::new(*x, *y, *z)),
            _ => Err(format!("#{id}: point with {} coordinates", c.len())),
        }
    }

    fn direction(&self, id: u64) -> Result<Vec3, String> {
        let inst = self.inst(id)?;
        if inst.simple_name() != Some("DIRECTION") {
            return Err(format!("#{id} is a {}, not a DIRECTION", inst.type_label()));
        }
        let c: Vec<f64> = inst
            .params()
            .get(1)
            .and_then(Param::as_list)
            .ok_or_else(|| format!("#{id}: direction without ratios"))?
            .iter()
            .map(|p| real(Some(p)))
            .collect::<Option<Vec<f64>>>()
            .ok_or_else(|| format!("#{id}: non-numeric direction"))?;
        let v = match c.as_slice() {
            [x, y] => Vec3::new(*x, *y, 0.0),
            [x, y, z] => Vec3::new(*x, *y, *z),
            _ => return Err(format!("#{id}: direction with {} ratios", c.len())),
        };
        v.normalized()
            .ok_or_else(|| format!("#{id}: zero direction"))
    }

    fn opt_direction(&self, p: Option<&Param>) -> Result<Option<Vec3>, String> {
        match p.and_then(Param::as_ref_id) {
            Some(id) => self.direction(id).map(Some),
            None => Ok(None),
        }
    }

    fn frame(&self, id: u64) -> Result<Frame, String> {
        let inst = self.inst(id)?;
        match inst.simple_name() {
            Some("AXIS2_PLACEMENT_3D") => {
                let o = self.point(self.ref_at(inst, 1, "location")?)?;
                let z = self.opt_direction(inst.params().get(2))?;
                let x = self.opt_direction(inst.params().get(3))?;
                Ok(Frame::new(o, z, x))
            }
            Some("AXIS2_PLACEMENT_2D") => {
                let o = self.point(self.ref_at(inst, 1, "location")?)?;
                let x = self.opt_direction(inst.params().get(2))?;
                Ok(Frame::new(o, None, x))
            }
            _ => Err(format!(
                "#{id} is a {}, not an axis placement",
                inst.type_label()
            )),
        }
    }

    fn knots_of(&self, attrs: &[&Param], mult_i: usize, knot_i: usize) -> Result<Vec<f64>, String> {
        let mults: Vec<i64> = attrs
            .get(mult_i)
            .and_then(|p| p.as_list())
            .ok_or("missing knot multiplicities")?
            .iter()
            .map(|p| p.as_int())
            .collect::<Option<_>>()
            .ok_or("non-integer multiplicity")?;
        let knots: Vec<f64> = attrs
            .get(knot_i)
            .and_then(|p| p.as_list())
            .ok_or("missing knots")?
            .iter()
            .map(|p| real(Some(p)))
            .collect::<Option<_>>()
            .ok_or("non-numeric knot")?;
        expand_knots(&knots, &mults)
    }

    fn point_list(&self, p: Option<&&Param>) -> Result<Vec<Point3>, String> {
        p.and_then(|p| p.as_list())
            .ok_or("missing control points")?
            .iter()
            .map(|q| {
                q.as_ref_id()
                    .ok_or_else(|| "control point is not a reference".to_string())
                    .and_then(|id| self.point(id))
            })
            .collect()
    }

    fn curve(&mut self, id: u64, depth: u32) -> Result<Curve, String> {
        if depth > 8 {
            return Err("curve nesting too deep".into());
        }
        let inst = self.inst(id)?;
        let label = inst.type_label();
        let pr = inst.params();
        if inst.is("B_SPLINE_CURVE") || inst.is("B_SPLINE_CURVE_WITH_KNOTS") {
            let order = [
                "REPRESENTATION_ITEM",
                "GEOMETRIC_REPRESENTATION_ITEM",
                "CURVE",
                "BOUNDED_CURVE",
                "B_SPLINE_CURVE",
                "B_SPLINE_CURVE_WITH_KNOTS",
            ];
            let a = inst.flattened(&order);
            if !inst.is("B_SPLINE_CURVE_WITH_KNOTS") {
                self.unsupported(&label);
                return Err(format!("{label} without explicit knots is not supported"));
            }
            let degree = a.get(1).and_then(|p| p.as_int()).ok_or("missing degree")?;
            let pts = self.point_list(a.get(2))?;
            let knots = self.knots_of(&a, 6, 7)?;
            let weights: Option<Vec<f64>> = match inst.record("RATIONAL_B_SPLINE_CURVE") {
                Some(r) => Some(
                    r.params
                        .first()
                        .and_then(Param::as_list)
                        .ok_or("missing weights")?
                        .iter()
                        .map(|p| real(Some(p)))
                        .collect::<Option<_>>()
                        .ok_or("non-numeric weight")?,
                ),
                None => None,
            };
            let deg = usize::try_from(degree).map_err(|_| "negative degree")?;
            return NurbsCurve::new(deg, &pts, weights.as_deref(), knots)
                .map(Curve::Nurbs)
                .map_err(|e| format!("#{id} B-spline curve: {e}"));
        }
        match inst.simple_name().unwrap_or("") {
            "LINE" => {
                let origin = self.point(self.ref_at(inst, 1, "pnt")?)?;
                let vec = self.inst(self.ref_at(inst, 2, "dir")?)?;
                let dir = self.direction(self.ref_at(vec, 1, "orientation")?)?;
                Ok(Curve::Line { origin, dir })
            }
            "CIRCLE" => {
                let frame = self.frame(self.ref_at(inst, 1, "position")?)?;
                let radius = real(pr.get(2)).ok_or("circle without radius")?;
                if radius <= 0.0 {
                    return Err(format!("#{id}: non-positive circle radius"));
                }
                Ok(Curve::Circle { frame, radius })
            }
            "ELLIPSE" => {
                let frame = self.frame(self.ref_at(inst, 1, "position")?)?;
                let a = real(pr.get(2)).ok_or("ellipse without semi-axis")?;
                let b = real(pr.get(3)).ok_or("ellipse without semi-axis")?;
                if a <= 0.0 || b <= 0.0 {
                    return Err(format!("#{id}: non-positive ellipse semi-axis"));
                }
                Ok(Curve::Ellipse { frame, a, b })
            }
            "POLYLINE" => {
                let pts = pr
                    .get(1)
                    .and_then(Param::as_list)
                    .ok_or("polyline without points")?
                    .iter()
                    .map(|q| {
                        q.as_ref_id()
                            .ok_or_else(|| "polyline point is not a reference".to_string())
                            .and_then(|id| self.point(id))
                    })
                    .collect::<Result<Vec<_>, _>>()?;
                Ok(Curve::Polyline(pts))
            }
            "TRIMMED_CURVE" => {
                let basis = self.ref_at(inst, 1, "basis_curve")?;
                self.curve(basis, depth + 1)
            }
            "SURFACE_CURVE" | "SEAM_CURVE" | "INTERSECTION_CURVE" | "BOUNDED_SURFACE_CURVE" => {
                let c3 = self.ref_at(inst, 1, "curve_3d")?;
                self.curve(c3, depth + 1)
            }
            _ => {
                self.unsupported(&label);
                Err(format!("unsupported curve {label} (#{id})"))
            }
        }
    }

    fn surface(&mut self, id: u64, angle: f64, depth: u32) -> Result<Surface, String> {
        if depth > 8 {
            return Err("surface nesting too deep".into());
        }
        let inst = self.inst(id)?;
        let label = inst.type_label();
        let pr = inst.params();
        if inst.is("B_SPLINE_SURFACE") || inst.is("B_SPLINE_SURFACE_WITH_KNOTS") {
            if !inst.is("B_SPLINE_SURFACE_WITH_KNOTS") {
                self.unsupported(&label);
                return Err(format!("{label} without explicit knots is not supported"));
            }
            let order = [
                "REPRESENTATION_ITEM",
                "GEOMETRIC_REPRESENTATION_ITEM",
                "SURFACE",
                "BOUNDED_SURFACE",
                "B_SPLINE_SURFACE",
                "B_SPLINE_SURFACE_WITH_KNOTS",
            ];
            let a = inst.flattened(&order);
            let pu = a
                .get(1)
                .and_then(|p| p.as_int())
                .ok_or("missing u degree")?;
            let pv = a
                .get(2)
                .and_then(|p| p.as_int())
                .ok_or("missing v degree")?;
            let rows = a
                .get(3)
                .and_then(|p| p.as_list())
                .ok_or("missing control points")?;
            let mut grid = Vec::with_capacity(rows.len());
            for r in rows {
                let row: Vec<Point3> = r
                    .as_list()
                    .ok_or("control point row is not a list")?
                    .iter()
                    .map(|q| {
                        q.as_ref_id()
                            .ok_or_else(|| "control point is not a reference".to_string())
                            .and_then(|id| self.point(id))
                    })
                    .collect::<Result<_, _>>()?;
                grid.push(row);
            }
            let ku = self.knots_of(&a, 8, 10)?;
            let kv = self.knots_of(&a, 9, 11)?;
            let weights: Option<Vec<Vec<f64>>> = match inst.record("RATIONAL_B_SPLINE_SURFACE") {
                Some(r) => Some(
                    r.params
                        .first()
                        .and_then(Param::as_list)
                        .ok_or("missing weights")?
                        .iter()
                        .map(|row| {
                            row.as_list()?
                                .iter()
                                .map(|p| real(Some(p)))
                                .collect::<Option<Vec<f64>>>()
                        })
                        .collect::<Option<_>>()
                        .ok_or("malformed weights")?,
                ),
                None => None,
            };
            let pu = usize::try_from(pu).map_err(|_| "negative degree")?;
            let pv = usize::try_from(pv).map_err(|_| "negative degree")?;
            return NurbsSurface::new(pu, pv, &grid, weights.as_deref(), ku, kv)
                .map(|s| Surface::Nurbs(Box::new(s)))
                .map_err(|e| format!("#{id} B-spline surface: {e}"));
        }
        let name = inst.simple_name().unwrap_or("");
        let frame = || -> Result<Frame, String> { self.frame(self.ref_at(inst, 1, "position")?) };
        let positive = |i: usize, what: &str| -> Result<f64, String> {
            let r = real(pr.get(i)).ok_or_else(|| format!("{name}: missing {what}"))?;
            if r > 0.0 {
                Ok(r)
            } else {
                Err(format!("#{id}: non-positive {what}"))
            }
        };
        match name {
            "PLANE" => Ok(Surface::Plane(frame()?)),
            "CYLINDRICAL_SURFACE" => Ok(Surface::Cylinder {
                frame: frame()?,
                radius: positive(2, "radius")?,
            }),
            "CONICAL_SURFACE" => {
                let radius = real(pr.get(2)).ok_or("cone without radius")?;
                let semi = real(pr.get(3)).ok_or("cone without semi-angle")? * angle;
                if radius < 0.0
                    || semi.abs() >= std::f64::consts::FRAC_PI_2
                    || semi.is_nan()
                    || semi == 0.0
                {
                    return Err(format!("#{id}: invalid cone radius or semi-angle"));
                }
                Ok(Surface::Cone {
                    frame: frame()?,
                    radius,
                    tan: semi.tan(),
                })
            }
            "SPHERICAL_SURFACE" => Ok(Surface::Sphere {
                frame: frame()?,
                radius: positive(2, "radius")?,
            }),
            "TOROIDAL_SURFACE" | "DEGENERATE_TOROIDAL_SURFACE" => Ok(Surface::Torus {
                frame: frame()?,
                major: positive(2, "major radius")?,
                minor: positive(3, "minor radius")?,
            }),
            "RECTANGULAR_TRIMMED_SURFACE" => {
                let basis = self.ref_at(inst, 1, "basis_surface")?;
                self.surface(basis, angle, depth + 1)
            }
            _ => {
                self.unsupported(&label);
                Err(format!("unsupported surface {label} (#{id})"))
            }
        }
    }
}

/// Per-solid tessellation state (edge cache shared by the faces of one solid).
struct SolidBuilder<'c, 'a> {
    ctx: &'c mut Ctx<'a>,
    tol: f64,
    angle: f64,
    vertices: HashMap<u64, Point3>,
    edges: HashMap<u64, Rc<Vec<Point3>>>,
    max_tris: usize,
}

impl SolidBuilder<'_, '_> {
    fn vertex(&mut self, id: u64) -> Result<Point3, String> {
        if let Some(&p) = self.vertices.get(&id) {
            return Ok(p);
        }
        let inst = self.ctx.inst(id)?;
        if inst.simple_name() != Some("VERTEX_POINT") {
            return Err(format!(
                "#{id} is a {}, not a VERTEX_POINT",
                inst.type_label()
            ));
        }
        let p = self
            .ctx
            .point(self.ctx.ref_at(inst, 1, "vertex_geometry")?)?;
        self.vertices.insert(id, p);
        Ok(p)
    }

    /// Polyline of an EDGE_CURVE from its start vertex to its end vertex.
    fn edge(&mut self, id: u64) -> Result<Rc<Vec<Point3>>, String> {
        if let Some(e) = self.edges.get(&id) {
            return Ok(e.clone());
        }
        let inst = self.ctx.inst(id)?;
        if inst.simple_name() != Some("EDGE_CURVE") {
            let l = inst.type_label();
            self.ctx.unsupported(&l);
            return Err(format!("unsupported edge {l} (#{id})"));
        }
        let vs = self.ctx.ref_at(inst, 1, "edge_start")?;
        let ve = self.ctx.ref_at(inst, 2, "edge_end")?;
        let geom = self.ctx.ref_at(inst, 3, "edge_geometry")?;
        let same = inst
            .params()
            .get(4)
            .and_then(Param::as_bool)
            .unwrap_or(true);
        let ps = self.vertex(vs)?;
        let pe = self.vertex(ve)?;
        let closed = vs == ve || (ps - pe).length() <= self.tol * 1e-3;
        let pts = match self.ctx.curve(geom, 0) {
            Ok(c) => c.sample(
                ps,
                pe,
                same,
                closed,
                &SampleTolerance {
                    chordal: self.tol,
                    angular: self.ctx.opts.angular_tolerance,
                    max_points: 100_000,
                },
            )?,
            Err(e) if !closed => {
                self.ctx.issue(format!(
                    "edge #{id}: {e}; approximated by a straight segment"
                ));
                vec![ps, pe]
            }
            Err(e) => return Err(format!("edge #{id}: {e}")),
        };
        let rc = Rc::new(pts);
        self.edges.insert(id, rc.clone());
        Ok(rc)
    }

    fn loop_points(&mut self, id: u64) -> Result<Vec<Point3>, String> {
        let inst = self.ctx.inst(id)?;
        match inst.simple_name().unwrap_or("") {
            "EDGE_LOOP" => {
                let list = inst
                    .params()
                    .get(1)
                    .and_then(Param::as_list)
                    .ok_or("edge loop without edges")?;
                let mut out: Vec<Point3> = Vec::new();
                for oe in list {
                    let mut eid = oe.as_ref_id().ok_or("edge loop item is not a reference")?;
                    let mut forward = true;
                    let mut guard = 0;
                    loop {
                        let e = self.ctx.inst(eid)?;
                        if e.simple_name() == Some("ORIENTED_EDGE") {
                            forward ^= !e.params().get(4).and_then(Param::as_bool).unwrap_or(true);
                            eid = self.ctx.ref_at(e, 3, "edge_element")?;
                            guard += 1;
                            if guard > 8 {
                                return Err("oriented edges nested too deep".into());
                            }
                        } else {
                            break;
                        }
                    }
                    let pts = self.edge(eid)?;
                    let seq: Box<dyn Iterator<Item = &Point3>> = if forward {
                        Box::new(pts.iter())
                    } else {
                        Box::new(pts.iter().rev())
                    };
                    let skip = usize::from(!out.is_empty());
                    out.extend(seq.skip(skip));
                }
                if out.len() > 1 {
                    if let (Some(a), Some(b)) = (out.first(), out.last()) {
                        if (*a - *b).length() <= self.tol {
                            out.pop();
                        }
                    }
                }
                Ok(out)
            }
            "POLY_LOOP" => inst
                .params()
                .get(1)
                .and_then(Param::as_list)
                .ok_or("poly loop without points")?
                .iter()
                .map(|q| {
                    q.as_ref_id()
                        .ok_or_else(|| "poly loop point is not a reference".to_string())
                        .and_then(|id| self.ctx.point(id))
                })
                .collect(),
            "VERTEX_LOOP" => Ok(vec![self.vertex(self.ctx.ref_at(
                inst,
                1,
                "loop_vertex",
            )?)?]),
            other => {
                let l = if other.is_empty() {
                    inst.type_label()
                } else {
                    other.to_string()
                };
                self.ctx.unsupported(&l);
                Err(format!("unsupported loop {l} (#{id})"))
            }
        }
    }

    /// Tessellates a face (with `flip` from enclosing ORIENTED_FACE/shell orientation).
    fn face(&mut self, id: u64, depth: u32) -> Result<FaceMesh, String> {
        if depth > 8 {
            return Err("oriented faces nested too deep".into());
        }
        let inst = self.ctx.inst(id)?;
        let name = inst.simple_name().unwrap_or("").to_string();
        let (bounds_p, geom, same_sense) = match name.as_str() {
            "ORIENTED_FACE" => {
                let el = self.ctx.ref_at(inst, 2, "face_element")?;
                let mut m = self.face(el, depth + 1)?;
                if inst.params().get(3).and_then(Param::as_bool) == Some(false) {
                    for t in &mut m.tris {
                        t.swap(1, 2);
                    }
                }
                return Ok(m);
            }
            "ADVANCED_FACE" | "FACE_SURFACE" => (
                inst.params().get(1),
                inst.params().get(2).and_then(Param::as_ref_id),
                inst.params()
                    .get(3)
                    .and_then(Param::as_bool)
                    .unwrap_or(true),
            ),
            "FACE" => (inst.params().get(1), None, true),
            _ => {
                let l = inst.type_label();
                self.ctx.unsupported(&l);
                return Err(format!("unsupported face {l} (#{id})"));
            }
        };
        let mut bounds = Vec::new();
        for b in bounds_p
            .and_then(Param::as_list)
            .ok_or("face without bounds")?
        {
            let bid = b.as_ref_id().ok_or("face bound is not a reference")?;
            let bi = self.ctx.inst(bid)?;
            let outer = match bi.simple_name() {
                Some("FACE_OUTER_BOUND") => true,
                Some("FACE_BOUND") => false,
                _ => return Err(format!("#{bid} is a {}, not a face bound", bi.type_label())),
            };
            let orient = bi.params().get(2).and_then(Param::as_bool).unwrap_or(true);
            let mut pts = self.loop_points(self.ctx.ref_at(bi, 1, "bound")?)?;
            if !orient {
                pts.reverse();
            }
            bounds.push(Bound { pts, outer });
        }
        let surface = match geom {
            Some(g) => self.ctx.surface(g, self.angle, 0)?,
            None => {
                // Poly face: plane through the loop, normal from the outer loop (Newell).
                let lp = bounds
                    .iter()
                    .find(|b| b.outer && b.pts.len() >= 3)
                    .or_else(|| bounds.iter().find(|b| b.pts.len() >= 3))
                    .ok_or("face without a polygonal boundary")?;
                let mut n = Vec3::ZERO;
                for i in 0..lp.pts.len() {
                    let a = lp.pts[i].to_vec();
                    let b = lp.pts[(i + 1) % lp.pts.len()].to_vec();
                    n += a.cross(b);
                }
                let n = n.normalized().ok_or("degenerate polygonal face")?;
                Surface::Plane(Frame::new(lp.pts[0], Some(n), None))
            }
        };
        tessellate_face(&surface, same_sense, &bounds, self.tol, self.max_tris)
    }
}

fn orient_consistently(mesh: &mut Mesh) {
    let s = mesh.edge_stats();
    if s.inconsistent > 0 && s.non_manifold == 0 {
        let n = mesh.triangles.len();
        let mut by_edge: HashMap<(u32, u32), Vec<usize>> = HashMap::new();
        for (i, t) in mesh.triangles.iter().enumerate() {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                by_edge.entry((a.min(b), a.max(b))).or_default().push(i);
            }
        }
        let mut seen = vec![false; n];
        for seed in 0..n {
            if seen[seed] {
                continue;
            }
            seen[seed] = true;
            let mut q = VecDeque::from([seed]);
            while let Some(i) = q.pop_front() {
                let t = mesh.triangles[i];
                for k in 0..3 {
                    let (a, b) = (t[k], t[(k + 1) % 3]);
                    let Some(adj) = by_edge.get(&(a.min(b), a.max(b))) else {
                        continue;
                    };
                    if adj.len() != 2 {
                        continue;
                    }
                    let j = if adj[0] == i { adj[1] } else { adj[0] };
                    if seen[j] {
                        continue;
                    }
                    let u = mesh.triangles[j];
                    let same_dir = (0..3).any(|m| u[m] == a && u[(m + 1) % 3] == b);
                    if same_dir {
                        mesh.triangles[j].swap(1, 2);
                    }
                    seen[j] = true;
                    q.push_back(j);
                }
            }
        }
        mesh.recompute_normals();
    }
    if mesh.volume() < 0.0 {
        mesh.flip();
    }
}

fn find_colour(ctx: &Ctx<'_>, p: &Param, depth: u32) -> Option<[f64; 3]> {
    if depth > 10 {
        return None;
    }
    match p {
        Param::List(l) => l.iter().find_map(|q| find_colour(ctx, q, depth + 1)),
        Param::Ref(id) => {
            let inst = ctx.f.get(*id).ok()?;
            match inst.simple_name() {
                Some("COLOUR_RGB") => {
                    let pr = inst.params();
                    Some([real(pr.get(1))?, real(pr.get(2))?, real(pr.get(3))?])
                }
                Some("DRAUGHTING_PRE_DEFINED_COLOUR") => match inst.params().first()?.as_str()? {
                    "red" => Some([1.0, 0.0, 0.0]),
                    "green" => Some([0.0, 1.0, 0.0]),
                    "blue" => Some([0.0, 0.0, 1.0]),
                    "yellow" => Some([1.0, 1.0, 0.0]),
                    "magenta" => Some([1.0, 0.0, 1.0]),
                    "cyan" => Some([0.0, 1.0, 1.0]),
                    "black" => Some([0.0, 0.0, 0.0]),
                    "white" => Some([1.0, 1.0, 1.0]),
                    _ => None,
                },
                _ => inst
                    .records()
                    .iter()
                    .flat_map(|r| r.params.iter())
                    .find_map(|q| find_colour(ctx, q, depth + 1)),
            }
        }
        _ => None,
    }
}

/// Imports the solids of a parsed STEP file.
pub fn import(file: &StepFile, opts: &ImportOptions) -> StepResult<ImportReport> {
    if !(opts.chordal_tolerance.is_finite() && opts.chordal_tolerance > 0.0) {
        return Err(StepError::Input(
            "chordal tolerance must be positive".into(),
        ));
    }
    let mut ctx = Ctx {
        f: file,
        opts,
        unsupported: BTreeMap::new(),
        issues: Vec::new(),
        units: HashMap::new(),
    };
    let mut solids: Vec<u64> = Vec::new();
    let mut reps: HashMap<u64, (Vec<u64>, Option<u64>, String)> = HashMap::new();
    let mut identity: Vec<(u64, u64)> = Vec::new();
    let mut transforms: Vec<(u64, u64, u64, u64)> = Vec::new(); // (rel, rep1, rep2, op)
    let mut sdrs: Vec<(u64, u64)> = Vec::new();
    let mut cdsr: HashMap<u64, u64> = HashMap::new(); // rel → pds
    let mut styled: Vec<(u64, u64)> = Vec::new();
    let mut nauo = 0usize;
    for &id in file.ids() {
        let inst = match file.get(id) {
            Ok(i) => i,
            Err(e) => {
                ctx.issue(format!("instance #{id} skipped: {e}"));
                continue;
            }
        };
        match inst {
            Instance::Simple(r) => {
                let n = r.name.as_str();
                if BREP_TYPES.contains(&n) {
                    solids.push(id);
                } else if NON_SOLID_GEOMETRY.contains(&n) {
                    ctx.unsupported(n);
                } else if (n.ends_with("_REPRESENTATION") || n == "REPRESENTATION")
                    && !n.contains("RELATIONSHIP")
                    && n != "SHAPE_DEFINITION_REPRESENTATION"
                    && n != "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION"
                {
                    if let (Some(items), Some(c)) = (
                        r.params.get(1).and_then(Param::as_list),
                        r.params.get(2).and_then(Param::as_ref_id),
                    ) {
                        let items = items.iter().filter_map(Param::as_ref_id).collect();
                        let name = r.params.first().and_then(Param::as_str).unwrap_or("");
                        reps.insert(id, (items, Some(c), name.to_string()));
                    }
                } else if n == "SHAPE_REPRESENTATION_RELATIONSHIP"
                    || n == "REPRESENTATION_RELATIONSHIP"
                {
                    if let (Some(a), Some(b)) = (
                        r.params.get(2).and_then(Param::as_ref_id),
                        r.params.get(3).and_then(Param::as_ref_id),
                    ) {
                        identity.push((a, b));
                    }
                } else if n == "SHAPE_DEFINITION_REPRESENTATION" {
                    if let (Some(a), Some(b)) = (
                        r.params.first().and_then(Param::as_ref_id),
                        r.params.get(1).and_then(Param::as_ref_id),
                    ) {
                        sdrs.push((a, b));
                    }
                } else if n == "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION" {
                    if let (Some(a), Some(b)) = (
                        r.params.first().and_then(Param::as_ref_id),
                        r.params.get(1).and_then(Param::as_ref_id),
                    ) {
                        cdsr.insert(a, b);
                    }
                } else if n == "NEXT_ASSEMBLY_USAGE_OCCURRENCE" {
                    nauo += 1;
                } else if n == "STYLED_ITEM" || n == "OVER_RIDING_STYLED_ITEM" {
                    if let Some(item) = r.params.get(2).and_then(Param::as_ref_id) {
                        styled.push((id, item));
                    }
                }
            }
            Instance::Complex(recs) => {
                let rr = recs
                    .iter()
                    .find(|r| r.name == "REPRESENTATION_RELATIONSHIP");
                let rrwt = recs
                    .iter()
                    .find(|r| r.name == "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION");
                if let Some(rr) = rr {
                    let a = rr.params.get(2).and_then(Param::as_ref_id);
                    let b = rr.params.get(3).and_then(Param::as_ref_id);
                    match (
                        a,
                        b,
                        rrwt.and_then(|t| t.params.first())
                            .and_then(Param::as_ref_id),
                    ) {
                        (Some(a), Some(b), Some(op)) => transforms.push((id, a, b, op)),
                        (Some(a), Some(b), None) => identity.push((a, b)),
                        _ => {}
                    }
                } else if let Some(rep) = recs.iter().find(|r| r.name == "REPRESENTATION") {
                    if let (Some(items), Some(c)) = (
                        rep.params.get(1).and_then(Param::as_list),
                        rep.params.get(2).and_then(Param::as_ref_id),
                    ) {
                        let items = items.iter().filter_map(Param::as_ref_id).collect();
                        let name = rep.params.first().and_then(Param::as_str).unwrap_or("");
                        reps.insert(id, (items, Some(c), name.to_string()));
                    }
                } else if recs.iter().any(|r| BREP_TYPES.contains(&r.name.as_str())) {
                    ctx.unsupported(&inst.type_label());
                }
            }
        }
    }
    let first_ctx = {
        let mut ids: Vec<&u64> = reps.keys().collect();
        ids.sort_unstable();
        ids.first().and_then(|r| reps[r].1)
    };
    let default_units = first_ctx.map_or((1.0, 1.0), |c| ctx.context_units(c));

    // Frames sharing: identity relations and several representations of one shape.
    let mut dsu = Dsu {
        parent: HashMap::new(),
    };
    for &(a, b) in &identity {
        dsu.union(a, b);
    }
    let mut pds_reps: HashMap<u64, Vec<u64>> = HashMap::new();
    for &(pds, rep) in &sdrs {
        pds_reps.entry(pds).or_default().push(rep);
    }
    for list in pds_reps.values() {
        for w in list.windows(2) {
            dsu.union(w[0], w[1]);
        }
    }
    let rep_units = |ctx: &mut Ctx<'_>, rep: u64| -> (f64, f64) {
        match reps.get(&rep).and_then(|r| r.1) {
            Some(c) => ctx.context_units(c),
            None => default_units,
        }
    };
    // Product names per frame group.
    let mut group_name: HashMap<u64, String> = HashMap::new();
    for &(pds, rep) in &sdrs {
        let name = (|| -> Option<String> {
            let pds_i = file.get(pds).ok()?;
            let pd = file.get(pds_i.params().get(2)?.as_ref_id()?).ok()?;
            let pd_rec = pd
                .records()
                .iter()
                .find(|r| r.name.starts_with("PRODUCT_DEFINITION"))?;
            let pdf = file.get(pd_rec.params.get(2)?.as_ref_id()?).ok()?;
            let pdf_rec = pdf.records().first()?;
            let prod = file.get(pdf_rec.params.get(2)?.as_ref_id()?).ok()?;
            let pr = prod.params();
            let n = pr.get(1).and_then(Param::as_str).filter(|s| !s.is_empty());
            n.or_else(|| pr.first().and_then(Param::as_str))
                .map(str::to_string)
        })();
        if let Some(n) = name {
            let g = dsu.find(rep);
            group_name.entry(g).or_insert(n);
        }
    }
    // Transform edges.
    let mut edges: Vec<Edge> = Vec::new();
    for &(rel, rep1, rep2, op) in &transforms {
        let r = (|| -> Result<Transform3, String> {
            let opi = ctx.inst(op)?;
            if opi.simple_name() != Some("ITEM_DEFINED_TRANSFORMATION") {
                let l = opi.type_label();
                ctx.unsupported(&l);
                return Err(format!("transformation {l} (#{op}) is not supported"));
            }
            let mut i1 = ctx.ref_at(opi, 2, "transform_item_1")?;
            let mut i2 = ctx.ref_at(opi, 3, "transform_item_2")?;
            let in_rep = |rep: u64, item: u64| reps.get(&rep).is_some_and(|r| r.0.contains(&item));
            if in_rep(rep2, i1) && in_rep(rep1, i2) && !in_rep(rep1, i1) {
                std::mem::swap(&mut i1, &mut i2);
            }
            let s1 = rep_units(&mut ctx, rep1).0;
            let s2 = rep_units(&mut ctx, rep2).0;
            let f1 = ctx.frame(i1)?.scaled(s1).to_world();
            let f2 = ctx.frame(i2)?.scaled(s2).to_world();
            let inv = f1.inverse().ok_or("singular placement")?;
            Ok(inv.then(&f2))
        })();
        match r {
            Ok(t) => {
                let label = cdsr
                    .get(&rel)
                    .and_then(|pds| file.get(*pds).ok())
                    .and_then(|pds| pds.params().get(2)?.as_ref_id())
                    .and_then(|n| file.get(n).ok())
                    .and_then(|n| {
                        let pr = n.params();
                        pr.get(1)
                            .and_then(Param::as_str)
                            .filter(|s| !s.is_empty())
                            .or_else(|| pr.first().and_then(Param::as_str))
                            .map(str::to_string)
                    })
                    .unwrap_or_else(|| format!("#{rel}"));
                edges.push(Edge {
                    child: dsu.find(rep1),
                    parent: dsu.find(rep2),
                    transform: t,
                    label,
                });
            }
            Err(e) => ctx.issue(format!("assembly relation #{rel} ignored: {e}")),
        }
    }
    // Mapped items.
    let mut rep_ids: Vec<u64> = reps.keys().copied().collect();
    rep_ids.sort_unstable();
    for &rep in &rep_ids {
        let items = reps[&rep].0.clone();
        for item in items {
            let Ok(inst) = file.get(item) else { continue };
            if inst.simple_name() != Some("MAPPED_ITEM") {
                continue;
            }
            let r = (|| -> Result<(u64, Transform3), String> {
                let map = ctx.inst(ctx.ref_at(inst, 1, "mapping_source")?)?;
                let origin = ctx.ref_at(map, 0, "mapping_origin")?;
                let mapped = ctx.ref_at(map, 1, "mapped_representation")?;
                let target = ctx.ref_at(inst, 2, "mapping_target")?;
                let s1 = rep_units(&mut ctx, mapped).0;
                let s2 = rep_units(&mut ctx, rep).0;
                let f1 = ctx.frame(origin)?.scaled(s1).to_world();
                let f2 = ctx.frame(target)?.scaled(s2).to_world();
                Ok((mapped, f1.inverse().ok_or("singular placement")?.then(&f2)))
            })();
            match r {
                Ok((mapped, t)) => edges.push(Edge {
                    child: dsu.find(mapped),
                    parent: dsu.find(rep),
                    transform: t,
                    label: inst
                        .params()
                        .first()
                        .and_then(Param::as_str)
                        .filter(|s| !s.is_empty())
                        .map_or_else(|| format!("#{item}"), str::to_string),
                }),
                Err(e) => ctx.issue(format!("mapped item #{item} ignored: {e}")),
            }
        }
    }
    edges.retain(|e| e.child != e.parent);
    // World placements per group (all paths to a root).
    fn worlds(
        g: u64,
        edges: &[Edge],
        memo: &mut HashMap<u64, World>,
        stack: &mut HashSet<u64>,
        cap: usize,
    ) -> World {
        if let Some(w) = memo.get(&g) {
            return w.clone();
        }
        if stack.len() > 64 || !stack.insert(g) {
            return Vec::new();
        }
        let mut out: World = Vec::new();
        let parents: Vec<&Edge> = edges.iter().filter(|e| e.child == g).collect();
        if parents.is_empty() {
            out.push((Transform3::IDENTITY, Vec::new()));
        }
        for e in parents {
            for (w, path) in worlds(e.parent, edges, memo, stack, cap) {
                if path.len() > 64 {
                    continue;
                }
                if out.len() >= cap {
                    break;
                }
                let mut p = path.clone();
                p.push(e.label.clone());
                out.push((e.transform.then(&w), p));
            }
        }
        stack.remove(&g);
        memo.insert(g, out.clone());
        out
    }
    let mut memo: HashMap<u64, World> = HashMap::new();
    // Which representations hold each solid.
    let mut solid_reps: HashMap<u64, Vec<u64>> = HashMap::new();
    for &rep in &rep_ids {
        for &item in &reps[&rep].0 {
            solid_reps.entry(item).or_default().push(rep);
        }
    }
    let mut colours: HashMap<u64, [f64; 3]> = HashMap::new();
    for &(si, item) in &styled {
        if let Ok(inst) = file.get(si) {
            if let Some(c) = inst.params().get(1).and_then(|p| find_colour(&ctx, p, 0)) {
                colours.entry(item).or_insert(c);
            }
        }
    }

    let mut report_solids = Vec::new();
    let mut total_tris = 0usize;
    for (si, &sid) in solids.iter().enumerate() {
        let holders = solid_reps.get(&sid).cloned().unwrap_or_default();
        let (len_mm, angle) = holders
            .first()
            .map_or(default_units, |&r| rep_units(&mut ctx, r));
        let mut groups: Vec<u64> = holders.iter().map(|&r| dsu.find(r)).collect();
        groups.sort_unstable();
        groups.dedup();
        let inst = match ctx.inst(sid) {
            Ok(i) => i,
            Err(e) => {
                ctx.issue(e);
                continue;
            }
        };
        let solid_name = inst
            .params()
            .first()
            .and_then(Param::as_str)
            .unwrap_or("")
            .to_string();
        // Shells: outer (+ voids) with their orientation.
        let mut shells: Vec<(u64, bool)> = Vec::new();
        if let Some(o) = inst.params().get(1).and_then(Param::as_ref_id) {
            shells.push((o, true));
        }
        if inst.simple_name() == Some("BREP_WITH_VOIDS") {
            for v in inst.params().get(2).and_then(Param::as_list).unwrap_or(&[]) {
                if let Some(v) = v.as_ref_id() {
                    shells.push((v, true));
                }
            }
        }
        let tol = opts.chordal_tolerance / len_mm;
        let budget = opts.max_triangles.saturating_sub(total_tris);
        let mut b = SolidBuilder {
            ctx: &mut ctx,
            tol,
            angle,
            vertices: HashMap::new(),
            edges: HashMap::new(),
            max_tris: budget,
        };
        let mut positions: Vec<Point3> = Vec::new();
        let mut triangles: Vec<[u32; 3]> = Vec::new();
        let mut face_ids: Vec<u32> = Vec::new();
        let mut faces: Vec<TopoId> = Vec::new();
        let mut failed = 0usize;
        for (shell, orient0) in shells {
            let mut shell_id = shell;
            let mut orient = orient0;
            let mut guard = 0;
            let face_list: Vec<u64> = loop {
                let s = match b.ctx.inst(shell_id) {
                    Ok(s) => s,
                    Err(e) => {
                        b.ctx.issue(e);
                        break Vec::new();
                    }
                };
                match s.simple_name() {
                    Some("ORIENTED_CLOSED_SHELL") => {
                        orient ^= !s.params().get(3).and_then(Param::as_bool).unwrap_or(true);
                        match s.params().get(2).and_then(Param::as_ref_id) {
                            Some(e) if guard < 8 => {
                                shell_id = e;
                                guard += 1;
                            }
                            _ => break Vec::new(),
                        }
                    }
                    Some("CLOSED_SHELL") | Some("OPEN_SHELL") => {
                        break s
                            .params()
                            .get(1)
                            .and_then(Param::as_list)
                            .unwrap_or(&[])
                            .iter()
                            .filter_map(Param::as_ref_id)
                            .collect();
                    }
                    _ => {
                        let l = s.type_label();
                        b.ctx.unsupported(&l);
                        b.ctx.issue(format!("solid #{sid}: unsupported shell {l}"));
                        break Vec::new();
                    }
                }
            };
            for fid in face_list {
                match b.face(fid, 0) {
                    Ok(m) => {
                        let base = positions.len() as u32;
                        let fi = faces.len() as u32;
                        faces.push(TopoId::new(
                            opts.feature.clone(),
                            FaceRole::Imported { index: fi },
                        ));
                        positions
                            .extend(m.points.iter().map(|p| Point3::from(p.to_vec() * len_mm)));
                        for t in m.tris {
                            let t = [t[0] + base, t[1] + base, t[2] + base];
                            triangles.push(if orient { t } else { [t[0], t[2], t[1]] });
                            face_ids.push(fi);
                        }
                        b.max_tris = budget.saturating_sub(triangles.len());
                        if triangles.len() > budget {
                            return Err(StepError::Limit(format!(
                                "more than {} triangles",
                                opts.max_triangles
                            )));
                        }
                    }
                    Err(e) => {
                        failed += 1;
                        b.ctx
                            .issue(format!("solid #{sid}, face #{fid} skipped: {e}"));
                    }
                }
            }
        }
        let face_count = faces.len() + failed;
        let mut mesh = match Mesh::new(positions, triangles, face_ids, faces) {
            Ok(m) => m,
            Err(e) => {
                ctx.issue(format!("solid #{sid}: {e}"));
                continue;
            }
        };
        mesh.merge_vertices(opts.weld_tolerance);
        orient_consistently(&mut mesh);
        let closed = mesh.is_closed() && mesh.volume() > 0.0;
        if !closed {
            let s = mesh.edge_stats();
            ctx.issue(format!(
                "solid #{sid} is not closed after tessellation ({} boundary, {} non-manifold \
                 edges, {failed} faces skipped)",
                s.boundary, s.non_manifold
            ));
        }
        total_tris += mesh.triangle_count();
        let mut product = None;
        let mut placements: World = Vec::new();
        if groups.is_empty() {
            placements.push((Transform3::IDENTITY, Vec::new()));
        }
        for g in &groups {
            if product.is_none() {
                product = group_name.get(g).cloned();
            }
            let mut stack = HashSet::new();
            placements.extend(worlds(
                *g,
                &edges,
                &mut memo,
                &mut stack,
                opts.max_instances,
            ));
        }
        if placements.is_empty() {
            ctx.issue(format!(
                "solid #{sid}: cyclic assembly structure, placed at origin"
            ));
            placements.push((Transform3::IDENTITY, Vec::new()));
        }
        let base_name = product
            .clone()
            .or_else(|| Some(solid_name.clone()).filter(|s| !s.is_empty()))
            .unwrap_or_else(|| format!("Solid{}", si + 1));
        for (pi, (t, path)) in placements.into_iter().enumerate() {
            if report_solids.len() >= opts.max_instances {
                return Err(StepError::Limit(format!(
                    "more than {} placed solids",
                    opts.max_instances
                )));
            }
            if pi > 0 {
                total_tris += mesh.triangle_count();
            }
            if total_tris > opts.max_triangles {
                return Err(StepError::Limit(format!(
                    "more than {} triangles",
                    opts.max_triangles
                )));
            }
            let placed = if t == Transform3::IDENTITY {
                mesh.clone()
            } else {
                mesh.transformed(&t)
            };
            report_solids.push(ImportedSolid {
                name: base_name.clone(),
                product: product.clone(),
                occurrence: path.join("/"),
                step_id: sid,
                mesh: placed,
                placement: t,
                closed,
                faces: face_count,
                failed_faces: failed,
                colour: colours.get(&sid).copied(),
            });
        }
    }
    if report_solids.is_empty() {
        let found: Vec<String> = ctx
            .unsupported
            .iter()
            .map(|(k, v)| format!("{k} ×{v}"))
            .collect();
        return Err(StepError::Empty(if found.is_empty() {
            "the file contains no B-rep solid".into()
        } else {
            format!(
                "the file contains no supported B-rep solid (unsupported: {})",
                found.join(", ")
            )
        }));
    }
    Ok(ImportReport {
        schemas: file.schemas(),
        solids: report_solids,
        length_unit_mm: default_units.0,
        assembly_occurrences: nauo,
        unsupported: ctx.unsupported,
        issues: ctx.issues,
    })
}
