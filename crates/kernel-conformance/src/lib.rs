//! Conformance suite for implementations of the Gustave [`Kernel`] trait.
//!
//! Every case is a function taking any `impl Kernel` and returning an [`Outcome`]:
//! behaviours are checked against analytic values, within the approximation bound the
//! backend declares ([`Kernel::approximation_tolerance`]: the volume of a solid may
//! differ from the exact one by at most `surface area × tolerance`). Operations a
//! backend reports as [`KernelError::Unsupported`] are skipped, never failed.
//!
//! The [`corpus`] module is the regression corpus of topological naming (which
//! references survive a dimension change, an added/removed sketch segment, reordered
//! booleans, a face split by a cut, a fillet), run as part of [`run_all`].
//!
//! ```no_run
//! # fn demo<K: kernel_api::Kernel>(kernel: &K) {
//! let report = kernel_conformance::run_all(kernel);
//! assert!(report.iter().all(|c| !c.outcome.is_failure()));
//! # }
//! ```

use kernel_api::gustave_geom::{Circle2, Curve2};
use kernel_api::gustave_math::{Point2, Point3, Tolerance, Transform3, Vec3};
use kernel_api::io::{
    GlbOptions, StlLimits, read_stl, write_3mf, write_glb, write_obj, write_stl_ascii,
    write_stl_binary,
};
use kernel_api::{
    Axis, BooleanKind, ExtrudeParams, FaceRef, FaceRole, KResult, Kernel, KernelError,
    MatchTolerance, Mesh, Profile, Resolution, RevolveParams, TessellationTolerance, TopoId,
    resolve,
};
use std::f64::consts::{PI, TAU};
use std::fmt;
use std::io::{Cursor, Read};

/// Outcome of one conformance case.
#[derive(Debug, Clone, PartialEq)]
pub enum Outcome {
    /// The behaviour is conformant.
    Pass,
    /// The backend does not support a required operation.
    Skip(String),
    /// The behaviour is not conformant.
    Fail(String),
}

impl Outcome {
    /// `true` for [`Outcome::Fail`].
    pub fn is_failure(&self) -> bool {
        matches!(self, Outcome::Fail(_))
    }
}

/// A named case result.
#[derive(Debug, Clone, PartialEq)]
pub struct CaseReport {
    /// Case name.
    pub name: &'static str,
    /// Outcome.
    pub outcome: Outcome,
}

impl fmt::Display for CaseReport {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match &self.outcome {
            Outcome::Pass => write!(f, "PASS {}", self.name),
            Outcome::Skip(why) => write!(f, "SKIP {} ({why})", self.name),
            Outcome::Fail(why) => write!(f, "FAIL {}: {why}", self.name),
        }
    }
}

/// Internal error type of a case: a kernel error or an assertion failure.
enum CaseError {
    Skip(String),
    Fail(String),
}

impl From<KernelError> for CaseError {
    fn from(e: KernelError) -> Self {
        if e.is_unsupported() {
            CaseError::Skip(e.to_string())
        } else {
            CaseError::Fail(format!("unexpected kernel error: {e}"))
        }
    }
}

type CaseResult = Result<(), CaseError>;

fn finish(r: CaseResult) -> Outcome {
    match r {
        Ok(()) => Outcome::Pass,
        Err(CaseError::Skip(s)) => Outcome::Skip(s),
        Err(CaseError::Fail(s)) => Outcome::Fail(s),
    }
}

macro_rules! ensure {
    ($cond:expr, $($fmt:tt)+) => {
        let ok: bool = $cond;
        if !ok {
            return Err(CaseError::Fail(format!($($fmt)+)));
        }
    };
}

pub mod corpus;
pub use corpus::Expect;

/// A case: name and function.
pub type Case<K> = (&'static str, fn(&K) -> Outcome);

/// All cases of the suite.
pub fn cases<K: Kernel>() -> Vec<Case<K>> {
    let mut all: Vec<Case<K>> = vec![
        ("plate_with_holes_volume", plate_with_holes_volume::<K>),
        ("revolved_cylinder_volume", revolved_cylinder_volume::<K>),
        (
            "union_of_overlapping_boxes",
            union_of_overlapping_boxes::<K>,
        ),
        (
            "difference_box_minus_cylinder",
            difference_box_minus_cylinder::<K>,
        ),
        ("intersection_of_boxes", intersection_of_boxes::<K>),
        ("box_mass_properties", box_mass_properties::<K>),
        ("transform_invariance", transform_invariance::<K>),
        (
            "naming_survives_distance_change",
            naming_survives_distance_change::<K>,
        ),
        ("naming_through_boolean", naming_through_boolean::<K>),
        ("invalid_inputs_are_errors", invalid_inputs_are_errors::<K>),
        ("optional_operations", optional_operations::<K>),
        ("export_stl_roundtrip", export_stl_roundtrip::<K>),
        ("export_glb_readable", export_glb_readable::<K>),
        ("export_3mf_readable", export_3mf_readable::<K>),
        ("export_obj_readable", export_obj_readable::<K>),
        ("chamfer_box_edges_exact", chamfer_box_edges_exact::<K>),
        (
            "fillet_box_edges_within_bound",
            fillet_box_edges_within_bound::<K>,
        ),
    ];
    all.extend(corpus::corpus::<K>());
    all
}

/// Runs every case and returns the reports.
pub fn run_all<K: Kernel>(kernel: &K) -> Vec<CaseReport> {
    cases::<K>()
        .into_iter()
        .map(|(name, f)| CaseReport {
            name,
            outcome: f(kernel),
        })
        .collect()
}

// ----------------------------------------------------------------------------- helpers

fn frame_at_z(z: f64) -> Transform3 {
    Transform3::translation(Vec3::new(0.0, 0.0, z))
}

/// Profile of a `w × h` rectangle with circular holes `(cx, cy, r)`.
fn plate_profile(w: f64, h: f64, holes: &[(f64, f64, f64)]) -> KResult<Profile> {
    let outer = kernel_api::polygon_curves(&[
        Point2::new(0.0, 0.0),
        Point2::new(w, 0.0),
        Point2::new(w, h),
        Point2::new(0.0, h),
    ]);
    let holes = holes
        .iter()
        .map(|&(x, y, r)| {
            vec![Curve2::Circle(Circle2 {
                center: Point2::new(x, y),
                radius: r,
            })]
        })
        .collect();
    Profile::from_chains(Transform3::IDENTITY, outer, holes, &Tolerance::default())
}

fn make_box<K: Kernel>(k: &K, min: Point3, size: Vec3, name: &str) -> Result<K::Shape, CaseError> {
    let p = Profile::rectangle(frame_at_z(min.z), min.x, min.y, size.x, size.y)?;
    Ok(k.extrude(&p, &ExtrudeParams::new(name, size.z))?.shape)
}

fn volume_of<K: Kernel>(k: &K, s: &K::Shape) -> Result<(f64, f64), CaseError> {
    let mp = k.mass_properties(s, 1.0)?;
    Ok((mp.volume, mp.area))
}

/// Checks `v ≈ exact` within the backend's declared approximation bound.
fn check_volume(what: &str, v: f64, area: f64, exact: f64, tol: f64) -> CaseResult {
    let bound = area * tol + 1e-9 * exact.abs().max(1.0);
    ensure!(
        (v - exact).abs() <= bound,
        "{what}: volume {v} differs from {exact} by more than {bound}"
    );
    Ok(())
}

fn check_valid<K: Kernel>(k: &K, s: &K::Shape, what: &str) -> CaseResult {
    let r = k.check(s);
    ensure!(r.is_valid(), "{what}: invalid shape: {:?}", r.issues);
    Ok(())
}

fn sample_mesh<K: Kernel>(k: &K) -> Result<Mesh, CaseError> {
    let p = plate_profile(40.0, 20.0, &[(10.0, 10.0, 4.0), (30.0, 10.0, 4.0)])?;
    let s = k.extrude(&p, &ExtrudeParams::new("Sample", 5.0))?.shape;
    let m = k.tessellate(&s, &TessellationTolerance::default())?;
    Ok(Mesh::clone(&m))
}

// ------------------------------------------------------------------------------- cases

/// A 100 × 50 × 10 plate with four Ø10 holes has the analytic volume.
pub fn plate_with_holes_volume<K: Kernel>(k: &K) -> Outcome {
    finish((|| {
        let holes = [
            (15.0, 15.0, 5.0),
            (85.0, 15.0, 5.0),
            (85.0, 35.0, 5.0),
            (15.0, 35.0, 5.0),
        ];
        let p = plate_profile(100.0, 50.0, &holes)?;
        let s = k.extrude(&p, &ExtrudeParams::new("Plate", 10.0))?.shape;
        check_valid(k, &s, "plate")?;
        let (v, a) = volume_of(k, &s)?;
        check_volume(
            "plate",
            v,
            a,
            100.0 * 50.0 * 10.0 - 4.0 * PI * 25.0 * 10.0,
            k.approximation_tolerance(),
        )
    })())
}

/// A rectangle revolved a full turn gives `π r² h`.
pub fn revolved_cylinder_volume<K: Kernel>(k: &K) -> Outcome {
    finish((|| {
        let (r, h) = (12.0, 30.0);
        let frame = Transform3::from_frame(Point3::ORIGIN, Vec3::X, Vec3::Z)
            .ok_or_else(|| CaseError::Fail("frame".into()))?;
        let p = Profile::rectangle(frame, 0.0, 0.0, r, h)?;
        let s = k
            .revolve(
                &p,
                &RevolveParams {
                    feature: "Rev".into(),
                    axis: Axis::new(Point3::ORIGIN, Vec3::Z),
                    angle: TAU,
                },
            )?
            .shape;
        check_valid(k, &s, "cylinder")?;
        let (v, a) = volume_of(k, &s)?;
        check_volume(
            "cylinder",
            v,
            a,
            PI * r * r * h,
            k.approximation_tolerance(),
        )
    })())
}

/// Two 10 mm cubes overlapping by half: union is 1500 mm³ (shared coplanar faces).
pub fn union_of_overlapping_boxes<K: Kernel>(k: &K) -> Outcome {
    finish((|| {
        let a = make_box(k, Point3::ORIGIN, Vec3::new(10.0, 10.0, 10.0), "A")?;
        let b = make_box(
            k,
            Point3::new(5.0, 0.0, 0.0),
            Vec3::new(10.0, 10.0, 10.0),
            "B",
        )?;
        let u = k.boolean(&a, &b, BooleanKind::Union, "U")?.shape;
        check_valid(k, &u, "union")?;
        let (v, a2) = volume_of(k, &u)?;
        check_volume("union", v, a2, 1500.0, 0.0)?;
        let c = make_box(
            k,
            Point3::new(2.0, 3.0, 4.0),
            Vec3::new(10.0, 10.0, 10.0),
            "C",
        )?;
        let u2 = k.boolean(&a, &c, BooleanKind::Union, "U2")?.shape;
        check_valid(k, &u2, "union (offset)")?;
        let (v2, a3) = volume_of(k, &u2)?;
        check_volume("union (offset)", v2, a3, 2000.0 - 8.0 * 7.0 * 6.0, 0.0)
    })())
}

/// A box minus a through cylinder and a box minus a box.
pub fn difference_box_minus_cylinder<K: Kernel>(k: &K) -> Outcome {
    finish((|| {
        let a = make_box(
            k,
            Point3::new(-15.0, -15.0, 0.0),
            Vec3::new(30.0, 30.0, 10.0),
            "A",
        )?;
        let cp = Profile::circle(frame_at_z(-5.0), 0.0, 0.0, 6.0)?;
        let c = k.extrude(&cp, &ExtrudeParams::new("Cyl", 20.0))?.shape;
        let d = k.boolean(&a, &c, BooleanKind::Difference, "D")?.shape;
        check_valid(k, &d, "box − cylinder")?;
        let (v, ar) = volume_of(k, &d)?;
        check_volume(
            "box − cylinder",
            v,
            ar,
            9000.0 - PI * 36.0 * 10.0,
            k.approximation_tolerance(),
        )?;
        let b = make_box(
            k,
            Point3::new(0.0, -15.0, 0.0),
            Vec3::new(30.0, 30.0, 10.0),
            "B",
        )?;
        let d2 = k.boolean(&a, &b, BooleanKind::Difference, "D2")?.shape;
        check_valid(k, &d2, "box − box")?;
        let (v2, a2) = volume_of(k, &d2)?;
        check_volume("box − box", v2, a2, 4500.0, 0.0)
    })())
}

/// Intersection of two overlapping cubes.
pub fn intersection_of_boxes<K: Kernel>(k: &K) -> Outcome {
    finish((|| {
        let a = make_box(k, Point3::ORIGIN, Vec3::new(10.0, 10.0, 10.0), "A")?;
        let b = make_box(
            k,
            Point3::new(4.0, 5.0, 6.0),
            Vec3::new(10.0, 10.0, 10.0),
            "B",
        )?;
        let i = k.boolean(&a, &b, BooleanKind::Intersection, "I")?.shape;
        check_valid(k, &i, "intersection")?;
        let (v, ar) = volume_of(k, &i)?;
        check_volume("intersection", v, ar, 6.0 * 5.0 * 4.0, 0.0)?;
        let far = make_box(
            k,
            Point3::new(50.0, 0.0, 0.0),
            Vec3::new(1.0, 1.0, 1.0),
            "F",
        )?;
        match k.boolean(&a, &far, BooleanKind::Intersection, "I2") {
            Err(KernelError::EmptyResult) => Ok(()),
            Err(e) if e.is_unsupported() => Err(CaseError::Skip(e.to_string())),
            other => Err(CaseError::Fail(format!(
                "disjoint intersection should be EmptyResult, got {:?}",
                other.map(|_| ())
            ))),
        }
    })())
}

/// Mass, centroid and inertia of a box against closed-form values.
pub fn box_mass_properties<K: Kernel>(k: &K) -> Outcome {
    finish((|| {
        let (a, b, c) = (10.0, 20.0, 30.0);
        let s = make_box(k, Point3::new(1.0, 2.0, 3.0), Vec3::new(a, b, c), "Box")?;
        let rho = 7.85e-6; // kg/mm³ (steel)
        let mp = k.mass_properties(&s, rho)?;
        let m = rho * a * b * c;
        let rel = |x: f64, y: f64| (x - y).abs() <= 1e-9 * y.abs().max(1e-12);
        ensure!(rel(mp.mass, m), "mass {} vs {m}", mp.mass);
        ensure!(
            rel(mp.area, 2.0 * (a * b + b * c + a * c)),
            "area {}",
            mp.area
        );
        let cen = Point3::new(1.0 + a / 2.0, 2.0 + b / 2.0, 3.0 + c / 2.0);
        ensure!(
            mp.centroid.distance(cen) < 1e-9,
            "centroid {:?}",
            mp.centroid
        );
        let expect = [
            m * (b * b + c * c) / 12.0,
            m * (a * a + c * c) / 12.0,
            m * (a * a + b * b) / 12.0,
        ];
        for (i, e) in expect.iter().enumerate() {
            ensure!(
                rel(mp.inertia[i][i], *e),
                "I[{i}][{i}] {} vs {e}",
                mp.inertia[i][i]
            );
            for j in 0..3 {
                if i != j {
                    ensure!(
                        mp.inertia[i][j].abs() <= 1e-9 * e,
                        "I[{i}][{j}] = {}",
                        mp.inertia[i][j]
                    );
                }
            }
        }
        Ok(())
    })())
}

/// Volume and validity are invariant under translations and rotations.
pub fn transform_invariance<K: Kernel>(k: &K) -> Outcome {
    finish((|| {
        let p = plate_profile(30.0, 20.0, &[(15.0, 10.0, 5.0)])?;
        let s = k.extrude(&p, &ExtrudeParams::new("P", 7.0))?.shape;
        let (v0, _) = volume_of(k, &s)?;
        let t = k.translate(&s, Vec3::new(100.0, -50.0, 3.0))?.shape;
        let r = k
            .rotate(
                &t,
                &Axis::new(Point3::new(1.0, 2.0, 3.0), Vec3::new(0.3, -1.0, 0.7)),
                1.1,
            )?
            .shape;
        check_valid(k, &r, "rotated")?;
        let (v1, _) = volume_of(k, &r)?;
        ensure!((v1 - v0).abs() <= 1e-9 * v0, "volume changed: {v0} → {v1}");
        ensure!(
            k.faces(&r)?.len() == k.faces(&s)?.len(),
            "transform changed the number of faces"
        );
        Ok(())
    })())
}

fn side(feature: &str, seg: u32) -> TopoId {
    TopoId::new(
        feature,
        FaceRole::Side {
            loop_index: 0,
            segment_index: seg,
        },
    )
}

/// The side face created by segment 2 keeps its name when the distance changes, and
/// its reference (with geometric signature) still resolves.
pub fn naming_survives_distance_change<K: Kernel>(k: &K) -> Outcome {
    finish((|| {
        let p = Profile::rectangle(Transform3::IDENTITY, 0.0, 0.0, 40.0, 20.0)?;
        let s1 = k.extrude(&p, &ExtrudeParams::new("Ext", 10.0))?;
        let faces1 = k.faces(&s1.shape)?;
        let target = side("Ext", 2);
        ensure!(
            s1.history.generated.contains(&target),
            "history does not list {target} as generated"
        );
        let d = faces1
            .iter()
            .find(|f| f.id == target)
            .ok_or_else(|| CaseError::Fail(format!("{target} missing")))?;
        let reference = FaceRef::from_descriptor(d);
        // Re-evaluate with another distance: the reference resolves by origin.
        let s2 = k.extrude(&p, &ExtrudeParams::new("Ext", 25.0))?;
        let faces2 = k.faces(&s2.shape)?;
        let r = resolve(
            &reference,
            &faces2,
            &[&s2.history],
            &MatchTolerance::default(),
        );
        ensure!(r == Resolution::Exact(target.clone()), "resolution {r:?}");
        // The face really is the one swept by segment 2 (top edge, normal +Y).
        let f2 = faces2
            .iter()
            .find(|f| f.id == target)
            .ok_or_else(|| CaseError::Fail("face lost".into()))?;
        ensure!(f2.normal.y > 0.999, "segment 2 face normal {:?}", f2.normal);
        ensure!(
            (f2.centroid.z - 12.5).abs() < 1e-6,
            "centroid {:?}",
            f2.centroid
        );
        // A reference to a face that no longer exists fails explicitly.
        let gone = FaceRef::by_id(side("Other", 0));
        ensure!(
            !resolve(&gone, &faces2, &[], &MatchTolerance::default()).is_resolved(),
            "unknown face resolved"
        );
        Ok(())
    })())
}

/// After a boolean, the original side face resolves to its descendant(s).
pub fn naming_through_boolean<K: Kernel>(k: &K) -> Outcome {
    finish((|| {
        let p = Profile::rectangle(Transform3::IDENTITY, 0.0, 0.0, 40.0, 20.0)?;
        let base = k.extrude(&p, &ExtrudeParams::new("Base", 10.0))?.shape;
        // A pocket notching the top (y = 20) side face.
        let tool = make_box(
            k,
            Point3::new(15.0, 15.0, 5.0),
            Vec3::new(10.0, 10.0, 10.0),
            "Pocket",
        )?;
        let cut = k.boolean(&base, &tool, BooleanKind::Difference, "Cut")?;
        let faces = k.faces(&cut.shape)?;
        let r = resolve(
            &FaceRef::by_id(side("Base", 2)),
            &faces,
            &[&cut.history],
            &MatchTolerance::default(),
        );
        ensure!(
            matches!(r, Resolution::Descendants(_)),
            "expected a descendant resolution, got {r:?}"
        );
        let ids = r.faces();
        ensure!(
            !ids.is_empty(),
            "side 2 did not resolve after the boolean: {r:?}"
        );
        for id in &ids {
            ensure!(
                id.root() == &side("Base", 2),
                "resolved to unrelated face {id}"
            );
            let d = faces
                .iter()
                .find(|f| &f.id == id)
                .ok_or_else(|| CaseError::Fail("face".into()))?;
            ensure!(d.normal.y > 0.999, "descendant normal {:?}", d.normal);
        }
        Ok(())
    })())
}

/// Invalid inputs yield typed errors, never panics or garbage.
pub fn invalid_inputs_are_errors<K: Kernel>(k: &K) -> Outcome {
    finish((|| {
        let p = Profile::rectangle(Transform3::IDENTITY, 0.0, 0.0, 10.0, 10.0)?;
        for d in [0.0, f64::NAN, f64::INFINITY] {
            let r = k.extrude(&p, &ExtrudeParams::new("E", d));
            ensure!(
                matches!(
                    r,
                    Err(KernelError::Degenerate(_) | KernelError::InvalidParameter(_))
                ),
                "extrude distance {d} accepted"
            );
        }
        let par = ExtrudeParams {
            direction: Some(Vec3::X),
            ..ExtrudeParams::new("E", 5.0)
        };
        ensure!(
            k.extrude(&p, &par).is_err(),
            "direction in the sketch plane accepted"
        );
        let frame = Transform3::from_frame(Point3::ORIGIN, Vec3::X, Vec3::Z)
            .ok_or_else(|| CaseError::Fail("frame".into()))?;
        let crossing = Profile::rectangle(frame, -5.0, 0.0, 10.0, 10.0)?;
        let r = k.revolve(
            &crossing,
            &RevolveParams {
                feature: "R".into(),
                axis: Axis::new(Point3::ORIGIN, Vec3::Z),
                angle: TAU,
            },
        );
        ensure!(r.is_err(), "profile crossing the axis accepted");
        let off_plane = k.revolve(
            &p,
            &RevolveParams {
                feature: "R".into(),
                axis: Axis::new(Point3::ORIGIN, Vec3::Z),
                angle: PI,
            },
        );
        ensure!(
            off_plane.is_err(),
            "axis normal to the sketch plane accepted"
        );
        Ok(())
    })())
}

/// Fillet / chamfer / shell / draft either work (valid solid) or are `Unsupported`.
pub fn optional_operations<K: Kernel>(k: &K) -> Outcome {
    finish((|| {
        let s = make_box(k, Point3::ORIGIN, Vec3::new(10.0, 10.0, 10.0), "B")?;
        let edge = kernel_api::EdgeRef {
            a: TopoId::new("B", FaceRole::EndCap),
            b: side("B", 0),
        };
        let results = [
            (
                "fillet",
                k.fillet(&s, std::slice::from_ref(&edge), 1.0, "F")
                    .map(|o| o.shape),
            ),
            (
                "chamfer",
                k.chamfer(&s, std::slice::from_ref(&edge), 1.0, "C")
                    .map(|o| o.shape),
            ),
            (
                "shell",
                k.shell(&s, &[TopoId::new("B", FaceRole::EndCap)], 1.0, "S")
                    .map(|o| o.shape),
            ),
        ];
        for (what, r) in results {
            match r {
                Ok(shape) => check_valid(k, &shape, what)?,
                Err(e) if e.is_unsupported() => {}
                Err(e) => return Err(CaseError::Fail(format!("{what}: {e}"))),
            }
        }
        let p = Profile::rectangle(Transform3::IDENTITY, 0.0, 0.0, 10.0, 10.0)?;
        let drafted = ExtrudeParams {
            draft_angle: Some(0.05),
            ..ExtrudeParams::new("D", 5.0)
        };
        match k.extrude(&p, &drafted) {
            Ok(o) => check_valid(k, &o.shape, "draft")?,
            Err(e) if e.is_unsupported() => {}
            Err(e) => return Err(CaseError::Fail(format!("draft: {e}"))),
        }
        Ok(())
    })())
}

/// Binary and ASCII STL exports read back to the same closed mesh.
pub fn export_stl_roundtrip<K: Kernel>(k: &K) -> Outcome {
    finish((|| {
        let m = sample_mesh(k)?;
        let mut bin = Vec::new();
        write_stl_binary(&m, &mut bin)?;
        ensure!(bin.len() == 84 + 50 * m.triangle_count(), "binary STL size");
        let mut asc = Vec::new();
        write_stl_ascii(&m, "sample", &mut asc)?;
        for (what, data) in [("binary", bin), ("ascii", asc)] {
            let r = read_stl(&data, "imp", &StlLimits::default())?;
            ensure!(
                r.triangle_count() == m.triangle_count(),
                "{what}: triangle count"
            );
            ensure!(
                r.vertex_count() == m.vertex_count(),
                "{what}: vertex count {} vs {}",
                r.vertex_count(),
                m.vertex_count()
            );
            ensure!(r.is_closed(), "{what}: re-read mesh is not closed");
            let (v0, v1) = (m.volume(), r.volume());
            ensure!((v0 - v1).abs() <= 1e-5 * v0, "{what}: volume {v0} → {v1}");
        }
        Ok(())
    })())
}

/// The `.glb` has a valid header, chunk layout and accessor counts.
pub fn export_glb_readable<K: Kernel>(k: &K) -> Outcome {
    finish((|| {
        let m = sample_mesh(k)?;
        let mut buf = Vec::new();
        write_glb(&m, "sample", &GlbOptions::default(), &mut buf)?;
        ensure!(buf.len() >= 28 && &buf[0..4] == b"glTF", "magic");
        let u32_at =
            |o: usize| u32::from_le_bytes([buf[o], buf[o + 1], buf[o + 2], buf[o + 3]]) as usize;
        ensure!(u32_at(4) == 2, "version");
        ensure!(u32_at(8) == buf.len() && buf.len() % 4 == 0, "total length");
        let jl = u32_at(12);
        ensure!(&buf[16..20] == b"JSON" && jl % 4 == 0, "JSON chunk");
        let json: serde_json::Value = serde_json::from_slice(&buf[20..20 + jl])
            .map_err(|e| CaseError::Fail(format!("JSON: {e}")))?;
        let bo = 20 + jl;
        let bl = u32_at(bo);
        ensure!(&buf[bo + 4..bo + 8] == b"BIN\0" && bl % 4 == 0, "BIN chunk");
        ensure!(bo + 8 + bl == buf.len(), "chunk sizes");
        let acc = &json["accessors"];
        let idx_count = acc[2]["count"].as_u64().unwrap_or(0) as usize;
        ensure!(
            idx_count == 3 * m.triangle_count(),
            "index count {idx_count}"
        );
        let vcount = acc[0]["count"].as_u64().unwrap_or(0) as usize;
        ensure!(
            vcount >= m.vertex_count() && acc[1]["count"].as_u64() == Some(vcount as u64),
            "vertex count {vcount}"
        );
        ensure!(
            json["buffers"][0]["byteLength"].as_u64().unwrap_or(0) as usize <= bl,
            "buffer length"
        );
        ensure!(json["asset"]["version"] == "2.0", "asset version");
        // Indices in range.
        let views = &json["bufferViews"];
        let off = views[2]["byteOffset"].as_u64().unwrap_or(0) as usize;
        for i in 0..idx_count {
            let o = bo + 8 + off + 4 * i;
            ensure!(u32_at(o) < vcount, "index out of range");
        }
        Ok(())
    })())
}

/// The 3MF package unzips and its model lists every vertex and triangle.
pub fn export_3mf_readable<K: Kernel>(k: &K) -> Outcome {
    finish((|| {
        let m = sample_mesh(k)?;
        let mut cur = Cursor::new(Vec::new());
        write_3mf(&m, "sample", &mut cur)?;
        let mut zip = zip::ZipArchive::new(Cursor::new(cur.into_inner()))
            .map_err(|e| CaseError::Fail(format!("zip: {e}")))?;
        for part in ["[Content_Types].xml", "_rels/.rels"] {
            ensure!(zip.by_name(part).is_ok(), "missing {part}");
        }
        let mut xml = String::new();
        zip.by_name("3D/3dmodel.model")
            .map_err(|e| CaseError::Fail(format!("model part: {e}")))?
            .read_to_string(&mut xml)
            .map_err(|e| CaseError::Fail(format!("read: {e}")))?;
        ensure!(
            xml.matches("<vertex ").count() == m.vertex_count(),
            "vertex count"
        );
        ensure!(
            xml.matches("<triangle ").count() == m.triangle_count(),
            "triangle count"
        );
        ensure!(xml.contains("unit=\"millimeter\""), "unit");
        Ok(())
    })())
}

/// The OBJ export lists every vertex and triangle with valid 1-based indices.
pub fn export_obj_readable<K: Kernel>(k: &K) -> Outcome {
    finish((|| {
        let m = sample_mesh(k)?;
        let mut buf = Vec::new();
        write_obj(&m, "sample", &mut buf)?;
        let text = String::from_utf8(buf).map_err(|_| CaseError::Fail("utf8".into()))?;
        let nv = text.lines().filter(|l| l.starts_with("v ")).count();
        let nf = text.lines().filter(|l| l.starts_with("f ")).count();
        ensure!(
            nv == m.vertex_count() && nf == m.triangle_count(),
            "counts {nv} {nf}"
        );
        for l in text.lines().filter(|l| l.starts_with("f ")) {
            for tok in l.split_whitespace().skip(1) {
                let v: usize = tok
                    .split('/')
                    .next()
                    .and_then(|s| s.parse().ok())
                    .ok_or_else(|| CaseError::Fail(format!("bad face token {tok}")))?;
                ensure!(v >= 1 && v <= nv, "index {v} out of range");
            }
        }
        Ok(())
    })())
}

/// Equal-distance chamfers of a box edge and of all its edges have the exact volumes
/// (`abc − d²L/2`, and `abc − 2d²(a + b + c) + 6d³` with notched corners).
pub fn chamfer_box_edges_exact<K: Kernel>(k: &K) -> Outcome {
    finish((|| {
        let (a, b, c, d) = (20.0, 30.0, 40.0, 2.0);
        let s = make_box(k, Point3::ORIGIN, Vec3::new(a, b, c), "B")?;
        let e = kernel_api::EdgeId::new(TopoId::new("B", FaceRole::EndCap), side("B", 0));
        let one = k.chamfer_edges(&s, &kernel_api::ChamferParams::equal("C", vec![e], d))?;
        check_valid(k, &one.shape, "chamfer")?;
        let (v, _) = volume_of(k, &one.shape)?;
        let exact = a * b * c - 0.5 * d * d * a;
        ensure!((v - exact).abs() < 1e-6 * exact, "one edge: {v} vs {exact}");
        let all: Vec<kernel_api::EdgeId> = k.edges(&s)?.into_iter().map(|e| e.id).collect();
        ensure!(all.len() == 12, "a box has 12 edges, got {}", all.len());
        let op = k.chamfer_edges(&s, &kernel_api::ChamferParams::equal("C", all, d))?;
        check_valid(k, &op.shape, "chamfer all")?;
        let (v, _) = volume_of(k, &op.shape)?;
        let exact = a * b * c - 2.0 * d * d * (a + b + c) + 6.0 * d * d * d;
        ensure!(
            (v - exact).abs() < 1e-6 * exact,
            "all edges: {v} vs {exact}"
        );
        Ok(())
    })())
}

/// Rounding every edge of a box gives the rounded box `(a', b', c') ⊕ ball(r)` within
/// the approximation bound of the backend.
pub fn fillet_box_edges_within_bound<K: Kernel>(k: &K) -> Outcome {
    finish((|| {
        let (a, b, c, r) = (20.0, 30.0, 40.0, 4.0);
        let s = make_box(k, Point3::ORIGIN, Vec3::new(a, b, c), "B")?;
        let all: Vec<kernel_api::EdgeId> = k.edges(&s)?.into_iter().map(|e| e.id).collect();
        let op = k.fillet_edges(&s, &kernel_api::FilletParams::new("F", all, r))?;
        check_valid(k, &op.shape, "fillet")?;
        let (v, area) = volume_of(k, &op.shape)?;
        let (x, y, z) = (a - 2.0 * r, b - 2.0 * r, c - 2.0 * r);
        let exact = x * y * z
            + 2.0 * r * (x * y + y * z + z * x)
            + PI * r * r * (x + y + z)
            + 4.0 / 3.0 * PI * r * r * r;
        check_volume("rounded box", v, area, exact, k.approximation_tolerance())
    })())
}
