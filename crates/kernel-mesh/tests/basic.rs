//! Unit-level behaviour of the polyhedral backend.

use kernel_api::gustave_geom::{Arc2, Circle2, Curve2, Line2};
use kernel_api::gustave_math::{Point2, Point3, Tolerance, Transform3, Vec3};
use kernel_api::{
    Axis, BooleanKind, ExtrudeParams, FaceRole, Kernel, KernelError, Profile, RevolveParams, TopoId,
};
use kernel_mesh::{MeshKernel, MeshSolid};
use std::f64::consts::{PI, TAU};

fn kernel() -> MeshKernel {
    MeshKernel::new()
}

fn boxed(k: &MeshKernel, min: [f64; 3], size: [f64; 3], name: &str) -> MeshSolid {
    let frame = Transform3::translation(Vec3::new(0.0, 0.0, min[2]));
    let p = Profile::rectangle(frame, min[0], min[1], size[0], size[1]).expect("profile");
    k.extrude(&p, &ExtrudeParams::new(name, size[2]))
        .expect("extrude")
        .shape
}

fn cylinder(k: &MeshKernel, cx: f64, cy: f64, z: f64, r: f64, h: f64, name: &str) -> MeshSolid {
    let frame = Transform3::translation(Vec3::new(0.0, 0.0, z));
    let p = Profile::circle(frame, cx, cy, r).expect("profile");
    k.extrude(&p, &ExtrudeParams::new(name, h))
        .expect("extrude")
        .shape
}

#[test]
fn extruded_box_is_closed_with_named_faces() {
    let k = kernel();
    let s = boxed(&k, [0.0, 0.0, 0.0], [10.0, 20.0, 30.0], "E1");
    assert!(k.check(&s).is_valid(), "{:?}", k.check(&s));
    let mp = k.mass_properties(&s, 1.0).expect("mp");
    assert!((mp.volume - 6000.0).abs() < 1e-9);
    assert!((mp.centroid.z - 15.0).abs() < 1e-9);
    // Box inertia about centroid: m (b² + c²) / 12.
    let m = mp.mass;
    assert!((mp.inertia[0][0] - m * (400.0 + 900.0) / 12.0).abs() < 1e-6 * m);
    assert!((mp.inertia[1][1] - m * (100.0 + 900.0) / 12.0).abs() < 1e-6 * m);
    assert!(mp.inertia[0][1].abs() < 1e-6 * m);
    let faces = k.faces(&s).expect("faces");
    assert_eq!(faces.len(), 6);
    let side2 = faces
        .iter()
        .find(|f| {
            f.id == TopoId::new(
                "E1",
                FaceRole::Side {
                    loop_index: 0,
                    segment_index: 2,
                },
            )
        })
        .expect("side 2");
    // Segment 2 of the rectangle is the top edge (y = 20): normal +Y.
    assert!((side2.normal.y - 1.0).abs() < 1e-12);
}

#[test]
fn negative_symmetric_and_oblique_extrusions() {
    let k = kernel();
    let p = Profile::rectangle(Transform3::IDENTITY, 0.0, 0.0, 2.0, 3.0).expect("p");
    for params in [
        ExtrudeParams::new("A", -4.0),
        ExtrudeParams::new("B", 4.0).symmetric(),
        ExtrudeParams {
            direction: Some(Vec3::new(1.0, 1.0, 1.0)),
            ..ExtrudeParams::new("C", 4.0 * 3f64.sqrt())
        },
    ] {
        let s = k.extrude(&p, &params).expect("extrude").shape;
        assert!(k.check(&s).is_valid());
        let v = s.mesh().volume();
        assert!((v - 24.0).abs() < 1e-9, "{}: {v}", params.feature);
    }
    let bad = ExtrudeParams {
        direction: Some(Vec3::X),
        ..ExtrudeParams::new("D", 1.0)
    };
    assert!(matches!(
        k.extrude(&p, &bad),
        Err(KernelError::Degenerate(_))
    ));
    let draft = ExtrudeParams {
        draft_angle: Some(0.1),
        ..ExtrudeParams::new("E", 1.0)
    };
    assert!(k.extrude(&p, &draft).expect_err("draft").is_unsupported());
}

#[test]
fn revolve_cylinder_sphere_and_partial() {
    let k = kernel();
    // Rectangle [0, 5] × [0, 10] in the XZ plane revolved about Z: cylinder r=5, h=10.
    let frame = Transform3::from_frame(Point3::ORIGIN, Vec3::X, Vec3::Z).expect("frame");
    let p = Profile::rectangle(frame, 0.0, 0.0, 5.0, 10.0).expect("p");
    let axis = Axis::new(Point3::ORIGIN, Vec3::Z);
    let full = k
        .revolve(
            &p,
            &RevolveParams {
                feature: "R".into(),
                axis,
                angle: TAU,
            },
        )
        .expect("revolve")
        .shape;
    assert!(k.check(&full).is_valid(), "{:?}", k.check(&full));
    let v = full.mesh().volume();
    let exact = PI * 25.0 * 10.0;
    let bound = full.mesh().area() * 0.01;
    assert!(v <= exact && exact - v <= bound, "{v} vs {exact}");
    let half = k
        .revolve(
            &p,
            &RevolveParams {
                feature: "R".into(),
                axis,
                angle: PI,
            },
        )
        .expect("revolve")
        .shape;
    assert!(k.check(&half).is_valid());
    assert!((half.mesh().volume() - v / 2.0).abs() < bound);
    // Sphere: half disc (arc + diameter on the axis).
    let arc = Curve2::Arc(Arc2 {
        center: Point2::ORIGIN,
        radius: 10.0,
        start_angle: -PI / 2.0,
        end_angle: PI / 2.0,
    });
    let dia = Curve2::Line(Line2 {
        start: Point2::new(0.0, 10.0),
        end: Point2::new(0.0, -10.0),
    });
    let sp = Profile::from_chains(frame, vec![arc, dia], vec![], &Tolerance::default()).expect("p");
    let sphere = k
        .revolve(
            &sp,
            &RevolveParams {
                feature: "S".into(),
                axis,
                angle: TAU,
            },
        )
        .expect("sphere")
        .shape;
    assert!(k.check(&sphere).is_valid(), "{:?}", k.check(&sphere));
    let exact = 4.0 / 3.0 * PI * 1000.0;
    let v = sphere.mesh().volume();
    assert!(
        exact - v >= 0.0 && exact - v <= sphere.mesh().area() * 0.01,
        "{v}"
    );
    // Crossing the axis is rejected.
    let crossing = Profile::rectangle(frame, -1.0, 0.0, 2.0, 1.0).expect("p");
    assert!(matches!(
        k.revolve(
            &crossing,
            &RevolveParams {
                feature: "X".into(),
                axis,
                angle: TAU
            }
        ),
        Err(KernelError::InvalidProfile(_))
    ));
}

#[test]
fn booleans_of_boxes() {
    let k = kernel();
    let a = boxed(&k, [0.0, 0.0, 0.0], [10.0, 10.0, 10.0], "A");
    let b = boxed(&k, [5.0, 0.0, 0.0], [10.0, 10.0, 10.0], "B");
    for (kind, vol) in [
        (BooleanKind::Union, 1500.0),
        (BooleanKind::Difference, 500.0),
        (BooleanKind::Intersection, 500.0),
    ] {
        let r = k.boolean(&a, &b, kind, "BOOL").expect("boolean");
        assert!(
            k.check(&r.shape).is_valid(),
            "{kind:?}: {:?}",
            k.check(&r.shape)
        );
        let v = r.shape.mesh().volume();
        assert!((v - vol).abs() < 1e-6, "{kind:?}: {v}");
    }
    // Shifted in every direction (no coplanar faces).
    let c = boxed(&k, [3.0, 4.0, 5.0], [10.0, 10.0, 10.0], "C");
    let u = k.boolean(&a, &c, BooleanKind::Union, "U").expect("u").shape;
    let inter = 7.0 * 6.0 * 5.0;
    assert!((u.mesh().volume() - (2000.0 - inter)).abs() < 1e-6);
    assert!(k.check(&u).is_valid());
    // Disjoint.
    let far = boxed(&k, [100.0, 0.0, 0.0], [1.0, 1.0, 1.0], "F");
    assert!(matches!(
        k.boolean(&a, &far, BooleanKind::Intersection, "I"),
        Err(KernelError::EmptyResult)
    ));
    let du = k
        .boolean(&a, &far, BooleanKind::Union, "U")
        .expect("u")
        .shape;
    assert!((du.mesh().volume() - 1001.0).abs() < 1e-9);
}

#[test]
fn box_minus_cylinder() {
    let k = kernel();
    let a = boxed(&k, [-10.0, -10.0, 0.0], [20.0, 20.0, 10.0], "A");
    let c = cylinder(&k, 0.0, 0.0, -1.0, 4.0, 12.0, "C");
    let r = k
        .boolean(&a, &c, BooleanKind::Difference, "D")
        .expect("diff");
    assert!(k.check(&r.shape).is_valid(), "{:?}", k.check(&r.shape));
    let v = r.shape.mesh().volume();
    let exact = 4000.0 - PI * 16.0 * 10.0;
    let bound = r.shape.mesh().area() * 0.01;
    assert!(v >= exact && v - exact <= bound, "{v} vs {exact}");
    // Face names: the cylinder wall comes from input 1.
    let faces = k.faces(&r.shape).expect("faces");
    let circle_side = TopoId::new(
        "C",
        FaceRole::Side {
            loop_index: 0,
            segment_index: 0,
        },
    );
    assert!(
        faces
            .iter()
            .any(|f| f.id == TopoId::from_input("D", 1, circle_side.clone()))
    );
    // Blind hole (cylinder ends inside the box).
    let blind = cylinder(&k, 0.0, 0.0, 5.0, 4.0, 10.0, "C2");
    let r2 = k
        .boolean(&a, &blind, BooleanKind::Difference, "D2")
        .expect("diff");
    assert!(k.check(&r2.shape).is_valid());
    let exact2 = 4000.0 - PI * 16.0 * 5.0;
    assert!((r2.shape.mesh().volume() - exact2).abs() <= r2.shape.mesh().area() * 0.01);
}

#[test]
fn plate_with_holes_from_curves() {
    let k = kernel();
    let mut curves = kernel_api::polygon_curves(&[
        Point2::new(0.0, 0.0),
        Point2::new(100.0, 0.0),
        Point2::new(100.0, 50.0),
        Point2::new(0.0, 50.0),
    ]);
    for (x, y) in [(10.0, 10.0), (90.0, 10.0), (90.0, 40.0), (10.0, 40.0)] {
        curves.push(Curve2::Circle(Circle2 {
            center: Point2::new(x, y),
            radius: 3.0,
        }));
    }
    let profiles =
        Profile::from_curves(Transform3::IDENTITY, &curves, &Tolerance::default()).expect("p");
    assert_eq!(profiles.len(), 1);
    let s = k
        .extrude(&profiles[0], &ExtrudeParams::new("Plate", 5.0))
        .expect("e")
        .shape;
    assert!(k.check(&s).is_valid());
    let exact = 5000.0 * 5.0 - 4.0 * PI * 9.0 * 5.0;
    let v = s.mesh().volume();
    assert!(
        v >= exact && v - exact <= s.mesh().area() * 0.01,
        "{v} {exact}"
    );
}

#[test]
fn transforms_preserve_volume_and_names() {
    let k = kernel();
    let a = boxed(&k, [0.0, 0.0, 0.0], [1.0, 2.0, 3.0], "A");
    let r = k
        .rotate(
            &a,
            &Axis::new(Point3::new(1.0, 1.0, 1.0), Vec3::new(1.0, 2.0, 3.0)),
            0.7,
        )
        .expect("rot");
    assert!((r.shape.mesh().volume() - 6.0).abs() < 1e-9);
    assert_eq!(r.shape.mesh().faces, a.mesh().faces);
    let mut mirror = Transform3::IDENTITY;
    mirror.m[1][1] = -1.0;
    let m = k.transform(&a, &mirror).expect("mirror").shape;
    assert!(k.check(&m).is_valid());
    let mut singular = Transform3::IDENTITY;
    singular.m[2][2] = 0.0;
    assert!(k.transform(&a, &singular).is_err());
}

#[test]
fn touching_configurations() {
    let k = kernel();
    let a = boxed(&k, [0.0, 0.0, 0.0], [10.0, 10.0, 10.0], "A");
    // Sharing a full face: the union is a single 20 × 10 × 10 box.
    let b = boxed(&k, [10.0, 0.0, 0.0], [10.0, 10.0, 10.0], "B");
    let u = k
        .boolean(&a, &b, BooleanKind::Union, "U")
        .expect("union")
        .shape;
    assert!(k.check(&u).is_valid());
    assert!((u.mesh().volume() - 2000.0).abs() < 1e-9);
    // Same solid twice.
    let same = k
        .boolean(&a, &a, BooleanKind::Union, "U")
        .expect("union")
        .shape;
    assert!((same.mesh().volume() - 1000.0).abs() < 1e-9);
    let none = k.boolean(&a, &a, BooleanKind::Difference, "D");
    assert!(matches!(none, Err(KernelError::EmptyResult)), "{none:?}");
    // Touching along an edge only: non-manifold, reported instead of returned.
    let c = boxed(&k, [10.0, 10.0, 0.0], [10.0, 10.0, 10.0], "C");
    let r = k.boolean(&a, &c, BooleanKind::Union, "U");
    match r {
        Ok(op) => assert!(k.check(&op.shape).is_valid()),
        Err(e) => assert!(matches!(e, KernelError::BooleanFailed(_)), "{e:?}"),
    }
}
