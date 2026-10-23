//! Drafted extrusions and shells of the polyhedral backend.

use kernel_api::gustave_math::{Point3, Transform3, Vec3};
use kernel_api::{Axis, ExtrudeParams, FaceRole, Kernel, Profile, RevolveParams, TopoId};
use kernel_mesh::{MeshKernel, MeshSolid};
use std::f64::consts::TAU;

fn boxed(k: &MeshKernel, size: [f64; 3], name: &str) -> MeshSolid {
    let p = Profile::rectangle(Transform3::IDENTITY, 0.0, 0.0, size[0], size[1]).expect("p");
    k.extrude(&p, &ExtrudeParams::new(name, size[2]))
        .expect("extrude")
        .shape
}

/// Prismatoid volume of a rectangle `w × l` tapered by `e` on each side over `h`.
fn frustum(w: f64, l: f64, e: f64, h: f64) -> f64 {
    let a = |k: f64| (w - 2.0 * k * e) * (l - 2.0 * k * e);
    h / 6.0 * (a(0.0) + 4.0 * a(0.5) + a(1.0))
}

#[test]
fn drafted_extrusion_is_a_frustum() {
    let k = MeshKernel::new();
    let p = Profile::rectangle(Transform3::IDENTITY, 0.0, 0.0, 20.0, 10.0).expect("p");
    let a = 5f64.to_radians();
    let h = 8.0;
    let s = k
        .extrude(
            &p,
            &ExtrudeParams {
                draft_angle: Some(a),
                ..ExtrudeParams::new("D", h)
            },
        )
        .expect("draft")
        .shape;
    assert!(k.check(&s).is_valid());
    let e = h * a.tan();
    let exact = frustum(20.0, 10.0, e, h);
    assert!(
        (s.mesh().volume() - exact).abs() < 1e-9,
        "{}",
        s.mesh().volume()
    );
    // Same names as a plain extrusion; the top face is smaller.
    let faces = k.faces(&s).expect("faces");
    assert_eq!(faces.len(), 6);
    let top = faces
        .iter()
        .find(|f| f.id == TopoId::new("D", FaceRole::EndCap))
        .expect("end");
    assert!((top.area - (20.0 - 2.0 * e) * (10.0 - 2.0 * e)).abs() < 1e-9);
    // Negative angle widens, reverse direction and symmetric work too.
    let wide = k
        .extrude(
            &p,
            &ExtrudeParams {
                draft_angle: Some(-a),
                ..ExtrudeParams::new("W", -h)
            },
        )
        .expect("wide")
        .shape;
    let exact = frustum(20.0, 10.0, -e, h);
    assert!((wide.mesh().volume() - exact).abs() < 1e-9);
    assert!(wide.mesh().bbox().min.z < -h + 1e-9);
    let sym = k
        .extrude(
            &p,
            &ExtrudeParams {
                draft_angle: Some(a),
                symmetric: true,
                ..ExtrudeParams::new("S", h)
            },
        )
        .expect("sym")
        .shape;
    assert!(k.check(&sym).is_valid());
    let e2 = 0.5 * h * a.tan();
    let half = frustum(20.0, 10.0, e2, 0.5 * h);
    assert!((sym.mesh().volume() - 2.0 * half).abs() < 1e-9);
}

#[test]
fn drafted_cone_and_too_large_angle() {
    let k = MeshKernel::new();
    let disc = Profile::circle(Transform3::IDENTITY, 0.0, 0.0, 10.0).expect("disc");
    let s = k
        .extrude(
            &disc,
            &ExtrudeParams {
                draft_angle: Some(10f64.to_radians()),
                ..ExtrudeParams::new("C", 5.0)
            },
        )
        .expect("cone")
        .shape;
    assert!(k.check(&s).is_valid());
    let big = ExtrudeParams {
        draft_angle: Some(60f64.to_radians()),
        ..ExtrudeParams::new("X", 20.0)
    };
    let err = k.extrude(&disc, &big).expect_err("too large");
    assert!(
        err.to_string().contains("draft angle is too large"),
        "{err}"
    );
}

#[test]
fn shell_of_an_open_box_has_the_exact_volume() {
    let k = MeshKernel::new();
    let b = boxed(&k, [40.0, 30.0, 20.0], "B");
    let top = TopoId::new("B", FaceRole::EndCap);
    let r = k
        .shell(&b, std::slice::from_ref(&top), 2.0, "Shell1")
        .expect("shell");
    assert!(k.check(&r.shape).is_valid());
    let v = r.shape.mesh().volume();
    let exact = 40.0 * 30.0 * 20.0 - 36.0 * 26.0 * 18.0;
    assert!((v - exact).abs() < 1e-6, "{v} vs {exact}");
    let names: Vec<String> = r
        .shape
        .mesh()
        .faces
        .iter()
        .map(ToString::to_string)
        .collect();
    assert!(names.contains(&"B/start".to_string()), "{names:?}");
    assert!(
        names.contains(&"Shell1/offset(B/start)".to_string()),
        "{names:?}"
    );
    // The open face survives as the rim of the walls.
    let rim = k.faces(&r.shape).expect("faces");
    let rim = rim.iter().find(|f| f.id == top).expect("rim");
    assert!((rim.area - (1200.0 - 36.0 * 26.0)).abs() < 1e-6);
    // Deterministic.
    let again = k
        .shell(&b, std::slice::from_ref(&top), 2.0, "Shell1")
        .expect("again");
    assert_eq!(again.shape.mesh(), r.shape.mesh());
}

#[test]
fn closed_shell_and_errors() {
    let k = MeshKernel::new();
    let b = boxed(&k, [10.0, 10.0, 10.0], "B");
    let r = k.shell(&b, &[], 1.0, "S").expect("closed");
    assert!((r.shape.mesh().volume() - (1000.0 - 512.0)).abs() < 1e-6);
    // Too thick: the inner walls cross.
    let err = k
        .shell(&b, &[TopoId::new("B", FaceRole::EndCap)], 6.0, "S")
        .expect_err("thick");
    assert!(err.to_string().contains("too large"), "{err}");
    let err = k
        .shell(&b, &[TopoId::new("Q", FaceRole::EndCap)], 1.0, "S")
        .expect_err("unknown face");
    assert!(err.to_string().contains("no face `Q/end`"), "{err}");
    assert!(k.shell(&b, &[], -1.0, "S").is_err());
}

#[test]
fn shell_of_a_cylinder_is_close_to_the_analytic_volume() {
    let k = MeshKernel::new();
    let frame = Transform3::from_frame(Point3::ORIGIN, Vec3::X, Vec3::Z).expect("frame");
    let p = Profile::rectangle(frame, 0.0, 0.0, 10.0, 20.0).expect("p");
    let s = k
        .revolve(
            &p,
            &RevolveParams {
                feature: "R".into(),
                axis: Axis::new(Point3::ORIGIN, Vec3::Z),
                angle: TAU,
            },
        )
        .expect("revolve")
        .shape;
    let top = s
        .mesh()
        .faces
        .iter()
        .find(|f| f.to_string() == "R/rev[0:2]")
        .cloned()
        .expect("top face");
    let r = k.shell(&s, &[top], 1.0, "Sh").expect("shell");
    assert!(k.check(&r.shape).is_valid());
    let v = r.shape.mesh().volume();
    let exact = std::f64::consts::PI * (100.0 * 20.0 - 81.0 * 19.0);
    assert!((v - exact).abs() / exact < 0.01, "{v} vs {exact}");
}

#[test]
fn shell_of_a_plate_with_a_through_hole_keeps_a_tube_around_it() {
    // Conception (français) : la face supérieure trouée est triangulée en éventail ; le
    // décalage (trou agrandi, contour resserré) retournerait ces triangles : la face est
    // retriangulée sur ses contours décalés.
    let k = MeshKernel::new();
    let b = boxed(&k, [40.0, 30.0, 20.0], "B");
    let below = Transform3::from_frame(Point3::new(0.0, 0.0, -1.0), Vec3::X, Vec3::Y).expect("f");
    let p = Profile::rectangle(below, 15.0, 10.0, 10.0, 10.0).expect("p");
    let tool = k
        .extrude(&p, &ExtrudeParams::new("H", 22.0))
        .expect("tool")
        .shape;
    let plate = k
        .boolean(&b, &tool, kernel_api::BooleanKind::Difference, "Cut")
        .expect("cut")
        .shape;
    assert!((plate.mesh().volume() - 22000.0).abs() < 1e-6);
    let top = plate
        .mesh()
        .faces
        .iter()
        .find(|f| f.root() == &TopoId::new("B", FaceRole::EndCap))
        .cloned()
        .expect("top");
    let r = k
        .shell(&plate, std::slice::from_ref(&top), 2.0, "Shell1")
        .expect("shell of a holed plate");
    assert!(k.check(&r.shape).is_valid());
    let v = r.shape.mesh().volume();
    let exact = (40.0 * 30.0 - 100.0) * 20.0 - (36.0 * 26.0 - 14.0 * 14.0) * 18.0;
    assert!((v - exact).abs() < 1e-6, "{v} vs {exact}");
    let again = k
        .shell(&plate, std::slice::from_ref(&top), 2.0, "Shell1")
        .expect("again");
    assert_eq!(again.shape.mesh(), r.shape.mesh());
}
