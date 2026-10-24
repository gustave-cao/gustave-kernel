//! Chamfers and fillets: validity, analytic volumes, naming.

use kernel_api::gustave_math::{Point2, Point3, Tolerance, Transform3, Vec3};
use kernel_api::{
    ChamferParams, EdgeId, ExtrudeParams, FaceRole, FilletParams, Kernel, KernelError, Profile,
    TopoId, polygon_curves,
};
use kernel_mesh::{MeshKernel, MeshSolid};
use std::f64::consts::PI;

const A: f64 = 20.0;
const B: f64 = 30.0;
const C: f64 = 40.0;

fn k() -> MeshKernel {
    MeshKernel::new()
}

fn side(f: &str, s: u32) -> TopoId {
    TopoId::new(
        f,
        FaceRole::Side {
            loop_index: 0,
            segment_index: s,
        },
    )
}

fn end(f: &str) -> TopoId {
    TopoId::new(f, FaceRole::EndCap)
}

fn start(f: &str) -> TopoId {
    TopoId::new(f, FaceRole::StartCap)
}

fn edge(a: TopoId, b: TopoId) -> EdgeId {
    EdgeId::new(a, b)
}

/// Box `[0, A] × [0, B] × [0, C]` named `Box` (sides 0 = y=0, 1 = x=A, 2 = y=B, 3 = x=0).
fn boxed(k: &MeshKernel) -> MeshSolid {
    let p = Profile::rectangle(Transform3::IDENTITY, 0.0, 0.0, A, B).expect("profile");
    k.extrude(&p, &ExtrudeParams::new("Box", C))
        .expect("box")
        .shape
}

fn all_edges(k: &MeshKernel, s: &MeshSolid) -> Vec<EdgeId> {
    k.edges(s)
        .expect("edges")
        .into_iter()
        .map(|e| e.id)
        .collect()
}

fn volume(k: &MeshKernel, s: &MeshSolid) -> f64 {
    k.mass_properties(s, 1.0).expect("mass").volume
}

fn area(k: &MeshKernel, s: &MeshSolid) -> f64 {
    k.mass_properties(s, 1.0).expect("mass").area
}

fn valid(k: &MeshKernel, s: &MeshSolid) {
    let r = k.check(s);
    assert!(r.is_valid(), "{r:?}");
}

/// Area of the faces created by a feature.
fn blend_area(k: &MeshKernel, s: &MeshSolid, feature: &str) -> f64 {
    k.faces(s)
        .expect("faces")
        .iter()
        .filter(|f| f.id.feature == feature)
        .map(|f| f.area)
        .sum()
}

#[test]
fn chamfer_one_edge_is_exact_and_named() {
    let k = k();
    let s = boxed(&k);
    let e = edge(end("Box"), side("Box", 0));
    let d = 3.0;
    let op = k
        .chamfer_edges(&s, &ChamferParams::equal("Ch1", vec![e.clone()], d))
        .expect("chamfer");
    valid(&k, &op.shape);
    let v = volume(&k, &op.shape);
    let exact = A * B * C - 0.5 * d * d * A;
    assert!((v - exact).abs() < 1e-9 * exact, "{v} vs {exact}");
    // Original faces keep their names, the bevel is named after the edge.
    let faces = k.faces(&op.shape).expect("faces");
    assert_eq!(faces.len(), 7);
    let bevel = TopoId::new(
        "Ch1",
        FaceRole::Chamfer {
            edge: Box::new(e.clone()),
        },
    );
    let f = faces.iter().find(|f| f.id == bevel).expect("bevel face");
    assert!((f.area - A * d * 2f64.sqrt()).abs() < 1e-9);
    assert!((f.normal.y + 0.5f64.sqrt()).abs() < 1e-9 && (f.normal.z - 0.5f64.sqrt()).abs() < 1e-9);
    assert_eq!(bevel.to_string(), "Ch1/chamfer[Box/end & Box/side[0:0]]");
    assert!(op.history.generated.contains(&bevel));
    assert!(op.history.modified.contains(&(end("Box"), end("Box"))));
    // The chamfered edge is gone; the new edges are named after the bevel.
    let edges = all_edges(&k, &op.shape);
    assert!(!edges.contains(&e));
    assert!(edges.contains(&edge(bevel.clone(), end("Box"))));
    assert!(edges.contains(&edge(bevel, side("Box", 0))));
    assert_eq!(edges.len(), 15);
}

#[test]
fn chamfer_four_parallel_and_all_twelve_edges() {
    let k = k();
    let s = boxed(&k);
    let d = 2.0;
    let vertical: Vec<EdgeId> = (0..4)
        .map(|i| edge(side("Box", i), side("Box", (i + 1) % 4)))
        .collect();
    let op = k
        .chamfer_edges(&s, &ChamferParams::equal("Ch", vertical, d))
        .expect("vertical");
    valid(&k, &op.shape);
    let exact = A * B * C - 4.0 * 0.5 * d * d * C;
    assert!((volume(&k, &op.shape) - exact).abs() < 1e-9 * exact);
    // All twelve edges: V = abc − 2d²(a + b + c) + 6d³ (pyramid-notch corners).
    let op = k
        .chamfer_edges(&s, &ChamferParams::equal("Ch", all_edges(&k, &s), d))
        .expect("all");
    valid(&k, &op.shape);
    let exact = A * B * C - 2.0 * d * d * (A + B + C) + 6.0 * d * d * d;
    let v = volume(&k, &op.shape);
    assert!((v - exact).abs() < 1e-8 * exact, "{v} vs {exact}");
}

#[test]
fn chamfer_distance_and_angle() {
    let k = k();
    let s = boxed(&k);
    let e = edge(end("Box"), side("Box", 1));
    let (d, a) = (4.0, 30f64.to_radians());
    let p = ChamferParams {
        angle: Some(a),
        reference_face: Some(end("Box")),
        ..ChamferParams::equal("Ch", vec![e.clone()], d)
    };
    let op = k.chamfer_edges(&s, &p).expect("chamfer");
    valid(&k, &op.shape);
    // 4 mm on the top face, 4·tan 30° down the side.
    let exact = A * B * C - 0.5 * d * d * a.tan() * B;
    assert!((volume(&k, &op.shape) - exact).abs() < 1e-9 * exact);
    let bb = k.bbox(&op.shape).expect("bbox");
    assert!((bb.max.x - A).abs() < 1e-9);
    // Same with the side as reference face: 4 mm down the side, 4·tan 30° on the top.
    let p2 = ChamferParams {
        reference_face: Some(side("Box", 1)),
        ..p.clone()
    };
    let op2 = k.chamfer_edges(&s, &p2).expect("chamfer");
    assert!((volume(&k, &op2.shape) - exact).abs() < 1e-9 * exact);
    // A face that is not on the edge is rejected; so is an angle that misses the face.
    let bad = ChamferParams {
        reference_face: Some(side("Box", 3)),
        ..p.clone()
    };
    assert!(matches!(
        k.chamfer_edges(&s, &bad),
        Err(KernelError::InvalidParameter(_))
    ));
    let steep = ChamferParams {
        angle: Some(95f64.to_radians()),
        ..p
    };
    // R-1145 : l'arête en échec est désignée.
    assert!(matches!(
        k.chamfer_edges(&s, &steep),
        Err(KernelError::BlendFailed { edge, .. }) if !edge.is_empty()
    ));
}

/// L-shaped bar: legs 20 × 5 along X and Y, height 10 (inner concave edge at (5, 5)).
fn l_shape(k: &MeshKernel) -> MeshSolid {
    let pts = [
        Point2::new(0.0, 0.0),
        Point2::new(20.0, 0.0),
        Point2::new(20.0, 5.0),
        Point2::new(5.0, 5.0),
        Point2::new(5.0, 20.0),
        Point2::new(0.0, 20.0),
    ];
    let p = Profile::from_chains(
        Transform3::IDENTITY,
        polygon_curves(&pts),
        vec![],
        &Tolerance::default(),
    )
    .expect("L");
    k.extrude(&p, &ExtrudeParams::new("L", 10.0))
        .expect("L")
        .shape
}

#[test]
fn concave_chamfer_and_fillet_add_material() {
    let k = k();
    let s = l_shape(&k);
    let v0 = volume(&k, &s);
    let inner = edge(side("L", 2), side("L", 3));
    let d = k.edges(&s).expect("edges");
    let ed = d.iter().find(|e| e.id == inner).expect("inner edge");
    assert_eq!(ed.convex, Some(false));
    let op = k
        .chamfer_edges(&s, &ChamferParams::equal("Ch", vec![inner.clone()], 2.0))
        .expect("chamfer");
    valid(&k, &op.shape);
    assert!((volume(&k, &op.shape) - (v0 + 0.5 * 4.0 * 10.0)).abs() < 1e-9 * v0);
    // The end faces were extended over the added material: still one face each.
    let faces = k.faces(&op.shape).expect("faces");
    assert_eq!(faces.iter().filter(|f| f.id == end("L")).count(), 1);
    let r = 3.0;
    let op = k
        .fillet_edges(&s, &FilletParams::new("F", vec![inner], r))
        .expect("fillet");
    valid(&k, &op.shape);
    let exact = v0 + (1.0 - PI / 4.0) * r * r * 10.0;
    let v = volume(&k, &op.shape);
    // Inscribed facets add slightly more than the exact round.
    let bound = blend_area(&k, &op.shape, "F") * k.approximation_tolerance();
    assert!(
        v >= exact - 1e-9 && v - exact <= bound,
        "{v} vs {exact} (bound {bound})"
    );
}

#[test]
fn fillet_one_edge_within_chordal_bound() {
    let k = k();
    let s = boxed(&k);
    let e = edge(start("Box"), side("Box", 2));
    for r in [1.0, 5.0] {
        let op = k
            .fillet_edges(&s, &FilletParams::new("F1", vec![e.clone()], r))
            .expect("fillet");
        valid(&k, &op.shape);
        let exact = A * B * C - (1.0 - PI / 4.0) * r * r * A;
        let v = volume(&k, &op.shape);
        let bound = blend_area(&k, &op.shape, "F1") * k.approximation_tolerance();
        assert!(
            v <= exact + 1e-9 && exact - v <= bound,
            "r = {r}: {v} vs {exact}"
        );
        // The round face area approaches the quarter cylinder.
        let ar = blend_area(&k, &op.shape, "F1");
        assert!((ar - 0.5 * PI * r * A).abs() < 0.01 * ar);
        // Bounding box unchanged (the round stays inside).
        let bb = k.bbox(&op.shape).expect("bbox");
        assert!((bb.max.y - B).abs() < 1e-9 && bb.min.z.abs() < 1e-9);
    }
    // Finer tolerance, smaller error.
    let fine = FilletParams {
        chordal_tolerance: Some(1e-4),
        ..FilletParams::new("F1", vec![e.clone()], 5.0)
    };
    let op = k.fillet_edges(&s, &fine).expect("fine");
    let exact = A * B * C - (1.0 - PI / 4.0) * 25.0 * A;
    assert!((volume(&k, &op.shape) - exact).abs() < 2e-4 * 0.5 * PI * 5.0 * A);
}

#[test]
fn fillet_all_twelve_box_edges_has_spherical_corners() {
    let k = k();
    let s = boxed(&k);
    let r = 4.0;
    let op = k
        .fillet_edges(&s, &FilletParams::new("F", all_edges(&k, &s), r))
        .expect("fillet");
    valid(&k, &op.shape);
    // Rounded box = inner box ⊕ ball (Steiner): a'b'c' + 2r(a'b' + b'c' + c'a')
    // + πr²(a' + b' + c') + 4/3 πr³, with a' = a − 2r…
    let (a, b, c) = (A - 2.0 * r, B - 2.0 * r, C - 2.0 * r);
    let exact = a * b * c
        + 2.0 * r * (a * b + b * c + c * a)
        + PI * r * r * (a + b + c)
        + 4.0 / 3.0 * PI * r * r * r;
    let v = volume(&k, &op.shape);
    let bound = blend_area(&k, &op.shape, "F") * k.approximation_tolerance();
    assert!(
        v <= exact + 1e-9 && exact - v <= bound,
        "{v} vs {exact} (bound {bound})"
    );
    // Surface: a'b' faces + quarter cylinders + one sphere.
    let exact_area = 2.0 * (a * b + b * c + c * a) + PI * r * (a + b + c) * 2.0 + 4.0 * PI * r * r;
    let ar = area(&k, &op.shape);
    assert!(
        (ar - exact_area).abs() < 0.002 * exact_area,
        "{ar} vs {exact_area}"
    );
    // 6 faces + 12 rounds + 8 corners.
    let faces = k.faces(&op.shape).expect("faces");
    assert_eq!(faces.len(), 26);
    let corners = faces
        .iter()
        .filter(|f| matches!(f.id.role, FaceRole::Corner { .. }))
        .count();
    assert_eq!(corners, 8);
    // Every corner patch lies on the sphere of radius r centred r inside the corner.
    let mesh = op.shape.mesh();
    for (t, &f) in mesh.face_ids.iter().enumerate() {
        if !matches!(mesh.faces[f as usize].role, FaceRole::Corner { .. }) {
            continue;
        }
        for p in mesh.triangle(t) {
            let cx = if p.x < A / 2.0 { r } else { A - r };
            let cy = if p.y < B / 2.0 { r } else { B - r };
            let cz = if p.z < C / 2.0 { r } else { C - r };
            let d = p.distance(Point3::new(cx, cy, cz));
            assert!((d - r).abs() < 1e-6, "corner vertex off the sphere: {d}");
        }
    }
}

#[test]
fn fillet_top_loop_with_mitred_corners() {
    let k = k();
    let s = boxed(&k);
    let r = 3.0;
    let top: Vec<EdgeId> = (0..4).map(|i| edge(end("Box"), side("Box", i))).collect();
    let op = k
        .fillet_edges(&s, &FilletParams::new("F", top, r))
        .expect("fillet");
    valid(&k, &op.shape);
    // Mitred joints: V = abc − Sp·perimeter + 8·Sp·x̄, with Sp = (1 − π/4) r² and x̄ the
    // distance of the spandrel centroid to the side face.
    let sp = (1.0 - PI / 4.0) * r * r;
    let xbar = r * (5.0 / 6.0 - PI / 4.0) / (1.0 - PI / 4.0);
    let exact = A * B * C - sp * 2.0 * (A + B) + 8.0 * sp * xbar;
    let v = volume(&k, &op.shape);
    let bound = blend_area(&k, &op.shape, "F") * k.approximation_tolerance();
    assert!(
        v <= exact + 1e-9 && exact - v <= bound,
        "{v} vs {exact} (bound {bound})"
    );
    // The vertical edges stay sharp: still 4 side faces meeting pairwise.
    let edges = all_edges(&k, &op.shape);
    for i in 0..4 {
        assert!(edges.contains(&edge(side("Box", i), side("Box", (i + 1) % 4))));
    }
}

#[test]
fn fillet_cylinder_rim_closed_chain() {
    let k = k();
    let (rad, h, r) = (10.0, 15.0, 2.0);
    let p = Profile::circle(Transform3::IDENTITY, 0.0, 0.0, rad).expect("circle");
    let s = k
        .extrude(&p, &ExtrudeParams::new("Cyl", h))
        .expect("cyl")
        .shape;
    let rim = edge(end("Cyl"), side("Cyl", 0));
    let e = k.edges(&s).expect("edges");
    let d = e.iter().find(|x| x.id == rim).expect("rim");
    assert!(d.closed && d.convex == Some(true));
    let v0 = volume(&k, &s);
    let op = k
        .fillet_edges(&s, &FilletParams::new("F", vec![rim], r))
        .expect("fillet");
    valid(&k, &op.shape);
    // Pappus: spandrel area × path of its centroid.
    let sp = (1.0 - PI / 4.0) * r * r;
    let xbar = r * (5.0 / 6.0 - PI / 4.0) / (1.0 - PI / 4.0);
    let removed = 2.0 * PI * (rad - xbar) * sp;
    let v = volume(&k, &op.shape);
    // Faceted cylinder and inscribed round facets: within area × tolerance.
    let bound = blend_area(&k, &op.shape, "F") * k.approximation_tolerance() + 0.002 * removed;
    assert!(
        ((v0 - v) - removed).abs() < bound,
        "{} vs {removed}",
        v0 - v
    );
    // Chamfer of the bottom rim too (exact cross-section on every facet).
    let op = k
        .chamfer_edges(
            &op.shape,
            &ChamferParams::equal("Ch", vec![edge(start("Cyl"), side("Cyl", 0))], 1.0),
        )
        .expect("chamfer");
    valid(&k, &op.shape);
}

#[test]
fn naming_of_blend_faces_survives_size_changes() {
    let k = k();
    let s = boxed(&k);
    let e = edge(end("Box"), side("Box", 0));
    let names = |r: f64| {
        let op = k
            .fillet_edges(&s, &FilletParams::new("F", vec![e.clone()], r))
            .expect("fillet");
        let mut f: Vec<String> = k
            .faces(&op.shape)
            .expect("faces")
            .iter()
            .map(|f| f.id.to_string())
            .collect();
        let mut ed: Vec<String> = all_edges(&k, &op.shape)
            .iter()
            .map(ToString::to_string)
            .collect();
        f.sort();
        ed.sort();
        (f, ed)
    };
    assert_eq!(names(1.0), names(4.0));
    let (faces, edges) = names(2.0);
    assert!(faces.contains(&"F/fillet[Box/end & Box/side[0:0]]".to_string()));
    assert!(edges.contains(&"Box/end & F/fillet[Box/end & Box/side[0:0]]".to_string()));
}

#[test]
fn blend_errors_are_typed() {
    let k = k();
    let s = boxed(&k);
    let e = edge(end("Box"), side("Box", 0));
    // Radius larger than the faces allow.
    assert!(matches!(
        k.fillet_edges(&s, &FilletParams::new("F", vec![e.clone()], 35.0)),
        Err(KernelError::BlendFailed { edge, message })
            if message.contains("too large") && edge == e.to_string()
    ));
    assert!(matches!(
        k.chamfer_edges(&s, &ChamferParams::equal("C", vec![e.clone()], 0.0)),
        Err(KernelError::InvalidParameter(_))
    ));
    assert!(matches!(
        k.fillet_edges(&s, &FilletParams::new("F", vec![], 1.0)),
        Err(KernelError::InvalidParameter(_))
    ));
    let missing = edge(end("Box"), start("Box"));
    assert!(matches!(
        k.fillet_edges(&s, &FilletParams::new("F", vec![missing], 1.0)),
        Err(KernelError::InvalidParameter(m)) if m.contains("does not exist")
    ));
    assert!(matches!(
        k.fillet_edges(&s, &FilletParams::new("", vec![e.clone()], 1.0)),
        Err(KernelError::InvalidParameter(_))
    ));
    // Legacy pair API.
    let op = k
        .fillet(&s, &[e.to_edge_ref()], 1.0, "F")
        .expect("legacy fillet");
    valid(&k, &op.shape);
    let op = k
        .chamfer(&s, &[e.to_edge_ref()], 1.0, "C")
        .expect("legacy chamfer");
    valid(&k, &op.shape);
    let _ = Vec3::X;
}

#[test]
fn chained_blends_on_a_filleted_body() {
    let k = k();
    let s = boxed(&k);
    let e = edge(end("Box"), side("Box", 0));
    let op = k
        .fillet_edges(&s, &FilletParams::new("F1", vec![e.clone()], 3.0))
        .expect("f1");
    // Chamfer the bottom edges of the filleted body, including the new round's
    // neighbours (edges of the start cap).
    let bottom: Vec<EdgeId> = all_edges(&k, &op.shape)
        .into_iter()
        .filter(|x| x.touches(&start("Box")))
        .collect();
    assert_eq!(bottom.len(), 4);
    let op2 = k
        .chamfer_edges(&op.shape, &ChamferParams::equal("C1", bottom, 1.0))
        .expect("chamfer");
    valid(&k, &op2.shape);
    // Fillet the edges between the round and the end faces (chain of facets meeting
    // the box ends).
    let ends: Vec<EdgeId> = all_edges(&k, &op.shape)
        .into_iter()
        .filter(|x| x.faces.iter().any(|f| f.feature == "F1"))
        .filter(|x| x.touches(&side("Box", 1)) || x.touches(&side("Box", 3)))
        .collect();
    assert_eq!(ends.len(), 2);
    let op3 = k
        .fillet_edges(&op.shape, &FilletParams::new("F2", ends, 0.5))
        .expect("fillet facets");
    valid(&k, &op3.shape);
}

#[test]
fn fillet_three_edges_of_one_corner() {
    let k = k();
    let s = boxed(&k);
    let r = 5.0;
    // The three edges meeting at the origin.
    let at_origin: Vec<EdgeId> = vec![
        edge(start("Box"), side("Box", 0)),
        edge(start("Box"), side("Box", 3)),
        edge(side("Box", 0), side("Box", 3)),
    ];
    let op = k
        .fillet_edges(&s, &FilletParams::new("F", at_origin, r))
        .expect("fillet");
    valid(&k, &op.shape);
    let sp = (1.0 - PI / 4.0) * r * r;
    let exact = A * B * C - sp * (A + B + C - 3.0 * r) - r * r * r * (1.0 - PI / 6.0);
    let v = volume(&k, &op.shape);
    let bound = blend_area(&k, &op.shape, "F") * k.approximation_tolerance();
    assert!(
        v <= exact + 1e-9 && exact - v <= bound,
        "{v} vs {exact} (bound {bound})"
    );
    let corners = k
        .faces(&op.shape)
        .expect("faces")
        .into_iter()
        .filter(|f| matches!(f.id.role, FaceRole::Corner { .. }))
        .count();
    assert_eq!(corners, 1);
}

/// Blending every edge of various parts either gives a valid solid or a typed error.
#[test]
fn blending_every_edge_is_valid_or_a_typed_error() {
    let k = k();
    let plate = {
        let outer = polygon_curves(&[
            Point2::new(0.0, 0.0),
            Point2::new(60.0, 0.0),
            Point2::new(60.0, 30.0),
            Point2::new(0.0, 30.0),
        ]);
        let hole = vec![kernel_api::gustave_geom::Curve2::Circle(
            kernel_api::gustave_geom::Circle2 {
                center: Point2::new(20.0, 15.0),
                radius: 6.0,
            },
        )];
        let p = Profile::from_chains(
            Transform3::IDENTITY,
            outer,
            vec![hole],
            &Tolerance::default(),
        )
        .expect("plate");
        k.extrude(&p, &ExtrudeParams::new("P", 8.0))
            .expect("plate")
            .shape
    };
    let pocketed = {
        let b = boxed(&k);
        let p = Profile::rectangle(
            Transform3::translation(Vec3::new(0.0, 0.0, 30.0)),
            5.0,
            5.0,
            10.0,
            10.0,
        )
        .expect("pocket");
        let t = k
            .extrude(&p, &ExtrudeParams::new("T", 20.0))
            .expect("tool")
            .shape;
        k.boolean(&b, &t, kernel_api::BooleanKind::Difference, "Cut")
            .expect("cut")
            .shape
    };
    let parts = [
        ("L", l_shape(&k)),
        ("plate", plate),
        ("box", boxed(&k)),
        ("pocketed", pocketed),
    ];
    let mut ok = 0;
    for (name, s) in &parts {
        let edges = all_edges(&k, s);
        for size in [0.5, 1.0] {
            let results = [
                (
                    "chamfer",
                    k.chamfer_edges(s, &ChamferParams::equal("C", edges.clone(), size)),
                ),
                (
                    "fillet",
                    k.fillet_edges(s, &FilletParams::new("F", edges.clone(), size)),
                ),
            ];
            for (what, r) in results {
                match r {
                    Ok(op) => {
                        let rep = k.check(&op.shape);
                        assert!(rep.is_valid(), "{name} {what} {size}: {rep:?}");
                        assert!(volume(&k, &op.shape) > 0.0);
                        ok += 1;
                    }
                    Err(e) => eprintln!("{name} {what} {size}: {e}"),
                }
            }
        }
    }
    assert!(ok >= 12, "only {ok} blends succeeded");
}

#[test]
fn mixed_convex_and_concave_edges_blend_in_two_phases() {
    let k = k();
    let s = l_shape(&k);
    let op = k
        .fillet_edges(&s, &FilletParams::new("F", all_edges(&k, &s), 1.0))
        .expect("fillet");
    valid(&k, &op.shape);
    // The top round continues over the top of the inner (concave) round.
    let inner = edge(side("L", 2), side("L", 3));
    let inner_round = TopoId::new(
        "F",
        FaceRole::Fillet {
            edge: Box::new(inner),
        },
    );
    let over = TopoId::new(
        "F",
        FaceRole::Fillet {
            edge: Box::new(edge(end("L"), inner_round.clone())),
        },
    );
    let faces = k.faces(&op.shape).expect("faces");
    assert!(faces.iter().any(|f| f.id == inner_round));
    assert!(faces.iter().any(|f| f.id == over), "{over} missing");
    assert!(op.history.generated.contains(&over));
}

// Revue de Poncelet, R-007 : deux congés séparés qui se recouvrent sur une même face
// donnaient une « lentille » au lieu d'une erreur.
#[test]
fn separate_blends_overlapping_on_a_face_are_refused() {
    let k = k();
    let s = boxed(&k);
    // The face x = A (side 1) is B = 30 wide between these two vertical edges.
    let edges = vec![
        edge(side("Box", 0), side("Box", 1)),
        edge(side("Box", 1), side("Box", 2)),
    ];
    let err = k
        .fillet_edges(&s, &FilletParams::new("F", edges.clone(), 16.0))
        .expect_err("overlap");
    assert!(
        matches!(&err, KernelError::BlendFailed { message, .. } if message.contains("overlap")),
        "{err}"
    );
    let ok = k
        .fillet_edges(&s, &FilletParams::new("F", edges, 14.0))
        .expect("fits");
    valid(&k, &ok.shape);
}
