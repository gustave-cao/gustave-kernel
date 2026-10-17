//! Kernel solids → STEP → kernel: geometry is preserved and the files are well formed.

use kernel_api::gustave_geom::{Arc2, Circle2, Curve2, Line2};
use kernel_api::gustave_math::{Point2, Point3, Tolerance, Transform3, Vec3};
use kernel_api::{Axis, BooleanKind, ExtrudeParams, Kernel, Mesh, Profile, RevolveParams};
use kernel_mesh::{MeshKernel, MeshSolid};
use kernel_step::{
    BrepKind, ExportOptions, ExportSolid, ImportOptions, Schema, StepFile, read_step, write_step,
};
use std::f64::consts::{PI, TAU};

fn boxed(k: &MeshKernel, min: [f64; 3], size: [f64; 3], name: &str) -> MeshSolid {
    let frame = Transform3::translation(Vec3::new(0.0, 0.0, min[2]));
    let p = Profile::rectangle(frame, min[0], min[1], size[0], size[1]).expect("profile");
    k.extrude(&p, &ExtrudeParams::new(name, size[2]))
        .expect("extrude")
        .shape
}

fn plate_with_holes(k: &MeshKernel) -> MeshSolid {
    let outer = kernel_api::polygon_curves(&[
        Point2::new(0.0, 0.0),
        Point2::new(80.0, 0.0),
        Point2::new(80.0, 40.0),
        Point2::new(0.0, 40.0),
    ]);
    let hole = |x: f64| {
        vec![Curve2::Circle(Circle2 {
            center: Point2::new(x, 20.0),
            radius: 6.0,
        })]
    };
    let p = Profile::from_chains(
        Transform3::IDENTITY,
        outer,
        vec![hole(20.0), hole(60.0)],
        &Tolerance::default(),
    )
    .expect("profile");
    k.extrude(&p, &ExtrudeParams::new("Plate", 8.0))
        .expect("extrude")
        .shape
}

fn sphere(k: &MeshKernel) -> MeshSolid {
    let frame = Transform3::from_frame(Point3::ORIGIN, Vec3::X, Vec3::Z).expect("frame");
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
    let sp = Profile::from_chains(frame, vec![arc, dia], vec![], &Tolerance::default())
        .expect("profile");
    k.revolve(
        &sp,
        &RevolveParams {
            feature: "S".into(),
            axis: Axis::new(Point3::ORIGIN, Vec3::Z),
            angle: TAU,
        },
    )
    .expect("revolve")
    .shape
}

fn opts() -> ExportOptions {
    ExportOptions {
        time_stamp: Some("2026-01-01T00:00:00".into()),
        ..ExportOptions::default()
    }
}

/// Exports, checks well-formedness, re-imports; returns (text, imported meshes).
fn roundtrip(solids: &[(&str, &Mesh)], o: &ExportOptions) -> (String, Vec<Mesh>) {
    let input: Vec<ExportSolid<'_>> = solids
        .iter()
        .map(|(n, m)| ExportSolid {
            name: n,
            mesh: m,
            colour: None,
        })
        .collect();
    let (text, stats) = write_step(&input, o).expect("export");
    assert_eq!(stats.solids, solids.len());
    let f = StepFile::parse(text.as_bytes()).expect("re-parse");
    let v = f.validate();
    assert!(
        v.is_ok(),
        "malformed {:?} dangling {:?}",
        v.malformed,
        v.dangling
    );
    assert_eq!(v.instances as u64, stats.instances);
    let rep = read_step(text.as_bytes(), &ImportOptions::default()).expect("import");
    assert!(rep.unsupported.is_empty(), "{:?}", rep.unsupported);
    assert!(rep.issues.is_empty(), "{:?}", rep.issues);
    let meshes = rep
        .solids
        .iter()
        .map(|s| {
            assert!(s.closed, "{} not closed", s.name);
            s.mesh.clone()
        })
        .collect();
    (text, meshes)
}

fn assert_same(a: &Mesh, b: &Mesh) {
    let (va, vb) = (a.volume(), b.volume());
    assert!(
        (va - vb).abs() <= 1e-9 * va.abs().max(1.0),
        "volume {va} vs {vb}"
    );
    let (sa, sb) = (a.area(), b.area());
    assert!((sa - sb).abs() <= 1e-9 * sa.max(1.0), "area {sa} vs {sb}");
    let (ba, bb) = (a.bbox(), b.bbox());
    assert!((ba.min - bb.min).length() < 1e-9 && (ba.max - bb.max).length() < 1e-9);
    assert!(b.is_closed());
}

#[test]
fn box_becomes_six_planar_faces_and_comes_back() {
    let k = MeshKernel::new();
    let s = boxed(&k, [1.0, 2.0, 3.0], [10.0, 20.0, 30.0], "B");
    let (text, back) = roundtrip(&[("block", s.mesh())], &opts());
    assert_eq!(back.len(), 1);
    assert_same(s.mesh(), &back[0]);
    assert_eq!(text.matches("ADVANCED_FACE(").count(), 6);
    assert_eq!(text.matches("EDGE_CURVE(").count(), 12);
    assert_eq!(text.matches("VERTEX_POINT(").count(), 8);
    assert!(text.contains("FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));"));
    assert!(text.contains("SI_UNIT(.MILLI.,.METRE.)"));
    assert!(text.contains("PRODUCT('block','block'"));
    assert!(text.contains("MANIFOLD_SOLID_BREP('block'"));
    assert!(text.contains("UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-7)"));
    let rep = read_step(text.as_bytes(), &ImportOptions::default()).expect("import");
    assert_eq!(rep.solids[0].name, "block");
    assert_eq!(rep.solids[0].faces, 6);
    assert_eq!(rep.length_unit_mm, 1.0);
}

#[test]
fn plate_with_holes_keeps_holes_as_inner_bounds() {
    let k = MeshKernel::new();
    let s = plate_with_holes(&k);
    let (text, back) = roundtrip(&[("plate", s.mesh())], &opts());
    assert_same(s.mesh(), &back[0]);
    // Two caps with two inner bounds each.
    assert_eq!(text.matches("FACE_BOUND(").count(), 4);
    let faces = text.matches("ADVANCED_FACE(").count();
    // Caps + 4 sides + one face per hole facet (quads, not triangles).
    let tris = s.mesh().triangle_count();
    assert!(
        faces > 6 && faces < tris / 2,
        "{faces} faces for {tris} triangles"
    );
}

#[test]
fn revolved_and_boolean_solids_roundtrip() {
    let k = MeshKernel::new();
    let sp = sphere(&k);
    let (_, back) = roundtrip(&[("sphere", sp.mesh())], &opts());
    assert_same(sp.mesh(), &back[0]);

    let a = boxed(&k, [0.0, 0.0, 0.0], [30.0, 30.0, 10.0], "A");
    let c = {
        let p = Profile::circle(
            Transform3::translation(Vec3::new(0.0, 0.0, -5.0)),
            15.0,
            15.0,
            7.0,
        )
        .expect("circle");
        k.extrude(&p, &ExtrudeParams::new("C", 20.0))
            .expect("c")
            .shape
    };
    let cut = k
        .boolean(&a, &c, BooleanKind::Difference, "Cut")
        .expect("cut")
        .shape;
    let b2 = boxed(&k, [20.0, 20.0, 5.0], [20.0, 20.0, 20.0], "D");
    let uni = k
        .boolean(&cut, &b2, BooleanKind::Union, "Join")
        .expect("union")
        .shape;
    let (_, back) = roundtrip(&[("part", uni.mesh())], &opts());
    assert_same(uni.mesh(), &back[0]);
}

#[test]
fn faceted_ap242_and_unmerged_variants_roundtrip() {
    let k = MeshKernel::new();
    let s = plate_with_holes(&k);
    let o = ExportOptions {
        brep: BrepKind::Faceted,
        schema: Schema::Ap242,
        ..opts()
    };
    let (text, back) = roundtrip(&[("plate", s.mesh())], &o);
    assert_same(s.mesh(), &back[0]);
    assert!(text.contains("FACETED_BREP('plate'"));
    assert!(text.contains("POLY_LOOP("));
    assert!(text.contains("AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF"));
    assert!(!text.contains("EDGE_CURVE("));
    let o = ExportOptions {
        merge_faces: false,
        ..opts()
    };
    let (text, back) = roundtrip(&[("plate", s.mesh())], &o);
    assert_same(s.mesh(), &back[0]);
    assert_eq!(
        text.matches("ADVANCED_FACE(").count(),
        s.mesh().triangle_count()
    );
}

#[test]
fn several_solids_become_an_assembly_with_names_and_colours() {
    let k = MeshKernel::new();
    let a = boxed(&k, [0.0, 0.0, 0.0], [10.0, 10.0, 10.0], "A");
    let b = boxed(&k, [20.0, 0.0, 0.0], [5.0, 5.0, 5.0], "B");
    let input = [
        ExportSolid {
            name: "left",
            mesh: a.mesh(),
            colour: Some([1.0, 0.0, 0.0]),
        },
        ExportSolid {
            name: "right é",
            mesh: b.mesh(),
            colour: None,
        },
    ];
    let o = ExportOptions {
        product_name: "assembly".into(),
        ..opts()
    };
    let (text, _) = write_step(&input, &o).expect("export");
    assert_eq!(text.matches("NEXT_ASSEMBLY_USAGE_OCCURRENCE(").count(), 2);
    assert!(text.contains("STYLED_ITEM('color'"));
    let rep = read_step(text.as_bytes(), &ImportOptions::default()).expect("import");
    assert_eq!(rep.assembly_occurrences, 2);
    assert_eq!(rep.solids.len(), 2);
    let left = rep.solids.iter().find(|s| s.name == "left").expect("left");
    let right = rep
        .solids
        .iter()
        .find(|s| s.name == "right é")
        .expect("right");
    assert_eq!(left.colour, Some([1.0, 0.0, 0.0]));
    assert_eq!(right.colour, None);
    assert_eq!(left.occurrence, "left");
    assert_same(a.mesh(), &left.mesh);
    assert_same(b.mesh(), &right.mesh);
}

#[test]
fn open_meshes_are_rejected_by_the_writer() {
    let k = MeshKernel::new();
    let s = boxed(&k, [0.0; 3], [1.0; 3], "B");
    let mut m = s.mesh().clone();
    m.triangles.pop();
    m.face_ids.pop();
    let r = write_step(
        &[ExportSolid {
            name: "x",
            mesh: &m,
            colour: None,
        }],
        &opts(),
    );
    assert!(r.is_err());
    assert!(write_step(&[], &opts()).is_err());
}

#[test]
fn filleted_and_chamfered_solids_round_trip() {
    let k = MeshKernel::new();
    let s = boxed(&k, [0.0, 0.0, 0.0], [30.0, 20.0, 10.0], "B");
    let edges: Vec<kernel_api::EdgeId> = k
        .edges(&s)
        .expect("edges")
        .into_iter()
        .map(|e| e.id)
        .collect();
    let f = k
        .fillet_edges(&s, &kernel_api::FilletParams::new("F", edges, 2.0))
        .expect("fillet")
        .shape;
    let top = kernel_api::EdgeId::new(
        kernel_api::TopoId::new("B", kernel_api::FaceRole::StartCap),
        kernel_api::TopoId::new(
            "B",
            kernel_api::FaceRole::Side {
                loop_index: 0,
                segment_index: 0,
            },
        ),
    );
    let c = k
        .chamfer_edges(&s, &kernel_api::ChamferParams::equal("C", vec![top], 3.0))
        .expect("chamfer")
        .shape;
    let (_, back) = roundtrip(&[("rounded", f.mesh()), ("bevelled", c.mesh())], &opts());
    assert_same(f.mesh(), &back[0]);
    assert_same(c.mesh(), &back[1]);
}
