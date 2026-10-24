//! STEP export with analytic surfaces (revue doc 19 R-605, ADR-0022): holes, bosses and
//! fillets of straight edges become cylinders bounded by circles and lines; other curved
//! faces stay faceted and are counted.

use kernel_api::gustave_geom::{Arc2, Circle2, Curve2, Line2};
use kernel_api::gustave_math::{Point2, Point3, Tolerance, Transform3, Vec3};
use kernel_api::{Axis, ExtrudeParams, FilletParams, Kernel, Profile, RevolveParams};
use kernel_mesh::{MeshKernel, MeshSolid};
use kernel_step::{
    BrepKind, ExportOptions, ExportSolid, ExportStats, ImportOptions, StepFile, read_step,
    write_step,
};
use std::f64::consts::{PI, TAU};

fn opts() -> ExportOptions {
    ExportOptions {
        time_stamp: Some("2026-01-01T00:00:00".into()),
        analytic_surfaces: true,
        ..ExportOptions::default()
    }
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

/// Exports one solid, checks the file and re-imports it (fine tolerance); returns the
/// text, the statistics and the imported volume.
fn export(mesh: &kernel_api::Mesh, o: &ExportOptions) -> (String, ExportStats, f64) {
    let (text, stats) = write_step(
        &[ExportSolid {
            name: "part",
            mesh,
            colour: None,
        }],
        o,
    )
    .expect("export");
    let f = StepFile::parse(text.as_bytes()).expect("re-parse");
    let v = f.validate();
    assert!(
        v.is_ok(),
        "malformed {:?} dangling {:?}",
        v.malformed,
        v.dangling
    );
    let rep = read_step(
        text.as_bytes(),
        &ImportOptions {
            chordal_tolerance: 0.001,
            ..ImportOptions::default()
        },
    )
    .expect("import");
    assert!(rep.unsupported.is_empty(), "{:?}", rep.unsupported);
    assert!(rep.issues.is_empty(), "{:?}", rep.issues);
    assert_eq!(rep.solids.len(), 1);
    assert!(rep.solids[0].closed, "imported solid not closed");
    (text, stats, rep.solids[0].mesh.volume())
}

fn count(text: &str, entity: &str) -> usize {
    text.matches(&format!("={entity}(")).count()
}

#[test]
fn holes_are_cylinders_bounded_by_circles() {
    let k = MeshKernel::new();
    let s = plate_with_holes(&k);
    let (text, stats, volume) = export(s.mesh(), &opts());
    assert_eq!(count(&text, "CYLINDRICAL_SURFACE"), 2, "{text}");
    assert_eq!(count(&text, "CIRCLE"), 4);
    assert_eq!(stats.cylindrical_faces, 2);
    assert_eq!(stats.faceted_curved, 0);
    // 6 plane faces + 2 cylinders; the hole walls are no longer facets.
    assert_eq!(stats.faces, 8);
    // Volume of the exact geometry (the mesh is a polygonal approximation).
    let exact = 80.0 * 40.0 * 8.0 - 2.0 * PI * 36.0 * 8.0;
    assert!((volume - exact).abs() < 1e-3 * exact, "{volume} vs {exact}");
}

#[test]
fn analytic_export_is_deterministic() {
    let k = MeshKernel::new();
    let s = plate_with_holes(&k);
    let (a, _, _) = export(s.mesh(), &opts());
    let (b, _, _) = export(s.mesh(), &opts());
    assert_eq!(a, b);
}

#[test]
fn a_cylinder_boss_is_one_cylindrical_face() {
    let k = MeshKernel::new();
    let p = Profile::from_chains(
        Transform3::IDENTITY,
        vec![Curve2::Circle(Circle2 {
            center: Point2::new(5.0, -3.0),
            radius: 10.0,
        })],
        vec![],
        &Tolerance::default(),
    )
    .expect("profile");
    let s = k
        .extrude(&p, &ExtrudeParams::new("Boss", 25.0))
        .expect("extrude")
        .shape;
    let (text, stats, volume) = export(s.mesh(), &opts());
    assert_eq!(stats.faces, 3, "{text}");
    assert_eq!(stats.cylindrical_faces, 1);
    let exact = PI * 100.0 * 25.0;
    assert!((volume - exact).abs() < 1e-3 * exact, "{volume} vs {exact}");
}

#[test]
fn fillets_of_straight_edges_are_cylinders() {
    let k = MeshKernel::new();
    let p = Profile::rectangle(Transform3::IDENTITY, 0.0, 0.0, 20.0, 30.0).expect("profile");
    let b = k
        .extrude(&p, &ExtrudeParams::new("Box", 40.0))
        .expect("box")
        .shape;
    let vertical: Vec<_> = k
        .edges(&b)
        .expect("edges")
        .into_iter()
        .filter(|e| {
            let d = e.points[e.points.len() - 1] - e.points[0];
            d.x.abs() < 1e-9 && d.y.abs() < 1e-9
        })
        .map(|e| e.id)
        .collect();
    assert_eq!(vertical.len(), 4);
    let s = k
        .fillet_edges(&b, &FilletParams::new("Round", vertical, 3.0))
        .expect("fillet")
        .shape;
    let (text, stats, volume) = export(s.mesh(), &opts());
    assert_eq!(stats.cylindrical_faces, 4, "{text}");
    assert_eq!(stats.faceted_curved, 0);
    let exact = (20.0 * 30.0 - (4.0 - PI) * 9.0) * 40.0;
    assert!((volume - exact).abs() < 1e-3 * exact, "{volume} vs {exact}");
}

#[test]
fn other_curved_faces_stay_faceted_and_are_counted() {
    let k = MeshKernel::new();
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
    let s = k
        .revolve(
            &sp,
            &RevolveParams {
                feature: "S".into(),
                axis: Axis::new(Point3::ORIGIN, Vec3::Z),
                angle: TAU,
            },
        )
        .expect("revolve")
        .shape;
    let (text, stats, volume) = export(s.mesh(), &opts());
    assert_eq!(stats.cylindrical_faces, 0);
    assert!(stats.faceted_curved >= 1, "{stats:?}");
    assert_eq!(count(&text, "CYLINDRICAL_SURFACE"), 0);
    assert!((volume - s.mesh().volume()).abs() < 1e-6 * volume);
}

#[test]
fn default_and_faceted_exports_report_approximated_surfaces() {
    let k = MeshKernel::new();
    let s = plate_with_holes(&k);
    for brep in [BrepKind::Advanced, BrepKind::Faceted] {
        let o = ExportOptions {
            brep,
            analytic_surfaces: false,
            ..opts()
        };
        let (text, stats) = write_step(
            &[ExportSolid {
                name: "p",
                mesh: s.mesh(),
                colour: None,
            }],
            &o,
        )
        .expect("export");
        assert_eq!(stats.cylindrical_faces, 0);
        assert_eq!(stats.faceted_curved, 2, "{brep:?}");
        assert_eq!(count(&text, "CYLINDRICAL_SURFACE"), 0);
    }
}

#[test]
fn a_blind_hole_cut_by_a_boolean_is_a_cylinder() {
    let k = MeshKernel::new();
    let p = Profile::rectangle(Transform3::IDENTITY, 0.0, 0.0, 50.0, 30.0).expect("profile");
    let b = k
        .extrude(&p, &ExtrudeParams::new("Block", 20.0))
        .expect("block")
        .shape;
    let frame = Transform3::translation(Vec3::new(0.0, 0.0, 8.0));
    let c = Profile::from_chains(
        frame,
        vec![Curve2::Circle(Circle2 {
            center: Point2::new(25.0, 15.0),
            radius: 5.0,
        })],
        vec![],
        &Tolerance::default(),
    )
    .expect("circle");
    let tool = k
        .extrude(&c, &ExtrudeParams::new("Drill", 30.0))
        .expect("tool")
        .shape;
    let s = k
        .boolean(&b, &tool, kernel_api::BooleanKind::Difference, "Hole")
        .expect("cut")
        .shape;
    let (text, stats, volume) = export(s.mesh(), &opts());
    assert_eq!(stats.cylindrical_faces, 1, "{text}");
    assert_eq!(stats.faceted_curved, 0);
    let exact = 50.0 * 30.0 * 20.0 - PI * 25.0 * 12.0;
    assert!((volume - exact).abs() < 1e-3 * exact, "{volume} vs {exact}");
}
