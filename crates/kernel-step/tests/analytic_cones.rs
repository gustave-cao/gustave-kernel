//! STEP export of cones and of the cylinders they border (revue doc 19 R-1137): a blind
//! hole with a drill point and a chamfered shaft keep an exact cylinder, and the point
//! and the chamfer become `CONICAL_SURFACE` faces bounded by circles.

use kernel_api::gustave_geom::{Circle2, Curve2};
use kernel_api::gustave_math::{Point2, Point3, Tolerance, Transform3, Vec3};
use kernel_api::{Axis, ExtrudeParams, Kernel, Profile, RevolveParams};
use kernel_mesh::MeshKernel;
use kernel_step::{ExportOptions, ExportSolid, ExportStats, ImportOptions, read_step, write_step};
use std::f64::consts::{PI, TAU};

fn opts() -> ExportOptions {
    ExportOptions {
        time_stamp: Some("2026-01-01T00:00:00".into()),
        analytic_surfaces: true,
        ..ExportOptions::default()
    }
}

/// Exports one solid, re-imports it (fine tolerance) and returns the text, the
/// statistics and the imported volume.
fn export(mesh: &kernel_api::Mesh) -> (String, ExportStats, f64) {
    let (text, stats) = write_step(
        &[ExportSolid {
            name: "part",
            mesh,
            colour: None,
        }],
        &opts(),
    )
    .expect("export");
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
fn a_blind_hole_with_a_drill_point_keeps_its_cylinder() {
    let k = MeshKernel::new();
    let p = Profile::rectangle(Transform3::IDENTITY, 0.0, 0.0, 50.0, 30.0).expect("profile");
    let block = k
        .extrude(&p, &ExtrudeParams::new("Block", 20.0))
        .expect("block")
        .shape;
    // Foret Ø10 à pointe de 118° : fond du cylindre à z = 8, pointe 3 mm plus bas.
    let (r, bottom) = (5.0, 8.0);
    let tip = r / (59f64.to_radians()).tan();
    let frame =
        Transform3::from_frame(Point3::new(25.0, 15.0, 0.0), Vec3::X, Vec3::Z).expect("frame");
    let section = kernel_api::polygon_curves(&[
        Point2::new(0.0, bottom - tip),
        Point2::new(r, bottom),
        Point2::new(r, 25.0),
        Point2::new(0.0, 25.0),
    ]);
    let sp = Profile::from_chains(frame, section, vec![], &Tolerance::default()).expect("drill");
    let drill = k
        .revolve(
            &sp,
            &RevolveParams {
                feature: "Drill".into(),
                axis: Axis::new(Point3::new(25.0, 15.0, 0.0), Vec3::Z),
                angle: TAU,
            },
        )
        .expect("revolve")
        .shape;
    let s = k
        .boolean(&block, &drill, kernel_api::BooleanKind::Difference, "Hole")
        .expect("cut")
        .shape;
    let (text, stats, volume) = export(s.mesh());
    assert_eq!(stats.cylindrical_faces, 1, "{stats:?}");
    assert_eq!(stats.conical_faces, 1, "{stats:?}");
    assert_eq!(stats.faceted_curved, 0, "{stats:?}");
    assert_eq!(count(&text, "CYLINDRICAL_SURFACE"), 1);
    assert_eq!(count(&text, "CONICAL_SURFACE"), 1);
    let exact = 50.0 * 30.0 * 20.0 - PI * r * r * (20.0 - bottom) - PI * r * r * tip / 3.0;
    assert!((volume - exact).abs() < 1e-3 * exact, "{volume} vs {exact}");
}

#[test]
fn a_chamfered_shaft_keeps_its_cylinder() {
    let k = MeshKernel::new();
    let p = Profile::from_chains(
        Transform3::IDENTITY,
        vec![Curve2::Circle(Circle2 {
            center: Point2::new(0.0, 0.0),
            radius: 10.0,
        })],
        vec![],
        &Tolerance::default(),
    )
    .expect("circle");
    let shaft = k
        .extrude(&p, &ExtrudeParams::new("Shaft", 40.0))
        .expect("shaft")
        .shape;
    let top: Vec<_> = k
        .edges(&shaft)
        .expect("edges")
        .into_iter()
        .filter(|e| e.points.iter().all(|q| (q.z - 40.0).abs() < 1e-9))
        .map(|e| e.id.to_edge_ref())
        .collect();
    assert!(!top.is_empty());
    let s = k
        .chamfer(&shaft, &top, 1.0, "Chamfer")
        .expect("chamfer")
        .shape;
    let (text, stats, volume) = export(s.mesh());
    assert_eq!(stats.cylindrical_faces, 1, "{stats:?}");
    assert_eq!(stats.conical_faces, 1, "{stats:?}");
    assert_eq!(stats.faceted_curved, 0, "{stats:?}");
    assert_eq!(count(&text, "CONICAL_SURFACE"), 1);
    // Anneau triangulaire de côté 1 retiré au rayon moyen 10 − 1/3 (Guldin).
    let exact = PI * 100.0 * 40.0 - TAU * (10.0 - 1.0 / 3.0) * 0.5;
    assert!((volume - exact).abs() < 1e-3 * exact, "{volume} vs {exact}");
}

#[test]
fn cone_export_is_deterministic() {
    let k = MeshKernel::new();
    let p = Profile::from_chains(
        Transform3::IDENTITY,
        vec![Curve2::Circle(Circle2 {
            center: Point2::new(3.0, -2.0),
            radius: 6.0,
        })],
        vec![],
        &Tolerance::default(),
    )
    .expect("circle");
    let shaft = k
        .extrude(&p, &ExtrudeParams::new("Shaft", 15.0))
        .expect("shaft")
        .shape;
    let ends: Vec<_> = k
        .edges(&shaft)
        .expect("edges")
        .into_iter()
        .filter(|e| {
            e.points
                .iter()
                .all(|q| q.z.abs() < 1e-9 || (q.z - 15.0).abs() < 1e-9)
        })
        .map(|e| e.id.to_edge_ref())
        .collect();
    let s = k
        .chamfer(&shaft, &ends, 0.5, "Chamfer")
        .expect("chamfer")
        .shape;
    let (a, sa, _) = export(s.mesh());
    let (b, _, _) = export(s.mesh());
    assert_eq!(a, b);
    assert_eq!(sa.cylindrical_faces, 1, "{sa:?}");
    assert_eq!(sa.conical_faces, 2, "{sa:?}");
}
