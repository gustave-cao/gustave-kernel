//! STEP export with analytic surfaces, revue doc 19 lot F (reste de R-1137): a hole that
//! opens into the wall of a pocket stays a cylinder. The wall cuts the facets of the hole
//! between two polygon vertices; those cut vertices lie on chords, inside the circle, and
//! are moved onto the exact circle along the wall before the cylinder is written.

use kernel_api::gustave_geom::{Circle2, Curve2};
use kernel_api::gustave_math::{Point2, Tolerance, Transform3, Vec3};
use kernel_api::{BooleanKind, ExtrudeParams, Kernel, Profile};
use kernel_mesh::{MeshKernel, MeshSolid};
use kernel_step::{ExportOptions, ExportSolid, ImportOptions, StepFile, read_step, write_step};
use std::f64::consts::PI;

fn opts() -> ExportOptions {
    ExportOptions {
        time_stamp: Some("2026-01-01T00:00:00".into()),
        analytic_surfaces: true,
        ..ExportOptions::default()
    }
}

fn count(text: &str, entity: &str) -> usize {
    text.matches(&format!("={entity}(")).count()
}

/// Block 50 × 30 × 20 with an open pocket (x < 25, z > 10) and a through hole of radius
/// 5 centred at (`cx`, 15) that straddles the pocket wall x = 25.
fn block_with_hole_in_pocket_wall(k: &MeshKernel, cx: f64) -> MeshSolid {
    let rect = |x0: f64, y0: f64, w: f64, h: f64, z: f64| {
        Profile::rectangle(
            Transform3::translation(Vec3::new(0.0, 0.0, z)),
            x0,
            y0,
            w,
            h,
        )
        .expect("rectangle")
    };
    let block = k
        .extrude(
            &rect(0.0, 0.0, 50.0, 30.0, 0.0),
            &ExtrudeParams::new("Block", 20.0),
        )
        .expect("block")
        .shape;
    let pocket = k
        .extrude(
            &rect(-1.0, -1.0, 26.0, 32.0, 10.0),
            &ExtrudeParams::new("Pocket", 11.0),
        )
        .expect("pocket tool")
        .shape;
    let block = k
        .boolean(&block, &pocket, BooleanKind::Difference, "Pocket")
        .expect("pocket")
        .shape;
    let c = Profile::from_chains(
        Transform3::translation(Vec3::new(0.0, 0.0, -1.0)),
        vec![Curve2::Circle(Circle2 {
            center: Point2::new(cx, 15.0),
            radius: 5.0,
        })],
        vec![],
        &Tolerance::default(),
    )
    .expect("circle");
    let drill = k
        .extrude(&c, &ExtrudeParams::new("Drill", 30.0))
        .expect("drill")
        .shape;
    k.boolean(&block, &drill, BooleanKind::Difference, "Hole")
        .expect("hole")
        .shape
}

fn export(mesh: &kernel_api::Mesh) -> (String, kernel_step::ExportStats, f64) {
    let (text, stats) = write_step(
        &[ExportSolid {
            name: "part",
            mesh,
            colour: None,
        }],
        &opts(),
    )
    .expect("export");
    let v = StepFile::parse(text.as_bytes())
        .expect("re-parse")
        .validate();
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

#[test]
fn a_hole_opening_into_a_pocket_wall_stays_a_cylinder() {
    let k = MeshKernel::new();
    // Centre décalé : le mur coupe les facettes entre deux sommets du polygone.
    let s = block_with_hole_in_pocket_wall(&k, 27.3);
    let (text, stats, volume) = export(s.mesh());
    assert_eq!(stats.faceted_curved, 0, "{stats:?}");
    assert_eq!(count(&text, "CYLINDRICAL_SURFACE"), 1, "{stats:?}");
    // Volume de la géométrie exacte : bloc − poche − trou (entier sous la poche, la
    // part x > 25 au-dessus).
    let (r, d) = (5.0f64, 25.0 - 27.3);
    let segment = r * r * (d / r).acos() - d * (r * r - d * d).sqrt();
    let exact = 50.0 * 30.0 * 20.0 - 25.0 * 30.0 * 10.0 - PI * r * r * 10.0 - segment * 10.0;
    assert!((volume - exact).abs() < 2e-3 * exact, "{volume} vs {exact}");
}

#[test]
fn the_wall_hole_export_is_deterministic() {
    let k = MeshKernel::new();
    let a = export(block_with_hole_in_pocket_wall(&k, 27.3).mesh()).0;
    let b = export(block_with_hole_in_pocket_wall(&k, 27.3).mesh()).0;
    assert_eq!(a, b);
}
