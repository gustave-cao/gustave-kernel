//! STEP export with analytic surfaces, revue doc 19 lot H3 (R-1604, PIE3-3): the inner
//! rounds of a shelled box stay cylinders. The shell offsets every facet of a faceted
//! round inwards: its inner vertices lie on a slightly smaller circle than the exact
//! offset cylinder, which the offset walls touch. The cylinder is taken tangent to those
//! walls and the vertices are moved onto it (by less than the facet sag).

use kernel_api::gustave_math::{Transform3, Vec3};
use kernel_api::{ChamferParams, ExtrudeParams, FilletParams, Kernel, Profile, TopoId};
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

/// Box 60 × 40 × 20 with its four vertical edges rounded (R 5), hollowed with walls of
/// `t`, open at the top.
fn shelled_rounded_box(k: &MeshKernel, t: f64) -> MeshSolid {
    let rect = Profile::rectangle(Transform3::translation(Vec3::ZERO), 0.0, 0.0, 60.0, 40.0)
        .expect("rectangle");
    let block = k
        .extrude(&rect, &ExtrudeParams::new("Block", 20.0))
        .expect("block")
        .shape;
    let vertical: Vec<_> = block
        .mesh()
        .topology()
        .edges
        .iter()
        .filter(|e| e.descriptor.direction().is_some_and(|d| d.z.abs() > 0.99))
        .map(|e| e.descriptor.id.clone())
        .collect();
    assert_eq!(vertical.len(), 4);
    let rounded = k
        .fillet_edges(&block, &FilletParams::new("Round", vertical, 5.0))
        .expect("fillet")
        .shape;
    let top: TopoId = "Block/end".parse().expect("face id");
    k.shell(&rounded, &[top], t, "Shell").expect("shell").shape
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
fn inner_rounds_of_a_shelled_box_stay_cylinders() {
    let k = MeshKernel::new();
    let t = 2.0;
    let s = shelled_rounded_box(&k, t);
    let (text, stats, volume) = export(s.mesh());
    assert_eq!(stats.faceted_curved, 0, "{stats:?}");
    assert_eq!(count(&text, "CYLINDRICAL_SURFACE"), 8, "{stats:?}");
    // Rayons exacts : 5 dehors, 3 dedans.
    let radii: Vec<f64> = text
        .lines()
        .filter(|l| l.contains("=CYLINDRICAL_SURFACE("))
        .filter_map(|l| {
            l.trim_end_matches(");")
                .rsplit(',')
                .next()
                .and_then(|r| r.trim().parse().ok())
        })
        .collect();
    assert_eq!(radii.len(), 8, "{radii:?}");
    for r in &radii {
        assert!(
            (r - 5.0).abs() < 1e-9 || (r - 3.0).abs() < 1e-9,
            "{radii:?}"
        );
    }
    // Volume de la géométrie exacte : boîte arrondie − creux arrondi (R 3), fond 2 mm.
    let outer = 60.0 * 40.0 - (4.0 - PI) * 25.0;
    let inner = 56.0 * 36.0 - (4.0 - PI) * 9.0;
    let exact = outer * 20.0 - inner * (20.0 - t);
    assert!((volume - exact).abs() < 2e-3 * exact, "{volume} vs {exact}");
}

/// Rounded box (no shell) whose whole top rim is chamfered (1 mm): the chamfer of each
/// round is a cone coaxial with it, bounded by the flat chamfer strips along straight
/// generatrices.
#[test]
fn a_chamfered_rounded_rim_keeps_cylinders_and_cones() {
    let k = MeshKernel::new();
    let rect = Profile::rectangle(Transform3::translation(Vec3::ZERO), 0.0, 0.0, 60.0, 40.0)
        .expect("rectangle");
    let block = k
        .extrude(&rect, &ExtrudeParams::new("Block", 20.0))
        .expect("block")
        .shape;
    let vertical: Vec<_> = block
        .mesh()
        .topology()
        .edges
        .iter()
        .filter(|e| e.descriptor.direction().is_some_and(|d| d.z.abs() > 0.99))
        .map(|e| e.descriptor.id.clone())
        .collect();
    let rounded = k
        .fillet_edges(&block, &FilletParams::new("Round", vertical, 5.0))
        .expect("fillet")
        .shape;
    let top: TopoId = "Block/end".parse().expect("face id");
    let rim: Vec<_> = rounded
        .mesh()
        .topology()
        .edges_of_face(&top)
        .iter()
        .map(|e| e.descriptor.id.clone())
        .collect();
    assert_eq!(rim.len(), 8);
    let s = k
        .chamfer_edges(&rounded, &ChamferParams::equal("Bevel", rim, 1.0))
        .expect("chamfer")
        .shape;
    let (text, stats, volume) = export(s.mesh());
    assert_eq!(stats.faceted_curved, 0, "{stats:?}");
    assert_eq!(count(&text, "CYLINDRICAL_SURFACE"), 4, "{stats:?}");
    assert_eq!(count(&text, "CONICAL_SURFACE"), 4, "{stats:?}");
    let exact = s.mesh().volume();
    assert!((volume - exact).abs() < 2e-3 * exact, "{volume} vs {exact}");
}

/// The tester's case (PIE3-3): rounded box, shell open at the top, then both edges of the
/// rim (outer and inner loops) chamfered. Outer and inner rounds, outer and inner corner
/// cones: all exact.
#[test]
fn a_shelled_box_with_a_chamfered_rim_is_all_exact() {
    let k = MeshKernel::new();
    let s = shelled_rounded_box(&k, 2.0);
    let mesh = s.mesh();
    let rim_face = (0..mesh.triangles.len())
        .find(|&i| {
            let [a, b, c] = mesh.triangle(i);
            mesh.normals[i].z > 0.99 && (a.z + b.z + c.z) / 3.0 > 19.99
        })
        .map(|i| mesh.faces[mesh.face_ids[i] as usize].clone())
        .expect("rim face");
    let rim: Vec<_> = mesh
        .topology()
        .edges_of_face(&rim_face)
        .iter()
        .map(|e| e.descriptor.id.clone())
        .collect();
    assert_eq!(rim.len(), 16);
    let s = k
        .chamfer_edges(&s, &ChamferParams::equal("Bevel", rim, 0.5))
        .expect("chamfer")
        .shape;
    let (text, stats, volume) = export(s.mesh());
    assert_eq!(stats.faceted_curved, 0, "{stats:?}");
    assert_eq!(count(&text, "CYLINDRICAL_SURFACE"), 8, "{stats:?}");
    assert_eq!(count(&text, "CONICAL_SURFACE"), 8, "{stats:?}");
    let exact = s.mesh().volume();
    assert!((volume - exact).abs() < 2e-3 * exact, "{volume} vs {exact}");
}

#[test]
fn the_shelled_box_export_is_deterministic() {
    let k = MeshKernel::new();
    let a = export(shelled_rounded_box(&k, 2.0).mesh()).0;
    let b = export(shelled_rounded_box(&k, 2.0).mesh()).0;
    assert_eq!(a, b);
}
