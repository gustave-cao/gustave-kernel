//! Hand-written STEP fixtures (see `fixtures/PROVENANCE.md`): analytic and B-spline
//! surfaces, units, assemblies, unsupported entities.

use kernel_step::{ImportOptions, ImportReport, StepError, StepFile, read_step};
use std::f64::consts::PI;

fn fixture(name: &str) -> String {
    let path = format!("{}/tests/fixtures/{name}", env!("CARGO_MANIFEST_DIR"));
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"))
}

fn import(text: &str) -> ImportReport {
    let f = StepFile::parse(text.as_bytes()).expect("parse");
    let v = f.validate();
    assert!(v.is_ok(), "{:?} {:?}", v.malformed, v.dangling);
    read_step(text.as_bytes(), &ImportOptions::default()).expect("import")
}

/// Checks a closed solid against its exact volume and area, with the error bound of a
/// tessellation at chordal tolerance `tol` (volume within `area × tol`).
fn check_solid(rep: &ImportReport, volume: f64, area: f64, bbox: ([f64; 3], [f64; 3])) {
    assert_eq!(rep.solids.len(), 1, "{:?}", rep.issues);
    let s = &rep.solids[0];
    assert!(s.closed, "not closed: {:?}", rep.issues);
    assert!(rep.issues.is_empty(), "{:?}", rep.issues);
    assert!(rep.unsupported.is_empty(), "{:?}", rep.unsupported);
    let tol = ImportOptions::default().chordal_tolerance;
    let v = s.mesh.volume();
    assert!(
        (v - volume).abs() <= 1.5 * area * tol,
        "volume {v} vs {volume}"
    );
    let a = s.mesh.area();
    assert!((a - area).abs() <= 0.01 * area, "area {a} vs {area}");
    let b = s.mesh.bbox();
    for k in 0..3 {
        let (lo, hi) = (
            [b.min.x, b.min.y, b.min.z][k],
            [b.max.x, b.max.y, b.max.z][k],
        );
        assert!((lo - bbox.0[k]).abs() < 2.0 * tol, "bbox min {k}: {lo}");
        assert!((hi - bbox.1[k]).abs() < 2.0 * tol, "bbox max {k}: {hi}");
    }
}

#[test]
fn cylinder_with_seam() {
    let rep = import(&fixture("cylinder.stp"));
    assert_eq!(rep.solids[0].name, "cylinder");
    assert_eq!(rep.solids[0].faces, 3);
    check_solid(
        &rep,
        PI * 100.0 * 20.0,
        2.0 * PI * 100.0 + 2.0 * PI * 10.0 * 20.0,
        ([-10.0, -10.0, 0.0], [10.0, 10.0, 20.0]),
    );
}

#[test]
fn cylinder_bounded_by_two_circles_without_seam() {
    let text = fixture("cylinder.stp")
        .replace(
            "#60=ADVANCED_FACE('',(#61),#63,.T.);",
            "#60=ADVANCED_FACE('',(#61,#68),#63,.T.);\n#68=FACE_BOUND('',#69,.T.);\n#69=EDGE_LOOP('',(#66));",
        )
        .replace("#62=EDGE_LOOP('',(#64,#65,#66,#67));", "#62=EDGE_LOOP('',(#64));");
    let rep = import(&text);
    check_solid(
        &rep,
        PI * 100.0 * 20.0,
        2.0 * PI * 100.0 + 2.0 * PI * 10.0 * 20.0,
        ([-10.0, -10.0, 0.0], [10.0, 10.0, 20.0]),
    );
}

#[test]
fn tighter_tolerance_gives_a_finer_and_closer_mesh() {
    let text = fixture("cylinder.stp");
    let coarse = read_step(text.as_bytes(), &ImportOptions::default()).expect("coarse");
    let fine = read_step(
        text.as_bytes(),
        &ImportOptions {
            chordal_tolerance: 0.001,
            ..ImportOptions::default()
        },
    )
    .expect("fine");
    let exact = PI * 100.0 * 20.0;
    let (c, f) = (&coarse.solids[0].mesh, &fine.solids[0].mesh);
    assert!(f.triangle_count() > c.triangle_count());
    assert!((f.volume() - exact).abs() < (c.volume() - exact).abs());
    assert!((f.volume() - exact).abs() < 2.0 * f.area() * 0.001);
}

#[test]
fn sphere_from_two_hemispheres_closed_at_the_poles() {
    let rep = import(&fixture("sphere.stp"));
    check_solid(
        &rep,
        4.0 / 3.0 * PI * 1000.0,
        4.0 * PI * 100.0,
        ([-10.0; 3], [10.0; 3]),
    );
    // No representation context owner: the brep name is used.
    assert_eq!(rep.solids[0].name, "ball");
}

#[test]
fn whole_sphere_as_one_face_bounded_by_a_vertex_loop() {
    let text = fixture("sphere.stp")
        .replace(
            "#31=CLOSED_SHELL('',(#40,#50));",
            "#31=CLOSED_SHELL('',(#40));",
        )
        .replace("#42=EDGE_LOOP('',(#44));", "#42=VERTEX_LOOP('',#101);");
    let rep = import(&text);
    check_solid(
        &rep,
        4.0 / 3.0 * PI * 1000.0,
        4.0 * PI * 100.0,
        ([-10.0; 3], [10.0; 3]),
    );
}

#[test]
fn cone_frustum_with_angles_in_degrees() {
    let rep = import(&fixture("cone.stp"));
    let slant = (25.0f64 + 100.0).sqrt();
    check_solid(
        &rep,
        PI * 10.0 / 3.0 * (25.0 + 50.0 + 100.0),
        PI * 25.0 + PI * 100.0 + PI * (5.0 + 10.0) * slant,
        ([-10.0, -10.0, 0.0], [10.0, 10.0, 10.0]),
    );
}

#[test]
fn closed_torus_over_its_whole_domain() {
    let rep = import(&fixture("torus.stp"));
    assert!(rep.schemas[0].starts_with("AP242"));
    check_solid(
        &rep,
        2.0 * PI * PI * 20.0 * 25.0,
        4.0 * PI * PI * 20.0 * 5.0,
        ([-25.0, -25.0, -5.0], [25.0, 25.0, 5.0]),
    );
}

#[test]
fn rational_bspline_dome_on_a_cube() {
    let rep = import(&fixture("bspline_box.stp"));
    assert_eq!(rep.solids[0].faces, 6);
    let s = &rep.solids[0];
    assert!(s.closed, "{:?}", rep.issues);
    let exact = 1000.0 + 100.0 * 3.0 / 9.0;
    let v = s.mesh.volume();
    assert!(
        (v - exact).abs() < 0.02 * 1.5 * 100.0,
        "volume {v} vs {exact}"
    );
    let b = s.mesh.bbox();
    // Dome apex: z = 10 + 3 · B1(½)² = 10.75.
    assert!((b.max.z - 10.75).abs() < 0.02, "{}", b.max.z);
    // A planar B-spline (centre control point not raised) gives the exact cube.
    let flat = fixture("bspline_box.stp").replace("(5.,5.,13.)", "(5.,5.,10.)");
    let rep = import(&flat);
    let v = rep.solids[0].mesh.volume();
    assert!((v - 1000.0).abs() < 1e-6, "{v}");
}

#[test]
fn assembly_in_inches_gives_two_placed_instances() {
    let rep = import(&fixture("assembly.stp"));
    assert_eq!(rep.assembly_occurrences, 2);
    assert!((rep.length_unit_mm - 25.4).abs() < 1e-12);
    assert_eq!(rep.solids.len(), 2, "{:?}", rep.issues);
    let inch3 = 25.4f64.powi(3);
    for s in &rep.solids {
        assert_eq!(s.name, "peg");
        assert_eq!(s.product.as_deref(), Some("peg"));
        assert!(s.closed);
        assert!((s.mesh.volume() - 2.0 * inch3).abs() < 1e-6 * inch3);
    }
    let second = rep
        .solids
        .iter()
        .find(|s| s.occurrence == "peg-2")
        .expect("peg-2");
    let b = second.mesh.bbox();
    let close = |a: f64, e: f64| (a - e * 25.4).abs() < 1e-9;
    assert!(close(b.min.x, 4.0) && close(b.max.x, 5.0), "{b:?}");
    assert!(close(b.min.y, 0.0) && close(b.max.y, 1.0), "{b:?}");
    assert!(close(b.max.z, 2.0), "{b:?}");
    let first = rep
        .solids
        .iter()
        .find(|s| s.occurrence == "peg-1")
        .expect("peg-1");
    assert!(close(first.mesh.bbox().max.x, 1.0));
}

#[test]
fn unsupported_surface_is_reported_not_hidden() {
    let text = fixture("bspline_box.stp").replace(
        "#210=ADVANCED_FACE('top',(#211),#300,.T.);",
        "#210=ADVANCED_FACE('top',(#211),#310,.T.);\n\
         #310=SURFACE_OF_LINEAR_EXTRUSION('',#65,#47);",
    );
    let rep = import(&text);
    assert_eq!(rep.unsupported.get("SURFACE_OF_LINEAR_EXTRUSION"), Some(&1));
    let s = &rep.solids[0];
    assert!(!s.closed);
    assert_eq!(s.failed_faces, 1);
    assert!(
        rep.issues
            .iter()
            .any(|i| i.contains("SURFACE_OF_LINEAR_EXTRUSION")),
        "{:?}",
        rep.issues
    );
}

#[test]
fn file_without_solid_explains_what_it_contains() {
    let text = "ISO-10303-21;HEADER;FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;DATA;\
        #1=CARTESIAN_POINT('',(0.,0.,0.));#2=GEOMETRIC_CURVE_SET('',(#1));\
        ENDSEC;END-ISO-10303-21;";
    match read_step(text.as_bytes(), &ImportOptions::default()) {
        Err(StepError::Empty(m)) => assert!(m.contains("GEOMETRIC_CURVE_SET"), "{m}"),
        other => panic!("{other:?}"),
    }
}

#[test]
fn unsupported_curve_on_an_open_edge_falls_back_to_a_segment() {
    // An unknown curve type on a straight edge: the edge becomes a segment, with an issue.
    let text = fixture("bspline_box.stp").replace(
        "#61=LINE('',#1,#45);",
        "#61=OFFSET_CURVE_3D('',#81,1.,.F.,#42);",
    );
    let rep = read_step(text.as_bytes(), &ImportOptions::default()).expect("import");
    assert!(rep.solids[0].closed);
    assert_eq!(rep.unsupported.get("OFFSET_CURVE_3D"), Some(&1));
    assert!(rep.issues.iter().any(|i| i.contains("straight segment")));
}

/// Meridian circle in the XZ plane (axis +Y): edges through both poles.
fn meridian_sphere() -> String {
    fixture("sphere.stp").replace(
        "#111=CIRCLE('',#21,10.);",
        "#111=CIRCLE('',#26,10.);\n#26=AXIS2_PLACEMENT_3D('',#22,#27,#24);\n#27=DIRECTION('',(0.,1.,0.));",
    )
}

#[test]
fn sphere_halves_bounded_by_a_meridian_through_the_poles() {
    let rep = import(&meridian_sphere());
    check_solid(
        &rep,
        4.0 / 3.0 * PI * 1000.0,
        4.0 * PI * 100.0,
        ([-10.0; 3], [10.0; 3]),
    );
}

#[test]
fn whole_sphere_bounded_by_a_seam_edge_used_twice() {
    let text = meridian_sphere()
        .replace(
            "#31=CLOSED_SHELL('',(#40,#50));",
            "#31=CLOSED_SHELL('',(#40));",
        )
        .replace(
            "#101=VERTEX_POINT('',#100);",
            "#102=CARTESIAN_POINT('',(0.,0.,-10.));\n#103=VERTEX_POINT('',#102);\n\
             #104=CARTESIAN_POINT('',(0.,0.,10.));\n#105=VERTEX_POINT('',#104);",
        )
        .replace(
            "#112=EDGE_CURVE('',#101,#101,#111,.T.);",
            "#112=EDGE_CURVE('',#103,#105,#111,.T.);",
        )
        .replace(
            "#42=EDGE_LOOP('',(#44));",
            "#42=EDGE_LOOP('',(#44,#45));\n#45=ORIENTED_EDGE('',*,*,#112,.F.);",
        );
    let rep = import(&text);
    check_solid(
        &rep,
        4.0 / 3.0 * PI * 1000.0,
        4.0 * PI * 100.0,
        ([-10.0; 3], [10.0; 3]),
    );
}

#[test]
fn tube_with_annular_faces_and_reversed_inner_cylinder() {
    let rep = import(&fixture("tube.stp"));
    assert_eq!(rep.solids[0].faces, 4);
    check_solid(
        &rep,
        PI * (100.0 - 16.0) * 20.0,
        2.0 * PI * (100.0 - 16.0) + 2.0 * PI * (10.0 + 4.0) * 20.0,
        ([-10.0, -10.0, 0.0], [10.0, 10.0, 20.0]),
    );
}

#[test]
fn assembly_with_mapped_items() {
    let mut text = fixture("assembly.stp").replace(
        "#30=SHAPE_REPRESENTATION('asm',(#31,#32,#33),#85);",
        "#30=SHAPE_REPRESENTATION('asm',(#31,#35,#36),#85);\n#34=REPRESENTATION_MAP(#41,#40);\n\
         #35=MAPPED_ITEM('m1',#34,#32);\n#36=MAPPED_ITEM('m2',#34,#33);",
    );
    for id in ["#63=", "#64=", "#73=", "#74="] {
        let start = text.find(id).expect("line");
        let end = start + text[start..].find('\n').expect("eol") + 1;
        text.replace_range(start..end, "");
    }
    let rep = import(&text);
    assert_eq!(rep.solids.len(), 2, "{:?}", rep.issues);
    let m2 = rep
        .solids
        .iter()
        .find(|s| s.occurrence == "m2")
        .expect("m2");
    let b = m2.mesh.bbox();
    assert!(
        (b.min.x - 4.0 * 25.4).abs() < 1e-9 && (b.max.y - 25.4).abs() < 1e-9,
        "{b:?}"
    );
}
