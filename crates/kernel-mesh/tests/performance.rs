//! Performance budgets (enforced in optimized builds only).

use kernel_api::gustave_math::{Point2, Tolerance, Transform3};
use kernel_api::{ExtrudeParams, Kernel, Profile};
use kernel_mesh::MeshKernel;
use std::f64::consts::TAU;
use std::time::Instant;

#[test]
fn extrude_1000_segments_under_50_ms() {
    let pts: Vec<Point2> = (0..1000)
        .map(|i| {
            let a = TAU * i as f64 / 1000.0;
            let r = if i % 2 == 0 {
                100.0
            } else {
                70.0 + 20.0 * (7.0 * a).sin()
            };
            Point2::new(r * a.cos(), r * a.sin())
        })
        .collect();
    let k = MeshKernel::new();
    let start = Instant::now();
    let p = Profile::from_chains(
        Transform3::IDENTITY,
        kernel_api::polygon_curves(&pts),
        vec![],
        &Tolerance::default(),
    )
    .expect("profile");
    let s = k
        .extrude(&p, &ExtrudeParams::new("E", 10.0))
        .expect("extrude");
    let elapsed = start.elapsed();
    assert!(s.shape.mesh().is_closed());
    assert_eq!(s.shape.mesh().triangle_count(), 2 * 998 + 2 * 1000);
    if !cfg!(debug_assertions) {
        assert!(elapsed.as_millis() < 50, "took {elapsed:?}");
    }
}
