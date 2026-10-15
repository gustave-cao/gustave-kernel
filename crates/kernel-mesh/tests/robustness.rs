//! Randomized robustness tests of the polyhedral backend.

use kernel_api::gustave_math::{Point2, Point3, Tolerance, Transform3, Vec3};
use kernel_api::{BooleanKind, ExtrudeParams, Kernel, KernelError, Profile};
use kernel_mesh::{MeshKernel, MeshKernelOptions, MeshSolid};
use proptest::prelude::*;

/// Small deterministic generator (64-bit LCG) for reproducible scenarios.
struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
    fn int(&mut self, n: u32) -> f64 {
        (self.next() * n as f64).floor()
    }
}

fn boxed(k: &MeshKernel, min: Point3, size: Vec3, name: &str) -> MeshSolid {
    let p = Profile::rectangle(
        Transform3::translation(Vec3::new(0.0, 0.0, min.z)),
        min.x,
        min.y,
        size.x,
        size.y,
    )
    .expect("profile");
    k.extrude(&p, &ExtrudeParams::new(name, size.z))
        .expect("extrude")
        .shape
}

fn cylinder(k: &MeshKernel, frame: Transform3, r: f64, h: f64, name: &str) -> MeshSolid {
    let p = Profile::circle(frame, 0.0, 0.0, r).expect("profile");
    k.extrude(&p, &ExtrudeParams::new(name, h))
        .expect("extrude")
        .shape
}

/// Checks |A∪B| + |A∩B| = |A| + |B| and |A−B| + |A∩B| = |A| when all succeed.
/// Returns `false` if an operation failed.
fn check_identities(k: &MeshKernel, a: &MeshSolid, b: &MeshSolid, tol: f64) -> bool {
    let va = a.mesh().volume();
    let vb = b.mesh().volume();
    let run = |kind| match k.boolean(a, b, kind, "B") {
        Ok(op) => {
            assert!(
                k.check(&op.shape).is_valid(),
                "{kind:?}: {:?}",
                k.check(&op.shape)
            );
            Some(op.shape.mesh().volume())
        }
        Err(KernelError::EmptyResult) => Some(0.0),
        Err(_) => None,
    };
    let (Some(u), Some(i), Some(d)) = (
        run(BooleanKind::Union),
        run(BooleanKind::Intersection),
        run(BooleanKind::Difference),
    ) else {
        return false;
    };
    assert!(
        (u + i - va - vb).abs() <= tol,
        "union/intersection: {u} + {i} vs {va} + {vb}"
    );
    assert!((d + i - va).abs() <= tol, "difference: {d} + {i} vs {va}");
    true
}

#[test]
fn random_axis_aligned_boxes_with_coplanar_faces() {
    let k = MeshKernel::new();
    let mut rng = Lcg(42);
    let mut failures = 0;
    let n = 150;
    for case in 0..n {
        let mut b = |name: &str| {
            let min = Point3::new(rng.int(6), rng.int(6), rng.int(6));
            let size = Vec3::new(1.0 + rng.int(5), 1.0 + rng.int(5), 1.0 + rng.int(5));
            boxed(&k, min, size, name)
        };
        let (a, c) = (b("A"), b("C"));
        if !check_identities(&k, &a, &c, 1e-6) {
            failures += 1;
            eprintln!("case {case}: an operation failed");
        }
    }
    // Touching configurations (shared edges/vertices only) legitimately produce
    // non-manifold results, which the backend reports as errors.
    assert!(failures * 10 <= n, "{failures} failures out of {n}");
}

#[test]
fn random_rotated_cylinders_and_boxes() {
    let k = MeshKernel::with_options(MeshKernelOptions {
        chordal_tolerance: 0.05,
        ..MeshKernelOptions::default()
    });
    let mut rng = Lcg(7);
    let mut failures = 0;
    let n = 40;
    for _ in 0..n {
        let a = boxed(
            &k,
            Point3::new(-5.0, -5.0, -5.0),
            Vec3::new(10.0, 10.0, 10.0),
            "A",
        );
        let axis = Vec3::new(rng.next() - 0.5, rng.next() - 0.5, rng.next() - 0.5);
        let origin = Point3::new(rng.next() * 4.0 - 2.0, rng.next() * 4.0 - 2.0, -8.0);
        let rot = Transform3::rotation(axis, rng.next() * 1.2);
        let frame = rot.then(&Transform3::translation(origin.to_vec()));
        let c = cylinder(&k, frame, 1.0 + rng.next() * 3.0, 16.0, "C");
        if !check_identities(&k, &a, &c, 1e-6) {
            failures += 1;
        }
    }
    assert_eq!(failures, 0);
}

#[test]
fn chained_booleans_stay_closed() {
    // Drill a grid of holes one by one into a plate: every intermediate result is used
    // as the input of the next boolean.
    let k = MeshKernel::new();
    let mut part = boxed(&k, Point3::ORIGIN, Vec3::new(60.0, 40.0, 8.0), "Plate");
    let mut expected = 60.0 * 40.0 * 8.0;
    for i in 0..5 {
        for j in 0..3 {
            let frame = Transform3::translation(Vec3::new(
                8.0 + 11.0 * i as f64,
                8.0 + 12.0 * j as f64,
                -1.0,
            ));
            let hole = cylinder(&k, frame, 2.5, 10.0, &format!("H{i}{j}"));
            expected -= hole.mesh().volume() * 0.8; // 8 of the 10 mm are inside
            part = k
                .boolean(&part, &hole, BooleanKind::Difference, &format!("Cut{i}{j}"))
                .expect("cut")
                .shape;
            assert!(k.check(&part).is_valid());
        }
    }
    assert!((part.mesh().volume() - expected).abs() < 1e-6 * expected);
}

#[test]
fn union_of_many_spheres_like_solids_is_valid() {
    // Overlapping revolved bodies with shared axis (coaxial seams).
    let k = MeshKernel::with_options(MeshKernelOptions {
        chordal_tolerance: 0.05,
        ..MeshKernelOptions::default()
    });
    let mut acc: Option<MeshSolid> = None;
    for i in 0..4 {
        let frame = Transform3::translation(Vec3::new(3.0 * i as f64, 0.0, 0.0));
        let c = cylinder(&k, frame, 2.0, 5.0 + i as f64, &format!("C{i}"));
        acc = Some(match acc {
            None => c,
            Some(a) => {
                k.boolean(&a, &c, BooleanKind::Union, "U")
                    .expect("union")
                    .shape
            }
        });
    }
    let s = acc.expect("solid");
    assert!(k.check(&s).is_valid());
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(64))]
    #[test]
    fn mesh_volume_invariant_under_rigid_transforms(
        w in 1.0f64..50.0, h in 1.0f64..50.0, d in 0.5f64..30.0,
        ax in -1.0f64..1.0, ay in -1.0f64..1.0, az in 0.1f64..1.0, angle in -6.3f64..6.3,
        tx in -1e3f64..1e3, ty in -1e3f64..1e3, tz in -1e3f64..1e3,
        mirror in any::<bool>(),
    ) {
        let k = MeshKernel::new();
        let r = (w.min(h) * 0.3).max(0.1);
        let outer = kernel_api::polygon_curves(&[
            Point2::new(0.0, 0.0), Point2::new(w, 0.0), Point2::new(w, h), Point2::new(0.0, h),
        ]);
        let hole = vec![kernel_api::gustave_geom::Curve2::Circle(kernel_api::gustave_geom::Circle2 {
            center: Point2::new(w / 2.0, h / 2.0), radius: r,
        })];
        let p = Profile::from_chains(Transform3::IDENTITY, outer, vec![hole], &Tolerance::default())
            .expect("profile");
        let s = k.extrude(&p, &ExtrudeParams::new("E", d)).expect("extrude").shape;
        let v0 = s.mesh().volume();
        let mut t = Transform3::rotation(Vec3::new(ax, ay, az), angle)
            .then(&Transform3::translation(Vec3::new(tx, ty, tz)));
        if mirror {
            t = t.then(&Transform3 { m: [[-1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0]] });
        }
        let moved = k.transform(&s, &t).expect("transform").shape;
        prop_assert!(k.check(&moved).is_valid());
        let v1 = moved.mesh().volume();
        prop_assert!((v1 - v0).abs() <= 1e-9 * v0.max(1.0), "{} vs {}", v0, v1);
        let m0 = k.mass_properties(&s, 1.0).expect("mp");
        let m1 = k.mass_properties(&moved, 1.0).expect("mp");
        // Rotation-invariant: trace of the inertia tensor.
        let tr = |m: &kernel_api::MassProperties| m.inertia[0][0] + m.inertia[1][1] + m.inertia[2][2];
        prop_assert!((tr(&m0) - tr(&m1)).abs() <= 1e-7 * tr(&m0));
        let c = t.apply_point(m0.centroid);
        prop_assert!(c.distance(m1.centroid) <= 1e-7 * (1.0 + c.to_vec().length()));
    }
}
