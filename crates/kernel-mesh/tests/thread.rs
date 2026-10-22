//! Helical sweep of thread profiles: validity, determinism, geometry of the result.

use kernel_api::gustave_math::{Point2, Point3, Transform3, Vec3};
use kernel_api::{BooleanKind, ExtrudeParams, FaceRole, Kernel, Profile, ThreadPart, TopoId};
use kernel_mesh::{
    ChamferRing, HelicalSweep, MeshKernel, MeshSolid, ProfilePoint, axial_section, chamfer_ring,
    helical_sweep, point_in_solid,
};

const P: f64 = 1.5;
const R: f64 = 5.0;

fn cylinder(k: &MeshKernel, r: f64, h: f64) -> MeshSolid {
    let p = Profile::circle(Transform3::translation(Vec3::ZERO), 0.0, 0.0, r).expect("profile");
    k.extrude(&p, &ExtrudeParams::new("Body", h))
        .expect("extrude")
        .shape
}

/// ISO 68-1 tooth space of an external thread, relative to the major radius, with a
/// margin `m` outside the material.
fn iso_external_groove(p: f64, m: f64) -> Vec<ProfilePoint> {
    let h = 0.866_025_403_784_438_6 * p;
    let t30 = (30f64).to_radians().tan();
    let top = 7.0 * p / 16.0 + m * t30;
    vec![
        ProfilePoint {
            dz: -p / 8.0,
            dr: -5.0 * h / 8.0,
            part: ThreadPart::Root,
        },
        ProfilePoint {
            dz: p / 8.0,
            dr: -5.0 * h / 8.0,
            part: ThreadPart::FlankPlus,
        },
        ProfilePoint {
            dz: top,
            dr: m,
            part: ThreadPart::Crest,
        },
        ProfilePoint {
            dz: -top,
            dr: m,
            part: ThreadPart::FlankMinus,
        },
    ]
}

fn sweep(left: bool, starts: u32, taper: f64, runout: bool) -> HelicalSweep {
    HelicalSweep {
        feature: "Thread1".into(),
        origin: Point3::new(0.0, 0.0, 20.0),
        axis: Vec3::new(0.0, 0.0, -1.0),
        x_dir: Vec3::new(1.0, 0.0, 0.0),
        z_start: -P,
        z_end: 12.0,
        pitch: P,
        starts,
        left_hand: left,
        radius: R,
        taper,
        profile: iso_external_groove(P, 0.05 * P),
        runout: runout.then_some((12.0 - 2.0 * P, 0.7 * P)),
        chord_tolerance: 0.01,
        min_segments_per_turn: 24,
    }
}

#[test]
fn sweeps_are_closed_deterministic_and_named() {
    for (left, starts, taper, runout) in [
        (false, 1, 0.0, false),
        (false, 1, 0.0, true),
        (true, 1, 0.0, true),
        (false, 2, 0.0, false),
        (false, 1, 1.0 / 32.0, false),
    ] {
        let mut p = sweep(left, starts, taper, runout);
        if starts > 1 {
            p.pitch = P / f64::from(starts) * 2.0;
            p.profile = iso_external_groove(p.pitch, 0.05 * p.pitch);
        }
        let a = helical_sweep(&p).expect("sweep");
        let b = helical_sweep(&p).expect("sweep");
        let (ma, mb) = (a.mesh(), b.mesh());
        assert!(ma.edge_stats().is_closed_manifold());
        assert!(ma.volume() > 0.0);
        assert_eq!(ma.triangles, mb.triangles);
        assert!(
            ma.positions
                .iter()
                .zip(&mb.positions)
                .all(|(x, y)| x.x.to_bits() == y.x.to_bits()
                    && x.y.to_bits() == y.y.to_bits()
                    && x.z.to_bits() == y.z.to_bits())
        );
        for part in [
            ThreadPart::FlankPlus,
            ThreadPart::FlankMinus,
            ThreadPart::Root,
        ] {
            assert!(
                ma.faces
                    .contains(&TopoId::new("Thread1", FaceRole::Thread { part }))
            );
        }
        // ~ 9 tours, 24 segments au moins : borne de triangles raisonnable.
        assert!(
            ma.triangle_count() < 40_000 * starts as usize,
            "{}",
            ma.triangle_count()
        );
    }
    // Profil plus large que le pas : refusé.
    let mut p = sweep(false, 1, 0.0, false);
    p.pitch = 0.5;
    assert!(helical_sweep(&p).is_err());
}

#[test]
fn threading_a_cylinder_gives_the_iso_profile() {
    let k = MeshKernel::new();
    let body = cylinder(&k, R, 20.0);
    let tool = helical_sweep(&sweep(false, 1, 0.0, true)).expect("tool");
    let t0 = std::time::Instant::now();
    let r = k
        .boolean(&body, &tool, BooleanKind::Difference, "Thread1")
        .expect("boolean");
    let ms = t0.elapsed().as_millis();
    let s = &r.shape;
    assert!(k.check(s).is_valid(), "{:?}", k.check(s));
    let removed = body.mesh().volume() - s.mesh().volume();
    // ≈ 0.685 mm² × 2π × 4.6 mm / 1.5 mm ≈ 13.2 mm³ par mm de filet complet.
    assert!((100.0..175.0).contains(&removed), "removed {removed}");
    eprintln!(
        "M10x1.5 × 12 mm: {} triangles, boolean {ms} ms",
        s.mesh().triangle_count()
    );
    // Section axiale : fonds plats au rayon d1, flancs à 30° du rayon, pas P.
    let h = 0.866_025_403_784_438_6 * P;
    let r1 = R - 5.0 * h / 8.0;
    let sec = axial_section(
        s.mesh(),
        Point3::new(0.0, 0.0, 20.0),
        Vec3::new(0.0, 0.0, -1.0),
        Vec3::new(0.3, 1.0, 0.0),
    );
    let full: Vec<(Point2, Point2)> = sec
        .into_iter()
        .filter(|(a, b)| a.x > 1.0 && b.x > 1.0 && a.x < 8.0 && b.x < 8.0)
        .collect();
    assert!(!full.is_empty());
    let rmin = full
        .iter()
        .map(|(a, b)| a.y.min(b.y))
        .fold(f64::INFINITY, f64::min);
    assert!((rmin - r1).abs() < 0.02, "root radius {rmin} vs {r1}");
    let mut roots: Vec<f64> = Vec::new();
    for (a, b) in &full {
        let (dz, dr) = (b.x - a.x, b.y - a.y);
        let len = (dz * dz + dr * dr).sqrt();
        if len < 0.05 {
            continue;
        }
        if a.y < r1 + 0.02 && b.y < r1 + 0.02 {
            roots.push(0.5 * (a.x + b.x));
        } else if dr.abs() > 0.1 * len && dz.abs() > 0.1 * len {
            let ang = (dz.abs() / dr.abs()).atan().to_degrees();
            assert!((ang - 30.0).abs() < 1.0, "flank angle {ang}");
        }
    }
    roots.sort_by(f64::total_cmp);
    roots.dedup_by(|a, b| (*a - *b).abs() < 0.2);
    assert!(roots.len() >= 3, "{roots:?}");
    for w in roots.windows(2) {
        assert!((w[1] - w[0] - P).abs() < 0.02, "pitch {}", w[1] - w[0]);
    }
    // Classement de points : dans la dent, hors du creux.
    assert!(point_in_solid(s.mesh(), Point3::new(0.0, 0.0, 10.0)));
    assert!(!point_in_solid(s.mesh(), Point3::new(0.0, 0.0, 25.0)));
}

#[test]
fn chamfer_ring_is_a_closed_ring() {
    for internal in [false, true] {
        let c = chamfer_ring(&ChamferRing {
            feature: "Thread1".into(),
            origin: Point3::new(0.0, 0.0, 20.0),
            axis: Vec3::new(0.0, 0.0, -1.0),
            radius: R,
            depth: 0.8,
            length: 0.8,
            internal,
            chord_tolerance: 0.01,
        })
        .expect("ring");
        assert!(c.mesh().edge_stats().is_closed_manifold());
        assert!(c.mesh().volume() > 0.0);
    }
}
