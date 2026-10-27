//! Revue doc 19, lot I3 (R-1801) : un lissage entre un profil à coins vifs et un profil
//! arrondi montrait des stries. La forme elle-même était fausse : coins des sections
//! rognés par le rééchantillonnage, et quadrilatères gauches pliés en deux triangles très
//! différents d'une section à l'autre.

use kernel_api::Profile;
use kernel_api::gustave_geom::{Arc2, Curve2, Line2};
use kernel_api::gustave_math::{Point2, Point3, Tolerance, Transform3, Vec3};
use kernel_mesh::MeshKernel;
use std::f64::consts::FRAC_PI_2;

fn at(z: f64) -> Transform3 {
    Transform3::translation(Vec3::new(0.0, 0.0, z))
}

fn line(a: (f64, f64), b: (f64, f64)) -> Curve2 {
    Curve2::Line(Line2 {
        start: Point2::new(a.0, a.1),
        end: Point2::new(b.0, b.1),
    })
}

fn arc(c: (f64, f64), r: f64, a0: f64, a1: f64) -> Curve2 {
    Curve2::Arc(Arc2 {
        center: Point2::new(c.0, c.1),
        radius: r,
        start_angle: a0,
        end_angle: a1,
    })
}

/// Rectangle `w × h` centred on the axis, at height `z`.
fn rect(z: f64, w: f64, h: f64) -> Profile {
    Profile::rectangle(at(z), -w / 2.0, -h / 2.0, w, h).expect("rectangle")
}

/// Slot: straight part `2 l`, end radius `r` (two lines, two half circles).
fn oblong(z: f64, l: f64, r: f64) -> Profile {
    let c = vec![
        line((-l, -r), (l, -r)),
        arc((l, 0.0), r, -FRAC_PI_2, FRAC_PI_2),
        line((l, r), (-l, r)),
        arc((-l, 0.0), r, FRAC_PI_2, 3.0 * FRAC_PI_2),
    ];
    Profile::from_chains(at(z), c, vec![], &Tolerance::default()).expect("oblong")
}

/// Rounded rectangle `2 (a + r) × 2 (b + r)`, corner radius `r` (eight segments).
fn rounded(z: f64, a: f64, b: f64, r: f64) -> Profile {
    let c = vec![
        line((-a, -b - r), (a, -b - r)),
        arc((a, -b), r, -FRAC_PI_2, 0.0),
        line((a + r, -b), (a + r, b)),
        arc((a, b), r, 0.0, FRAC_PI_2),
        line((a, b + r), (-a, b + r)),
        arc((-a, b), r, FRAC_PI_2, 2.0 * FRAC_PI_2),
        line((-a - r, b), (-a - r, -b)),
        arc((-a, -b), r, 2.0 * FRAC_PI_2, 3.0 * FRAC_PI_2),
    ];
    Profile::from_chains(at(z), c, vec![], &Tolerance::default()).expect("rounded")
}

fn cases() -> Vec<(&'static str, Vec<Profile>)> {
    vec![
        (
            "rectangle → cercle",
            vec![
                rect(0.0, 40.0, 20.0),
                Profile::circle(at(30.0), 0.0, 0.0, 8.0).expect("circle"),
            ],
        ),
        (
            "rectangle → oblong",
            vec![rect(0.0, 40.0, 20.0), oblong(30.0, 12.0, 6.0)],
        ),
        (
            "rectangle → rectangle arrondi",
            vec![rect(0.0, 40.0, 20.0), rounded(30.0, 11.0, 3.0, 4.0)],
        ),
        (
            "cercle → oblong",
            vec![
                Profile::circle(at(0.0), 0.0, 0.0, 8.0).expect("circle"),
                oblong(30.0, 12.0, 6.0),
            ],
        ),
        (
            "rectangle → oblong → cercle",
            vec![
                rect(0.0, 40.0, 20.0),
                oblong(20.0, 12.0, 6.0),
                Profile::circle(at(45.0), 0.0, 0.0, 5.0).expect("circle"),
            ],
        ),
    ]
}

#[test]
fn r1801_loft_keeps_the_corners_and_joints_of_every_section() {
    let k = MeshKernel::new();
    let mut wanted = Vec::new();
    for (x, y) in [(-20.0, -10.0), (20.0, -10.0), (20.0, 10.0), (-20.0, 10.0)] {
        wanted.push(Point3::new(x, y, 0.0));
    }
    for (x, y) in [(-12.0, -6.0), (12.0, -6.0), (12.0, 6.0), (-12.0, 6.0)] {
        wanted.push(Point3::new(x, y, 30.0));
    }
    let loft = k
        .loft(&[rect(0.0, 40.0, 20.0), oblong(30.0, 12.0, 6.0)], "L")
        .expect("loft")
        .shape;
    for w in wanted {
        let miss = loft
            .mesh()
            .positions
            .iter()
            .map(|p| (*p - w).length())
            .fold(f64::INFINITY, f64::min);
        // Avant : coins du rectangle rognés jusqu'à 0,7 mm (rééchantillonnage régulier).
        assert!(miss < 1e-9, "{w:?} missed by {miss}");
    }
}

/// Largest angle (degrees) between a render vertex normal and the plane of a triangle
/// using it.
fn worst_shading_deviation(m: &kernel_api::Mesh) -> f64 {
    let rb = m.render_buffers();
    let p = |i: u32| {
        let q = rb.positions[i as usize];
        Vec3::new(f64::from(q[0]), f64::from(q[1]), f64::from(q[2]))
    };
    let mut worst = 0.0f64;
    for tri in rb.indices.chunks(3) {
        let Some(n) = (p(tri[1]) - p(tri[0]))
            .cross(p(tri[2]) - p(tri[0]))
            .normalized()
        else {
            continue;
        };
        for &v in tri {
            let q = rb.normals[v as usize];
            let vn = Vec3::new(f64::from(q[0]), f64::from(q[1]), f64::from(q[2]));
            worst = worst.max(vn.dot(n).clamp(-1.0, 1.0).acos().to_degrees());
        }
    }
    worst
}

#[test]
fn r1801_smooth_to_smooth_loft_is_shaded_without_stripes() {
    // Cercle → oblong : aucun coin, aucune arête vive. Avant : les quadrilatères allant
    // d'une section à l'autre se pliaient fortement en deux triangles, et les normales
    // moyennées s'écartaient beaucoup des facettes (bandes claires et sombres).
    let k = MeshKernel::new();
    let loft = k
        .loft(
            &[
                Profile::circle(at(0.0), 0.0, 0.0, 8.0).expect("circle"),
                oblong(30.0, 12.0, 6.0),
            ],
            "L",
        )
        .expect("loft")
        .shape;
    let worst = worst_shading_deviation(loft.mesh());
    assert!(worst < 10.0, "worst shading deviation {worst}°");
}

#[test]
fn r1801_lofts_are_closed_and_deterministic() {
    let k = MeshKernel::new();
    for (name, sections) in cases() {
        let a = k.loft(&sections, "L").expect(name).shape;
        let b = k.loft(&sections, "L").expect(name).shape;
        assert!(
            a.mesh().edge_stats().is_closed_manifold(),
            "{name}: {:?}",
            a.mesh().edge_stats()
        );
        assert!(a.mesh().volume() > 0.0, "{name}");
        assert_eq!(a.mesh().positions, b.mesh().positions, "{name}");
        assert_eq!(a.mesh().triangles, b.mesh().triangles, "{name}");
        assert_eq!(
            a.mesh().render_buffers(),
            b.mesh().render_buffers(),
            "{name}"
        );
    }
}

#[test]
fn r1801_a_fading_crease_is_shaded_without_a_jump() {
    // Deux triangles d'une même face repliés d'un angle θ autour de leur arête commune.
    // Avant : la normale du sommet commun passait d'un coup de « moyennée » à « propre au
    // triangle » quand θ franchissait l'angle de pli (cassure nette de l'ombrage le long
    // d'un pli qui s'efface, du coin vif vers l'arrondi d'un lissage).
    use kernel_api::{FaceRole, Mesh, TopoId};
    let normal_at = |deg: f64| {
        let a = deg.to_radians();
        let positions = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(-1.0, 0.5, 0.0),
            Point3::new(a.cos(), 0.5, a.sin()),
        ];
        let face = TopoId::new(
            "F",
            FaceRole::Side {
                loop_index: 0,
                segment_index: 1,
            },
        );
        let m = Mesh::new(
            positions,
            vec![[0, 1, 2], [1, 0, 3]],
            vec![0, 0],
            vec![face],
        )
        .expect("mesh");
        let rb = m.render_buffers();
        let q = rb.normals[rb.indices[0] as usize];
        Vec3::new(f64::from(q[0]), f64::from(q[1]), f64::from(q[2]))
    };
    let mut prev = normal_at(10.0);
    let mut deg = 10.0;
    while deg < 60.0 {
        deg += 0.5;
        let n = normal_at(deg);
        let step = n.dot(prev).clamp(-1.0, 1.0).acos().to_degrees();
        assert!(step < 2.0, "jump of {step}° at θ = {deg}°");
        prev = n;
    }
}
