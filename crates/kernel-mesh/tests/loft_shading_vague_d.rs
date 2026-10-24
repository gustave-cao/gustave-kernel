//! Revue doc 19, vague de contrôle, lot D (R-1153) : un lissage carré → carré est
//! ombré par pans plats, sans mélange des normales aux arêtes du tronc de pyramide ;
//! un lissage carré → cercle reste lisse sur sa partie courbe.

use kernel_api::Profile;
use kernel_api::gustave_math::{Transform3, Vec3};
use kernel_mesh::MeshKernel;

fn at(z: f64) -> Transform3 {
    Transform3::translation(Vec3::new(0.0, 0.0, z))
}

/// Largest angle (degrees) between a render vertex normal and the normal of a triangle
/// using it, over the whole mesh.
fn worst_deviation(m: &kernel_api::Mesh) -> f64 {
    let rb = m.render_buffers();
    let mut worst = 0.0f64;
    for tri in rb.indices.chunks(3) {
        let p = |i: u32| {
            let q = rb.positions[i as usize];
            Vec3::new(f64::from(q[0]), f64::from(q[1]), f64::from(q[2]))
        };
        let Some(n) = (p(tri[1]) - p(tri[0]))
            .cross(p(tri[2]) - p(tri[0]))
            .normalized()
        else {
            continue;
        };
        for &v in tri {
            let q = rb.normals[v as usize];
            let vn = Vec3::new(f64::from(q[0]), f64::from(q[1]), f64::from(q[2]));
            let a = vn.dot(n).clamp(-1.0, 1.0).acos().to_degrees();
            worst = worst.max(a);
        }
    }
    worst
}

#[test]
fn a_square_to_square_loft_is_shaded_by_flat_sides() {
    let k = MeshKernel::new();
    let base = Profile::rectangle(at(0.0), -10.0, -10.0, 20.0, 20.0).expect("base");
    let top = Profile::rectangle(at(30.0), -5.0, -5.0, 10.0, 10.0).expect("top");
    let loft = k.loft(&[base, top], "Loft1").expect("loft").shape;
    // Avant : une normale moyennée sur toute la face latérale, jusqu'à ~45° d'écart
    // avec les pans plats aux arêtes (bandes claires et sombres).
    let worst = worst_deviation(loft.mesh());
    assert!(worst < 15.0, "worst deviation {worst}°");
}

#[test]
fn a_square_to_circle_loft_stays_smooth_on_its_curved_part() {
    let k = MeshKernel::new();
    let base = Profile::rectangle(at(0.0), -10.0, -10.0, 20.0, 20.0).expect("base");
    let top = Profile::circle(at(25.0), 0.0, 0.0, 6.0).expect("top");
    let loft = k.loft(&[base, top], "Loft1").expect("loft").shape;
    let rb = loft.mesh().render_buffers();
    // Toujours un sommet partagé entre facettes voisines de la partie courbe : moins de
    // la moitié de sommets que de coins de triangles (seuls les coins du carré sont
    // dédoublés).
    assert!(
        rb.positions.len() * 2 < rb.indices.len(),
        "{} / {}",
        rb.positions.len(),
        rb.indices.len()
    );
    // Déterministe.
    assert_eq!(rb, loft.mesh().render_buffers());
}
