//! Exact mass properties of closed triangle meshes.
//!
//! Each oriented triangle `(a, b, c)` forms a signed tetrahedron with a reference point
//! `o` (here the bounding-box centre, for accuracy). For a tetrahedron with vertices
//! `v0 = o, v1, v2, v3` (relative to `o`, so `v0 = 0`) and signed volume
//! `V = det[v1 v2 v3] / 6`, the affine map from the unit simplex gives
//!
//! - `∫ x dV = V (v1 + v2 + v3) / 4`,
//! - `∫ x_i x_j dV = V / 20 · (Σ_k v_k,i v_k,j + S_i S_j)` with `S = v1 + v2 + v3`,
//!
//! the latter following from the barycentric moments over a tetrahedron of volume `V`,
//! `∫ λ_k λ_l dV = V (1 + δ_kl) / 20`, with `x = Σ_k λ_k v_k`.
//! Summing over all triangles of a closed mesh yields the moments of the enclosed
//! volume (divergence theorem); the inertia tensor follows from the second moments
//! `C` as `I = ρ (tr(C) 𝟙 − C)`, moved to the centroid with the parallel-axis theorem.

use kernel_api::gustave_math::{Point3, Vec3};
use kernel_api::{KResult, KernelError, MassProperties, Mesh};

/// Computes the mass properties of a closed, outward-oriented mesh.
pub fn mass_properties(mesh: &Mesh, density: f64) -> KResult<MassProperties> {
    if !density.is_finite() || density < 0.0 {
        return Err(KernelError::InvalidParameter(
            "density must be finite and non-negative".into(),
        ));
    }
    let bbox = mesh.bbox();
    if bbox.is_empty() {
        return Err(KernelError::InvalidShape("empty mesh".into()));
    }
    let o = bbox.center();
    let mut vol = 0.0;
    let mut first = Vec3::ZERO;
    let mut second = [[0.0f64; 3]; 3];
    let mut area = 0.0;
    for i in 0..mesh.triangle_count() {
        let [a, b, c] = mesh.triangle(i);
        let (v1, v2, v3) = (a - o, b - o, c - o);
        area += 0.5 * (v2 - v1).cross(v3 - v1).length();
        let v = v1.dot(v2.cross(v3)) / 6.0;
        vol += v;
        let s = v1 + v2 + v3;
        first += s * (v / 4.0);
        let comp = |p: Vec3| [p.x, p.y, p.z];
        let (p1, p2, p3, ps) = (comp(v1), comp(v2), comp(v3), comp(s));
        for i in 0..3 {
            for j in 0..3 {
                second[i][j] +=
                    v / 20.0 * (p1[i] * p1[j] + p2[i] * p2[j] + p3[i] * p3[j] + ps[i] * ps[j]);
            }
        }
    }
    if vol <= 0.0 {
        return Err(KernelError::InvalidShape(
            "mesh encloses no positive volume (open or inverted)".into(),
        ));
    }
    let cen = first / vol; // relative to o
    let cv = [cen.x, cen.y, cen.z];
    // Second moments about the centroid.
    let mut cc = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            cc[i][j] = second[i][j] - vol * cv[i] * cv[j];
        }
    }
    let tr = cc[0][0] + cc[1][1] + cc[2][2];
    let mut inertia = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let delta = if i == j { tr } else { 0.0 };
            inertia[i][j] = density * (delta - cc[i][j]);
        }
    }
    Ok(MassProperties {
        volume: vol,
        area,
        mass: density * vol,
        centroid: Point3::new(o.x + cen.x, o.y + cen.y, o.z + cen.z),
        inertia,
        bbox,
    })
}
