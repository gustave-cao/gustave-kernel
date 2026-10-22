//! Shell (hollowing) of a polyhedral solid with a uniform wall thickness.
//!
//! Conception (français) : la coque est `solide − intérieur`, où l'intérieur est le
//! solide dont **chaque face plane est décalée vers l'intérieur** de l'épaisseur, sauf
//! les faces ouvertes, décalées vers l'extérieur (l'intérieur les traverse, le booléen
//! les retire). Le maillage intérieur garde la connectivité du solide : chaque sommet
//! est déplacé à l'intersection des plans décalés de ses facettes (solution de norme
//! minimale du système `n_i · δ = décalage_i`, exacte pour 1, 2 ou 3 plans
//! indépendants). Un sommet où plus de trois plans se rencontrent n'a en général pas
//! de solution (sommet d'une pyramide) : il est refusé, sauf sur une face courbe
//! facettée où l'écart reste sous la tolérance (cylindres, sphères, tores issus d'une
//! révolution). Un décalage qui ferait se croiser les parois (épaisseur plus grande
//! qu'une partie du solide) est détecté — triangle retourné ou sommet intérieur trop
//! proche d'une autre face — et refusé avec la position du problème : jamais de solide
//! invalide renvoyé.
//!
//! Noms : les faces extérieures gardent leur nom, les parois intérieures s'appellent
//! `<fonction>/offset(<face d'origine>)`.

use crate::csg::{self, CsgTolerances};
use kernel_api::gustave_math::{Point3, Vec3};
use kernel_api::{BooleanKind, FaceRole, KResult, KernelError, Mesh, TopoHistory, TopoId};
use std::collections::{BTreeSet, HashMap};

/// Hollows `mesh` with wall `thickness`, removing `open` faces.
pub(crate) fn shell(
    mesh: &Mesh,
    open: &[TopoId],
    thickness: f64,
    feature: &str,
    tol: CsgTolerances,
) -> KResult<(Mesh, TopoHistory)> {
    if feature.is_empty() {
        return Err(KernelError::InvalidParameter(
            "feature name must not be empty".into(),
        ));
    }
    if !(thickness.is_finite() && thickness > 0.0) {
        return Err(KernelError::InvalidParameter(
            "shell thickness must be positive".into(),
        ));
    }
    let mut open_idx = BTreeSet::new();
    for f in open {
        let i =
            mesh.faces.iter().position(|g| g == f).ok_or_else(|| {
                KernelError::InvalidParameter(format!("the solid has no face `{f}`"))
            })?;
        open_idx.insert(i as u32);
    }
    let used: BTreeSet<u32> = mesh.face_ids.iter().copied().collect();
    if used.iter().all(|f| open_idx.contains(f)) {
        return Err(KernelError::InvalidParameter(
            "every face of the solid would be removed".into(),
        ));
    }
    let t = thickness;
    // Open faces move outwards by this margin, so the inner solid crosses them.
    let margin = t;
    let shift = |tri: usize| -> f64 {
        if open_idx.contains(&mesh.face_ids[tri]) {
            margin
        } else {
            -t
        }
    };
    // Incident triangles of every vertex.
    let nv = mesh.positions.len();
    let mut incident: Vec<Vec<u32>> = vec![Vec::new(); nv];
    for (ti, tri) in mesh.triangles.iter().enumerate() {
        for &v in tri {
            incident[v as usize].push(ti as u32);
        }
    }
    // Faceted curved faces: accept a small inconsistency of the offset planes.
    let residual_tol = (0.01 * t).clamp(1e-9, 0.01);
    let mut inner_pos = mesh.positions.clone();
    for (v, tris) in incident.iter().enumerate() {
        if tris.is_empty() {
            continue;
        }
        let mut planes: Vec<(Vec3, f64)> = Vec::new();
        for &ti in tris {
            let n = mesh.normals[ti as usize];
            if n.length() < 0.5 {
                continue; // degenerate triangle
            }
            let s = shift(ti as usize);
            match planes.iter().find(|(m, _)| m.dot(n) > 1.0 - 1e-12) {
                Some((_, s2)) if (s2 - s).abs() > 1e-12 => {
                    return Err(KernelError::InvalidParameter(format!(
                        "an open face is coplanar with a closed face at {} (remove both \
                         or neither)",
                        fmt_point(mesh.positions[v])
                    )));
                }
                Some(_) => {}
                None => planes.push((n, s)),
            }
        }
        let delta = min_norm_solution(&planes);
        let worst = planes
            .iter()
            .map(|(n, s)| (n.dot(delta) - s).abs())
            .fold(0.0, f64::max);
        if worst > residual_tol {
            return Err(KernelError::unsupported(
                crate::BACKEND_NAME,
                format!(
                    "shell at {}: {} faces meet at this vertex and their offsets do not \
                     meet at a point (pointed vertex)",
                    fmt_point(mesh.positions[v]),
                    planes.len()
                ),
            ));
        }
        inner_pos[v] = mesh.positions[v] + delta;
    }
    // Inner mesh: same connectivity, faces renamed `offset(<face>)`.
    let faces: Vec<TopoId> = mesh
        .faces
        .iter()
        .map(|f| {
            TopoId::new(
                feature,
                FaceRole::Offset {
                    original: Box::new(f.clone()),
                },
            )
        })
        .collect();
    let inner = Mesh::new(
        inner_pos,
        mesh.triangles.clone(),
        mesh.face_ids.clone(),
        faces,
    )?;
    let too_thick = |p: Point3| {
        KernelError::InvalidParameter(format!(
            "the shell thickness {t} mm is too large near {}: the inner walls would cross",
            fmt_point(p)
        ))
    };
    for (ti, (n0, n1)) in mesh.normals.iter().zip(&inner.normals).enumerate() {
        if n0.length() > 0.5 && n0.dot(*n1) <= 1e-6 {
            return Err(too_thick(inner.triangle(ti)[0]));
        }
    }
    check_clearance(mesh, &inner, &incident, &open_idx, t, residual_tol).map_err(too_thick)?;
    let (result, _) = csg::boolean(mesh, &inner, BooleanKind::Difference, feature, tol)?;
    let result = rename(result, feature);
    if !result.is_closed() || result.volume() <= 0.0 {
        return Err(KernelError::BooleanFailed(
            "the hollowed solid is not closed".into(),
        ));
    }
    let present: BTreeSet<&TopoId> = result.faces.iter().collect();
    let mut history = TopoHistory::default();
    // An open face usually survives as the rim of the walls (same name).
    for f in &mesh.faces {
        if present.contains(f) {
            history.modified.push((f.clone(), f.clone()));
        } else {
            history.deleted.push(f.clone());
        }
    }
    history.generated = result
        .faces
        .iter()
        .filter(|f| matches!(f.role, FaceRole::Offset { .. }))
        .cloned()
        .collect();
    Ok((result, history))
}

fn fmt_point(p: Point3) -> String {
    format!("({:.3}, {:.3}, {:.3}) mm", p.x, p.y, p.z)
}

/// Minimum-norm `δ` with `n_i · δ = s_i` (least squares when inconsistent).
fn min_norm_solution(planes: &[(Vec3, f64)]) -> Vec3 {
    let mut m = [[0.0f64; 3]; 3];
    let mut b = [0.0f64; 3];
    for (n, s) in planes {
        let a = [n.x, n.y, n.z];
        for r in 0..3 {
            for c in 0..3 {
                m[r][c] += a[r] * a[c];
            }
            b[r] += s * a[r];
        }
    }
    // Tikhonov regularisation: the null-space components of `b` are zero, so the
    // solution tends to the minimum-norm one.
    let lambda = 1e-13;
    for (r, row) in m.iter_mut().enumerate() {
        row[r] += lambda;
    }
    solve3(m, b).map_or(Vec3::ZERO, |x| Vec3::new(x[0], x[1], x[2]))
}

/// Gaussian elimination with partial pivoting.
#[allow(clippy::needless_range_loop)] // élimination de Gauss : indices explicites plus lisibles
fn solve3(mut m: [[f64; 3]; 3], mut b: [f64; 3]) -> Option<[f64; 3]> {
    for col in 0..3 {
        let piv = (col..3).max_by(|&i, &j| m[i][col].abs().total_cmp(&m[j][col].abs()))?;
        if m[piv][col].abs() < 1e-300 {
            return None;
        }
        m.swap(col, piv);
        b.swap(col, piv);
        for r in col + 1..3 {
            let f = m[r][col] / m[col][col];
            for c in col..3 {
                m[r][c] -= f * m[col][c];
            }
            b[r] -= f * b[col];
        }
    }
    let mut x = [0.0; 3];
    for r in (0..3).rev() {
        let mut acc = b[r];
        for c in r + 1..3 {
            acc -= m[r][c] * x[c];
        }
        x[r] = acc / m[r][r];
    }
    Some(x)
}

/// Every inner vertex not on an open face stays at least `t` away from the outer
/// surface (minus the tolerance); returns the offending position otherwise.
fn check_clearance(
    outer: &Mesh,
    inner: &Mesh,
    incident: &[Vec<u32>],
    open: &BTreeSet<u32>,
    t: f64,
    tol: f64,
) -> Result<(), Point3> {
    let min_d = t - tol - 1e-9 * t.max(1.0);
    let tris: Vec<([Point3; 3], Point3, Point3)> = (0..outer.triangles.len())
        .filter(|&i| !open.contains(&outer.face_ids[i]))
        .map(|i| {
            let p = outer.triangle(i);
            let lo = Point3::new(
                p[0].x.min(p[1].x).min(p[2].x),
                p[0].y.min(p[1].y).min(p[2].y),
                p[0].z.min(p[1].z).min(p[2].z),
            );
            let hi = Point3::new(
                p[0].x.max(p[1].x).max(p[2].x),
                p[0].y.max(p[1].y).max(p[2].y),
                p[0].z.max(p[1].z).max(p[2].z),
            );
            (p, lo, hi)
        })
        .collect();
    for (v, inc) in incident.iter().enumerate() {
        if inc.is_empty()
            || inc
                .iter()
                .any(|&ti| open.contains(&outer.face_ids[ti as usize]))
        {
            continue;
        }
        let q = inner.positions[v];
        for (p, lo, hi) in &tris {
            // Bounding-box rejection.
            if q.x < lo.x - min_d
                || q.x > hi.x + min_d
                || q.y < lo.y - min_d
                || q.y > hi.y + min_d
                || q.z < lo.z - min_d
                || q.z > hi.z + min_d
            {
                continue;
            }
            if closest_on_triangle(q, p).distance(q) < min_d {
                return Err(q);
            }
        }
    }
    Ok(())
}

/// Closest point of triangle `t` to `p` (Ericson, *Real-Time Collision Detection*).
fn closest_on_triangle(p: Point3, t: &[Point3; 3]) -> Point3 {
    let [a, b, c] = *t;
    let ab = b - a;
    let ac = c - a;
    let ap = p - a;
    let d1 = ab.dot(ap);
    let d2 = ac.dot(ap);
    if d1 <= 0.0 && d2 <= 0.0 {
        return a;
    }
    let bp = p - b;
    let d3 = ab.dot(bp);
    let d4 = ac.dot(bp);
    if d3 >= 0.0 && d4 <= d3 {
        return b;
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        return a + ab * (d1 / (d1 - d3));
    }
    let cp = p - c;
    let d5 = ab.dot(cp);
    let d6 = ac.dot(cp);
    if d6 >= 0.0 && d5 <= d6 {
        return c;
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        return a + ac * (d2 / (d2 - d6));
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        return b + (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6)));
    }
    let denom = 1.0 / (va + vb + vc);
    a + ab * (vb * denom) + ac * (vc * denom)
}

/// Removes the `in<k>(…)` wrappers added by the shell's own boolean (outer faces keep
/// their names, inner walls are `offset(…)`).
fn rename(mut m: Mesh, feature: &str) -> Mesh {
    let mut table: Vec<TopoId> = Vec::new();
    let mut index: HashMap<TopoId, u32> = HashMap::new();
    let remap: Vec<u32> = m
        .faces
        .iter()
        .map(|f| {
            let u = f.unwrapped_from(feature);
            *index.entry(u.clone()).or_insert_with(|| {
                table.push(u);
                table.len() as u32 - 1
            })
        })
        .collect();
    for f in &mut m.face_ids {
        *f = remap[*f as usize];
    }
    m.faces = table;
    m
}
