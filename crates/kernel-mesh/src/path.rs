//! Sweep of a profile along a path and loft between sections (revue doc 19, R-903).
//!
//! Conception (français) :
//! - **Balayage** : le chemin arrive déjà échantillonné (polyligne dense, l'appelant
//!   découpe lignes et arcs à la tolérance de corde). Le repère du profil est transporté
//!   le long du chemin par la méthode de la **double réflexion** (repère à rotation
//!   minimale, Wang et al. 2008) : pas de torsion parasite, et sur un chemin plan le
//!   repère revient exactement à son départ (chemins fermés). Chaque échantillon porte
//!   un anneau de points du profil ; anneaux reliés en quadrilatères, bouchons
//!   triangulés aux deux bouts (pas de bouchon pour un chemin fermé). Un coude trop
//!   serré pour la taille du profil (anneaux qui se croisent) est refusé.
//! - **Lissage** : chaque section (contour extérieur sans trou) est rééchantillonnée au
//!   même nombre de points, à abscisse curviligne régulière ; le départ de chaque
//!   section est choisi au plus près de la précédente (rotation d'indices qui minimise
//!   la somme des carrés des écarts) et le sens est aligné ; sections voisines reliées
//!   par des faces réglées. Une face latérale par intervalle entre sections.
//!
//! Noms des faces : `StartCap`, `EndCap` ; balayage : `Side { loop, segment }` du
//! segment de profil (comme une extrusion) ; lissage : `Side { 0, i + 1 }` pour
//! l'intervalle `i`.

use crate::triangulate::{TriangulationError, triangulate};
use kernel_api::gustave_math::{Point2, Point3, Vec3};
use kernel_api::{FaceRole, KResult, KernelError, Mesh, Profile, TopoHistory, TopoId};
use std::collections::HashMap;

/// Parameters of a sweep along a path.
#[derive(Debug, Clone, PartialEq)]
pub struct PathSweepParams {
    /// Feature name (first part of the face names).
    pub feature: String,
    /// Path samples (world coordinates), at least two; for a closed path the last point
    /// is **not** repeated.
    pub path: Vec<Point3>,
    /// The path is closed (its end joins its start, tangent-continuous): no caps.
    pub closed: bool,
}

#[derive(Default)]
struct Faces {
    table: Vec<TopoId>,
    index: HashMap<TopoId, u32>,
}

impl Faces {
    fn id(&mut self, t: TopoId) -> u32 {
        if let Some(&i) = self.index.get(&t) {
            return i;
        }
        let i = self.table.len() as u32;
        self.index.insert(t.clone(), i);
        self.table.push(t);
        i
    }
}

fn cap(outer: &[Point2], holes: &[Vec<Point2>]) -> KResult<Vec<[u32; 3]>> {
    triangulate(outer, holes).map_err(|e| match e {
        TriangulationError::TooFewPoints => {
            KernelError::InvalidProfile("outer loop has fewer than 3 points".into())
        }
        TriangulationError::BridgeFailed(h) => {
            KernelError::InvalidProfile(format!("hole {h} could not be triangulated"))
        }
    })
}

fn finish(
    positions: Vec<Point3>,
    triangles: Vec<[u32; 3]>,
    face_ids: Vec<u32>,
    faces: Faces,
) -> KResult<(Mesh, TopoHistory)> {
    let mut mesh = Mesh::new(positions, triangles, face_ids, faces.table.clone())?;
    if mesh.volume() < 0.0 {
        mesh.flip();
    }
    let history = TopoHistory {
        generated: faces.table,
        ..TopoHistory::default()
    };
    Ok((mesh, history))
}

fn reflect(v: Vec3, n: Vec3, c: f64) -> Vec3 {
    v - n * (2.0 / c * n.dot(v))
}

/// Sweeps `profile` along `params.path`.
pub(crate) fn sweep_path(
    profile: &Profile,
    params: &PathSweepParams,
    chord: f64,
) -> KResult<(Mesh, TopoHistory)> {
    if params.feature.is_empty() {
        return Err(KernelError::InvalidParameter(
            "feature name must not be empty".into(),
        ));
    }
    let path = &params.path;
    let closed = params.closed;
    let n = path.len();
    if n < 2 || (closed && n < 3) {
        return Err(KernelError::Degenerate("the path is too short".into()));
    }
    let seg = |i: usize| path[(i + 1) % n] - path[i];
    let nseg = if closed { n } else { n - 1 };
    let mut dirs = Vec::with_capacity(nseg);
    for i in 0..nseg {
        dirs.push(
            seg(i)
                .normalized()
                .ok_or_else(|| KernelError::Degenerate("the path has a zero-length step".into()))?,
        );
    }
    for i in 0..nseg {
        if !closed && i + 1 >= nseg {
            break;
        }
        let (a, b) = (dirs[i], dirs[(i + 1) % nseg]);
        if a.dot(b) < 0.5 {
            return Err(KernelError::InvalidParameter(
                "the path turns too sharply between two samples (it must be tangent-continuous)"
                    .into(),
            ));
        }
    }
    let tangent = |k: usize| -> Vec3 {
        if closed {
            let prev = dirs[(k + nseg - 1) % nseg];
            (prev + dirs[k % nseg])
                .normalized()
                .unwrap_or(dirs[k % nseg])
        } else if k == 0 {
            dirs[0]
        } else if k == n - 1 {
            dirs[nseg - 1]
        } else {
            (dirs[k - 1] + dirs[k]).normalized().unwrap_or(dirs[k])
        }
    };
    let normal = profile.normal();
    let t0 = tangent(0);
    if t0.dot(normal).abs() < 1e-3 {
        return Err(KernelError::InvalidParameter(
            "the path starts along the profile plane (it must cross the profile)".into(),
        ));
    }
    let polys = profile.polygons(chord);
    let mut flat: Vec<Point2> = Vec::new();
    let mut loops: Vec<(usize, usize)> = Vec::new();
    for p in &polys {
        if p.points.len() < 3 {
            return Err(KernelError::InvalidProfile(
                "loop collapses to fewer than 3 points".into(),
            ));
        }
        loops.push((flat.len(), p.points.len()));
        flat.extend_from_slice(&p.points);
    }
    let world: Vec<Point3> = flat.iter().map(|p| profile.to_world(*p)).collect();
    // Repère de départ : r0 dans le plan normal au chemin, s0 = t0 × r0.
    let x = profile.to_world(Point2::new(1.0, 0.0)) - profile.to_world(Point2::ORIGIN);
    let r0 = (x - t0 * x.dot(t0))
        .normalized()
        .or_else(|| {
            let y = profile.to_world(Point2::new(0.0, 1.0)) - profile.to_world(Point2::ORIGIN);
            (y - t0 * y.dot(t0)).normalized()
        })
        .ok_or_else(|| KernelError::Degenerate("no frame at the path start".into()))?;
    let local: Vec<[f64; 3]> = world
        .iter()
        .map(|p| {
            let v = *p - path[0];
            let s0 = t0.cross(r0);
            [v.dot(r0), v.dot(s0), v.dot(t0)]
        })
        .collect();
    // Transport du repère (double réflexion).
    let mut frames: Vec<(Vec3, Vec3)> = Vec::with_capacity(n);
    frames.push((t0, r0));
    for k in 0..n - 1 {
        let (t, r) = frames[k];
        let v1 = path[k + 1] - path[k];
        let c1 = v1.dot(v1);
        let (rl, tl) = (reflect(r, v1, c1), reflect(t, v1, c1));
        let t1 = tangent(k + 1);
        let v2 = t1 - tl;
        let c2 = v2.dot(v2);
        let r1 = if c2 <= 1e-300 {
            rl
        } else {
            reflect(rl, v2, c2)
        };
        frames.push((t1, r1));
    }
    let np = world.len();
    let mut positions: Vec<Point3> = Vec::with_capacity(n * np);
    for (k, (t, r)) in frames.iter().enumerate() {
        let s = t.cross(*r);
        for l in &local {
            positions.push(path[k] + *r * l[0] + s * l[1] + *t * l[2]);
        }
    }
    // Anneaux qui reculent : coude trop serré pour la taille du profil.
    let rings = n;
    let steps = if closed { n } else { n - 1 };
    for k in 0..steps {
        let k1 = (k + 1) % rings;
        let d = dirs[k % nseg];
        for i in 0..np {
            let step = positions[k1 * np + i] - positions[k * np + i];
            if step.dot(d) <= 1e-12 {
                return Err(KernelError::Degenerate(
                    "the profile is too large for a bend of the path (the swept rings cross)"
                        .into(),
                ));
            }
        }
    }
    let vid = |i: usize, k: usize| -> u32 { ((k % rings) * np + i) as u32 };
    let mut faces = Faces::default();
    let mut triangles = Vec::new();
    let mut face_ids = Vec::new();
    if !closed {
        let holes: Vec<Vec<Point2>> = polys[1..].iter().map(|p| p.points.clone()).collect();
        let tris = cap(&polys[0].points, &holes)?;
        let fs = faces.id(TopoId::new(&params.feature, FaceRole::StartCap));
        let fe = faces.id(TopoId::new(&params.feature, FaceRole::EndCap));
        for t in &tris {
            let [a, b, c] = t.map(|i| i as usize);
            triangles.push([vid(a, 0), vid(c, 0), vid(b, 0)]);
            face_ids.push(fs);
            triangles.push([vid(a, n - 1), vid(b, n - 1), vid(c, n - 1)]);
            face_ids.push(fe);
        }
    }
    let plist: Vec<_> = profile.loops().collect();
    for (li, &(off, len)) in loops.iter().enumerate() {
        let lp = plist[li];
        for e in 0..len {
            let (ia, ib) = (off + e, off + (e + 1) % len);
            let sg = &lp.segments[polys[li].edge_segment[e]];
            let f = faces.id(TopoId::new(
                &params.feature,
                FaceRole::Side {
                    loop_index: lp.tag,
                    segment_index: sg.tag,
                },
            ));
            for k in 0..steps {
                let (a0, b0, a1, b1) = (vid(ia, k), vid(ib, k), vid(ia, k + 1), vid(ib, k + 1));
                triangles.push([a0, b0, b1]);
                face_ids.push(f);
                triangles.push([a0, b1, a1]);
                face_ids.push(f);
            }
        }
    }
    finish(positions, triangles, face_ids, faces)
}

/// Resamples a closed polygon to `n` points at regular arc length, from its first point.
fn resample(points: &[Point2], n: usize) -> Vec<Point2> {
    let m = points.len();
    let mut cum = vec![0.0; m + 1];
    for i in 0..m {
        cum[i + 1] = cum[i] + points[i].distance(points[(i + 1) % m]);
    }
    let total = cum[m];
    let mut out = Vec::with_capacity(n);
    let mut j = 0;
    for k in 0..n {
        let s = total * k as f64 / n as f64;
        while j + 1 < m && cum[j + 1] < s {
            j += 1;
        }
        let len = cum[j + 1] - cum[j];
        let t = if len > 0.0 { (s - cum[j]) / len } else { 0.0 };
        out.push(points[j].lerp(points[(j + 1) % m], t.clamp(0.0, 1.0)));
    }
    out
}

/// Lofts between `sections` (in order), each a profile with one outer loop.
pub(crate) fn loft(
    sections: &[Profile],
    feature: &str,
    chord: f64,
) -> KResult<(Mesh, TopoHistory)> {
    if feature.is_empty() {
        return Err(KernelError::InvalidParameter(
            "feature name must not be empty".into(),
        ));
    }
    if sections.len() < 2 {
        return Err(KernelError::InvalidParameter(
            "a loft needs at least two sections".into(),
        ));
    }
    let mut polys = Vec::with_capacity(sections.len());
    for s in sections {
        if !s.holes().is_empty() {
            return Err(KernelError::unsupported(
                crate::BACKEND_NAME,
                "loft sections with holes",
            ));
        }
        let p = s.polygons(chord).into_iter().next().ok_or_else(|| {
            KernelError::InvalidProfile("a loft section has no outer loop".into())
        })?;
        if p.points.len() < 3 {
            return Err(KernelError::InvalidProfile(
                "loop collapses to fewer than 3 points".into(),
            ));
        }
        polys.push(p.points);
    }
    let n = polys.iter().map(Vec::len).max().unwrap_or(3).clamp(16, 720);
    // Sections rééchantillonnées, alignées (sens et départ) sur la précédente.
    let mut rings: Vec<Vec<Point3>> = Vec::with_capacity(sections.len());
    let mut flats: Vec<Vec<Point2>> = Vec::with_capacity(sections.len());
    for (k, s) in sections.iter().enumerate() {
        let mut flat = resample(&polys[k], n);
        if k > 0 && s.normal().dot(sections[0].normal()) < 0.0 {
            flat.reverse();
        }
        let world: Vec<Point3> = flat.iter().map(|p| s.to_world(*p)).collect();
        let (flat, world) = match rings.last() {
            None => (flat, world),
            Some(prev) => {
                let best = (0..n)
                    .map(|off| {
                        let e: f64 = (0..n)
                            .map(|i| {
                                let d = world[(i + off) % n] - prev[i];
                                d.dot(d)
                            })
                            .sum();
                        (e, off)
                    })
                    .min_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)))
                    .map_or(0, |b| b.1);
                (
                    (0..n).map(|i| flat[(i + best) % n]).collect(),
                    (0..n).map(|i| world[(i + best) % n]).collect(),
                )
            }
        };
        flats.push(flat);
        rings.push(world);
    }
    let last = rings.len() - 1;
    let positions: Vec<Point3> = rings.iter().flatten().copied().collect();
    let vid = |i: usize, k: usize| -> u32 { (k * n + i % n) as u32 };
    let mut faces = Faces::default();
    let mut triangles = Vec::new();
    let mut face_ids = Vec::new();
    let fs = faces.id(TopoId::new(feature, FaceRole::StartCap));
    let fe = faces.id(TopoId::new(feature, FaceRole::EndCap));
    // Bouchons : triangulés dans le plan de leur section (sens rétabli au besoin).
    for (k, f) in [(0usize, fs), (last, fe)] {
        let mut pts = flats[k].clone();
        let reversed = kernel_api::polygon_signed_area(&pts) < 0.0;
        if reversed {
            pts.reverse();
        }
        let tris = cap(&pts, &[])?;
        for t in &tris {
            let mut idx = t.map(|i| i as usize);
            if reversed {
                idx = idx.map(|i| n - 1 - i);
            }
            let [a, b, c] = idx;
            if k == 0 {
                triangles.push([vid(a, k), vid(c, k), vid(b, k)]);
            } else {
                triangles.push([vid(a, k), vid(b, k), vid(c, k)]);
            }
            face_ids.push(f);
        }
    }
    for k in 0..last {
        let f = faces.id(TopoId::new(
            feature,
            FaceRole::Side {
                loop_index: 0,
                segment_index: k as u32 + 1,
            },
        ));
        for i in 0..n {
            let (a0, b0, a1, b1) = (vid(i, k), vid(i + 1, k), vid(i, k + 1), vid(i + 1, k + 1));
            triangles.push([a0, b0, b1]);
            face_ids.push(f);
            triangles.push([a0, b1, a1]);
            face_ids.push(f);
        }
    }
    finish(positions, triangles, face_ids, faces)
}

#[cfg(test)]
mod tests {
    use super::*;
    use kernel_api::gustave_math::Transform3;

    fn square(frame: Transform3, half: f64) -> Profile {
        Profile::rectangle(frame, -half, -half, 2.0 * half, 2.0 * half).expect("square")
    }

    #[test]
    fn straight_sweep_is_an_extrusion() {
        let p = square(Transform3::IDENTITY, 1.0);
        let params = PathSweepParams {
            feature: "S".into(),
            path: vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 0.0, 10.0)],
            closed: false,
        };
        let (m, _) = sweep_path(&p, &params, 0.01).expect("sweep");
        assert!((m.volume() - 40.0).abs() < 1e-9, "{}", m.volume());
    }

    #[test]
    fn quarter_bend_follows_pappus() {
        // Carré 2 × 2 centré sur un arc de rayon 10 (quart de tour) : V = A · L.
        let frame = Transform3::rotation(Vec3::new(1.0, 0.0, 0.0), -std::f64::consts::FRAC_PI_2)
            .then(&Transform3::translation(Vec3::new(10.0, 0.0, 0.0)));
        let p = square(frame, 1.0);
        let steps = 200;
        let path: Vec<Point3> = (0..=steps)
            .map(|i| {
                let a = std::f64::consts::FRAC_PI_2 * i as f64 / steps as f64;
                Point3::new(10.0 * a.cos(), 10.0 * a.sin(), 0.0)
            })
            .collect();
        let params = PathSweepParams {
            feature: "S".into(),
            path,
            closed: false,
        };
        let (m, _) = sweep_path(&p, &params, 0.01).expect("sweep");
        let exact = 4.0 * 10.0 * std::f64::consts::FRAC_PI_2;
        assert!(
            (m.volume() - exact).abs() / exact < 1e-3,
            "{} {exact}",
            m.volume()
        );
        // Coude trop serré : refusé.
        let tight = PathSweepParams {
            feature: "S".into(),
            path: (0..=steps)
                .map(|i| {
                    let a = std::f64::consts::FRAC_PI_2 * i as f64 / steps as f64;
                    Point3::new(10.0 + 0.5 * (a.cos() - 1.0), 0.5 * a.sin(), 0.0)
                })
                .collect(),
            closed: false,
        };
        assert!(sweep_path(&p, &tight, 0.01).is_err());
    }

    #[test]
    fn loft_between_two_squares_is_a_frustum() {
        let a = square(Transform3::IDENTITY, 2.0);
        let b = square(Transform3::translation(Vec3::new(0.0, 0.0, 6.0)), 1.0);
        let (m, _) = loft(&[a, b], "L", 0.01).expect("loft");
        // Tronc de pyramide : h/3 (A1 + A2 + √(A1·A2)).
        let exact = 6.0 / 3.0 * (16.0 + 4.0 + 8.0);
        assert!((m.volume() - exact).abs() < 1e-6, "{} {exact}", m.volume());
    }
}
