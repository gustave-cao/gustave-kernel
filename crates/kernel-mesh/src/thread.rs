//! Helical sweep of a thread profile (modelled threads), entry chamfer ring and the
//! geometric helpers used to verify threads (axial sections, point classification).
//!
//! Conception (français) : le noyau balaie un **profil plan fermé** donné dans le
//! demi-plan axial `(dz, dr)` — l'espace entre deux filets, construit par l'appelant à
//! partir du profil de base exact de la norme — le long d'une hélice cylindrique ou
//! conique : la bissectrice du profil reste perpendiculaire à l'axe et le pas se mesure
//! le long de l'axe (ISO 7-1, ASME B1.20.1). Le rayon d'un point du profil vaut
//! `radius + taper × z + dr + décalage de dégagement`, `z` étant sa position axiale :
//! sur un cône le profil suit la conicité sans se déformer. Multi-filets : une spire par
//! filet, décalées de `2π / n` ; à gauche : l'angle décroît quand `z` croît. Le
//! dégagement (cône d'évanouissement) décale radialement le profil, linéairement,
//! jusqu'à ce qu'il sorte de la matière : l'outil reste une spire valide qui quitte la
//! pièce sans face tangente.
//!
//! Discrétisation : un nombre de segments par tour tel que la flèche reste sous la
//! tolérance de corde au plus grand rayon, avec un minimum par tour ; tout est calculé
//! dans un ordre fixe (résultat identique bit à bit). L'outil est ensuite combiné au
//! corps par un booléen BSP ordinaire : pour qu'il soit robuste, l'outil dépasse la
//! face filetée d'une marge (pas de face coïncidente), commence un pas avant
//! l'extrémité libre et se termine dans le vide (dégagement) ou par une face
//! d'extrémité franche.

use crate::MeshSolid;
use crate::triangulate::triangulate;
use kernel_api::gustave_math::{Point2, Point3, Vec3};
use kernel_api::{FaceRole, KResult, KernelError, Mesh, ThreadPart, TopoId};
use std::f64::consts::TAU;

/// One vertex of a thread profile, with the part naming the edge to the next vertex.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ProfilePoint {
    /// Axial offset from the helix point (mm).
    pub dz: f64,
    /// Radial offset from the reference radius (mm).
    pub dr: f64,
    /// Part of the face swept by the edge starting at this point.
    pub part: ThreadPart,
}

/// Parameters of [`helical_sweep`].
#[derive(Debug, Clone, PartialEq)]
pub struct HelicalSweep {
    /// Feature naming the faces (`<feature>/flank[+]`…).
    pub feature: String,
    /// A point of the axis (axial coordinate 0).
    pub origin: Point3,
    /// Axis direction (the thread runs towards +axis).
    pub axis: Vec3,
    /// Direction of angle 0 (perpendicular to the axis).
    pub x_dir: Vec3,
    /// Axial position of the helix at the start of the sweep.
    pub z_start: f64,
    /// Axial position of the helix at the end of the sweep (`> z_start`).
    pub z_end: f64,
    /// Pitch (axial distance between adjacent threads).
    pub pitch: f64,
    /// Number of starts (lead = pitch × starts).
    pub starts: u32,
    /// Left-hand helix.
    pub left_hand: bool,
    /// Reference radius at axial coordinate 0.
    pub radius: f64,
    /// Radius change per unit axial length (0 = cylinder; 1:16 on the diameter =
    /// 1/32).
    pub taper: f64,
    /// Closed profile (at least 3 points, axial extent below the pitch).
    pub profile: Vec<ProfilePoint>,
    /// Runout: radial shift growing linearly from 0 at axial position `.0` to `.1` at
    /// `z_end` (outwards > 0).
    pub runout: Option<(f64, f64)>,
    /// Maximum chordal deviation (mm).
    pub chord_tolerance: f64,
    /// Minimum number of segments per turn.
    pub min_segments_per_turn: u32,
}

/// Face table deduplicating names (insertion order, deterministic).
#[derive(Default)]
struct FaceTable(Vec<TopoId>);

impl FaceTable {
    fn id(&mut self, t: TopoId) -> u32 {
        match self.0.iter().position(|f| *f == t) {
            Some(i) => i as u32,
            None => {
                self.0.push(t);
                (self.0.len() - 1) as u32
            }
        }
    }
}

fn invalid(m: impl Into<String>) -> KernelError {
    KernelError::InvalidParameter(m.into())
}

/// Segments per turn for a radius and a chordal tolerance.
pub fn segments_per_turn(radius: f64, chord: f64, min: u32) -> u32 {
    let ratio = (1.0 - chord / radius.max(1e-9)).clamp(-1.0, 1.0);
    let step = 2.0 * ratio.acos();
    let n = if step > 1e-9 {
        (TAU / step).ceil() as u32
    } else {
        min
    };
    n.max(min).max(3)
}

/// Sweeps the profile along the helix (one coil per start) into a closed mesh.
pub fn helical_sweep(p: &HelicalSweep) -> KResult<MeshSolid> {
    if p.feature.is_empty() {
        return Err(invalid("feature name must not be empty"));
    }
    let axis = p
        .axis
        .normalized()
        .ok_or_else(|| invalid("thread axis has zero length"))?;
    let x = (p.x_dir - axis * p.x_dir.dot(axis))
        .normalized()
        .ok_or_else(|| invalid("reference direction is parallel to the axis"))?;
    let y = axis.cross(x);
    if !(p.pitch.is_finite() && p.pitch > 0.0) {
        return Err(invalid("pitch must be positive"));
    }
    if p.starts == 0 || p.starts > 16 {
        return Err(invalid("starts must be between 1 and 16"));
    }
    if p.z_end.partial_cmp(&p.z_start) != Some(std::cmp::Ordering::Greater) {
        return Err(invalid("the thread has no length"));
    }
    if p.profile.len() < 3 {
        return Err(invalid("the thread profile needs at least 3 points"));
    }
    let (zmin, zmax) = p
        .profile
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), q| {
            (a.min(q.dz), b.max(q.dz))
        });
    if zmax - zmin >= p.pitch - 1e-9 {
        return Err(invalid(
            "the thread profile is wider than the pitch (adjacent turns would overlap)",
        ));
    }
    let lead = p.pitch * f64::from(p.starts);
    let shift = |zc: f64| match p.runout {
        Some((z0, s)) if zc > z0 && p.z_end > z0 => s * ((zc - z0) / (p.z_end - z0)).min(1.0),
        _ => 0.0,
    };
    let radius_at = |zc: f64, q: &ProfilePoint| p.radius + p.taper * (zc + q.dz) + q.dr + shift(zc);
    // Rayon maximal (discrétisation) et rayon minimal (validité).
    let mut rmax: f64 = 0.0;
    let mut rmin = f64::INFINITY;
    for zc in [p.z_start, p.z_end] {
        for q in &p.profile {
            let r = radius_at(zc, q);
            rmax = rmax.max(r);
            rmin = rmin.min(r);
        }
    }
    if let Some((z0, _)) = p.runout
        && z0 > p.z_start
        && z0 < p.z_end
    {
        for q in &p.profile {
            let r = radius_at(z0, q);
            rmax = rmax.max(r);
            rmin = rmin.min(r);
        }
    }
    if rmin.partial_cmp(&1e-6) != Some(std::cmp::Ordering::Greater) {
        return Err(invalid("the thread profile crosses the axis"));
    }
    let per_turn = segments_per_turn(rmax, p.chord_tolerance, p.min_segments_per_turn);
    let turns = (p.z_end - p.z_start) / lead;
    let steps = ((turns * f64::from(per_turn)).ceil() as usize).max(1);
    if steps
        .saturating_mul(p.profile.len())
        .saturating_mul(f64::from(p.starts) as usize)
        > 4_000_000
    {
        return Err(invalid(
            "the thread would need too many triangles (raise the chordal tolerance)",
        ));
    }
    let total = turns * TAU;
    let sign = if p.left_hand { -1.0 } else { 1.0 };
    let np = p.profile.len();
    // Triangulation des faces d'extrémité dans le plan du profil.
    let poly: Vec<Point2> = p.profile.iter().map(|q| Point2::new(q.dz, q.dr)).collect();
    let cap = triangulate(&poly, &[])
        .map_err(|_| invalid("the thread profile is not a simple polygon"))?;
    let mut faces = FaceTable::default();
    let mut positions: Vec<Point3> = Vec::with_capacity((steps + 1) * np * p.starts as usize);
    let mut triangles: Vec<[u32; 3]> = Vec::new();
    let mut face_ids: Vec<u32> = Vec::new();
    let runout_id = faces.id(TopoId::new(
        &p.feature,
        FaceRole::Thread {
            part: ThreadPart::Runout,
        },
    ));
    let part_ids: Vec<u32> = p
        .profile
        .iter()
        .map(|q| faces.id(TopoId::new(&p.feature, FaceRole::Thread { part: q.part })))
        .collect();
    let mut cap_set: std::collections::BTreeSet<[u32; 3]> = std::collections::BTreeSet::new();
    for s in 0..p.starts {
        let base = positions.len() as u32;
        let theta0 = TAU * f64::from(s) / f64::from(p.starts);
        for j in 0..=steps {
            let t = total * (j as f64) / (steps as f64);
            let zc = p.z_start + (p.z_end - p.z_start) * (j as f64) / (steps as f64);
            let th = theta0 + sign * t;
            let (sn, cs) = th.sin_cos();
            let radial = x * cs + y * sn;
            for q in &p.profile {
                let r = radius_at(zc, q);
                positions.push(p.origin + axis * (zc + q.dz) + radial * r);
            }
        }
        let idx = |j: usize, i: usize| base + (j * np + (i % np)) as u32;
        for j in 0..steps {
            let zc = p.z_start + (p.z_end - p.z_start) * ((j as f64) + 0.5) / (steps as f64);
            let in_runout = p.runout.is_some_and(|(z0, _)| zc > z0);
            for (i, &pid) in part_ids.iter().enumerate() {
                let (a, b, c, d) = (idx(j, i), idx(j, i + 1), idx(j + 1, i + 1), idx(j + 1, i));
                let f = if in_runout { runout_id } else { pid };
                triangles.push([a, b, c]);
                triangles.push([a, c, d]);
                face_ids.push(f);
                face_ids.push(f);
            }
        }
        for t in &cap {
            // Début : orientation inverse de la fin.
            let first = [
                idx(0, t[0] as usize),
                idx(0, t[2] as usize),
                idx(0, t[1] as usize),
            ];
            let last = [
                idx(steps, t[0] as usize),
                idx(steps, t[1] as usize),
                idx(steps, t[2] as usize),
            ];
            for tri in [first, last] {
                triangles.push(tri);
                face_ids.push(runout_id);
                cap_set.insert(tri);
            }
        }
    }
    let mut mesh = Mesh::new(positions, triangles, face_ids, faces.0)?;
    // Faces d'extrémité orientées comme les flancs : leur sens dépend de l'orientation
    // du profil et du sens de l'hélice ; on les retourne si les arêtes se contredisent.
    if mesh.edge_stats().inconsistent > 0 {
        for (t, f) in mesh.triangles.iter_mut().zip(&mesh.face_ids) {
            if *f == runout_id && cap_set.contains(t) {
                t.swap(1, 2);
            }
        }
        mesh.recompute_normals();
    }
    if mesh.volume() < 0.0 {
        mesh.flip();
    }
    // Triangles dégénérés (profil sur l'axe…) : refusés par la validation.
    MeshSolid::from_mesh(mesh)
}

/// Parameters of [`chamfer_ring`].
#[derive(Debug, Clone, PartialEq)]
pub struct ChamferRing {
    /// Feature naming the face (`<feature>/runout`).
    pub feature: String,
    /// A point of the axis on the face plane.
    pub origin: Point3,
    /// Axis direction pointing into the material.
    pub axis: Vec3,
    /// Radius of the threaded face at the face plane.
    pub radius: f64,
    /// Radial depth of the chamfer (towards the axis for an external thread, away
    /// from it for an internal one).
    pub depth: f64,
    /// Axial length of the chamfer.
    pub length: f64,
    /// Internal thread (the chamfer widens the hole).
    pub internal: bool,
    /// Maximum chordal deviation (mm).
    pub chord_tolerance: f64,
}

/// Ring of triangular section removing the entry chamfer of a thread (subtract it from
/// the body before the thread).
pub fn chamfer_ring(c: &ChamferRing) -> KResult<MeshSolid> {
    let axis = c
        .axis
        .normalized()
        .ok_or_else(|| invalid("chamfer axis has zero length"))?;
    if !(c.depth > 0.0 && c.length > 0.0 && c.radius > c.depth) {
        return Err(invalid("chamfer depth and length must be positive"));
    }
    let x = axis
        .any_orthogonal()
        .normalized()
        .ok_or_else(|| invalid("degenerate axis"))?;
    let y = axis.cross(x);
    let m = 0.05 * c.length.max(c.depth);
    // Section (axial, rayon) : triangle débordant de la marge hors matière.
    let sec: [(f64, f64); 3] = if c.internal {
        [
            (-m, c.radius - m),
            (-m, c.radius + c.depth + m * c.depth / c.length),
            (c.length, c.radius - m),
        ]
    } else {
        [
            (-m, c.radius + m),
            (c.length, c.radius + m),
            (-m, c.radius - c.depth - m * c.depth / c.length),
        ]
    };
    let n = segments_per_turn(c.radius + c.depth + m, c.chord_tolerance, 24) as usize;
    let mut positions = Vec::with_capacity(3 * n);
    for k in 0..n {
        let th = TAU * k as f64 / n as f64;
        let (sn, cs) = th.sin_cos();
        let radial = x * cs + y * sn;
        for (z, r) in sec {
            positions.push(c.origin + axis * z + radial * r);
        }
    }
    let mut triangles = Vec::with_capacity(6 * n);
    for k in 0..n {
        let a = 3 * k as u32;
        let b = 3 * ((k + 1) % n) as u32;
        for i in 0..3u32 {
            let i2 = (i + 1) % 3;
            triangles.push([a + i, a + i2, b + i2]);
            triangles.push([a + i, b + i2, b + i]);
        }
    }
    let faces = vec![TopoId::new(
        &c.feature,
        FaceRole::Thread {
            part: ThreadPart::Runout,
        },
    )];
    let face_ids = vec![0; triangles.len()];
    let mut mesh = Mesh::new(positions, triangles, face_ids, faces)?;
    if mesh.volume() < 0.0 {
        mesh.flip();
    }
    MeshSolid::from_mesh(mesh)
}

/// Section of a mesh by the half-plane bounded by the axis and containing `dir`:
/// segments in `(axial, radial)` coordinates.
pub fn axial_section(mesh: &Mesh, origin: Point3, axis: Vec3, dir: Vec3) -> Vec<(Point2, Point2)> {
    let Some(a) = axis.normalized() else {
        return Vec::new();
    };
    let Some(u) = (dir - a * dir.dot(a)).normalized() else {
        return Vec::new();
    };
    // Plan contenant l'axe et u : normale n = a × u ; demi-plan : composante u > 0.
    let n = a.cross(u);
    let mut out = Vec::new();
    for t in 0..mesh.triangles.len() {
        let pts = mesh.triangle(t);
        let d: Vec<f64> = pts.iter().map(|p| (*p - origin).dot(n)).collect();
        let mut cut = Vec::with_capacity(2);
        for i in 0..3 {
            let j = (i + 1) % 3;
            if (d[i] > 0.0) != (d[j] > 0.0) {
                let s = d[i] / (d[i] - d[j]);
                let q = pts[i] + (pts[j] - pts[i]) * s;
                cut.push(q);
            }
        }
        if cut.len() == 2 {
            let to2 = |q: Point3| {
                let v = q - origin;
                Point2::new(v.dot(a), v.dot(u))
            };
            let (p0, p1) = (to2(cut[0]), to2(cut[1]));
            if p0.y > 0.0 && p1.y > 0.0 {
                out.push((p0, p1));
            }
        }
    }
    out
}

/// `true` when `p` lies inside the closed mesh (parity of the crossings of a fixed,
/// skew ray; retried along other directions when the ray grazes an edge).
pub fn point_in_solid(mesh: &Mesh, p: Point3) -> bool {
    const DIRS: [[f64; 3]; 3] = [
        [0.577_215_664_9, 0.301_029_995_9, 0.759_134_589_4],
        [-0.412_310_562_6, 0.836_660_026_5, 0.360_555_127_5],
        [0.267_261_241_9, -0.534_522_483_8, 0.801_783_725_7],
    ];
    let mut votes = 0;
    for d in DIRS {
        let d = Vec3::new(d[0], d[1], d[2]);
        let mut hits = 0u32;
        let mut grazing = false;
        for t in 0..mesh.triangles.len() {
            let [a, b, c] = mesh.triangle(t);
            let e1 = b - a;
            let e2 = c - a;
            let h = d.cross(e2);
            let det = e1.dot(h);
            if det.abs() < 1e-14 {
                continue;
            }
            let f = 1.0 / det;
            let sv = p - a;
            let u = f * sv.dot(h);
            let q = sv.cross(e1);
            let v = f * d.dot(q);
            let tt = f * e2.dot(q);
            if tt <= 0.0 {
                continue;
            }
            let eps = 1e-10;
            if (-eps..=eps).contains(&u) || (-eps..=eps).contains(&v) || (1.0 - u - v).abs() <= eps
            {
                if (-eps..=1.0 + eps).contains(&u) && v >= -eps && u + v <= 1.0 + eps {
                    grazing = true;
                }
                continue;
            }
            if u > 0.0 && v > 0.0 && u + v < 1.0 {
                hits += 1;
            }
        }
        if !grazing {
            return hits % 2 == 1;
        }
        if hits % 2 == 1 {
            votes += 1;
        }
    }
    votes >= 2
}
