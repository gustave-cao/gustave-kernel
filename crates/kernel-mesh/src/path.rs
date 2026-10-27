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
//! - **Lissage** (R-1801) : chaque section (contour extérieur sans trou) garde ses
//!   sommets exacts (coins, raccords ligne/arc) et reçoit un paramètre dans [0, 1) :
//!   segment à segment quand toutes les sections ont le même nombre de segments, à
//!   abscisse curviligne sinon. Le sens est aligné et le départ de chaque section est
//!   choisi au plus près de la précédente (somme des carrés des écarts). Les anneaux
//!   sont échantillonnés à la réunion des paramètres de toutes les sections, puis reliés
//!   par des faces réglées, subdivisées par des anneaux intermédiaires pour que chaque
//!   quadrilatère (gauche) se plie peu. Une face latérale par intervalle entre sections.
//!
//! Noms des faces : `StartCap`, `EndCap` ; balayage : `Side { loop, segment }` du
//! segment de profil (comme une extrusion) ; lissage : `Side { 0, i + 1 }` pour
//! l'intervalle `i`.

use crate::triangulate::{TriangulationError, triangulate_with_tolerance};
use kernel_api::gustave_math::{Point2, Point3, Vec3};
use kernel_api::{FaceRole, KResult, KernelError, LoopPolygon, Mesh, Profile, TopoHistory, TopoId};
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

fn cap(outer: &[Point2], holes: &[Vec<Point2>], flat_tol: f64) -> KResult<Vec<[u32; 3]>> {
    triangulate_with_tolerance(outer, holes, flat_tol).map_err(|e| match e {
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
        let tris = cap(&polys[0].points, &holes, 0.0)?;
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

/// Parameter gap under which two section parameters are the same point of the
/// correspondence (and a parameter snaps to a section's own vertex).
const PARAM_EPS: f64 = 1e-9;

/// Uniform parameters used to score a start choice between two sections.
const SCORE_SAMPLES: usize = 64;

/// A loft section ready for matching: its polygon (exact vertices, corners included) in
/// the section plane and in world coordinates, and its edge lengths.
struct LoftSection {
    flat: Vec<Point2>,
    world: Vec<Point3>,
    /// Index of the segment run each edge `i → i + 1` belongs to (0, 1, …).
    run: Vec<usize>,
    /// Number of segment runs (segments that survived the polygonization).
    runs: usize,
    /// Cumulative arc length at each vertex (`cum[m]` is the perimeter).
    cum: Vec<f64>,
}

/// Correspondence of a section: `(parameter in [0, 1), vertex index)` in increasing
/// parameter order, the first one at parameter 0.
type Order = Vec<(f64, usize)>;

/// A point of a section: `(vertex a, vertex b, t)` on the edge `a → b` (`a == b` for a
/// vertex of the section itself).
type Along = (usize, usize, f64);

impl LoftSection {
    fn new(profile: &Profile, poly: LoopPolygon, reverse: bool) -> Self {
        let m = poly.points.len();
        let (flat, edge_segment) = if reverse {
            // Arête i du contour inversé = arête (m − 2 − i) mod m de l'original.
            let flat: Vec<Point2> = poly.points.iter().rev().copied().collect();
            let es: Vec<usize> = (0..m)
                .map(|i| poly.edge_segment[(2 * m - 2 - i) % m])
                .collect();
            (flat, es)
        } else {
            (poly.points, poly.edge_segment)
        };
        let world = flat.iter().map(|p| profile.to_world(*p)).collect();
        // Suites d'arêtes issues du même segment, numérotées depuis la première arête
        // du contour (une suite coupée par le départ du contour est recollée).
        let mut run = vec![0usize; m];
        let mut runs = 1;
        for i in 1..m {
            if edge_segment[i] != edge_segment[i - 1] {
                runs += 1;
            }
            run[i] = runs - 1;
        }
        if runs > 1 && edge_segment[m - 1] == edge_segment[0] {
            runs -= 1;
            for r in run.iter_mut().filter(|r| **r == runs) {
                *r = 0;
            }
        }
        let mut cum = vec![0.0; m + 1];
        for i in 0..m {
            cum[i + 1] = cum[i] + flat[i].distance(flat[(i + 1) % m]);
        }
        Self {
            flat,
            world,
            run,
            runs,
            cum,
        }
    }

    fn len(&self) -> usize {
        self.flat.len()
    }

    /// Arc-length correspondence starting at vertex `start`.
    fn by_length(&self, start: usize) -> Order {
        let m = self.len();
        let total = self.cum[m];
        (0..m)
            .map(|k| {
                let i = (start + k) % m;
                let s = if i >= start {
                    self.cum[i] - self.cum[start]
                } else {
                    self.cum[i] + total - self.cum[start]
                };
                (s / total, i)
            })
            .collect()
    }

    /// Segment-to-segment correspondence: run `(r + j) mod runs` spans the parameters
    /// `[j, j + 1] / runs`, by arc length inside the run.
    fn by_segment(&self, r: usize) -> Order {
        let m = self.len();
        let runs = self.runs;
        let mut length = vec![0.0; runs];
        for i in 0..m {
            length[self.run[i]] += self.cum[i + 1] - self.cum[i];
        }
        // Premier sommet de la suite r (la suite 0 peut commencer en fin de contour).
        let first = (0..m)
            .find(|&i| self.run[i] == r && self.run[(i + m - 1) % m] != r)
            .unwrap_or(0);
        let mut out = Vec::with_capacity(m);
        let mut along = 0.0;
        for k in 0..m {
            let i = (first + k) % m;
            let q = self.run[i];
            if k > 0 && q != self.run[(i + m - 1) % m] {
                along = 0.0;
            }
            let slot = ((q + runs - r) % runs) as f64;
            let f = if length[q] > 0.0 {
                along / length[q]
            } else {
                0.0
            };
            out.push(((slot + f) / runs as f64, i));
            along += self.cum[i + 1] - self.cum[i];
        }
        out
    }

    /// Points at the sorted parameters `us` along the correspondence `order`: the exact
    /// vertex where a parameter meets one, a point of the edge otherwise.
    fn sample(&self, order: &Order, us: &[f64]) -> Vec<Along> {
        let m = order.len();
        let mut j = 0;
        us.iter()
            .map(|&u| {
                while j + 1 < m && order[j + 1].0 <= u + PARAM_EPS {
                    j += 1;
                }
                let (p0, a) = order[j];
                let (p1, b) = if j + 1 < m {
                    order[j + 1]
                } else {
                    (1.0, order[0].1)
                };
                if u - p0 <= PARAM_EPS {
                    (a, a, 0.0)
                } else if p1 - u <= PARAM_EPS {
                    (b, b, 0.0)
                } else {
                    (a, b, (u - p0) / (p1 - p0))
                }
            })
            .collect()
    }

    fn world_at(&self, s: Along) -> Point3 {
        if s.0 == s.1 {
            self.world[s.0]
        } else {
            self.world[s.0].lerp(self.world[s.1], s.2)
        }
    }

    fn flat_at(&self, s: Along) -> Point2 {
        if s.0 == s.1 {
            self.flat[s.0]
        } else {
            self.flat[s.0].lerp(self.flat[s.1], s.2)
        }
    }
}

/// Largest fold aimed for between the two triangles of a side quadrilateral.
const MAX_FOLD_DEG: f64 = 3.0;

/// Upper bound of the rings inserted between two sections.
const MAX_STEPS: usize = 64;

/// Number of ring intervals between two matched rings so that the twist of each
/// quadrilateral (its non-planarity) folds it by at most about [`MAX_FOLD_DEG`].
///
/// Conception (français) : le quadrilatère `a0 b0 b1 a1` est un morceau de surface
/// réglée ; son gauchissement est la composante normale de `(b1 − a1) − (b0 − a0)`.
/// Découpé en `s` tranches le long des génératrices, ce gauchissement est divisé par
/// `s`, et l'angle de pli entre ses deux triangles vaut environ gauchissement / (s ·
/// largeur). Un quadrilatère plan (tronc de pyramide) ne demande aucune tranche.
fn loft_steps(r0: &[Point3], r1: &[Point3]) -> usize {
    let n = r0.len();
    let fold = MAX_FOLD_DEG.to_radians();
    let mut need = 1.0f64;
    for i in 0..n {
        let j = (i + 1) % n;
        let (e0, e1) = (r0[j] - r0[i], r1[j] - r1[i]);
        let along = (r1[i] - r0[i]) + (r1[j] - r0[j]);
        let Some(normal) = (e0 + e1).cross(along).normalized() else {
            continue;
        };
        let width = e0.length().max(e1.length());
        if width > 0.0 {
            need = need.max((e1 - e0).dot(normal).abs() / (width * fold));
        }
    }
    let mut steps = if need.is_finite() {
        (need.ceil() as usize).clamp(1, MAX_STEPS)
    } else {
        MAX_STEPS
    };
    // L'estimation est approchée : contrôle sur les plis réels, raffinement au besoin.
    loop {
        let worst = worst_fold(r0, r1, steps);
        if worst <= fold || steps >= MAX_STEPS {
            return steps;
        }
        let grow = (steps as f64 * worst / fold).ceil() as usize;
        steps = grow.clamp(steps + 1, MAX_STEPS);
    }
}

/// Splits the quadrilateral `a0 b0 b1 a1` (rings `0` then `1`) by its shorter
/// diagonal; returns the two triangles.
fn split_quad(a0: u32, b0: u32, a1: u32, b1: u32, p: impl Fn(u32) -> Point3) -> [[u32; 3]; 2] {
    if (p(b0) - p(a1)).length_squared() < (p(b1) - p(a0)).length_squared() {
        [[a0, b0, a1], [b0, b1, a1]]
    } else {
        [[a0, b0, b1], [a0, b1, a1]]
    }
}

/// Largest angle (radians) between the two triangles of a side quadrilateral when
/// `r0 → r1` is cut into `steps` slices.
fn worst_fold(r0: &[Point3], r1: &[Point3], steps: usize) -> f64 {
    let n = r0.len();
    let mut worst = 0.0f64;
    for j in 0..steps {
        let (t0, t1) = (j as f64 / steps as f64, (j + 1) as f64 / steps as f64);
        for i in 0..n {
            let k = (i + 1) % n;
            let pts = [
                r0[i].lerp(r1[i], t0),
                r0[k].lerp(r1[k], t0),
                r0[i].lerp(r1[i], t1),
                r0[k].lerp(r1[k], t1),
            ];
            let p = |v: u32| pts[v as usize];
            let normal = |t: [u32; 3]| (p(t[1]) - p(t[0])).cross(p(t[2]) - p(t[0])).normalized();
            let [ta, tb] = split_quad(0, 1, 2, 3, p);
            if let (Some(na), Some(nb)) = (normal(ta), normal(tb)) {
                worst = worst.max(na.dot(nb).clamp(-1.0, 1.0).acos());
            }
        }
    }
    worst
}

/// Sum of squared distances between two sections at uniform parameters.
fn order_cost(a: &LoftSection, oa: &Order, b: &LoftSection, ob: &Order) -> f64 {
    let us: Vec<f64> = (0..SCORE_SAMPLES)
        .map(|j| j as f64 / SCORE_SAMPLES as f64)
        .collect();
    a.sample(oa, &us)
        .into_iter()
        .zip(b.sample(ob, &us))
        .map(|(sa, sb)| {
            let d = a.world_at(sa) - b.world_at(sb);
            d.dot(d)
        })
        .sum()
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
    let mut secs = Vec::with_capacity(sections.len());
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
        let reverse = s.normal().dot(sections[0].normal()) < 0.0;
        secs.push(LoftSection::new(s, p, reverse));
    }
    // Correspondance entre sections (revue doc 19, R-1801) : segment à segment quand
    // toutes les sections ont le même nombre de segments, sinon à abscisse curviligne ;
    // départ choisi au plus près de la section précédente.
    let by_segment = secs[0].runs > 1 && secs.iter().all(|s| s.runs == secs[0].runs);
    let mut orders: Vec<Order> = Vec::with_capacity(secs.len());
    for (k, s) in secs.iter().enumerate() {
        let candidates = if by_segment { s.runs } else { s.len() };
        let make = |c: usize| {
            if by_segment {
                s.by_segment(c)
            } else {
                s.by_length(c)
            }
        };
        let order = match orders.last() {
            None => make(0),
            Some(prev) => (0..candidates)
                .map(|c| {
                    let o = make(c);
                    (order_cost(s, &o, &secs[k - 1], prev), c, o)
                })
                .min_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)))
                .map(|(_, _, o)| o)
                .unwrap_or_else(|| make(0)),
        };
        orders.push(order);
    }
    // Paramètres communs : réunion des sommets de toutes les sections, pour que chaque
    // coin et chaque point de raccord de chaque section soit un sommet du maillage.
    let mut us: Vec<f64> = orders.iter().flatten().map(|&(u, _)| u).collect();
    us.sort_by(f64::total_cmp);
    let mut common: Vec<f64> = Vec::with_capacity(us.len());
    for u in us {
        let fresh = common.last().is_none_or(|&l| u - l > PARAM_EPS);
        if fresh && 1.0 - u > PARAM_EPS {
            common.push(u);
        }
    }
    let n = common.len();
    let mut rings: Vec<Vec<Point3>> = Vec::with_capacity(secs.len());
    let mut flats: Vec<Vec<Point2>> = Vec::with_capacity(secs.len());
    for (s, o) in secs.iter().zip(&orders) {
        let at = s.sample(o, &common);
        rings.push(at.iter().map(|&x| s.world_at(x)).collect());
        flats.push(at.iter().map(|&x| s.flat_at(x)).collect());
    }
    // Anneaux intermédiaires (R-1801) : entre deux sections, la surface réglée est
    // gauche (ses génératrices tournent) ; sans subdivision, chaque quadrilatère allant
    // d'une section à l'autre se pliait en deux triangles très différents (stries).
    let mut all: Vec<Vec<Point3>> = vec![rings[0].clone()];
    let mut section_ring = vec![0usize];
    for k in 0..rings.len() - 1 {
        let (r0, r1) = (&rings[k], &rings[k + 1]);
        let steps = loft_steps(r0, r1);
        for j in 1..steps {
            let t = j as f64 / steps as f64;
            all.push(r0.iter().zip(r1).map(|(a, b)| a.lerp(*b, t)).collect());
        }
        all.push(r1.clone());
        section_ring.push(all.len() - 1);
    }
    let last = all.len() - 1;
    let positions: Vec<Point3> = all.iter().flatten().copied().collect();
    let vid = |i: usize, k: usize| -> u32 { (k * n + i % n) as u32 };
    let mut faces = Faces::default();
    let mut triangles = Vec::new();
    let mut face_ids = Vec::new();
    let fs = faces.id(TopoId::new(feature, FaceRole::StartCap));
    let fe = faces.id(TopoId::new(feature, FaceRole::EndCap));
    // Bouchons : triangulés dans le plan de leur section (sens rétabli au besoin).
    for (s, k, f) in [(0usize, 0usize, fs), (flats.len() - 1, last, fe)] {
        let mut pts = flats[s].clone();
        let reversed = kernel_api::polygon_signed_area(&pts) < 0.0;
        if reversed {
            pts.reverse();
        }
        let tris = cap(&pts, &[], chord * 1e-3)?;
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
        // Intervalle entre sections auquel appartient l'anneau k.
        let interval = section_ring.partition_point(|&r| r <= k) - 1;
        let f = faces.id(TopoId::new(
            feature,
            FaceRole::Side {
                loop_index: 0,
                segment_index: interval as u32 + 1,
            },
        ));
        for i in 0..n {
            let (a0, b0, a1, b1) = (vid(i, k), vid(i + 1, k), vid(i, k + 1), vid(i + 1, k + 1));
            // Quadrilatère gauche coupé par sa plus courte diagonale : pli le plus
            // faible, triangles les moins effilés.
            triangles.extend(split_quad(a0, b0, a1, b1, |v| positions[v as usize]));
            face_ids.push(f);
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
        // Faces planes : ni anneau intermédiaire ni sommet ajouté (R-1801).
        assert_eq!(m.positions.len(), 8);
    }

    /// Largest angle (degrees) between the two triangles of each side quadrilateral
    /// (side triangles come in pairs, after the caps).
    fn worst_quad_fold(m: &Mesh) -> f64 {
        let first = m.face_ids.iter().position(|&f| f >= 2).expect("sides");
        let unit = |t: usize| m.normals[t].normalized().expect("normal");
        (first..m.triangles.len())
            .step_by(2)
            .map(|t| {
                unit(t)
                    .dot(unit(t + 1))
                    .clamp(-1.0, 1.0)
                    .acos()
                    .to_degrees()
            })
            .fold(0.0, f64::max)
    }

    #[test]
    fn r1801_side_quads_are_nearly_planar() {
        // Rectangle → cercle : avant, chaque quadrilatère allait d'une section à l'autre
        // et se pliait jusqu'à ~45° en deux triangles (les stries de la capture).
        let at = |z: f64| Transform3::translation(Vec3::new(0.0, 0.0, z));
        let base = Profile::rectangle(at(0.0), -10.0, -10.0, 20.0, 20.0).expect("base");
        let top = Profile::circle(at(25.0), 0.0, 0.0, 6.0).expect("top");
        let (m, _) = loft(&[base, top], "L", 0.01).expect("loft");
        let fold = worst_quad_fold(&m);
        assert!(fold <= MAX_FOLD_DEG + 0.5, "worst fold {fold}°");
    }
}
