//! Tessellation of one B-rep face in the parameter plane of its surface.
//!
//! Conception (français) : chaque boucle de bord (déjà échantillonnée en 3D, arêtes
//! partagées entre faces ⇒ maillage étanche) est ramenée dans le plan `(u, v)` par
//! inversion de la surface, en « déroulant » les coordonnées périodiques pour qu'elles
//! restent continues. Une boucle qui fait le tour de la surface (nombre d'enroulement
//! non nul, ex. les deux cercles d'un cylindre sans arête de couture) est refermée :
//! - deux boucles opposées → un seul polygone, reliées par une couture artificielle
//!   échantillonnée à l'identique des deux côtés (mêmes points 3D) ;
//! - une seule boucle (calotte de sphère, cône avec sommet) → fermeture par le pôle ;
//! - aucune boucle utilisable sur une surface fermée (sphère, tore complets) → domaine
//!   paramétrique entier.
//!
//! Un sommet situé sur un pôle (où `u` n'est pas défini) devient un segment du polygone
//! entre les `u` de ses voisins. Le polygone est triangulé (oreilles, avec trous), puis
//! raffiné : on coupe en leur milieu les arêtes **intérieures** dont l'écart à la surface
//! dépasse la tolérance (les deux triangles voisins sont coupés ensemble, le maillage reste
//! conforme), et on insère le centre des triangles encore trop éloignés. Les arêtes de bord
//! ne sont jamais coupées : elles appartiennent aussi à la face voisine.

use crate::geom::Surface;
use kernel_api::gustave_math::{Point2, Point3, Vec3, incircle};
use std::collections::HashMap;

/// A boundary loop of a face, oriented (bound orientation already applied).
#[derive(Debug, Clone)]
pub(crate) struct Bound {
    pub pts: Vec<Point3>,
    pub outer: bool,
}

/// Triangles of one face (counter-clockwise seen from outside).
#[derive(Debug, Clone, Default)]
pub(crate) struct FaceMesh {
    pub points: Vec<Point3>,
    pub tris: Vec<[u32; 3]>,
}

#[derive(Debug, Clone, Copy)]
struct UvPt {
    uv: [f64; 2],
    p: Point3,
}

struct UvLoop {
    pts: Vec<UvPt>,
    /// Winding numbers in u and v.
    k: [i64; 2],
    outer: bool,
}

fn wrap_near(x: f64, r: f64, period: f64) -> f64 {
    let mut y = x;
    while y - r > 0.5 * period {
        y -= period;
    }
    while r - y > 0.5 * period {
        y += period;
    }
    y
}

fn signed_area(pts: &[UvPt]) -> f64 {
    let mut a = 0.0;
    for i in 0..pts.len() {
        let p = pts[i].uv;
        let q = pts[(i + 1) % pts.len()].uv;
        a += p[0] * q[1] - q[0] * p[1];
    }
    0.5 * a
}

/// Parametric view of a surface where axis `s` (0 = u, 1 = v) may be swapped.
struct View<'a> {
    surf: &'a Surface,
    swap: bool,
}

impl View<'_> {
    fn eval(&self, a: [f64; 2]) -> Point3 {
        if self.swap {
            self.surf.eval(a[1], a[0])
        } else {
            self.surf.eval(a[0], a[1])
        }
    }
}

/// `u` leaving a pole: the representative of `u_next` on the side imposed by the face
/// orientation (a counter-clockwise boundary passes a pole at the top of the parameter
/// domain towards decreasing `u`, at the bottom towards increasing `u`).
fn pole_exit(u_in: f64, u_next: f64, top: bool, left: bool, period: f64) -> f64 {
    let mut u = u_next;
    if top == left {
        while u >= u_in {
            u -= period;
        }
        while u < u_in - period {
            u += period;
        }
    } else {
        while u <= u_in {
            u += period;
        }
        while u > u_in + period {
            u -= period;
        }
    }
    u
}

/// Converts a loop of 3D points to unwrapped `(u, v)` coordinates with pole handling.
/// `left`: the face lies to the left of its boundary in the natural parameter plane.
fn loop_uv(surf: &Surface, pts: &[Point3], pole_tol: f64, left: bool) -> UvLoop {
    let periods = surf.periods();
    let per = [periods.0, periods.1];
    let n = pts.len();
    let poles: Vec<bool> = pts.iter().map(|&p| surf.is_pole(p, pole_tol)).collect();
    let mut out: Vec<UvPt> = Vec::with_capacity(n + 4);
    match (0..n).find(|&i| !poles[i]) {
        None => {
            // Degenerate loop made of poles only.
            for &p in pts {
                let (u, v) = surf.invert(p, None);
                out.push(UvPt { uv: [u, v], p });
            }
        }
        Some(start) => {
            let mut prev: Option<(f64, f64)> = None;
            let mut pending: Vec<(Point3, f64)> = Vec::new();
            let emit_poles = |out: &mut Vec<UvPt>,
                              pending: &mut Vec<(Point3, f64)>,
                              u_in: f64,
                              v_in: f64,
                              next: f64|
             -> f64 {
                let (pp, vp) = pending[0];
                let u_out = match per[0] {
                    Some(pu) => pole_exit(u_in, next, vp > v_in, left, pu),
                    None => next,
                };
                out.push(UvPt {
                    uv: [u_in, vp],
                    p: pp,
                });
                if (u_out - u_in).abs() > 1e-12 {
                    let (pl, vl) = pending[pending.len() - 1];
                    out.push(UvPt {
                        uv: [u_out, vl],
                        p: pl,
                    });
                }
                pending.clear();
                u_out
            };
            for d in 0..n {
                let i = (start + d) % n;
                let p = pts[i];
                if poles[i] {
                    let (_, v) = surf.invert(p, prev);
                    pending.push((p, v));
                    continue;
                }
                let mut uv = surf.invert(p, prev);
                if let Some(r) = prev {
                    uv = surf.unwrap_near(uv, r);
                    if !pending.is_empty() {
                        let u_out = emit_poles(&mut out, &mut pending, r.0, r.1, uv.0);
                        uv.0 = u_out;
                    } else if let (Some(pu), true) =
                        (per[0], (uv.0 - r.0).abs() > std::f64::consts::FRAC_PI_2)
                    {
                        // A chord passing close to a pole: same side rule as through it.
                        let vm = 0.5 * (uv.1 + r.1);
                        if let Some(vp) = surf
                            .poles()
                            .into_iter()
                            .min_by(|a, b| (a - vm).abs().total_cmp(&(b - vm).abs()))
                        {
                            uv.0 = pole_exit(r.0, uv.0, vp > vm, left, pu);
                        }
                    }
                }
                out.push(UvPt {
                    uv: [uv.0, uv.1],
                    p,
                });
                prev = Some(uv);
            }
            if !pending.is_empty() {
                if let (Some(r), Some(first)) = (prev, out.first().map(|q| q.uv)) {
                    emit_poles(&mut out, &mut pending, r.0, r.1, first[0]);
                }
            }
        }
    }
    // Winding numbers: the closing edge is taken as the shortest periodic step.
    let mut k = [0i64; 2];
    if let (Some(first), Some(last)) = (out.first(), out.last()) {
        for ax in 0..2 {
            if let Some(pp) = per[ax] {
                let closing = wrap_near(first.uv[ax], last.uv[ax], pp) - last.uv[ax];
                let net = last.uv[ax] - first.uv[ax] + closing;
                k[ax] = (net / pp).round() as i64;
            }
        }
    }
    UvLoop {
        pts: out,
        k,
        outer: false,
    }
}

/// Interior sample parameters `t ∈ (0, 1)` along a straight segment `a → b` of the
/// parameter plane, refined until the chord is within `tol` of the surface.
fn segment_samples(view: &View<'_>, a: [f64; 2], b: [f64; 2], tol: f64) -> Vec<f64> {
    let at = |t: f64| view.eval([a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t]);
    let mut out = Vec::new();
    let mut stack = vec![(0.0f64, 1.0f64, 0u32)];
    while let Some((x, y, d)) = stack.pop() {
        let m = 0.5 * (x + y);
        let err = (at(m) - at(x).midpoint(at(y))).length();
        // Always split at least twice so that a symmetric curve cannot hide its sag.
        if d < 16 && (err > tol || d < 2 && err > 1e-3 * tol) {
            stack.push((m, y, d + 1));
            stack.push((x, m, d + 1));
        } else if y < 1.0 {
            out.push(y);
        }
    }
    out
}

fn push_segment(out: &mut Vec<UvPt>, view: &View<'_>, a: [f64; 2], b: [f64; 2], ts: &[f64]) {
    for &t in ts {
        let uv = [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t];
        out.push(UvPt {
            uv,
            p: view.eval(uv),
        });
    }
}

/// Tessellates one face. `same_sense`: the face normal equals the natural surface
/// normal `∂S/∂u × ∂S/∂v`.
pub(crate) fn tessellate_face(
    surf: &Surface,
    same_sense: bool,
    bounds: &[Bound],
    tol: f64,
    max_tris: usize,
) -> Result<FaceMesh, String> {
    let pole_tol = tol * 1e-3;
    let mut loops: Vec<UvLoop> = bounds
        .iter()
        .filter(|b| b.pts.len() >= 2)
        .map(|b| {
            let mut l = loop_uv(surf, &b.pts, pole_tol, same_sense);
            l.outer = b.outer;
            l
        })
        .collect();
    let periods = surf.periods();
    let wraps_u = loops.iter().any(|l| l.k[0] != 0);
    let wraps_v = loops.iter().any(|l| l.k[1] != 0);
    if loops.iter().any(|l| l.k[0] != 0 && l.k[1] != 0) || (wraps_u && wraps_v) {
        return Err("face boundary winds around the surface in both directions".into());
    }
    let swap = wraps_v && !wraps_u;
    if swap {
        for l in &mut loops {
            for q in &mut l.pts {
                q.uv.swap(0, 1);
            }
            l.k.swap(0, 1);
        }
    }
    let view = View { surf, swap };
    let period = if swap { periods.1 } else { periods.0 };
    // In swapped coordinates the orientation flips.
    let left = same_sense != swap;
    let (wrapping, mut others): (Vec<UvLoop>, Vec<UvLoop>) =
        loops.into_iter().partition(|l| l.k[0] != 0);
    others.retain(|l| l.pts.len() >= 3 && signed_area(&l.pts).abs() > 0.0);

    let mut outer: Vec<UvPt>;
    match wrapping.len() {
        0 if others.is_empty() => {
            // Closed surface with no usable boundary: the whole parameter domain.
            let (v0, v1) = match surf {
                Surface::Sphere { .. } => {
                    (-std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_2)
                }
                Surface::Torus { .. } => (0.0, std::f64::consts::TAU),
                _ => return Err("face has no boundary".into()),
            };
            let pu = std::f64::consts::TAU;
            let view = View { surf, swap: false };
            let bottom = segment_samples(&view, [0.0, v0], [pu, v0], tol);
            let right = segment_samples(&view, [pu, v0], [pu, v1], tol);
            let mut poly = Vec::new();
            let corner = |uv: [f64; 2]| UvPt {
                uv,
                p: surf.eval(uv[0], uv[1]),
            };
            poly.push(corner([0.0, v0]));
            push_segment(&mut poly, &view, [0.0, v0], [pu, v0], &bottom);
            poly.push(corner([pu, v0]));
            push_segment(&mut poly, &view, [pu, v0], [pu, v1], &right);
            poly.push(corner([pu, v1]));
            let top: Vec<f64> = bottom.iter().map(|t| 1.0 - t).rev().collect();
            push_segment(&mut poly, &view, [pu, v1], [0.0, v1], &top);
            poly.push(corner([0.0, v1]));
            let left_side: Vec<f64> = right.iter().map(|t| 1.0 - t).rev().collect();
            push_segment(&mut poly, &view, [0.0, v1], [0.0, v0], &left_side);
            outer = poly;
            let mut m = triangulate_and_refine(&view, outer, Vec::new(), tol, max_tris)?;
            if !same_sense {
                for t in &mut m.tris {
                    t.swap(1, 2);
                }
            }
            return Ok(m);
        }
        0 => {
            let oi = others
                .iter()
                .position(|l| l.outer)
                .or_else(|| {
                    (0..others.len()).max_by(|&a, &b| {
                        signed_area(&others[a].pts)
                            .abs()
                            .total_cmp(&signed_area(&others[b].pts).abs())
                    })
                })
                .ok_or("face has no boundary")?;
            outer = others.remove(oi).pts;
        }
        1 => {
            let a = &wrapping[0];
            let ka = a.k[0];
            let p = period.ok_or("winding loop on a non-periodic surface")?;
            if swap {
                return Err("closing a face by a pole of a torus is not supported".into());
            }
            let above = (ka > 0) == left;
            let vmin = a.pts.iter().map(|q| q.uv[1]).fold(f64::INFINITY, f64::min);
            let vmax = a
                .pts
                .iter()
                .map(|q| q.uv[1])
                .fold(f64::NEG_INFINITY, f64::max);
            let pole = surf
                .poles()
                .into_iter()
                .filter(|&v| {
                    if above {
                        v >= vmax - 1e-9
                    } else {
                        v <= vmin + 1e-9
                    }
                })
                .min_by(|x, y| {
                    let dx = if above { x - vmax } else { vmin - x };
                    let dy = if above { y - vmax } else { vmin - y };
                    dx.total_cmp(&dy)
                })
                .ok_or(
                    "a single boundary loop goes around a surface without a pole on the face \
                     side (unsupported face topology)",
                )?;
            let s0 = a.pts[0];
            let end = [s0.uv[0] + ka as f64 * p, s0.uv[1]];
            let mut poly = a.pts.clone();
            poly.push(UvPt { uv: end, p: s0.p });
            let top = [end[0], pole];
            let seam = segment_samples(&view, end, top, tol);
            push_segment(&mut poly, &view, end, top, &seam);
            let pole_p = surf.eval(end[0], pole);
            poly.push(UvPt { uv: top, p: pole_p });
            for q in a.pts.iter().skip(1).rev() {
                poly.push(UvPt {
                    uv: [q.uv[0], pole],
                    p: pole_p,
                });
            }
            let start_top = [s0.uv[0], pole];
            poly.push(UvPt {
                uv: start_top,
                p: pole_p,
            });
            let back: Vec<f64> = seam.iter().map(|t| 1.0 - t).rev().collect();
            push_segment(&mut poly, &view, start_top, s0.uv, &back);
            outer = poly;
        }
        2 => {
            let (a, b) = (&wrapping[0], &wrapping[1]);
            let p = period.ok_or("winding loop on a non-periodic surface")?;
            if a.k[0] != -b.k[0] {
                return Err("two boundary loops wind around the surface in the same sense".into());
            }
            let s0 = a.pts[0];
            let a_end = [s0.uv[0] + a.k[0] as f64 * p, s0.uv[1]];
            // Start of B: the point closest (in u, modulo the period) to the end of A.
            let j = (0..b.pts.len())
                .min_by(|&x, &y| {
                    let dx = (wrap_near(b.pts[x].uv[0], a_end[0], p) - a_end[0]).abs();
                    let dy = (wrap_near(b.pts[y].uv[0], a_end[0], p) - a_end[0]).abs();
                    dx.total_cmp(&dy)
                })
                .ok_or("empty boundary loop")?;
            let mut bseq: Vec<UvPt> = Vec::with_capacity(b.pts.len() + 1);
            let mut prev_u = a_end[0];
            for d in 0..b.pts.len() {
                let mut q = b.pts[(j + d) % b.pts.len()];
                q.uv[0] = wrap_near(q.uv[0], prev_u, p);
                prev_u = q.uv[0];
                bseq.push(q);
            }
            let b0 = bseq[0];
            let b_end = [b0.uv[0] + b.k[0] as f64 * p, b0.uv[1]];
            let mut poly = a.pts.clone();
            poly.push(UvPt { uv: a_end, p: s0.p });
            let seam = segment_samples(&view, a_end, b0.uv, tol);
            push_segment(&mut poly, &view, a_end, b0.uv, &seam);
            poly.extend(bseq.iter().copied());
            poly.push(UvPt { uv: b_end, p: b0.p });
            let back: Vec<f64> = seam.iter().map(|t| 1.0 - t).rev().collect();
            push_segment(&mut poly, &view, b_end, s0.uv, &back);
            outer = poly;
        }
        _ => return Err("more than two boundary loops wind around the surface".into()),
    }
    // Holes: shift periodic copies next to the outer loop.
    if let Some(p) = period {
        let (umin, umax) = outer
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), q| {
                (a.min(q.uv[0]), b.max(q.uv[0]))
            });
        let mid = 0.5 * (umin + umax);
        for h in &mut others {
            let c = h.pts.iter().map(|q| q.uv[0]).sum::<f64>() / h.pts.len() as f64;
            let shift = wrap_near(c, mid, p) - c;
            for q in &mut h.pts {
                q.uv[0] += shift;
            }
        }
    }
    let holes: Vec<Vec<UvPt>> = others.into_iter().map(|l| l.pts).collect();
    let mut m = triangulate_and_refine(&view, std::mem::take(&mut outer), holes, tol, max_tris)?;
    if !left {
        for t in &mut m.tris {
            t.swap(1, 2);
        }
    }
    Ok(m)
}

fn dedup(mut pts: Vec<UvPt>) -> Vec<UvPt> {
    pts.dedup_by(|a, b| a.uv == b.uv);
    while pts.len() > 1 && pts.first().map(|q| q.uv) == pts.last().map(|q| q.uv) {
        pts.pop();
    }
    pts
}

fn cross(o: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
}

/// Working triangulation in the parameter plane, with a scaled metric (`q`) that
/// makes the parameter plane roughly isometric to the surface for Delaunay tests.
struct Work<'a> {
    view: &'a View<'a>,
    scale: [f64; 2],
    uv: Vec<[f64; 2]>,
    xyz: Vec<Point3>,
    tris: Vec<[u32; 3]>,
    edges: HashMap<(u32, u32), usize>,
    last: usize,
}

impl Work<'_> {
    fn q(&self, i: u32) -> [f64; 2] {
        let p = self.uv[i as usize];
        [p[0] * self.scale[0], p[1] * self.scale[1]]
    }

    fn qp(&self, uv: [f64; 2]) -> [f64; 2] {
        [uv[0] * self.scale[0], uv[1] * self.scale[1]]
    }

    fn point(&mut self, uv: [f64; 2]) -> u32 {
        self.uv.push(uv);
        self.xyz.push(self.view.eval(uv));
        (self.uv.len() - 1) as u32
    }

    fn set_tri(&mut self, i: usize, t: [u32; 3]) {
        if i == self.tris.len() {
            self.tris.push(t);
        } else {
            self.tris[i] = t;
        }
        for k in 0..3 {
            self.edges.insert((t[k], t[(k + 1) % 3]), i);
        }
    }

    fn edge_error(&self, a: u32, b: u32) -> f64 {
        let (ua, ub) = (self.uv[a as usize], self.uv[b as usize]);
        let (pa, pb) = (self.xyz[a as usize], self.xyz[b as usize]);
        [0.25, 0.5, 0.75]
            .iter()
            .map(|&t| {
                let uv = [ua[0] + (ub[0] - ua[0]) * t, ua[1] + (ub[1] - ua[1]) * t];
                (self.view.eval(uv) - pa.lerp(pb, t)).length()
            })
            .fold(0.0, f64::max)
    }

    fn centroid_error(&self, t: [u32; 3]) -> f64 {
        let c_uv = [
            (self.uv[t[0] as usize][0] + self.uv[t[1] as usize][0] + self.uv[t[2] as usize][0])
                / 3.0,
            (self.uv[t[0] as usize][1] + self.uv[t[1] as usize][1] + self.uv[t[2] as usize][1])
                / 3.0,
        ];
        let c3 = Point3::from(
            (self.xyz[t[0] as usize].to_vec()
                + self.xyz[t[1] as usize].to_vec()
                + self.xyz[t[2] as usize].to_vec())
                / 3.0,
        );
        (self.view.eval(c_uv) - c3).length()
    }

    fn rot(t: [u32; 3], x: u32) -> [u32; 3] {
        if t[0] == x {
            t
        } else if t[1] == x {
            [t[1], t[2], t[0]]
        } else {
            [t[2], t[0], t[1]]
        }
    }

    /// Flips the interior edge `(a, b)` if this keeps both triangles valid.
    fn flip(&mut self, a: u32, b: u32) -> Option<(u32, u32)> {
        let (&t1, &t2) = (self.edges.get(&(a, b))?, self.edges.get(&(b, a))?);
        let r1 = Self::rot(self.tris[t1], a);
        let r2 = Self::rot(self.tris[t2], b);
        if r1[1] != b || r2[1] != a {
            return None;
        }
        let (c, d) = (r1[2], r2[2]);
        if c == d || self.edges.contains_key(&(c, d)) {
            return None;
        }
        let (qa, qb, qc, qd) = (self.q(a), self.q(b), self.q(c), self.q(d));
        if cross(qc, qa, qd) <= 0.0 || cross(qd, qb, qc) <= 0.0 {
            return None;
        }
        self.edges.remove(&(a, b));
        self.edges.remove(&(b, a));
        self.set_tri(t1, [c, a, d]);
        self.set_tri(t2, [d, b, c]);
        Some((c, d))
    }

    fn should_flip(&self, a: u32, b: u32) -> bool {
        let (Some(&t1), Some(&t2)) = (self.edges.get(&(a, b)), self.edges.get(&(b, a))) else {
            return false;
        };
        let r1 = Self::rot(self.tris[t1], a);
        let r2 = Self::rot(self.tris[t2], b);
        let (c, d) = (r1[2], r2[2]);
        let (qa, qb, qc, qd) = (self.q(a), self.q(b), self.q(c), self.q(d));
        let p = |x: [f64; 2]| Point2::new(x[0], x[1]);
        let s = cross(qa, qb, qc).abs().max(1e-300);
        incircle(p(qa), p(qb), p(qc), p(qd)) > 1e-12 * s * s.sqrt().max(1.0)
    }

    /// Restores the Delaunay property around a new vertex: `stack` holds edges
    /// `(x, y)` of triangles `(x, y, m)`.
    fn legalize(&mut self, m: u32, mut stack: Vec<(u32, u32)>) {
        let mut guard = 0;
        while let Some((x, y)) = stack.pop() {
            guard += 1;
            if guard > 10_000 {
                break;
            }
            if self.should_flip(x, y) {
                if let Some((c, d)) = self.flip(x, y) {
                    let other = if c == m { d } else { c };
                    stack.push((x, other));
                    stack.push((other, y));
                }
            }
        }
    }

    /// Splits the interior edge `(a, b)` at parameter `uv` (on the segment).
    fn split_at(&mut self, a: u32, b: u32, uv: [f64; 2]) -> Option<u32> {
        let (&t1, &t2) = (self.edges.get(&(a, b))?, self.edges.get(&(b, a))?);
        let r1 = Self::rot(self.tris[t1], a);
        let r2 = Self::rot(self.tris[t2], b);
        if r1[1] != b || r2[1] != a {
            return None;
        }
        let (c, d) = (r1[2], r2[2]);
        let m = self.point(uv);
        self.edges.remove(&(a, b));
        self.edges.remove(&(b, a));
        let n1 = self.tris.len();
        self.set_tri(t1, [a, m, c]);
        self.set_tri(n1, [m, b, c]);
        let n2 = self.tris.len();
        self.set_tri(t2, [b, m, d]);
        self.set_tri(n2, [m, a, d]);
        self.last = t1;
        self.legalize(m, vec![(c, a), (b, c), (d, b), (a, d)]);
        Some(m)
    }

    /// Inserts a vertex inside triangle `t`.
    fn insert_in(&mut self, t: usize, uv: [f64; 2]) -> u32 {
        let [a, b, c] = self.tris[t];
        let m = self.point(uv);
        for k in 0..3 {
            let tr = self.tris[t];
            self.edges.remove(&(tr[k], tr[(k + 1) % 3]));
        }
        self.set_tri(t, [a, b, m]);
        let j = self.tris.len();
        self.set_tri(j, [b, c, m]);
        let j = self.tris.len();
        self.set_tri(j, [c, a, m]);
        self.last = t;
        self.legalize(m, vec![(a, b), (b, c), (c, a)]);
        m
    }

    fn contains(&self, t: usize, p: [f64; 2]) -> bool {
        let [a, b, c] = self.tris[t];
        let (qa, qb, qc) = (self.q(a), self.q(b), self.q(c));
        cross(qa, qb, p) >= 0.0 && cross(qb, qc, p) >= 0.0 && cross(qc, qa, p) >= 0.0
    }

    /// Triangle containing the scaled point `p` (walk, then exhaustive search).
    fn locate(&self, p: [f64; 2]) -> Option<usize> {
        let mut t = self.last.min(self.tris.len().saturating_sub(1));
        for _ in 0..4 * self.tris.len().min(4096) + 16 {
            let tr = self.tris[t];
            let mut moved = false;
            for k in 0..3 {
                let (x, y) = (tr[k], tr[(k + 1) % 3]);
                if cross(self.q(x), self.q(y), p) < 0.0 {
                    match self.edges.get(&(y, x)) {
                        Some(&n) => {
                            t = n;
                            moved = true;
                            break;
                        }
                        None => return (0..self.tris.len()).find(|&i| self.contains(i, p)),
                    }
                }
            }
            if !moved {
                return Some(t);
            }
        }
        (0..self.tris.len()).find(|&i| self.contains(i, p))
    }
}

/// Distance from `p` to segment `a b`.
fn seg_dist(p: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
    let l2 = dx * dx + dy * dy;
    let t = if l2 > 0.0 {
        (((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / l2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let (x, y) = (a[0] + t * dx - p[0], a[1] + t * dy - p[1]);
    (x * x + y * y).sqrt()
}

fn inside_polygon(p: [f64; 2], poly: &[[f64; 2]]) -> bool {
    let mut inside = false;
    let n = poly.len();
    for i in 0..n {
        let (a, b) = (poly[i], poly[(i + n - 1) % n]);
        if (a[1] > p[1]) != (b[1] > p[1]) {
            let x = a[0] + (p[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1]);
            if p[0] < x {
                inside = !inside;
            }
        }
    }
    inside
}

/// Surface metric and curvature estimates over a parameter box: mean `|∂S/∂u|`,
/// `|∂S/∂v|` and maximum normal curvatures along `u` and `v`.
fn metric(view: &View<'_>, lo: [f64; 2], hi: [f64; 2]) -> ([f64; 2], [f64; 2]) {
    let span = [(hi[0] - lo[0]).max(1e-12), (hi[1] - lo[1]).max(1e-12)];
    let h = [span[0] * 1e-4, span[1] * 1e-4];
    let mut speed = [0.0f64; 2];
    let mut count = 0.0;
    let mut kappa = [0.0f64; 2];
    let n = 6;
    for i in 0..=n {
        for j in 0..=n {
            let uv = [
                lo[0] + span[0] * (0.05 + 0.9 * i as f64 / n as f64),
                lo[1] + span[1] * (0.05 + 0.9 * j as f64 / n as f64),
            ];
            let p = view.eval(uv);
            let pu = view.eval([uv[0] + h[0], uv[1]]);
            let mu = view.eval([uv[0] - h[0], uv[1]]);
            let pv = view.eval([uv[0], uv[1] + h[1]]);
            let mv = view.eval([uv[0], uv[1] - h[1]]);
            let su = (pu - mu) / (2.0 * h[0]);
            let sv = (pv - mv) / (2.0 * h[1]);
            let suu = (pu.to_vec() + mu.to_vec() - p.to_vec() * 2.0) / (h[0] * h[0]);
            let svv = (pv.to_vec() + mv.to_vec() - p.to_vec() * 2.0) / (h[1] * h[1]);
            let Some(nrm) = su.cross(sv).normalized() else {
                continue;
            };
            let (lu, lv) = (su.length_squared(), sv.length_squared());
            if lu > 0.0 {
                kappa[0] = kappa[0].max(suu.dot(nrm).abs() / lu);
            }
            if lv > 0.0 {
                kappa[1] = kappa[1].max(svv.dot(nrm).abs() / lv);
            }
            speed[0] += lu.sqrt();
            speed[1] += lv.sqrt();
            count += 1.0;
        }
    }
    if count > 0.0 {
        speed = [speed[0] / count, speed[1] / count];
    }
    ([speed[0].max(1e-12), speed[1].max(1e-12)], kappa)
}

fn triangulate_and_refine(
    view: &View<'_>,
    outer: Vec<UvPt>,
    holes: Vec<Vec<UvPt>>,
    tol: f64,
    max_tris: usize,
) -> Result<FaceMesh, String> {
    let outer = dedup(outer);
    if outer.len() < 3 {
        return Err("degenerate face boundary".into());
    }
    let holes: Vec<Vec<UvPt>> = holes
        .into_iter()
        .map(dedup)
        .filter(|h| h.len() >= 3)
        .collect();
    let o2: Vec<Point2> = outer
        .iter()
        .map(|q| Point2::new(q.uv[0], q.uv[1]))
        .collect();
    let h2: Vec<Vec<Point2>> = holes
        .iter()
        .map(|h| h.iter().map(|q| Point2::new(q.uv[0], q.uv[1])).collect())
        .collect();
    let tris = kernel_mesh::triangulate(&o2, &h2)
        .map_err(|e| format!("cannot triangulate the face boundary: {e:?}"))?;
    let rings: Vec<Vec<[f64; 2]>> = std::iter::once(&outer)
        .chain(holes.iter())
        .map(|r| r.iter().map(|q| q.uv).collect())
        .collect();
    let all: Vec<UvPt> = outer
        .into_iter()
        .chain(holes.into_iter().flatten())
        .collect();
    let curved = !matches!(view.surf, Surface::Plane(_));
    let (lo, hi) = rings[0].iter().fold(
        ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]),
        |(lo, hi), p| {
            (
                [lo[0].min(p[0]), lo[1].min(p[1])],
                [hi[0].max(p[0]), hi[1].max(p[1])],
            )
        },
    );
    let (scale, kappa) = if curved {
        metric(view, lo, hi)
    } else {
        ([1.0, 1.0], [0.0, 0.0])
    };
    let mut w = Work {
        view,
        scale,
        uv: all.iter().map(|q| q.uv).collect(),
        xyz: all.iter().map(|q| q.p).collect(),
        tris: Vec::with_capacity(tris.len() * 2),
        edges: HashMap::new(),
        last: 0,
    };
    for t in tris {
        let i = w.tris.len();
        w.set_tri(i, t);
    }
    if !curved {
        return Ok(FaceMesh {
            points: w.xyz,
            tris: w.tris,
        });
    }
    // 1. Constrained Delaunay triangulation of the boundary (Lawson flips).
    for _ in 0..64 {
        let mut flipped = false;
        let keys: Vec<(u32, u32)> = w.edges.keys().copied().filter(|&(a, b)| a < b).collect();
        for (a, b) in keys {
            if w.should_flip(a, b) && w.flip(a, b).is_some() {
                flipped = true;
            }
        }
        if !flipped {
            break;
        }
    }
    // 2. Interior points on a grid whose spacing follows the curvature.
    let spacing = |k: f64, speed: f64, extent: f64| -> f64 {
        if k <= 1e-12 {
            extent
        } else {
            ((6.0 * tol / k).sqrt() / speed).min(extent)
        }
    };
    let ext = [hi[0] - lo[0], hi[1] - lo[1]];
    let mut step = [
        spacing(kappa[0], scale[0], ext[0]),
        spacing(kappa[1], scale[1], ext[1]),
    ];
    let max_grid = (max_tris / 2).max(16) as f64;
    let cells = (ext[0] / step[0]).ceil() * (ext[1] / step[1]).ceil();
    if cells > max_grid {
        let f = (cells / max_grid).sqrt();
        step = [step[0] * f, step[1] * f];
    }
    let nu = (ext[0] / step[0]).ceil().max(1.0) as usize;
    let nv = (ext[1] / step[1]).ceil().max(1.0) as usize;
    if nu > 1 || nv > 1 {
        let hq = (step[0] * scale[0]).min(step[1] * scale[1]);
        let segs: Vec<([f64; 2], [f64; 2])> = rings
            .iter()
            .flat_map(|r| (0..r.len()).map(move |i| (r[i], r[(i + 1) % r.len()])))
            .map(|(a, b)| (w.qp(a), w.qp(b)))
            .collect();
        for i in 0..=nu {
            for j in 0..=nv {
                let uv = [
                    lo[0] + ext[0] * i as f64 / nu as f64,
                    lo[1] + ext[1] * j as f64 / nv as f64,
                ];
                if !inside_polygon(uv, &rings[0])
                    || rings[1..].iter().any(|h| inside_polygon(uv, h))
                {
                    continue;
                }
                let q = w.qp(uv);
                if segs.iter().any(|&(a, b)| seg_dist(q, a, b) < 0.5 * hq) {
                    continue;
                }
                if let Some(t) = w.locate(q) {
                    let tr = w.tris[t];
                    if tr.iter().any(|&v| {
                        let p = w.q(v);
                        ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2)).sqrt() < 0.3 * hq
                    }) {
                        continue;
                    }
                    w.insert_in(t, uv);
                }
                if w.tris.len() > max_tris {
                    return Err(format!(
                        "face needs more than {max_tris} triangles at this tolerance"
                    ));
                }
            }
        }
    }
    // 3. Residual refinement: split the longest interior edge of every triangle still
    //    too far from the surface (or insert its centre).
    for _pass in 0..48 {
        let bad: Vec<[u32; 3]> = w
            .tris
            .iter()
            .copied()
            .filter(|&t| {
                w.centroid_error(t) > tol
                    || (0..3).any(|k| {
                        let (a, b) = (t[k], t[(k + 1) % 3]);
                        w.edges.contains_key(&(b, a)) && w.edge_error(a, b) > tol
                    })
            })
            .collect();
        if bad.is_empty() {
            break;
        }
        for t in bad {
            // The triangle may have been changed by an earlier split of this pass.
            let Some(&ti) = w.edges.get(&(t[0], t[1])) else {
                continue;
            };
            if w.tris[ti] != t {
                continue;
            }
            let mut best: Option<(f64, u32, u32)> = None;
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                let (qa, qb) = (w.q(a), w.q(b));
                let len = (qa[0] - qb[0]).hypot(qa[1] - qb[1]);
                if best.is_none_or(|x| len > x.0) {
                    best = Some((len, a, b));
                }
            }
            let Some((_, a, b)) = best else { continue };
            if w.edges.contains_key(&(b, a)) {
                let (ua, ub) = (w.uv[a as usize], w.uv[b as usize]);
                w.split_at(a, b, [0.5 * (ua[0] + ub[0]), 0.5 * (ua[1] + ub[1])]);
            } else if w.edge_error(a, b) <= tol {
                // Boundary edges that do not follow the surface in the parameter plane
                // (chords passing by a pole) cannot be improved: leave those triangles.
                let c = [
                    (w.uv[t[0] as usize][0] + w.uv[t[1] as usize][0] + w.uv[t[2] as usize][0])
                        / 3.0,
                    (w.uv[t[0] as usize][1] + w.uv[t[1] as usize][1] + w.uv[t[2] as usize][1])
                        / 3.0,
                ];
                w.insert_in(ti, c);
            }
            if w.tris.len() > max_tris {
                return Err(format!(
                    "face needs more than {max_tris} triangles at this tolerance"
                ));
            }
        }
    }
    let _ = Vec3::ZERO;
    Ok(FaceMesh {
        points: w.xyz,
        tris: w.tris,
    })
}
