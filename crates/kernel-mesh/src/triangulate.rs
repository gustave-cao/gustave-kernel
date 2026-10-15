//! Triangulation of planar polygons with holes by ear clipping.
//!
//! Holes are first connected to the outer boundary by "bridge" edges (a ray is cast
//! from the right-most vertex of each hole towards +x and the closest mutually visible
//! boundary vertex is chosen), producing a single weakly simple polygon that is then
//! ear-clipped. All orientation and containment tests use the exact `orient2d`
//! predicate, so collinear points are handled consistently: a 180° vertex is never an
//! ear tip, and a point lying on a candidate diagonal blocks that ear.

use gustave_math::{Orientation, Point2, orient2d};

/// Why a triangulation failed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum TriangulationError {
    /// The outer loop has fewer than 3 vertices.
    TooFewPoints,
    /// A hole could not be connected to the outer boundary (hole outside the outer
    /// loop, or intersecting it).
    BridgeFailed(usize),
}

fn orient(a: Point2, b: Point2, c: Point2) -> i8 {
    match orient2d(a, b, c) {
        Orientation::CounterClockwise => 1,
        Orientation::Clockwise => -1,
        Orientation::Collinear => 0,
    }
}

fn signed_area(pts: &[Point2], idx: &[u32]) -> f64 {
    let n = idx.len();
    let mut a = 0.0;
    for i in 0..n {
        let p = pts[idx[i] as usize];
        let q = pts[idx[(i + 1) % n] as usize];
        a += p.x * q.y - q.x * p.y;
    }
    0.5 * a
}

/// Triangulates `outer` minus `holes`.
///
/// Vertex indices in the result refer to the concatenation `outer ++ holes[0] ++
/// holes[1] ++ …`. Triangles are counter-clockwise. Input loop orientations are
/// normalized internally (outer CCW, holes CW), and every input vertex is used, so the
/// triangulation conforms to the loop edges (no T-junctions with side walls).
pub fn triangulate(
    outer: &[Point2],
    holes: &[Vec<Point2>],
) -> Result<Vec<[u32; 3]>, TriangulationError> {
    triangulate_with_tolerance(outer, holes, 0.0)
}

/// Like [`triangulate`], with a flatness tolerance: a vertex closer than `flat_tol` to
/// the line through its neighbours is treated as flat (never an ear tip), and a flat
/// vertex closer than `flat_tol` to a candidate diagonal blocks that ear. This avoids
/// sliver triangles along nearly straight chains of vertices (as produced by
/// booleans), at the price of exactness: use `0.0` for exact predicates only.
pub fn triangulate_with_tolerance(
    outer: &[Point2],
    holes: &[Vec<Point2>],
    flat_tol: f64,
) -> Result<Vec<[u32; 3]>, TriangulationError> {
    if outer.len() < 3 {
        return Err(TriangulationError::TooFewPoints);
    }
    let mut pts: Vec<Point2> = outer.to_vec();
    let mut poly: Vec<u32> = (0..outer.len() as u32).collect();
    if signed_area(&pts, &poly) < 0.0 {
        poly.reverse();
    }
    let mut hole_loops: Vec<Vec<u32>> = Vec::with_capacity(holes.len());
    for h in holes {
        if h.len() < 3 {
            continue;
        }
        let base = pts.len() as u32;
        pts.extend_from_slice(h);
        let mut l: Vec<u32> = (base..base + h.len() as u32).collect();
        if signed_area(&pts, &l) > 0.0 {
            l.reverse();
        }
        hole_loops.push(l);
    }
    // Bridge holes, right-most first.
    let max_x = |l: &Vec<u32>| {
        l.iter()
            .map(|&i| pts[i as usize].x)
            .fold(f64::NEG_INFINITY, f64::max)
    };
    let mut order: Vec<usize> = (0..hole_loops.len()).collect();
    order.sort_by(|&a, &b| max_x(&hole_loops[b]).total_cmp(&max_x(&hole_loops[a])));
    for &hi in &order {
        poly =
            bridge_hole(&pts, poly, &hole_loops[hi]).ok_or(TriangulationError::BridgeFailed(hi))?;
    }
    Ok(ear_clip(&pts, &poly, flat_tol.max(0.0)))
}

/// Connects `hole` (CW) into `poly` (CCW, possibly already bridged).
fn bridge_hole(pts: &[Point2], poly: Vec<u32>, hole: &[u32]) -> Option<Vec<u32>> {
    let p = |i: u32| pts[i as usize];
    // Right-most hole vertex (ties: lowest y).
    let (hm, &mi) = hole.iter().enumerate().max_by(|a, b| {
        let (pa, pb) = (p(*a.1), p(*b.1));
        pa.x.total_cmp(&pb.x).then(pb.y.total_cmp(&pa.y))
    })?;
    let m = p(mi);
    // Ray +x: closest edge crossing, among edges going upward (boundary seen from inside).
    let n = poly.len();
    let mut best: Option<(f64, usize)> = None; // (x, position in poly of chosen endpoint)
    let mut hit_vertex = false;
    for i in 0..n {
        let (ia, ib) = (poly[i], poly[(i + 1) % n]);
        let (a, b) = (p(ia), p(ib));
        if !(a.y <= m.y && m.y <= b.y && a.y < b.y) {
            continue;
        }
        // Edge must be to the right of m (m on its left side or on it).
        if orient(a, b, m) < 0 {
            continue;
        }
        let x = if b.y == a.y {
            a.x.max(b.x)
        } else {
            a.x + (m.y - a.y) * (b.x - a.x) / (b.y - a.y)
        };
        if x < m.x {
            continue;
        }
        if best.is_none_or(|(bx, _)| x < bx) {
            let (pos, exact) = if a.y == m.y && a.x >= m.x {
                (i, true)
            } else if b.y == m.y && b.x >= m.x {
                ((i + 1) % n, true)
            } else if a.x > b.x {
                (i, false)
            } else {
                ((i + 1) % n, false)
            };
            best = Some((x, pos));
            hit_vertex = exact;
        }
    }
    let (ix, mut pos) = best?;
    if !hit_vertex {
        // Reflex vertices inside triangle (m, i, cand) may block visibility: pick the
        // one with the smallest angle to the ray (ties: closest).
        let i_pt = Point2::new(ix, m.y);
        let cand = p(poly[pos]);
        let (t0, t1, t2) = if orient(m, i_pt, cand) >= 0 {
            (m, i_pt, cand)
        } else {
            (m, cand, i_pt)
        };
        let mut best_key: Option<(f64, f64)> = None;
        for k in 0..n {
            let v = p(poly[k]);
            if poly[k] == poly[pos] {
                continue;
            }
            let prev = p(poly[(k + n - 1) % n]);
            let next = p(poly[(k + 1) % n]);
            if orient(prev, v, next) > 0 {
                continue; // convex: cannot block
            }
            if orient(t0, t1, v) >= 0 && orient(t1, t2, v) >= 0 && orient(t2, t0, v) >= 0 {
                let d = v - m;
                if d.x <= 0.0 {
                    continue;
                }
                let key = ((d.y / d.x).abs(), d.length_squared());
                if best_key.is_none_or(|bk| key.0 < bk.0 || (key.0 == bk.0 && key.1 < bk.1)) {
                    best_key = Some(key);
                    pos = k;
                }
            }
        }
    }
    // A vertex may occur several times (earlier bridges): use the occurrence whose
    // interior wedge contains m.
    let target = poly[pos];
    let occurrences: Vec<usize> = (0..n).filter(|&k| poly[k] == target).collect();
    if occurrences.len() > 1 {
        if let Some(&k) = occurrences.iter().find(|&&k| {
            let v = p(poly[k]);
            let pr = p(poly[(k + n - 1) % n]);
            let nx = p(poly[(k + 1) % n]);
            if orient(pr, v, nx) > 0 {
                orient(v, nx, m) > 0 && orient(pr, v, m) > 0
            } else {
                orient(v, nx, m) >= 0 || orient(pr, v, m) >= 0
            }
        }) {
            pos = k;
        }
    }
    // Splice: ..., P, M, hole..., M, P, ...
    let mut out = Vec::with_capacity(n + hole.len() + 2);
    out.extend_from_slice(&poly[..=pos]);
    for k in 0..=hole.len() {
        out.push(hole[(hm + k) % hole.len()]);
    }
    out.push(poly[pos]);
    out.extend_from_slice(&poly[pos + 1..]);
    Some(out)
}

/// Ear clipping of a (weakly) simple CCW polygon given as indices into `pts`.
/// Distance from `q` to the line through `a` and `b` (or to `a` if they coincide).
fn line_distance(a: Point2, b: Point2, q: Point2) -> f64 {
    let d = b - a;
    let l = d.length();
    if l == 0.0 {
        return q.distance(a);
    }
    (d.cross(q - a) / l).abs()
}

/// Distance from `q` to the segment `[a, b]`.
fn segment_distance(a: Point2, b: Point2, q: Point2) -> f64 {
    let d = b - a;
    let l2 = d.length_squared();
    let t = if l2 > 0.0 {
        ((q - a).dot(d) / l2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    q.distance(a + d * t)
}

fn ear_clip(pts: &[Point2], poly: &[u32], tol: f64) -> Vec<[u32; 3]> {
    let n = poly.len();
    let mut tris = Vec::with_capacity(n.saturating_sub(2));
    if n < 3 {
        return tris;
    }
    let p = |k: usize| pts[poly[k] as usize];
    let mut prev: Vec<usize> = (0..n).map(|i| (i + n - 1) % n).collect();
    let mut next: Vec<usize> = (0..n).map(|i| (i + 1) % n).collect();
    let mut alive = vec![true; n];
    // Reflex (or flat) flags, updated as vertices are removed.
    // "Reflex" here means "not strictly convex": reflex or (nearly) flat.
    let not_convex = |a: Point2, b: Point2, c: Point2| {
        orient(a, b, c) <= 0 || (tol > 0.0 && line_distance(a, c, b) <= tol)
    };
    let mut reflex: Vec<bool> = (0..n)
        .map(|i| not_convex(p(prev[i]), p(i), p(next[i])))
        .collect();
    let mut reflex_list: Vec<usize> = (0..n).filter(|&i| reflex[i]).collect();
    let mut remaining = n;
    let mut cur = 0usize;
    let mut stalled = 0usize;
    let is_ear = |i: usize,
                  prev: &[usize],
                  next: &[usize],
                  reflex: &[bool],
                  alive: &[bool],
                  list: &[usize]| {
        let (ia, ic) = (prev[i], next[i]);
        let (a, b, c) = (p(ia), p(i), p(ic));
        if not_convex(a, b, c) {
            return false;
        }
        let (minx, maxx) = (a.x.min(b.x).min(c.x), a.x.max(b.x).max(c.x));
        let (miny, maxy) = (a.y.min(b.y).min(c.y), a.y.max(b.y).max(c.y));
        let (va, vb, vc) = (poly[ia], poly[i], poly[ic]);
        for &k in list {
            if !alive[k] || !reflex[k] {
                continue;
            }
            let vk = poly[k];
            if vk == va || vk == vb || vk == vc {
                continue;
            }
            let q = p(k);
            if q.x < minx - tol || q.x > maxx + tol || q.y < miny - tol || q.y > maxy + tol {
                continue;
            }
            if orient(a, b, q) >= 0 && orient(b, c, q) >= 0 && orient(c, a, q) >= 0 {
                return false;
            }
            if tol > 0.0 && segment_distance(a, c, q) <= tol {
                return false;
            }
        }
        true
    };
    while remaining > 3 {
        if is_ear(cur, &prev, &next, &reflex, &alive, &reflex_list) {
            let (a, c) = (prev[cur], next[cur]);
            tris.push([poly[a], poly[cur], poly[c]]);
            alive[cur] = false;
            next[a] = c;
            prev[c] = a;
            remaining -= 1;
            for v in [a, c] {
                let was = reflex[v];
                reflex[v] = not_convex(p(prev[v]), p(v), p(next[v]));
                if reflex[v] && !was {
                    reflex_list.push(v);
                }
            }
            if reflex_list.len() > 64 && reflex_list.len() > 2 * remaining {
                reflex_list.retain(|&k| alive[k] && reflex[k]);
            }
            cur = c;
            stalled = 0;
            continue;
        }
        cur = next[cur];
        stalled += 1;
        if stalled > remaining {
            // No strict ear: clip a flat (collinear) vertex if any, producing a zero-area
            // triangle that keeps the triangulation conforming; otherwise force the
            // first convex vertex (input was not simple).
            let start = cur;
            let mut pick = None;
            let mut k = start;
            loop {
                let (a, c) = (p(prev[k]), p(next[k]));
                if orient(a, p(k), c) == 0 || (tol > 0.0 && line_distance(a, c, p(k)) <= tol) {
                    pick = Some(k);
                    break;
                }
                k = next[k];
                if k == start {
                    break;
                }
            }
            if pick.is_none() {
                k = start;
                loop {
                    if orient(p(prev[k]), p(k), p(next[k])) > 0 {
                        pick = Some(k);
                        break;
                    }
                    k = next[k];
                    if k == start {
                        break;
                    }
                }
            }
            let k = pick.unwrap_or(start);
            let (a, c) = (prev[k], next[k]);
            tris.push([poly[a], poly[k], poly[c]]);
            alive[k] = false;
            next[a] = c;
            prev[c] = a;
            remaining -= 1;
            for v in [a, c] {
                let was = reflex[v];
                reflex[v] = not_convex(p(prev[v]), p(v), p(next[v]));
                if reflex[v] && !was {
                    reflex_list.push(v);
                }
            }
            cur = c;
            stalled = 0;
        }
    }
    let a = cur;
    let (b, c) = (next[a], next[next[a]]);
    tris.push([poly[a], poly[b], poly[c]]);
    // Drop triangles that reuse the same vertex (bridge duplicates collapsing).
    tris.retain(|t| t[0] != t[1] && t[1] != t[2] && t[0] != t[2]);
    tris
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    fn tri_area(pts: &[Point2], t: &[u32; 3]) -> f64 {
        let (a, b, c) = (pts[t[0] as usize], pts[t[1] as usize], pts[t[2] as usize]);
        0.5 * (b - a).cross(c - a)
    }

    fn all_points(outer: &[Point2], holes: &[Vec<Point2>]) -> Vec<Point2> {
        let mut v = outer.to_vec();
        for h in holes {
            v.extend_from_slice(h);
        }
        v
    }

    fn poly_area(p: &[Point2]) -> f64 {
        kernel_api::polygon_signed_area(p)
    }

    #[test]
    fn square() {
        let s = vec![
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 0.0),
            Point2::new(1.0, 1.0),
            Point2::new(0.0, 1.0),
        ];
        let t = triangulate(&s, &[]).expect("ok");
        assert_eq!(t.len(), 2);
    }

    #[test]
    fn collinear_points_are_kept() {
        // Square with extra points on every edge.
        let mut s = Vec::new();
        for i in 0..4 {
            s.push(Point2::new(i as f64, 0.0));
        }
        for i in 0..4 {
            s.push(Point2::new(4.0, i as f64));
        }
        for i in 0..4 {
            s.push(Point2::new(4.0 - i as f64, 4.0));
        }
        for i in 0..4 {
            s.push(Point2::new(0.0, 4.0 - i as f64));
        }
        let t = triangulate(&s, &[]).expect("ok");
        assert_eq!(t.len(), s.len() - 2);
        let total: f64 = t.iter().map(|t| tri_area(&s, t)).sum();
        assert!((total - 16.0).abs() < 1e-12);
        for tr in &t {
            assert!(tri_area(&s, tr) > 0.0);
        }
    }

    #[test]
    fn square_with_two_holes() {
        let outer = vec![
            Point2::new(0.0, 0.0),
            Point2::new(10.0, 0.0),
            Point2::new(10.0, 10.0),
            Point2::new(0.0, 10.0),
        ];
        let sq = |x: f64, y: f64| {
            vec![
                Point2::new(x, y),
                Point2::new(x + 2.0, y),
                Point2::new(x + 2.0, y + 2.0),
                Point2::new(x, y + 2.0),
            ]
        };
        // Same max x for both holes and aligned with the outer corner: stress bridging.
        let holes = vec![sq(2.0, 2.0), sq(2.0, 6.0), sq(6.0, 4.0)];
        let t = triangulate(&outer, &holes).expect("ok");
        let pts = all_points(&outer, &holes);
        let total: f64 = t.iter().map(|t| tri_area(&pts, t)).sum();
        assert!((total - (100.0 - 12.0)).abs() < 1e-9, "{total}");
        assert_eq!(t.len(), 4 + 12 + 2 * 3 - 2);
    }

    fn star(radii: &[f64], cx: f64, cy: f64, scale: f64) -> Vec<Point2> {
        let n = radii.len();
        radii
            .iter()
            .enumerate()
            .map(|(i, r)| {
                let a = std::f64::consts::TAU * i as f64 / n as f64;
                Point2::new(cx + scale * r * a.cos(), cy + scale * r * a.sin())
            })
            .collect()
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(200))]
        #[test]
        fn star_polygons_with_holes(
            radii in prop::collection::vec(0.5f64..1.0, 12..60),
            hole_radii in prop::collection::vec(prop::collection::vec(0.5f64..1.0, 3..12), 0..4),
            reverse in any::<bool>(),
        ) {
            let mut outer = star(&radii, 0.0, 0.0, 100.0);
            if reverse { outer.reverse(); }
            // Holes in disjoint cells of the inner disk: with at least 12 vertices at radius
            // >= 50, every edge stays farther than 43 from the centre.
            let holes: Vec<Vec<Point2>> = hole_radii.iter().enumerate().map(|(k, r)| {
                let a = std::f64::consts::FRAC_PI_2 * k as f64 + 0.3;
                star(r, 25.0 * a.cos(), 25.0 * a.sin(), 8.0)
            }).collect();
            let t = triangulate(&outer, &holes).expect("triangulation");
            let pts = all_points(&outer, &holes);
            let expected = poly_area(&outer).abs() - holes.iter().map(|h| poly_area(h).abs()).sum::<f64>();
            let total: f64 = t.iter().map(|tr| tri_area(&pts, tr)).sum();
            prop_assert!((total - expected).abs() <= 1e-9 * expected.abs().max(1.0), "{} vs {}", total, expected);
            let n_pts = outer.len() + holes.iter().map(|h| h.len()).sum::<usize>();
            prop_assert_eq!(t.len(), n_pts + 2 * holes.len() - 2);
            for tr in &t {
                let a = tri_area(&pts, tr);
                prop_assert!(a >= 0.0, "clockwise triangle");
                let (p0, p1, p2) = (pts[tr[0] as usize], pts[tr[1] as usize], pts[tr[2] as usize]);
                let c = Point2::new((p0.x + p1.x + p2.x) / 3.0, (p0.y + p1.y + p2.y) / 3.0);
                if a > 1e-9 {
                    prop_assert!(kernel_api::point_in_polygon(c, &outer), "triangle outside");
                    for h in &holes {
                        prop_assert!(!kernel_api::point_in_polygon(c, h), "triangle in hole");
                    }
                }
            }
        }
    }
}
