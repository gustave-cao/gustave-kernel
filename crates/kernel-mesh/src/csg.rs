//! Mesh booleans with binary space partitioning (BSP) trees.
//!
//! The classic polygon-BSP construction: each solid's boundary polygons are organised
//! in a BSP tree whose planes are the polygons' supporting planes ("autopartition");
//! a region reached through a missing *front* child is outside the solid, a region
//! reached through a missing *back* child is inside. Clipping a polygon set by a tree
//! splits the polygons by the planes they cross and drops the fragments that end up
//! inside (or, for an inverted tree, outside). Union, difference and intersection are
//! sequences of such clips, with coplanar faces routed by orientation so that shared
//! faces are kept exactly once.
//!
//! Split points are computed from the edge end points in a canonical (lexicographic)
//! order, so neighbouring polygons that share an edge obtain bit-identical points. The
//! resulting polygon soup is then welded, T-junctions are removed by inserting the
//! vertices lying on unmatched edges, and every polygon is re-triangulated, which
//! yields a closed indexed mesh. Face names propagate as
//! [`kernel_api::FaceRole::FromInput`].

use crate::triangulate::triangulate_with_tolerance;
use kernel_api::gustave_math::{BBox3, Point2, Point3, Vec3};
use kernel_api::{BooleanKind, KResult, KernelError, Mesh, TopoHistory, TopoId, weld_map};
use std::collections::{HashMap, HashSet};

#[derive(Debug, Clone, Copy)]
struct Plane {
    n: Vec3,
    w: f64,
}

impl Plane {
    fn dist(&self, p: Point3) -> f64 {
        self.n.dot(p.to_vec()) - self.w
    }
    fn flipped(self) -> Plane {
        Plane {
            n: -self.n,
            w: -self.w,
        }
    }
}

/// Convex polygon with its supporting plane and source face index.
#[derive(Debug, Clone)]
struct Poly {
    verts: Vec<Point3>,
    plane: Plane,
    src: u32,
    /// Index of the originating triangle in its input mesh.
    tri: u32,
    /// Coplanar region of the input (edge-connected triangles of one face in one
    /// plane); fragments of a region are merged back before re-triangulation.
    group: u32,
}

impl Poly {
    fn flip(&mut self) {
        self.verts.reverse();
        self.plane = self.plane.flipped();
    }
}

/// Plane of a polygon by Newell's method (robust for nearly degenerate polygons).
fn newell(verts: &[Point3]) -> Option<Plane> {
    let mut n = Vec3::ZERO;
    let mut c = Vec3::ZERO;
    let k = verts.len();
    for i in 0..k {
        let (a, b) = (verts[i], verts[(i + 1) % k]);
        n.x += (a.y - b.y) * (a.z + b.z);
        n.y += (a.z - b.z) * (a.x + b.x);
        n.z += (a.x - b.x) * (a.y + b.y);
        c += a.to_vec();
    }
    let n = n.normalized()?;
    let c = c / k as f64;
    Some(Plane { n, w: n.dot(c) })
}

const COPLANAR: u8 = 0;
const FRONT: u8 = 1;
const BACK: u8 = 2;
const SPANNING: u8 = 3;

enum Split {
    Coplanar(Poly),
    Front(Poly),
    Back(Poly),
    Spanning(Poly, Poly),
}

fn lex_less(a: Point3, b: Point3) -> bool {
    (a.x, a.y, a.z) < (b.x, b.y, b.z)
}

/// Intersection of edge `ab` with the plane, independent of the edge direction.
fn edge_point(pl: &Plane, a: Point3, b: Point3) -> Point3 {
    let (p, q) = if lex_less(a, b) { (a, b) } else { (b, a) };
    let (dp, dq) = (pl.dist(p), pl.dist(q));
    let den = dp - dq;
    if den == 0.0 {
        return p;
    }
    let t = (dp / den).clamp(0.0, 1.0);
    p + (q - p) * t
}

fn split(pl: &Plane, poly: Poly, eps: f64) -> Split {
    let mut types: Vec<u8> = Vec::with_capacity(poly.verts.len());
    let mut all = COPLANAR;
    for &v in &poly.verts {
        let d = pl.dist(v);
        let t = if d < -eps {
            BACK
        } else if d > eps {
            FRONT
        } else {
            COPLANAR
        };
        all |= t;
        types.push(t);
    }
    match all {
        COPLANAR => Split::Coplanar(poly),
        FRONT => Split::Front(poly),
        BACK => Split::Back(poly),
        _ => {
            let n = poly.verts.len();
            let mut f = Vec::with_capacity(n + 1);
            let mut b = Vec::with_capacity(n + 1);
            for i in 0..n {
                let j = (i + 1) % n;
                let (ti, tj) = (types[i], types[j]);
                let (vi, vj) = (poly.verts[i], poly.verts[j]);
                if ti != BACK {
                    f.push(vi);
                }
                if ti != FRONT {
                    b.push(vi);
                }
                if (ti | tj) == SPANNING {
                    let x = edge_point(pl, vi, vj);
                    f.push(x);
                    b.push(x);
                }
            }
            let mk = |verts: Vec<Point3>| Poly {
                verts,
                plane: poly.plane,
                src: poly.src,
                tri: poly.tri,
                group: poly.group,
            };
            Split::Spanning(mk(f), mk(b))
        }
    }
}

const NONE: u32 = u32::MAX;

#[derive(Debug, Clone)]
struct Node {
    plane: Plane,
    front: u32,
    back: u32,
}

/// A BSP tree used as a solid classifier.
#[derive(Debug, Clone, Default)]
struct Bsp {
    nodes: Vec<Node>,
    /// Classification of the whole space when the tree has no node.
    empty_inside: bool,
}

/// Picks a splitting polygon among a few candidates (fewest splits, then balance).
fn choose_plane(list: &[Poly], eps: f64) -> Plane {
    let n = list.len();
    if n <= 3 {
        return list[0].plane;
    }
    let cands = n.min(5);
    let samples = n.min(24);
    let mut best = (usize::MAX, list[0].plane);
    for c in 0..cands {
        let pl = list[c * n / cands].plane;
        let (mut fr, mut bk, mut sp) = (0usize, 0usize, 0usize);
        for s in 0..samples {
            let poly = &list[s * n / samples];
            let mut all = COPLANAR;
            for &v in &poly.verts {
                let d = pl.dist(v);
                all |= if d < -eps {
                    BACK
                } else if d > eps {
                    FRONT
                } else {
                    COPLANAR
                };
            }
            match all {
                FRONT => fr += 1,
                BACK => bk += 1,
                SPANNING => sp += 1,
                _ => {}
            }
        }
        let score = 8 * sp + fr.abs_diff(bk);
        if score < best.0 {
            best = (score, pl);
        }
    }
    best.1
}

impl Bsp {
    fn build(polys: Vec<Poly>, eps: f64) -> Bsp {
        let mut t = Bsp::default();
        // (parent node, is_front_child, polygons)
        let mut stack: Vec<(u32, bool, Vec<Poly>)> = vec![(NONE, false, polys)];
        while let Some((parent, is_front, list)) = stack.pop() {
            if list.is_empty() {
                continue;
            }
            let plane = choose_plane(&list, eps);
            let id = t.nodes.len() as u32;
            t.nodes.push(Node {
                plane,
                front: NONE,
                back: NONE,
            });
            if parent != NONE {
                let p = &mut t.nodes[parent as usize];
                if is_front {
                    p.front = id;
                } else {
                    p.back = id;
                }
            }
            let mut front = Vec::new();
            let mut back = Vec::new();
            for poly in list {
                match split(&plane, poly, eps) {
                    Split::Coplanar(_) => {}
                    Split::Front(p) => front.push(p),
                    Split::Back(p) => back.push(p),
                    Split::Spanning(f, b) => {
                        front.push(f);
                        back.push(b);
                    }
                }
            }
            stack.push((id, true, front));
            stack.push((id, false, back));
        }
        t
    }

    /// Removes the parts of `polys` inside the solid (outside when `inverted`).
    /// Coplanar polygons facing the same way as a node's plane go to its front side.
    fn clip(&self, polys: Vec<Poly>, inverted: bool, eps: f64, out: &mut Vec<Poly>) {
        if self.nodes.is_empty() {
            if self.empty_inside == inverted {
                out.extend(polys);
            }
            return;
        }
        let mut stack: Vec<(u32, Poly)> = polys.into_iter().map(|p| (0, p)).collect();
        while let Some((ni, poly)) = stack.pop() {
            let node = &self.nodes[ni as usize];
            let mut route = |front: bool, p: Poly, stack: &mut Vec<(u32, Poly)>| {
                let child = if front { node.front } else { node.back };
                if child != NONE {
                    stack.push((child, p));
                } else if front != inverted {
                    out.push(p);
                }
            };
            match split(&node.plane, poly, eps) {
                Split::Coplanar(p) => {
                    let same = node.plane.n.dot(p.plane.n) > 0.0;
                    route(same, p, &mut stack);
                }
                Split::Front(p) => route(true, p, &mut stack),
                Split::Back(p) => route(false, p, &mut stack),
                Split::Spanning(f, b) => {
                    route(true, f, &mut stack);
                    route(false, b, &mut stack);
                }
            }
        }
    }
}

/// Position of an input triangle with respect to the other solid.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Status {
    /// Close to the other solid's boundary: must be clipped by its BSP tree.
    Near,
    /// Strictly inside the other solid.
    Inside,
    /// Strictly outside the other solid.
    Outside,
}

/// Generalized winding number of a closed mesh at `p` (≈ 1 inside, ≈ 0 outside),
/// from the solid angles of its triangles (Van Oosterom–Strackee formula).
fn winding_number(m: &Mesh, p: Point3) -> f64 {
    let mut total = 0.0;
    for i in 0..m.triangle_count() {
        let [a, b, c] = m.triangle(i);
        let (a, b, c) = (a - p, b - p, c - p);
        let (la, lb, lc) = (a.length(), b.length(), c.length());
        let num = a.dot(b.cross(c));
        let den = la * lb * lc + a.dot(b) * lc + a.dot(c) * lb + b.dot(c) * la;
        total += 2.0 * num.atan2(den);
    }
    total / (4.0 * std::f64::consts::PI)
}

/// Uniform grid of triangle bounding boxes for overlap queries.
struct BoxGrid {
    origin: Point3,
    cell: Vec3,
    dims: [usize; 3],
    cells: Vec<Vec<u32>>,
    boxes: Vec<BBox3>,
}

impl BoxGrid {
    fn new(boxes: Vec<BBox3>) -> Self {
        let all = boxes.iter().fold(BBox3::EMPTY, |b, x| b.union(*x));
        let k = ((boxes.len() as f64).cbrt().ceil() as usize).clamp(1, 96);
        let size = all.max - all.min;
        let cell = Vec3::new(
            (size.x / k as f64).max(1e-12),
            (size.y / k as f64).max(1e-12),
            (size.z / k as f64).max(1e-12),
        );
        let mut g = BoxGrid {
            origin: all.min,
            cell,
            dims: [k, k, k],
            cells: vec![Vec::new(); k * k * k],
            boxes,
        };
        for i in 0..g.boxes.len() {
            let (lo, hi) = g.range(&g.boxes[i]);
            for x in lo[0]..=hi[0] {
                for y in lo[1]..=hi[1] {
                    for z in lo[2]..=hi[2] {
                        let c = (x * k + y) * k + z;
                        g.cells[c].push(i as u32);
                    }
                }
            }
        }
        g
    }

    fn range(&self, b: &BBox3) -> ([usize; 3], [usize; 3]) {
        let idx = |v: f64, o: f64, c: f64, d: usize| -> usize {
            (((v - o) / c).floor().max(0.0) as usize).min(d - 1)
        };
        (
            [
                idx(b.min.x, self.origin.x, self.cell.x, self.dims[0]),
                idx(b.min.y, self.origin.y, self.cell.y, self.dims[1]),
                idx(b.min.z, self.origin.z, self.cell.z, self.dims[2]),
            ],
            [
                idx(b.max.x, self.origin.x, self.cell.x, self.dims[0]),
                idx(b.max.y, self.origin.y, self.cell.y, self.dims[1]),
                idx(b.max.z, self.origin.z, self.cell.z, self.dims[2]),
            ],
        )
    }

    /// Indices of boxes overlapping `b` (sorted, unique).
    fn overlapping(&self, b: &BBox3) -> Vec<u32> {
        let (lo, hi) = self.range(b);
        let k = self.dims[0];
        let mut out = Vec::new();
        for x in lo[0]..=hi[0] {
            for y in lo[1]..=hi[1] {
                for z in lo[2]..=hi[2] {
                    for &i in &self.cells[(x * k + y) * k + z] {
                        if self.boxes[i as usize].intersects(b) {
                            out.push(i);
                        }
                    }
                }
            }
        }
        out.sort_unstable();
        out.dedup();
        out
    }

    fn any_overlap(&self, b: &BBox3) -> bool {
        let all = BBox3 {
            min: self.origin,
            max: self.origin
                + Vec3::new(
                    self.cell.x * self.dims[0] as f64,
                    self.cell.y * self.dims[1] as f64,
                    self.cell.z * self.dims[2] as f64,
                ),
        };
        if !all.inflated(1e-9).intersects(b) {
            return false;
        }
        let (lo, hi) = self.range(b);
        let k = self.dims[0];
        for x in lo[0]..=hi[0] {
            for y in lo[1]..=hi[1] {
                for z in lo[2]..=hi[2] {
                    for &i in &self.cells[(x * k + y) * k + z] {
                        if self.boxes[i as usize].intersects(b) {
                            return true;
                        }
                    }
                }
            }
        }
        false
    }
}

/// Clips the parts of `poly` outside the box `q` away.
fn clip_to_box(poly: Poly, q: &BBox3, eps: f64) -> Option<Poly> {
    let planes = [
        Plane {
            n: -Vec3::X,
            w: -q.min.x,
        },
        Plane {
            n: Vec3::X,
            w: q.max.x,
        },
        Plane {
            n: -Vec3::Y,
            w: -q.min.y,
        },
        Plane {
            n: Vec3::Y,
            w: q.max.y,
        },
        Plane {
            n: -Vec3::Z,
            w: -q.min.z,
        },
        Plane {
            n: Vec3::Z,
            w: q.max.z,
        },
    ];
    let mut p = poly;
    for pl in &planes {
        p = match split(pl, p, eps) {
            Split::Front(_) => return None,
            Split::Coplanar(p) | Split::Back(p) => p,
            Split::Spanning(_, b) => b,
        };
    }
    Some(p)
}

/// Splits near triangles into spatially compact clusters of at most `max` members
/// (recursive median split along the widest axis of their centroids).
fn cluster(items: &mut [(u32, Point3)], max: usize, out: &mut Vec<Vec<u32>>) {
    if items.len() <= max {
        out.push(items.iter().map(|i| i.0).collect());
        return;
    }
    let b = BBox3::from_points(items.iter().map(|i| i.1));
    let d = b.max - b.min;
    let key = |p: &Point3| {
        if d.x >= d.y && d.x >= d.z {
            p.x
        } else if d.y >= d.z {
            p.y
        } else {
            p.z
        }
    };
    let mid = items.len() / 2;
    items.select_nth_unstable_by(mid, |a, b| key(&a.1).total_cmp(&key(&b.1)));
    let (l, r) = items.split_at_mut(mid);
    cluster(l, max, out);
    cluster(r, max, out);
}

/// Everything needed to clip the polygons of mesh `y` against the solid `x`.
///
/// Triangles of `y` whose bounding box overlaps no triangle box of `x` cannot touch
/// `x`'s boundary: they are classified per edge-connected patch with one winding
/// number evaluation. The remaining ("near") triangles are grouped into compact
/// clusters; each cluster is clipped by a BSP tree of `x` restricted to the box `Q`
/// enclosing the cluster: `x`'s polygons are clipped to `Q` first, which keeps the
/// tree exact for every point of `Q` (each leaf region inside `Q` is convex, free of
/// boundary, and adjacent to a polygon fragment lying in `Q`). Local trees keep the
/// cost near-linear, whereas a global autopartition tree of a convex solid
/// degenerates into a chain.
struct Classifier {
    trees: Vec<Bsp>,
    status: Vec<Status>,
    /// Cluster (tree index) of each near triangle of `y`.
    cluster_of: Vec<u32>,
}

impl Classifier {
    fn new(x: &Mesh, x_polys: &[Poly], y: &Mesh, eps: f64) -> Self {
        let pad = 10.0 * eps;
        let grid = BoxGrid::new(
            (0..x.triangle_count())
                .map(|i| BBox3::from_points(x.triangle(i)).inflated(pad))
                .collect(),
        );
        let ny = y.triangle_count();
        let mut status = vec![Status::Outside; ny];
        let mut near: Vec<(u32, Point3)> = Vec::new();
        for (i, st) in status.iter_mut().enumerate() {
            let tri = y.triangle(i);
            let b = BBox3::from_points(tri);
            if grid.any_overlap(&b.inflated(pad)) {
                *st = Status::Near;
                let [a, bb, c] = tri;
                near.push((
                    i as u32,
                    Point3::from((a.to_vec() + bb.to_vec() + c.to_vec()) / 3.0),
                ));
            }
        }
        // Far patches: flood fill over shared edges, one winding test per patch.
        let mut edge_tris: HashMap<(u32, u32), Vec<u32>> = HashMap::with_capacity(3 * ny);
        for (i, t) in y.triangles.iter().enumerate() {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                edge_tris
                    .entry((a.min(b), a.max(b)))
                    .or_default()
                    .push(i as u32);
            }
        }
        let mut done: Vec<bool> = status.iter().map(|s| *s == Status::Near).collect();
        for seed in 0..ny {
            if done[seed] {
                continue;
            }
            let [a, b, c] = y.triangle(seed);
            let centroid = Point3::from((a.to_vec() + b.to_vec() + c.to_vec()) / 3.0);
            let st = if winding_number(x, centroid) > 0.5 {
                Status::Inside
            } else {
                Status::Outside
            };
            let mut stack = vec![seed as u32];
            done[seed] = true;
            while let Some(t) = stack.pop() {
                status[t as usize] = st;
                let tri = y.triangles[t as usize];
                for k in 0..3 {
                    let (a, b) = (tri[k], tri[(k + 1) % 3]);
                    if let Some(list) = edge_tris.get(&(a.min(b), a.max(b))) {
                        for &n in list {
                            if !done[n as usize] {
                                done[n as usize] = true;
                                stack.push(n);
                            }
                        }
                    }
                }
            }
        }
        // Local trees.
        let mut poly_of_tri: HashMap<u32, usize> = HashMap::with_capacity(x_polys.len());
        for (i, p) in x_polys.iter().enumerate() {
            poly_of_tri.insert(p.tri, i);
        }
        let mut clusters = Vec::new();
        cluster(&mut near, 32, &mut clusters);
        let mut cluster_of = vec![u32::MAX; ny];
        let mut trees = Vec::with_capacity(clusters.len());
        for (ci, members) in clusters.iter().enumerate() {
            let mut q = BBox3::EMPTY;
            for &t in members {
                cluster_of[t as usize] = ci as u32;
                q = q.union(BBox3::from_points(y.triangle(t as usize)));
            }
            let q = q.inflated(100.0 * eps + 1e-9 * (q.max - q.min).length());
            let local: Vec<Poly> = grid
                .overlapping(&q)
                .into_iter()
                .filter_map(|t| poly_of_tri.get(&t))
                .filter_map(|&pi| clip_to_box(x_polys[pi].clone(), &q, eps))
                .collect();
            let mut tree = Bsp::build(local, eps);
            if tree.nodes.is_empty() {
                tree.empty_inside = winding_number(x, q.center()) > 0.5;
            }
            trees.push(tree);
        }
        Classifier {
            trees,
            status,
            cluster_of,
        }
    }

    /// Removes the parts of `polys` (coming from mesh `y`) inside `x`, or outside when
    /// `inverted`.
    fn clip(&self, polys: Vec<Poly>, inverted: bool, eps: f64) -> Vec<Poly> {
        let mut out = Vec::with_capacity(polys.len());
        let mut near: Vec<Vec<Poly>> = vec![Vec::new(); self.trees.len()];
        for p in polys {
            match self.status[p.tri as usize] {
                Status::Near => near[self.cluster_of[p.tri as usize] as usize].push(p),
                Status::Inside => {
                    if inverted {
                        out.push(p);
                    }
                }
                Status::Outside => {
                    if !inverted {
                        out.push(p);
                    }
                }
            }
        }
        for (tree, list) in self.trees.iter().zip(near) {
            if !list.is_empty() {
                tree.clip(list, inverted, eps, &mut out);
            }
        }
        out
    }
}

fn flip_all(mut v: Vec<Poly>) -> Vec<Poly> {
    for p in &mut v {
        p.flip();
    }
    v
}

fn find(parent: &mut [u32], mut x: u32) -> u32 {
    while parent[x as usize] != x {
        let p = parent[x as usize];
        parent[x as usize] = parent[p as usize];
        x = p;
    }
    x
}

/// Converts a mesh to polygons; `group_offset` is advanced past the groups used.
fn mesh_polys(m: &Mesh, src_offset: u32, group_offset: &mut u32, eps: f64) -> Vec<Poly> {
    let planes: Vec<Option<Plane>> = (0..m.triangle_count())
        .map(|i| newell(&m.triangle(i)))
        .collect();
    // Union-find of edge-adjacent coplanar triangles of the same face.
    let n = m.triangle_count();
    let mut parent: Vec<u32> = (0..n as u32).collect();
    let mut edges: HashMap<(u32, u32), u32> = HashMap::with_capacity(3 * n);
    for (i, t) in m.triangles.iter().enumerate() {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            if let Some(&j) = edges.get(&(b, a)) {
                let (ji, ii) = (j as usize, i);
                if m.face_ids[ji] == m.face_ids[ii] {
                    if let (Some(p), Some(q)) = (planes[ii], planes[ji]) {
                        if (p.n - q.n).length() <= 1e-9 && (p.w - q.w).abs() <= eps {
                            let (ra, rb) = (find(&mut parent, i as u32), find(&mut parent, j));
                            if ra != rb {
                                parent[ra as usize] = rb;
                            }
                        }
                    }
                }
            }
            edges.insert((a, b), i as u32);
        }
    }
    let mut group_id: HashMap<u32, u32> = HashMap::new();
    let mut out = Vec::with_capacity(n);
    for (i, plane) in planes.iter().enumerate() {
        let Some(plane) = *plane else { continue };
        let root = find(&mut parent, i as u32);
        let next = *group_offset + group_id.len() as u32;
        let group = *group_id.entry(root).or_insert(next);
        out.push(Poly {
            verts: m.triangle(i).to_vec(),
            plane,
            src: src_offset + m.face_ids[i],
            tri: i as u32,
            group,
        });
    }
    *group_offset += group_id.len() as u32;
    out
}

/// Tolerances of the boolean pipeline.
#[derive(Debug, Clone, Copy)]
pub(crate) struct CsgTolerances {
    /// Distance under which a point is considered on a splitting plane.
    pub plane_eps: f64,
    /// Vertex welding / T-junction distance.
    pub weld: f64,
}

/// Boolean of two closed meshes.
pub(crate) fn boolean(
    a: &Mesh,
    b: &Mesh,
    kind: BooleanKind,
    feature: &str,
    tol: CsgTolerances,
) -> KResult<(Mesh, TopoHistory)> {
    let eps = tol.plane_eps;
    let (ba, bb) = (a.bbox(), b.bbox());
    let fa = a.faces.len() as u32;
    let mut groups = 0u32;
    let pa = mesh_polys(a, 0, &mut groups, eps);
    let pb = mesh_polys(b, fa, &mut groups, eps);
    let disjoint = !ba.inflated(eps).intersects(&bb.inflated(eps));
    let result: Vec<Poly> = if disjoint {
        match kind {
            BooleanKind::Union => pa.into_iter().chain(pb).collect(),
            BooleanKind::Difference => pa,
            BooleanKind::Intersection => Vec::new(),
        }
    } else {
        // `ca` clips polygons of `a` against solid `b`, `cb` those of `b` against `a`.
        let ca = Classifier::new(b, &pb, a, eps);
        let cb = Classifier::new(a, &pa, b, eps);
        match kind {
            BooleanKind::Union => {
                let a1 = ca.clip(pa, false, eps);
                let b1 = cb.clip(pb, false, eps);
                let b2 = cb.clip(flip_all(b1), false, eps);
                a1.into_iter().chain(flip_all(b2)).collect()
            }
            BooleanKind::Difference => {
                let a1 = ca.clip(flip_all(pa), false, eps);
                let b1 = cb.clip(pb, true, eps);
                let b2 = cb.clip(flip_all(b1), true, eps);
                flip_all(a1).into_iter().chain(b2).collect()
            }
            BooleanKind::Intersection => {
                let b1 = cb.clip(pb, true, eps);
                let a1 = ca.clip(flip_all(pa), true, eps);
                let b2 = cb.clip(flip_all(b1), true, eps);
                flip_all(a1).into_iter().chain(flip_all(b2)).collect()
            }
        }
    };
    if result.is_empty() {
        return Err(KernelError::EmptyResult);
    }
    // Face names.
    let mut used: Vec<bool> = vec![false; (fa as usize) + b.faces.len()];
    for p in &result {
        used[p.src as usize] = true;
    }
    let original = |s: usize| -> (u32, &TopoId) {
        if s < fa as usize {
            (0, &a.faces[s])
        } else {
            (1, &b.faces[s - fa as usize])
        }
    };
    let mut new_index = vec![u32::MAX; used.len()];
    let mut faces = Vec::new();
    let mut history = TopoHistory::default();
    for (s, &u) in used.iter().enumerate() {
        let (input, orig) = original(s);
        if u {
            new_index[s] = faces.len() as u32;
            let id = TopoId::from_input(feature, input, orig.clone());
            history.modified.push((orig.clone(), id.clone()));
            faces.push(id);
        } else {
            history.deleted.push(orig.clone());
        }
    }
    let merged = polys_to_mesh(&result, &new_index, faces.clone(), tol.weld, true);
    let mut mesh = match merged {
        Ok(m) => m,
        Err(_) => polys_to_mesh(&result, &new_index, faces.clone(), tol.weld, false)?,
    };
    if !mesh.edge_stats().is_closed_manifold() {
        // Region merging can fail on pinched configurations: keep the raw fragments.
        mesh = polys_to_mesh(&result, &new_index, faces, tol.weld, false)?;
    }
    let stats = mesh.edge_stats();
    if !stats.is_closed_manifold() {
        return Err(KernelError::BooleanFailed(format!(
            "result is not a closed manifold ({} boundary, {} non-manifold, {} inconsistent edges)",
            stats.boundary, stats.non_manifold, stats.inconsistent
        )));
    }
    if mesh.volume() <= 0.0 {
        return Err(KernelError::EmptyResult);
    }
    Ok((mesh, history))
}

fn newell_normal(pos: &[Point3], idx: &[u32]) -> Vec3 {
    let mut n = Vec3::ZERO;
    let k = idx.len();
    for i in 0..k {
        let (a, b) = (pos[idx[i] as usize], pos[idx[(i + 1) % k] as usize]);
        n.x += (a.y - b.y) * (a.z + b.z);
        n.y += (a.z - b.z) * (a.x + b.x);
        n.z += (a.x - b.x) * (a.y + b.y);
    }
    n * 0.5
}

/// Projection of 3D points onto the plane most aligned with `n`, preserving the
/// counter-clockwise orientation seen from the side `n` points to.
fn projector(n: Vec3) -> fn(Point3) -> Point2 {
    let (ax, ay, az) = (n.x.abs(), n.y.abs(), n.z.abs());
    if az >= ax && az >= ay {
        if n.z > 0.0 {
            |p| Point2::new(p.x, p.y)
        } else {
            |p| Point2::new(p.y, p.x)
        }
    } else if ax >= ay {
        if n.x > 0.0 {
            |p| Point2::new(p.y, p.z)
        } else {
            |p| Point2::new(p.z, p.y)
        }
    } else if n.y > 0.0 {
        |p| Point2::new(p.z, p.x)
    } else {
        |p| Point2::new(p.x, p.z)
    }
}

/// A planar region to triangulate: outer loop and holes (vertex indices).
struct Region {
    outer: Vec<u32>,
    holes: Vec<Vec<u32>>,
    normal: Vec3,
    face: u32,
}

/// Merges the fragments of one coplanar region into boundary loops. Returns `None`
/// when the boundary is not a set of simple loops.
fn merge_region(pos: &[Point3], loops: &[&Vec<u32>], n: Vec3, face: u32) -> Option<Vec<Region>> {
    // Directed edges that are not cancelled by an opposite edge of the region.
    let mut count: HashMap<(u32, u32), i32> = HashMap::new();
    for v in loops {
        for i in 0..v.len() {
            let (a, b) = (v[i], v[(i + 1) % v.len()]);
            *count.entry((a, b)).or_insert(0) += 1;
        }
    }
    let mut next: HashMap<u32, u32> = HashMap::new();
    for (&(a, b), &c) in &count {
        let back = count.get(&(b, a)).copied().unwrap_or(0);
        if c == back {
            continue;
        }
        if c == 1 && back == 0 {
            if next.insert(a, b).is_some() {
                return None; // pinch vertex
            }
        } else if c > back {
            return None;
        }
    }
    // Trace loops.
    let proj = projector(n);
    let mut rings: Vec<(Vec<u32>, f64)> = Vec::new();
    let mut starts: Vec<u32> = next.keys().copied().collect();
    starts.sort_unstable();
    let mut seen: HashSet<u32> = HashSet::new();
    for s in starts {
        if seen.contains(&s) {
            continue;
        }
        let mut ring = vec![s];
        seen.insert(s);
        let mut cur = *next.get(&s)?;
        while cur != s {
            if !seen.insert(cur) {
                return None;
            }
            ring.push(cur);
            cur = *next.get(&cur)?;
        }
        if ring.len() < 3 {
            return None;
        }
        let pts: Vec<Point2> = ring.iter().map(|&i| proj(pos[i as usize])).collect();
        let area = kernel_api::polygon_signed_area(&pts);
        rings.push((ring, area));
    }
    let outers: Vec<usize> = (0..rings.len()).filter(|&i| rings[i].1 > 0.0).collect();
    if outers.is_empty() {
        return None;
    }
    let mut regions: Vec<Region> = outers
        .iter()
        .map(|&o| Region {
            outer: rings[o].0.clone(),
            holes: Vec::new(),
            normal: n,
            face,
        })
        .collect();
    for h in (0..rings.len()).filter(|&i| rings[i].1 <= 0.0) {
        let probe = proj(pos[rings[h].0[0] as usize]);
        let owner = (0..outers.len())
            .filter(|&k| {
                let poly: Vec<Point2> = rings[outers[k]]
                    .0
                    .iter()
                    .map(|&i| proj(pos[i as usize]))
                    .collect();
                kernel_api::point_in_polygon(probe, &poly)
            })
            .min_by(|&x, &y| rings[outers[x]].1.total_cmp(&rings[outers[y]].1))?;
        regions[owner].holes.push(rings[h].0.clone());
    }
    Some(regions)
}

/// Removes vertices that lie, within `tol`, on the straight segment joining their
/// only two neighbours in the whole boundary graph (they carry no geometry).
fn remove_collinear(pos: &[Point3], regions: &mut [Region], tol: f64) {
    let mut nbrs: HashMap<u32, Vec<u32>> = HashMap::new();
    let mut add = |a: u32, b: u32| {
        for (x, y) in [(a, b), (b, a)] {
            let e = nbrs.entry(x).or_default();
            if !e.contains(&y) && e.len() < 3 {
                e.push(y);
            }
        }
    };
    let rings = |r: &Region| -> Vec<Vec<u32>> {
        std::iter::once(r.outer.clone())
            .chain(r.holes.iter().cloned())
            .collect()
    };
    for r in regions.iter() {
        for ring in rings(r) {
            for i in 0..ring.len() {
                add(ring[i], ring[(i + 1) % ring.len()]);
            }
        }
    }
    let removable: HashSet<u32> = nbrs
        .iter()
        .filter(|(_, n)| n.len() == 2)
        .filter(|&(&v, n)| {
            let (p, q, x) = (pos[n[0] as usize], pos[n[1] as usize], pos[v as usize]);
            let d = q - p;
            let l2 = d.length_squared();
            if l2 <= 0.0 {
                return false;
            }
            let t = (x - p).dot(d) / l2;
            t > 0.0 && t < 1.0 && (p + d * t).distance(x) <= tol
        })
        .map(|(&v, _)| v)
        .collect();
    if removable.is_empty() {
        return;
    }
    let prune = |ring: &Vec<u32>| -> Vec<u32> {
        let kept: Vec<u32> = ring
            .iter()
            .copied()
            .filter(|v| !removable.contains(v))
            .collect();
        if kept.len() >= 3 { kept } else { ring.clone() }
    };
    for r in regions.iter_mut() {
        r.outer = prune(&r.outer);
        for h in &mut r.holes {
            *h = prune(h);
        }
    }
}

/// Welds, removes slivers and T-junctions, merges coplanar fragments (when `merge`)
/// and triangulates a polygon soup.
fn polys_to_mesh(
    polys: &[Poly],
    face_index: &[u32],
    faces: Vec<TopoId>,
    weld: f64,
    merge: bool,
) -> KResult<Mesh> {
    let mut raw: Vec<Point3> = Vec::new();
    let mut loops: Vec<(Vec<u32>, Vec3, u32, u32)> = Vec::with_capacity(polys.len());
    for p in polys {
        let base = raw.len() as u32;
        raw.extend_from_slice(&p.verts);
        loops.push((
            (base..base + p.verts.len() as u32).collect(),
            p.plane.n,
            face_index[p.src as usize],
            p.group,
        ));
    }
    let remap = weld_map(&raw, weld);
    let pos = &raw;
    // Map to representatives, drop repeated vertices and slivers.
    let mut cleaned: Vec<(Vec<u32>, Vec3, u32, u32)> = Vec::with_capacity(loops.len());
    for (idx, n, f, g) in loops {
        let mut v: Vec<u32> = Vec::with_capacity(idx.len());
        for i in idx {
            let r = remap[i as usize];
            if v.last() != Some(&r) {
                v.push(r);
            }
        }
        while v.len() > 1 && v.first() == v.last() {
            v.pop();
        }
        if v.len() < 3 {
            continue;
        }
        let area = newell_normal(pos, &v).length();
        let max_edge = (0..v.len())
            .map(|i| pos[v[i] as usize].distance(pos[v[(i + 1) % v.len()] as usize]))
            .fold(0.0, f64::max);
        if max_edge <= 0.0 || 2.0 * area / max_edge <= weld {
            continue;
        }
        cleaned.push((v, n, f, g));
    }
    // T-junction removal.
    for _ in 0..6 {
        let mut bal: HashMap<(u32, u32), i32> = HashMap::new();
        for (v, _, _, _) in &cleaned {
            for i in 0..v.len() {
                let (a, b) = (v[i], v[(i + 1) % v.len()]);
                *bal.entry((a.min(b), a.max(b))).or_insert(0) += if a < b { 1 } else { -1 };
            }
        }
        let open: HashSet<(u32, u32)> = bal
            .into_iter()
            .filter(|&(_, c)| c != 0)
            .map(|(k, _)| k)
            .collect();
        if open.is_empty() {
            break;
        }
        let mut cand: Vec<u32> = open.iter().flat_map(|&(a, b)| [a, b]).collect();
        cand.sort_unstable();
        cand.dedup();
        cand.sort_by(|&a, &b| pos[a as usize].x.total_cmp(&pos[b as usize].x));
        let xs: Vec<f64> = cand.iter().map(|&c| pos[c as usize].x).collect();
        let mut changed = false;
        for (v, _, _, _) in &mut cleaned {
            let mut out: Vec<u32> = Vec::with_capacity(v.len());
            for i in 0..v.len() {
                let (a, b) = (v[i], v[(i + 1) % v.len()]);
                out.push(a);
                if !open.contains(&(a.min(b), a.max(b))) {
                    continue;
                }
                let (pa, pb) = (pos[a as usize], pos[b as usize]);
                let d = pb - pa;
                let len2 = d.length_squared();
                if len2 <= weld * weld {
                    continue;
                }
                let len = len2.sqrt();
                let lo = pa.x.min(pb.x) - weld;
                let hi = pa.x.max(pb.x) + weld;
                let start = xs.partition_point(|&x| x < lo);
                let mut ins: Vec<(f64, u32)> = Vec::new();
                for k in start..cand.len() {
                    if xs[k] > hi {
                        break;
                    }
                    let c = cand[k];
                    if c == a || c == b {
                        continue;
                    }
                    let pc = pos[c as usize];
                    let t = (pc - pa).dot(d) / len2;
                    if t * len <= weld || (1.0 - t) * len <= weld {
                        continue;
                    }
                    if (pa + d * t).distance(pc) <= weld {
                        ins.push((t, c));
                    }
                }
                if !ins.is_empty() {
                    ins.sort_by(|x, y| x.0.total_cmp(&y.0));
                    out.extend(ins.into_iter().map(|(_, c)| c));
                    changed = true;
                }
            }
            *v = out;
        }
        if !changed {
            break;
        }
    }
    // Regions: merged coplanar fragments, or the fragments themselves.
    let mut by_group: HashMap<u32, Vec<usize>> = HashMap::new();
    for (i, c) in cleaned.iter().enumerate() {
        by_group.entry(c.3).or_default().push(i);
    }
    let mut groups: Vec<(u32, Vec<usize>)> = by_group.into_iter().collect();
    groups.sort_unstable_by_key(|g| g.0);
    let mut regions: Vec<Region> = Vec::with_capacity(cleaned.len());
    for (_, members) in groups {
        let (n, f) = (cleaned[members[0]].1, cleaned[members[0]].2);
        let merged = if merge && members.len() > 1 {
            let loops: Vec<&Vec<u32>> = members.iter().map(|&i| &cleaned[i].0).collect();
            merge_region(pos, &loops, n, f)
        } else {
            None
        };
        match merged {
            Some(r) => regions.extend(r),
            None => regions.extend(members.iter().map(|&i| Region {
                outer: cleaned[i].0.clone(),
                holes: Vec::new(),
                normal: cleaned[i].1,
                face: cleaned[i].2,
            })),
        }
    }
    if merge {
        remove_collinear(pos, &mut regions, weld);
    }
    // Triangulate.
    let mut triangles: Vec<[u32; 3]> = Vec::new();
    let mut face_ids: Vec<u32> = Vec::new();
    for r in &regions {
        if r.holes.is_empty() && r.outer.len() == 3 {
            triangles.push([r.outer[0], r.outer[1], r.outer[2]]);
        } else {
            let proj = projector(r.normal);
            let to2d = |l: &Vec<u32>| l.iter().map(|&i| proj(pos[i as usize])).collect::<Vec<_>>();
            let hole_pts: Vec<Vec<Point2>> = r.holes.iter().map(to2d).collect();
            let mut index = r.outer.clone();
            for h in &r.holes {
                index.extend_from_slice(h);
            }
            match triangulate_with_tolerance(&to2d(&r.outer), &hole_pts, weld) {
                Ok(t) => triangles.extend(t.into_iter().map(|t| {
                    [
                        index[t[0] as usize],
                        index[t[1] as usize],
                        index[t[2] as usize],
                    ]
                })),
                Err(_) if r.holes.is_empty() => {
                    let v = &r.outer;
                    triangles.extend((1..v.len() - 1).map(|k| [v[0], v[k], v[k + 1]]));
                }
                Err(_) => {
                    return Err(KernelError::BooleanFailed(
                        "could not triangulate a merged face region".into(),
                    ));
                }
            }
        }
        face_ids.resize(triangles.len(), r.face);
    }
    let mut mesh = Mesh::new(raw, triangles, face_ids, faces)?;
    mesh.compact_vertices();
    mesh.recompute_normals();
    Ok(mesh)
}
