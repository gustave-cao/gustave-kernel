//! Recognition of analytic surfaces in the planar faces of a polyhedral solid (STEP
//! export, revue doc 19 R-605, ADR-0022).
//!
//! Conception (français) : le noyau est polyédrique ; une face courbe nommée (perçage,
//! cercle extrudé, congé d'arête droite) arrive en facettes planes portant toutes le même
//! nom de face. On regroupe les facettes connexes de même nom dont les normales diffèrent
//! et on cherche un **cylindre** qui passe exactement (à la tolérance près) par tous leurs
//! sommets : normales perpendiculaires à un même axe, sommets projetés sur un même cercle
//! (ajustement algébrique de Kåsa, exact quand les points sont sur le cercle). Le groupe
//! devient une seule face `CYLINDRICAL_SURFACE` ; ses bords sont repris en arêtes
//! analytiques : génératrice droite (`LINE`) ou cercle (`CIRCLE`) dans un plan
//! perpendiculaire à l'axe. Tout bord qui n'entre pas dans ces cas (intersection oblique →
//! ellipse, cylindre contre cylindre non tangent…) fait retomber le groupe en facettes :
//! le fichier reste exact et cohérent, jamais une surface analytique bordée de cordes.
//! Les arêtes sont découpées en « parcours » entre sommets de coin (sommet touché par plus
//! de deux faces ou répété dans une boucle) ; un parcours est calculé une seule fois et
//! partagé, à l'envers, par la face voisine.
//!
//! Les cônes, tores et sphères restent en facettes (plan dans l'ADR-0022) ; ils sont
//! comptés dans [`Plan::faceted_curved`] pour avertir l'utilisateur.

use crate::export::PolyFaces;
use kernel_api::gustave_math::{Point3, Vec3};
use std::collections::{BTreeMap, BTreeSet};

/// A cylinder recognised from facets.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Cylinder {
    /// A point of the axis.
    pub origin: Point3,
    /// Unit axis direction.
    pub axis: Vec3,
    /// Radius (mm).
    pub radius: f64,
    /// The facet normals point away from the axis (a boss), not towards it (a hole).
    pub outward: bool,
}

/// Surface carrying an exported face.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Surface {
    /// Plane with its unit outward normal.
    Plane(Vec3),
    /// Cylinder; `usize` is the recognised group it comes from.
    Cylinder(Cylinder, usize),
}

/// A face of the plan: surface and vertex loops (indices into the positions). For a
/// plane, `loops[0]` is the outer loop.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Face {
    pub surface: Surface,
    pub loops: Vec<Vec<u32>>,
}

/// Geometry of an edge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum EdgeGeom {
    /// Straight segment between the end vertices.
    Line,
    /// Circle (arc from the first to the last vertex counter-clockwise about `normal`,
    /// or the full circle when they are the same vertex).
    Circle {
        center: Point3,
        normal: Vec3,
        radius: f64,
    },
}

/// An edge: its vertices in the direction it is written (first and last are the end
/// vertices; equal for a closed edge) and its geometry.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Edge {
    pub verts: Vec<u32>,
    pub geom: EdgeGeom,
}

/// B-rep plan of a solid: faces, edges and, for each loop of each face, the oriented
/// edges (`true`: in the edge direction).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Plan {
    pub faces: Vec<Face>,
    pub edges: Vec<Edge>,
    pub loops: Vec<Vec<Vec<(usize, bool)>>>,
    /// Curved surfaces (connected facets of a same face name that are not coplanar) left
    /// as facets.
    pub faceted_curved: usize,
}

struct Dsu(Vec<usize>);

impl Dsu {
    fn find(&mut self, mut x: usize) -> usize {
        while self.0[x] != x {
            self.0[x] = self.0[self.0[x]];
            x = self.0[x];
        }
        x
    }
    fn union(&mut self, a: usize, b: usize) {
        let (ra, rb) = (self.find(a), self.find(b));
        if ra != rb {
            self.0[ra.max(rb)] = ra.min(rb);
        }
    }
}

fn key(a: u32, b: u32) -> (u32, u32) {
    (a.min(b), a.max(b))
}

/// Connected faces of a same face name whose normals differ (curved surfaces), in a
/// deterministic order.
pub(crate) fn curved_groups(pf: &PolyFaces) -> Vec<Vec<usize>> {
    let n = pf.faces.len();
    let mut seg: BTreeMap<(u32, u32), Vec<usize>> = BTreeMap::new();
    for (fi, f) in pf.faces.iter().enumerate() {
        for l in &f.loops {
            for i in 0..l.len() {
                seg.entry(key(l[i], l[(i + 1) % l.len()]))
                    .or_default()
                    .push(fi);
            }
        }
    }
    let mut dsu = Dsu((0..n).collect());
    for fs in seg.values() {
        if let [a, b] = fs.as_slice()
            && pf.faces[*a].source == pf.faces[*b].source
        {
            dsu.union(*a, *b);
        }
    }
    let mut comps: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for f in 0..n {
        let r = dsu.find(f);
        comps.entry(r).or_default().push(f);
    }
    comps
        .into_values()
        .filter(|c| {
            let n0 = pf.faces[c[0]].normal;
            c.len() >= 2 && c.iter().any(|&f| pf.faces[f].normal.dot(n0) < 1.0 - 1e-9)
        })
        .collect()
}

fn frame(n: Vec3) -> (Vec3, Vec3) {
    let x = n.any_orthogonal().normalized().unwrap_or(Vec3::X);
    (x, n.cross(x))
}

#[allow(clippy::needless_range_loop)] // élimination de Gauss : indices explicites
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
    x.iter().all(|v| v.is_finite()).then_some(x)
}

/// Cylinder through every vertex of the faces `group`, if there is one.
fn fit_cylinder(pf: &PolyFaces, group: &[usize], tol: f64, size: f64) -> Option<Cylinder> {
    let pts = &pf.positions;
    let n0 = pf.faces[group[0]].normal;
    let mut best = (0.0, Vec3::ZERO);
    for &f in group {
        let c = n0.cross(pf.faces[f].normal);
        if c.length() > best.0 {
            best = (c.length(), c);
        }
    }
    if best.0 < 1e-6 {
        return None;
    }
    let axis = best.1.normalized()?;
    if group
        .iter()
        .any(|&f| pf.faces[f].normal.dot(axis).abs() > 1e-7)
    {
        return None;
    }
    let verts: BTreeSet<u32> = group
        .iter()
        .flat_map(|&f| pf.faces[f].loops.iter().flatten().copied())
        .collect();
    if verts.len() < 3 {
        return None;
    }
    // Kåsa : x² + y² + D x + E y + F = 0, moindres carrés, coordonnées centrées.
    let (e1, e2) = frame(axis);
    let mean = verts
        .iter()
        .fold(Vec3::ZERO, |a, &v| a + pts[v as usize].to_vec())
        * (1.0 / verts.len() as f64);
    let m0 = Point3::ORIGIN + mean;
    let q = |v: u32| {
        let d = pts[v as usize] - m0;
        (d.dot(e1), d.dot(e2))
    };
    let mut m = [[0.0f64; 3]; 3];
    let mut b = [0.0f64; 3];
    for &v in &verts {
        let (x, y) = q(v);
        let a = [x, y, 1.0];
        let rhs = -(x * x + y * y);
        for r in 0..3 {
            for c in 0..3 {
                m[r][c] += a[r] * a[c];
            }
            b[r] += a[r] * rhs;
        }
    }
    let [d, e, f] = solve3(m, b)?;
    let (cx, cy) = (-d / 2.0, -e / 2.0);
    let r2 = cx * cx + cy * cy - f;
    if !(r2.is_finite() && r2 > 0.0) {
        return None;
    }
    let radius = r2.sqrt();
    if radius > 1e3 * size || radius < tol {
        return None;
    }
    if verts.iter().any(|&v| {
        let (x, y) = q(v);
        (((x - cx).powi(2) + (y - cy).powi(2)).sqrt() - radius).abs() > tol
    }) {
        return None;
    }
    let origin = m0 + e1 * cx + e2 * cy;
    // Les normales regardent toutes l'axe ou s'en détournent toutes.
    let mut sense = 0i32;
    for &fi in group {
        let face = &pf.faces[fi];
        let outer = face.loops.first()?;
        let c = outer
            .iter()
            .fold(Vec3::ZERO, |a, &v| a + pts[v as usize].to_vec())
            * (1.0 / outer.len() as f64);
        let rel = (Point3::ORIGIN + c) - origin;
        let radial = (rel - axis * rel.dot(axis)).normalized()?;
        let s = radial.dot(face.normal);
        if s.abs() < 0.5 {
            return None;
        }
        let s = if s > 0.0 { 1 } else { -1 };
        if sense != 0 && s != sense {
            return None;
        }
        sense = s;
    }
    Some(Cylinder {
        origin,
        axis,
        radius,
        outward: sense > 0,
    })
}

/// Boundary loops of the union of the faces `group` (segments used in both directions
/// inside the group cancel out); `None` when a boundary vertex branches.
fn merged_loops(pf: &PolyFaces, group: &[usize]) -> Option<Vec<Vec<u32>>> {
    let mut directed: BTreeSet<(u32, u32)> = BTreeSet::new();
    for &f in group {
        for l in &pf.faces[f].loops {
            for i in 0..l.len() {
                directed.insert((l[i], l[(i + 1) % l.len()]));
            }
        }
    }
    let mut out: BTreeMap<u32, u32> = BTreeMap::new();
    for &(a, b) in &directed {
        if !directed.contains(&(b, a)) && out.insert(a, b).is_some() {
            return None;
        }
    }
    let mut loops = Vec::new();
    while let Some((&start, _)) = out.iter().next() {
        let mut lp = vec![start];
        let mut cur = out.remove(&start)?;
        while cur != start {
            lp.push(cur);
            cur = out.remove(&cur)?;
        }
        if lp.len() < 2 {
            return None;
        }
        loops.push(lp);
    }
    (!loops.is_empty()).then_some(loops)
}

fn collinear(pts: &[Point3], a: u32, b: u32, c: u32) -> bool {
    let (u, w) = (
        pts[b as usize] - pts[a as usize],
        pts[c as usize] - pts[b as usize],
    );
    u.dot(w) > 0.0 && u.cross(w).length() <= 1e-12 * u.length() * w.length()
}

/// Splits a polyline at its non-collinear vertices: one line per straight stretch.
fn lines(pts: &[Point3], verts: &[u32]) -> Vec<Edge> {
    let mut out = Vec::new();
    let mut start = 0;
    for i in 1..verts.len() {
        let last = i + 1 == verts.len();
        if last || !collinear(pts, verts[i - 1], verts[i], verts[i + 1]) {
            out.push(Edge {
                verts: vec![verts[start], verts[i]],
                geom: EdgeGeom::Line,
            });
            start = i;
        }
    }
    out
}

fn radial_distance(c: &Cylinder, p: Point3) -> f64 {
    let rel = p - c.origin;
    (rel - c.axis * rel.dot(c.axis)).length()
}

/// Geometry of the run `verts` between faces `fa` and `fb`; `Err(group)` when a
/// cylinder's boundary is not a line or a circle (the group falls back to facets).
fn classify(
    pts: &[Point3],
    verts: &[u32],
    fa: &Face,
    fb: &Face,
    tol: f64,
) -> Result<Vec<Edge>, usize> {
    let cyls: Vec<(Cylinder, usize)> = [fa.surface, fb.surface]
        .iter()
        .filter_map(|s| match s {
            Surface::Cylinder(c, g) => Some((*c, *g)),
            Surface::Plane(_) => None,
        })
        .collect();
    let Some(&(cyl, group)) = cyls.first() else {
        return Ok(lines(pts, verts));
    };
    let (first, last) = (verts[0], verts[verts.len() - 1]);
    let (p0, pn) = (pts[first as usize], pts[last as usize]);
    let on = |c: &Cylinder, p: Point3| (radial_distance(c, p) - c.radius).abs() <= tol;
    // Génératrice : parcours droit parallèle à l'axe, sur le(s) cylindre(s).
    let straight = first != last
        && (1..verts.len() - 1).all(|i| collinear(pts, verts[i - 1], verts[i], verts[i + 1]));
    if straight {
        let along = (pn - p0).normalized();
        if cyls.iter().all(|(c, _)| {
            along.is_some_and(|d| d.dot(c.axis).abs() >= 1.0 - 1e-9) && on(c, p0) && on(c, pn)
        }) {
            return Ok(vec![Edge {
                verts: vec![first, last],
                geom: EdgeGeom::Line,
            }]);
        }
        return Err(group);
    }
    // Cercle : un cylindre contre un plan perpendiculaire à son axe.
    let plane = [fa.surface, fb.surface].iter().find_map(|s| match s {
        Surface::Plane(n) => Some(*n),
        Surface::Cylinder(..) => None,
    });
    if !plane.is_some_and(|n| cyls.len() == 1 && n.dot(cyl.axis).abs() >= 1.0 - 1e-9) {
        return Err(group);
    }
    if verts.len() < 3 || !on(&cyl, p0) || !on(&cyl, pn) {
        return Err(group);
    }
    if verts
        .iter()
        .any(|&v| radial_distance(&cyl, pts[v as usize]) > cyl.radius + tol)
    {
        return Err(group);
    }
    let center = cyl.origin + cyl.axis * (p0 - cyl.origin).dot(cyl.axis);
    let p1 = pts[verts[1] as usize];
    let turn = (p0 - center).cross(p1 - center).dot(cyl.axis);
    let normal = if turn >= 0.0 { cyl.axis } else { -cyl.axis };
    Ok(vec![Edge {
        verts: vec![first, last],
        geom: EdgeGeom::Circle {
            center,
            normal,
            radius: cyl.radius,
        },
    }])
}

type Loops = Vec<Vec<Vec<(usize, bool)>>>;

/// Runs already written: canonical key → (edges, directed reference segment).
type Runs = BTreeMap<(u32, u32), (Vec<usize>, (u32, u32))>;

/// Edges and oriented loops of `faces`; `Err(group)` names a cylinder group to drop.
fn edge_plan(pts: &[Point3], faces: &[Face], tol: f64) -> Result<(Vec<Edge>, Loops), usize> {
    let mut seg: BTreeMap<(u32, u32), Vec<usize>> = BTreeMap::new();
    let mut vertex_faces: BTreeMap<u32, BTreeSet<usize>> = BTreeMap::new();
    let mut repeated: BTreeSet<u32> = BTreeSet::new();
    for (fi, f) in faces.iter().enumerate() {
        let mut seen: BTreeSet<u32> = BTreeSet::new();
        for l in &f.loops {
            for i in 0..l.len() {
                seg.entry(key(l[i], l[(i + 1) % l.len()]))
                    .or_default()
                    .push(fi);
                vertex_faces.entry(l[i]).or_default().insert(fi);
                if !seen.insert(l[i]) {
                    repeated.insert(l[i]);
                }
            }
        }
    }
    // Un segment doit séparer exactement deux faces ; sinon, le groupe cylindrique fautif
    // retombe en facettes.
    for fs in seg.values() {
        if fs.len() != 2 || fs[0] == fs[1] {
            for &f in fs {
                if let Surface::Cylinder(_, g) = faces[f].surface {
                    return Err(g);
                }
            }
        }
    }
    let corner =
        |v: u32| repeated.contains(&v) || vertex_faces.get(&v).map_or(0, BTreeSet::len) != 2;
    let mut edges: Vec<Edge> = Vec::new();
    // Parcours déjà écrit : clé canonique → (arêtes, segment orienté de référence).
    let mut runs: Runs = BTreeMap::new();
    let mut loops: Loops = Vec::with_capacity(faces.len());
    for (fi, f) in faces.iter().enumerate() {
        let mut face_loops = Vec::with_capacity(f.loops.len());
        for lp in &f.loops {
            let m = lp.len();
            let other = |i: usize| -> usize {
                let fs = &seg[&key(lp[i % m], lp[(i + 1) % m])];
                if fs[0] == fi {
                    fs.get(1).copied().unwrap_or(fi)
                } else {
                    fs[0]
                }
            };
            let breaks: Vec<usize> = (0..m)
                .filter(|&i| corner(lp[i]) || other(i + m - 1) != other(i))
                .collect();
            // (indice du premier segment, sommets du parcours).
            let mut pieces: Vec<(usize, Vec<u32>)> = Vec::new();
            if breaks.is_empty() {
                let s = (0..m).min_by_key(|&i| lp[i]).unwrap_or(0);
                let mut run: Vec<u32> = (0..m).map(|k| lp[(s + k) % m]).collect();
                run.push(lp[s]);
                pieces.push((s, run));
            } else {
                for (j, &b) in breaks.iter().enumerate() {
                    let e = breaks[(j + 1) % breaks.len()];
                    let len = if e > b { e - b } else { e + m - b };
                    pieces.push((b, (0..=len).map(|k| lp[(b + k) % m]).collect()));
                }
            }
            let mut oriented = Vec::new();
            for (start, run) in pieces {
                let k = (0..run.len() - 1)
                    .map(|i| key(run[i], run[i + 1]))
                    .min()
                    .unwrap_or((0, 0));
                if let Some((list, reference)) = runs.get(&k) {
                    let forward = run.windows(2).any(|w| (w[0], w[1]) == *reference);
                    if forward {
                        oriented.extend(list.iter().map(|&e| (e, true)));
                    } else {
                        oriented.extend(list.iter().rev().map(|&e| (e, false)));
                    }
                    continue;
                }
                let neighbour = &faces[other(start)];
                let made = classify(pts, &run, f, neighbour, tol)?;
                let ids: Vec<usize> = (edges.len()..edges.len() + made.len()).collect();
                edges.extend(made);
                oriented.extend(ids.iter().map(|&e| (e, true)));
                runs.insert(k, (ids, (run[0], run[1])));
            }
            face_loops.push(oriented);
        }
        loops.push(face_loops);
    }
    Ok((edges, loops))
}

/// Builds the B-rep plan of planar faces `pf`, recognising cylinders (`size`: diagonal of
/// the solid's bounding box, for tolerances).
pub(crate) fn plan(pf: &PolyFaces, size: f64) -> Plan {
    let tol = 1e-7 * size.max(1.0);
    let groups = curved_groups(pf);
    let mut live: Vec<Option<Cylinder>> = groups
        .iter()
        .map(|g| fit_cylinder(pf, g, tol, size))
        .collect();
    let mut merged: Vec<Option<Vec<Vec<u32>>>> = groups
        .iter()
        .zip(&live)
        .map(|(g, c)| c.and_then(|_| merged_loops(pf, g)))
        .collect();
    for (c, m) in live.iter_mut().zip(&merged) {
        if m.is_none() {
            *c = None;
        }
    }
    loop {
        let mut owner: Vec<Option<usize>> = vec![None; pf.faces.len()];
        for (gi, g) in groups.iter().enumerate() {
            if live[gi].is_some() {
                for &f in g {
                    owner[f] = Some(gi);
                }
            }
        }
        let mut faces = Vec::with_capacity(pf.faces.len());
        let mut emitted: BTreeSet<usize> = BTreeSet::new();
        for (fi, f) in pf.faces.iter().enumerate() {
            match owner[fi] {
                None => faces.push(Face {
                    surface: Surface::Plane(f.normal),
                    loops: f.loops.clone(),
                }),
                Some(gi) => {
                    if emitted.insert(gi)
                        && let (Some(c), Some(l)) = (live[gi], merged[gi].as_ref())
                    {
                        faces.push(Face {
                            surface: Surface::Cylinder(c, gi),
                            loops: l.clone(),
                        });
                    }
                }
            }
        }
        match edge_plan(&pf.positions, &faces, tol) {
            Ok((edges, loops)) => {
                let faceted_curved = live.iter().filter(|c| c.is_none()).count();
                return Plan {
                    faces,
                    edges,
                    loops,
                    faceted_curved,
                };
            }
            Err(g) => {
                live[g] = None;
                merged[g] = None;
            }
        }
    }
}
