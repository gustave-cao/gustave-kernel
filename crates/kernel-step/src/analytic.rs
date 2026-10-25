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
//! Un groupe qui n'est pas un cylindre peut être un **cône** (revue doc 19 R-1137) : fond
//! de perçage à pointe, chanfrein d'arbre ou de trou. Ses normales font toutes le même angle
//! avec l'axe ; ses sommets forment deux cercles coaxiaux (ou un cercle et la pointe). Il
//! devient une face `CONICAL_SURFACE`, et le bord commun avec le cylindre voisin est un
//! cercle : le cylindre n'est plus découpé en cordes par les facettes du cône et reste
//! exact. Deux surfaces de révolution coaxiales se bordent donc par un cercle, comme une
//! surface de révolution et un plan perpendiculaire à son axe.
//!
//! Un trou qui débouche dans une paroi parallèle à son axe (paroi de poche, revue doc 19
//! lot F) : la paroi coupe des facettes entre deux sommets du polygone, et les sommets de
//! coupe sont sur des cordes, à l'intérieur du cercle. Le cercle est alors ajusté sur les
//! autres sommets, et chaque sommet de coupe est déplacé sur le cercle exact le long de la
//! paroi (intersection de la paroi et du plan perpendiculaire à l'axe) : il reste sur la
//! paroi et sur les faces planes perpendiculaires à l'axe qui le touchent, et devient le
//! vrai point d'intersection paroi / cylindre. Les positions déplacées sont dans
//! [`Plan::positions`] ; un groupe qui retombe en facettes garde ses sommets d'origine.
//!
//! Les tores et sphères restent en facettes (plan dans l'ADR-0022) ; ils sont comptés dans
//! [`Plan::faceted_curved`] pour avertir l'utilisateur.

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

/// A cone recognised from facets (STEP `CONICAL_SURFACE`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Cone {
    /// Centre of the reference circle, on the axis.
    pub origin: Point3,
    /// Unit axis direction, along which the radius grows.
    pub axis: Vec3,
    /// Radius of the reference circle (mm, > 0).
    pub radius: f64,
    /// Tangent of the semi-angle (> 0): radius growth per unit of height along `axis`.
    pub tan: f64,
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
    /// Cone; `usize` is the recognised group it comes from.
    Cone(Cone, usize),
}

/// A surface of revolution seen through its axis: cylinder (`tan == 0`) or cone.
#[derive(Debug, Clone, Copy)]
struct Revolved {
    origin: Point3,
    axis: Vec3,
    radius: f64,
    tan: f64,
    group: usize,
}

impl Revolved {
    fn of(s: &Surface) -> Option<Self> {
        match *s {
            Surface::Plane(_) => None,
            Surface::Cylinder(c, group) => Some(Self {
                origin: c.origin,
                axis: c.axis,
                radius: c.radius,
                tan: 0.0,
                group,
            }),
            Surface::Cone(k, group) => Some(Self {
                origin: k.origin,
                axis: k.axis,
                radius: k.radius,
                tan: k.tan,
                group,
            }),
        }
    }
    fn height(&self, p: Point3) -> f64 {
        (p - self.origin).dot(self.axis)
    }
    fn radius_at(&self, p: Point3) -> f64 {
        self.radius + self.tan * self.height(p)
    }
    fn axis_distance(&self, p: Point3) -> f64 {
        let rel = p - self.origin;
        (rel - self.axis * rel.dot(self.axis)).length()
    }
    fn contains(&self, p: Point3, tol: f64) -> bool {
        (self.axis_distance(p) - self.radius_at(p)).abs() <= tol
    }
    fn coaxial(&self, o: &Self, tol: f64) -> bool {
        self.axis.dot(o.axis).abs() >= 1.0 - 1e-9 && self.axis_distance(o.origin) <= tol
    }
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
    /// Vertex positions to write: those of the solid, with the cut vertices of the
    /// recognised cylinders moved onto their circle.
    pub positions: Vec<Point3>,
}

/// Faces touching each vertex, and the faces of every curved group (a coaxial surface of
/// revolution bounding a hole is not a wall).
struct VertexFaces {
    faces: BTreeMap<u32, Vec<usize>>,
    curved: BTreeSet<usize>,
}

/// Moves of cut vertices onto a cylinder: (vertex, new position).
type Snaps = Vec<(u32, Point3)>;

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

/// Cylinder through every vertex of the faces `group`, if there is one; otherwise a
/// cylinder through the vertices that only touch the group and planes perpendicular to
/// its axis, the others (cut by a wall parallel to the axis) being moved onto it.
fn fit_cylinder(
    pf: &PolyFaces,
    vf: &VertexFaces,
    group: &[usize],
    tol: f64,
    size: f64,
) -> Option<(Cylinder, Snaps)> {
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
    let verts: Vec<u32> = group_vertices(pf, group).into_iter().collect();
    let (origin, radius, snaps) = match fit_circle(pts, &verts, axis, tol, size) {
        Some((o, r)) => (o, r, Vec::new()),
        None => fit_cut_circle(pf, vf, group, &verts, axis, tol, size)
            .or_else(|| fit_offset_circle(pf, vf, group, &verts, axis, tol, size))?,
    };
    // Les normales regardent toutes l'axe ou s'en détournent toutes.
    let outward = normal_sense(pf, group, origin, axis, 0.5)?;
    Some((
        Cylinder {
            origin,
            axis,
            radius,
            outward,
        },
        snaps,
    ))
}

/// Circle of a hole cut by a wall parallel to its axis (revue doc 19, lot F): fitted on
/// the vertices touching only the group and planes perpendicular to `axis`; every other
/// vertex touches one wall plane parallel to the axis, lies inside the circle, and is
/// moved onto it along the wall.
fn fit_cut_circle(
    pf: &PolyFaces,
    vf: &VertexFaces,
    group: &[usize],
    verts: &[u32],
    axis: Vec3,
    tol: f64,
    size: f64,
) -> Option<(Point3, f64, Snaps)> {
    let pts = &pf.positions;
    let parallel = |n: Vec3| n.dot(axis).abs() >= 1.0 - 1e-9;
    // Normale de la paroi touchée par un sommet (`None` : aucune ; `Some(None)` : paroi
    // inutilisable — oblique, ou deux parois différentes).
    let wall = |v: u32| -> Option<Option<Vec3>> {
        let mut w: Option<Vec3> = None;
        for &f in vf.faces.get(&v)? {
            if group.contains(&f) || vf.curved.contains(&f) || parallel(pf.faces[f].normal) {
                continue;
            }
            let n = pf.faces[f].normal;
            if n.dot(axis).abs() > 1e-9 {
                return Some(None);
            }
            match w {
                Some(m) if m.dot(n) < 1.0 - 1e-9 => return Some(None),
                _ => w = Some(n),
            }
        }
        w.map(Some)
    };
    let mut on = Vec::new();
    let mut cut = Vec::new();
    for &v in verts {
        match wall(v) {
            None => on.push(v),
            Some(Some(n)) => cut.push((v, n)),
            Some(None) => return None,
        }
    }
    if cut.is_empty() || on.len() < 3 {
        return None;
    }
    let (origin, radius) = fit_circle(pts, &on, axis, tol, size)?;
    let mut snaps = Vec::with_capacity(cut.len());
    for (v, n) in cut {
        let p = pts[v as usize];
        let rel = p - origin;
        let q = rel - axis * rel.dot(axis);
        let d = n.cross(axis).normalized()?;
        // |q + t d| = r, le plus petit déplacement ; le sommet est sur une corde, donc à
        // l'intérieur du cercle, et le déplacement reste petit devant le rayon.
        let b = q.dot(d);
        let disc = b * b - (q.length_squared() - radius * radius);
        if q.length() > radius + tol || disc < 0.0 {
            return None;
        }
        let root = disc.sqrt();
        let t = if (-b + root).abs() <= (-b - root).abs() {
            -b + root
        } else {
            -b - root
        };
        if t.abs() > 0.25 * radius {
            return None;
        }
        snaps.push((v, p + d * t));
    }
    Some((origin, radius, snaps))
}

/// Largest gap, relative to the radius, between the circle of the inner vertices of an
/// offset round and the walls tangent to it ([`fit_offset_circle`]): the sag of facets
/// 23° apart, far coarser than any chordal tolerance in use.
const OFFSET_ROUND_GAP: f64 = 0.02;

/// Round offset by a shell (revue doc 19, lot H3, R-1604): every facet of a faceted round
/// moved inwards by the wall thickness `t`. Its inner vertices lie on a circle smaller by
/// `t (1 / cos(θ/2) − 1)` (θ: angle between facets) than the exact offset cylinder,
/// and its end vertices on the offset walls, which the exact cylinder touches. The
/// cylinder is taken tangent to those walls (they must agree, `tol`); the inner vertices
/// are moved radially onto it (less than [`OFFSET_ROUND_GAP`] of the radius, within the
/// planes perpendicular to the axis they touch), the end vertices along their wall to the
/// tangent point. A vertex touching two different walls leaves the group faceted. A
/// vertex shared with another curved group is moved too: [`plan`] keeps the move only
/// if that group is recognised as well.
///
/// A wall may be oblique to the axis: the flat strips of a chamfer, along a level of a
/// cone ([`fit_cone`], the chamfer of a faceted round) or above a round. Only its trace
/// in the plane of the vertex (perpendicular to the axis) counts: the end vertices move
/// along that trace, so they stay on the wall.
///
/// Conception (français) : la coque d'un congé facetté (polygone inscrit dans le cercle
/// R) donne un polygone inscrit dans le cercle R − t / cos(θ/2), alors que les parois
/// décalées restent à R − t de l'axe, tangentes au vrai cylindre décalé. On écrit ce vrai
/// cylindre (rayon R − t, celui que l'utilisateur attend : 3 mm pour un congé de 5 mm et
/// une coque de 2 mm) et on y pose les sommets ; le déplacement reste sous la flèche des
/// facettes.
#[allow(clippy::too_many_arguments)]
fn fit_offset_circle(
    pf: &PolyFaces,
    vf: &VertexFaces,
    group: &[usize],
    verts: &[u32],
    axis: Vec3,
    tol: f64,
    size: f64,
) -> Option<(Point3, f64, Snaps)> {
    let pts = &pf.positions;
    let parallel = |n: Vec3| n.dot(axis).abs() >= 1.0 - 1e-9;
    let mut on = Vec::new();
    let mut cut: Vec<(u32, Vec3)> = Vec::new();
    for &v in verts {
        let mut wall: Option<Vec3> = None;
        for &f in vf.faces.get(&v)? {
            // Une autre surface courbe (le cône du chanfrein au-dessus d'un congé décalé)
            // déplace le sommet de la même façon si elle est reconnue ; sinon `plan`
            // remet ce groupe en facettes (aucun sommet ne quitte une face plane).
            if group.contains(&f) || vf.curved.contains(&f) || parallel(pf.faces[f].normal) {
                continue;
            }
            let n = pf.faces[f].normal;
            // Paroi oblique (bande de chanfrein) : sa trace dans le plan du niveau.
            let n = if n.dot(axis).abs() <= 1e-9 {
                n
            } else {
                (n - axis * n.dot(axis)).normalized()?
            };
            match wall {
                Some(m) if m.dot(n) < 1.0 - 1e-9 => return None,
                _ => wall = Some(n),
            }
        }
        match wall {
            None => on.push(v),
            Some(n) => cut.push((v, n)),
        }
    }
    if cut.is_empty() || on.len() < 3 {
        return None;
    }
    let (origin, inner) = fit_circle(pts, &on, axis, tol, size)?;
    let radial = |p: Point3| {
        let rel = p - origin;
        rel - axis * rel.dot(axis)
    };
    // Rayon : distance de l'axe aux parois, la même pour toutes.
    let mut radius: Option<f64> = None;
    for &(v, n) in &cut {
        let d = radial(pts[v as usize]).dot(n).abs();
        match radius {
            Some(r) if (r - d).abs() > tol => return None,
            Some(_) => {}
            None => radius = Some(d),
        }
    }
    let radius = radius?;
    let gap = radius - inner;
    if gap < -tol || gap > OFFSET_ROUND_GAP * radius {
        return None;
    }
    let mut snaps = Vec::with_capacity(verts.len());
    for &v in &on {
        let p = pts[v as usize];
        let q = radial(p);
        let u = q.normalized()?;
        snaps.push((v, p + (u * radius - q)));
    }
    for (v, n) in cut {
        let p = pts[v as usize];
        let q = radial(p);
        let side = if q.dot(n) >= 0.0 { n } else { n * -1.0 };
        let delta = side * radius - q;
        // Le déplacement reste dans la paroi (le point de contact est sur elle) et petit.
        if delta.dot(n).abs() > tol || delta.length() > 0.25 * radius {
            return None;
        }
        snaps.push((v, p + delta));
    }
    Some((origin, radius, snaps))
}

fn group_vertices(pf: &PolyFaces, group: &[usize]) -> BTreeSet<u32> {
    group
        .iter()
        .flat_map(|&f| pf.faces[f].loops.iter().flatten().copied())
        .collect()
}

/// Circle through the vertices `verts` seen along `axis` (Kåsa least squares, centred
/// coordinates): its centre, in the plane through the vertices' centroid, and its radius;
/// `None` when a vertex is off the circle by more than `tol`.
fn fit_circle(
    pts: &[Point3],
    verts: &[u32],
    axis: Vec3,
    tol: f64,
    size: f64,
) -> Option<(Point3, f64)> {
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
    for &v in verts {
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
    Some((m0 + e1 * cx + e2 * cy, radius))
}

/// `Some(true)` when every facet normal of `group` points away from the axis, `Some(false)`
/// when they all point towards it; `None` when they disagree or a radial component is
/// below `min`.
fn normal_sense(
    pf: &PolyFaces,
    group: &[usize],
    origin: Point3,
    axis: Vec3,
    min: f64,
) -> Option<bool> {
    let pts = &pf.positions;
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
        if s.abs() < min {
            return None;
        }
        let s = if s > 0.0 { 1 } else { -1 };
        if sense != 0 && s != sense {
            return None;
        }
        sense = s;
    }
    Some(sense > 0)
}

/// Cone through every vertex of the faces `group`, if there is one: the facet normals
/// make a same angle with the axis, and the vertices form two coaxial circles of
/// different radii (or one circle and the apex).
fn fit_cone(
    pf: &PolyFaces,
    vf: &VertexFaces,
    group: &[usize],
    tol: f64,
    size: f64,
) -> Option<(Cone, Snaps)> {
    let pts = &pf.positions;
    let normals: Vec<Vec3> = group.iter().map(|&f| pf.faces[f].normal).collect();
    // Les pointes des normales sont sur un cercle de la sphère unité : l'axe est la
    // normale du plan de ce cercle.
    let n0 = normals[0];
    let d1 = normals
        .iter()
        .map(|&n| n - n0)
        .max_by(|a, b| a.length().total_cmp(&b.length()))?;
    let axis = normals
        .iter()
        .map(|&n| d1.cross(n - n0))
        .max_by(|a, b| a.length().total_cmp(&b.length()))?;
    if axis.length() < 1e-6 {
        return None;
    }
    let axis = axis.normalized()?;
    let c = n0.dot(axis);
    if c.abs() < 1e-6
        || c.abs() > 1.0 - 1e-6
        || normals.iter().any(|n| (n.dot(axis) - c).abs() > 1e-7)
    {
        return None;
    }
    // Sommets rangés par hauteur le long de l'axe : deux niveaux exactement.
    let verts = group_vertices(pf, group);
    let base = pts[*verts.first()? as usize];
    let mut by_height: Vec<(f64, u32)> = verts
        .iter()
        .map(|&v| ((pts[v as usize] - base).dot(axis), v))
        .collect();
    by_height.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let mut levels: Vec<Vec<u32>> = Vec::new();
    let mut last = f64::NEG_INFINITY;
    for &(h, v) in &by_height {
        if h - last > tol {
            levels.push(Vec::new());
        }
        if let Some(l) = levels.last_mut() {
            l.push(v);
        }
        last = h;
    }
    if levels.len() != 2 {
        return None;
    }
    let mut circles: Vec<(Point3, f64)> = Vec::with_capacity(2);
    let mut snaps = Snaps::new();
    for l in &levels {
        match l.len() {
            1 => circles.push((pts[l[0] as usize], 0.0)),
            2 => return None,
            _ => match fit_circle(pts, l, axis, tol, size) {
                Some(c) => circles.push(c),
                // Chanfrein d'un congé facetté : niveau décalé, bordé par les bandes
                // planes du chanfrein (R-1604).
                None => {
                    let (o, r, moved) = fit_offset_circle(pf, vf, group, l, axis, tol, size)?;
                    circles.push((o, r));
                    snaps.extend(moved);
                }
            },
        }
    }
    let ((c0, r0), (c1, r1)) = (circles[0], circles[1]);
    let off = c1 - c0;
    let h = off.dot(axis);
    if (off - axis * h).length() > tol || (r1 - r0).abs() <= tol || h.abs() <= tol {
        return None;
    }
    // Axe orienté vers les grands rayons ; cercle de référence : le plus grand.
    let (axis, origin, radius, small) = if r1 > r0 {
        (if h > 0.0 { axis } else { -axis }, c1, r1, r0)
    } else {
        (if h > 0.0 { -axis } else { axis }, c0, r0, r1)
    };
    let tan = (radius - small) / h.abs();
    let outward = normal_sense(pf, group, origin, axis, 1e-3)?;
    Some((
        Cone {
            origin,
            axis,
            radius,
            tan,
            outward,
        },
        snaps,
    ))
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

/// Geometry of the run `verts` between faces `fa` and `fb`; `Err(group)` when the
/// boundary of a cylinder or a cone is not a line or a circle (the group falls back to
/// facets).
fn classify(
    pts: &[Point3],
    verts: &[u32],
    fa: &Face,
    fb: &Face,
    tol: f64,
) -> Result<Vec<Edge>, usize> {
    let revs: Vec<Revolved> = [fa.surface, fb.surface]
        .iter()
        .filter_map(Revolved::of)
        .collect();
    let Some(&rev) = revs.first() else {
        return Ok(lines(pts, verts));
    };
    let group = rev.group;
    let (first, last) = (verts[0], verts[verts.len() - 1]);
    let (p0, pn) = (pts[first as usize], pts[last as usize]);
    // Génératrice : parcours droit parallèle à l'axe, sur le(s) cylindre(s), ou, sur un
    // cône, droit dans un plan axial et passant par la pointe (chanfrein d'un coin
    // arrondi bordé par les bandes planes du chanfrein, revue doc 19, lot H3, R-1604) :
    // extrémités et milieu sur le cône.
    let straight = first != last
        && (1..verts.len() - 1).all(|i| collinear(pts, verts[i - 1], verts[i], verts[i + 1]));
    if straight {
        let along = (pn - p0).normalized();
        let generatrix = |r: &Revolved, d: Vec3| {
            if r.tan == 0.0 {
                return d.dot(r.axis).abs() >= 1.0 - 1e-9;
            }
            let rel = p0 - r.origin;
            let Some(radial) = (rel - r.axis * rel.dot(r.axis)).normalized() else {
                return false;
            };
            let mid = p0 + (pn - p0) * 0.5;
            d.dot(r.axis.cross(radial)).abs() <= 1e-9 && r.contains(mid, tol)
        };
        if revs.iter().all(|r| {
            along.is_some_and(|d| generatrix(r, d)) && r.contains(p0, tol) && r.contains(pn, tol)
        }) {
            return Ok(vec![Edge {
                verts: vec![first, last],
                geom: EdgeGeom::Line,
            }]);
        }
        return Err(group);
    }
    // Cercle : une surface de révolution contre un plan perpendiculaire à son axe, ou
    // deux surfaces de révolution coaxiales (cylindre et cône d'un chanfrein ou d'un fond
    // de perçage).
    let plane = [fa.surface, fb.surface].iter().find_map(|s| match s {
        Surface::Plane(n) => Some(*n),
        Surface::Cylinder(..) | Surface::Cone(..) => None,
    });
    let pair = match (revs.as_slice(), plane) {
        ([_], Some(n)) => n.dot(rev.axis).abs() >= 1.0 - 1e-9,
        ([a, b], None) => a.coaxial(b, tol),
        _ => false,
    };
    if !pair
        || verts.len() < 3
        || revs
            .iter()
            .any(|r| !r.contains(p0, tol) || !r.contains(pn, tol))
    {
        return Err(group);
    }
    let h0 = rev.height(p0);
    let radius = rev.radius_at(p0);
    if radius <= tol
        || verts.iter().any(|&v| {
            let p = pts[v as usize];
            (rev.height(p) - h0).abs() > tol || rev.axis_distance(p) > radius + tol
        })
    {
        return Err(group);
    }
    let center = rev.origin + rev.axis * h0;
    let p1 = pts[verts[1] as usize];
    let turn = (p0 - center).cross(p1 - center).dot(rev.axis);
    let normal = if turn >= 0.0 { rev.axis } else { -rev.axis };
    Ok(vec![Edge {
        verts: vec![first, last],
        geom: EdgeGeom::Circle {
            center,
            normal,
            radius,
        },
    }])
}

type Loops = Vec<Vec<Vec<(usize, bool)>>>;

/// Runs already written: canonical key → (edges, directed reference segment).
type Runs = BTreeMap<(u32, u32), (Vec<usize>, (u32, u32))>;

/// Edges and oriented loops of `faces`; `Err(group)` names a cylinder or cone group to
/// drop.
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
    // Un segment doit séparer exactement deux faces ; sinon, le groupe courbe fautif
    // retombe en facettes.
    for fs in seg.values() {
        if fs.len() != 2 || fs[0] == fs[1] {
            for &f in fs {
                if let Some(r) = Revolved::of(&faces[f].surface) {
                    return Err(r.group);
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

/// Builds the B-rep plan of planar faces `pf`, recognising cylinders and cones (`size`:
/// diagonal of the solid's bounding box, for tolerances).
pub(crate) fn plan(pf: &PolyFaces, size: f64) -> Plan {
    let tol = 1e-7 * size.max(1.0);
    let groups = curved_groups(pf);
    let mut vf = VertexFaces {
        faces: BTreeMap::new(),
        curved: groups.iter().flatten().copied().collect(),
    };
    for (fi, f) in pf.faces.iter().enumerate() {
        for &v in f.loops.iter().flatten() {
            let list = vf.faces.entry(v).or_default();
            if list.last() != Some(&fi) {
                list.push(fi);
            }
        }
    }
    let mut snaps: Vec<Snaps> = vec![Vec::new(); groups.len()];
    let mut live: Vec<Option<Surface>> = groups
        .iter()
        .enumerate()
        .map(|(gi, g)| match fit_cylinder(pf, &vf, g, tol, size) {
            Some((c, moved)) => {
                snaps[gi] = moved;
                Some(Surface::Cylinder(c, gi))
            }
            None => fit_cone(pf, &vf, g, tol, size).map(|(k, moved)| {
                snaps[gi] = moved;
                Surface::Cone(k, gi)
            }),
        })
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
                            surface: c,
                            loops: l.clone(),
                        });
                    }
                }
            }
        }
        // Un sommet déplacé reste sur toute face plane écrite (paroi, plan perpendiculaire à
        // l'axe, facette d'une surface non reconnue) ; sinon le groupe qui le déplace
        // retombe en facettes (revue doc 19, lot H3, R-1604).
        let stray = snaps.iter().enumerate().find_map(|(gi, moved)| {
            live[gi]?;
            moved
                .iter()
                .any(|&(v, p)| {
                    let delta = p - pf.positions[v as usize];
                    vf.faces.get(&v).is_some_and(|fs| {
                        fs.iter().any(|&f| {
                            owner[f].is_none() && pf.faces[f].normal.dot(delta).abs() > tol
                        })
                    })
                })
                .then_some(gi)
        });
        if let Some(gi) = stray {
            live[gi] = None;
            merged[gi] = None;
            continue;
        }
        // Sommets de coupe des cylindres retenus, posés sur leur cercle.
        let mut positions = pf.positions.clone();
        for (gi, moved) in snaps.iter().enumerate() {
            if live[gi].is_some() {
                for &(v, p) in moved {
                    positions[v as usize] = p;
                }
            }
        }
        match edge_plan(&positions, &faces, tol) {
            Ok((edges, loops)) => {
                let faceted_curved = live.iter().filter(|c| c.is_none()).count();
                return Plan {
                    faces,
                    edges,
                    loops,
                    faceted_curved,
                    positions,
                };
            }
            Err(g) => {
                live[g] = None;
                merged[g] = None;
            }
        }
    }
}
