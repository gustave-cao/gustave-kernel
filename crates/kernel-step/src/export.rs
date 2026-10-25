//! STEP export of polyhedral solids.
//!
//! Conception (français) : un solide du noyau polyédrique est un maillage fermé dont
//! chaque triangle porte le nom de sa face d'origine. On reconstruit des faces planes
//! polygonales en regroupant les triangles adjacents qui ont **le même nom de face** et
//! sont coplanaires (union-find sur les arêtes, puis vérification de la planéité du
//! groupe ; un groupe non plan est rendu triangle par triangle). Les bords de chaque
//! groupe sont chaînés en boucles (au sommet de pincement, on prend l'arête sortante qui
//! tourne le plus à droite, ce qui garde des boucles simples) ; la boucle de plus grande
//! aire positive est extérieure, les autres sont des trous. Les sommets colinéaires
//! partagés par exactement deux faces sont retirés (arêtes plus longues, mêmes de part et
//! d'autre), les autres sont gardés pour que les arêtes restent communes aux deux faces.
//!
//! Sortie : `MANIFOLD_SOLID_BREP` à faces `ADVANCED_FACE` (PLANE, EDGE_LOOP,
//! ORIENTED_EDGE, EDGE_CURVE + LINE, VERTEX_POINT) ou, en repli, `FACETED_BREP` à
//! boucles `POLY_LOOP` ; structure produit (PRODUCT, PRODUCT_DEFINITION,
//! SHAPE_DEFINITION_REPRESENTATION…), unités en millimètres, incertitude, couleurs
//! (`STYLED_ITEM`) et, pour plusieurs solides, un assemblage
//! (NEXT_ASSEMBLY_USAGE_OCCURRENCE + ITEM_DEFINED_TRANSFORMATION identité).

use crate::error::{StepError, StepResult};
use crate::part21::{Header, Param, Part21Writer, Record, p};
use kernel_api::gustave_math::{Point3, Vec3};
use kernel_api::{Mesh, weld_map};
use std::collections::{HashMap, HashSet};

/// Application protocol (schema) written in FILE_SCHEMA.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Schema {
    /// AP214 (`AUTOMOTIVE_DESIGN`), the most widely read schema.
    #[default]
    Ap214,
    /// AP242 (managed model based 3D engineering).
    Ap242,
}

impl Schema {
    /// Schema identifier of FILE_SCHEMA.
    pub fn identifier(self) -> &'static str {
        match self {
            Schema::Ap214 => "AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }",
            Schema::Ap242 => {
                "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF { 1 0 10303 442 1 1 4 }"
            }
        }
    }

    fn application(self) -> (&'static str, &'static str, i64) {
        match self {
            Schema::Ap214 => (
                "core data for automotive mechanical design processes",
                "automotive_design",
                2000,
            ),
            Schema::Ap242 => (
                "managed model based 3d engineering",
                "ap242_managed_model_based_3d_engineering",
                2011,
            ),
        }
    }
}

/// How solids are represented.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum BrepKind {
    /// `MANIFOLD_SOLID_BREP` with planar `ADVANCED_FACE`s (edges and vertices shared).
    #[default]
    Advanced,
    /// `FACETED_BREP` with `POLY_LOOP` bounds (simpler, read by every reader).
    Faceted,
}

/// Export options.
#[derive(Debug, Clone, PartialEq)]
pub struct ExportOptions {
    /// Schema of the file.
    pub schema: Schema,
    /// Solid representation.
    pub brep: BrepKind,
    /// Merge coplanar triangles of a same named face into polygonal faces (otherwise one
    /// face per triangle).
    pub merge_faces: bool,
    /// FILE_NAME.name.
    pub file_name: String,
    /// Name of the root product (assembly when there are several solids).
    pub product_name: String,
    /// FILE_NAME.author.
    pub author: String,
    /// FILE_NAME.organization.
    pub organization: String,
    /// FILE_NAME.originating_system.
    pub originating_system: String,
    /// FILE_NAME.time_stamp; `None` = current UTC time.
    pub time_stamp: Option<String>,
    /// Length uncertainty written in the representation context (mm).
    pub uncertainty: f64,
    /// Advanced B-reps only: write the curved faces recognised as cylinders (holes,
    /// extruded circles and arcs, fillets of straight edges) as `CYLINDRICAL_SURFACE`,
    /// and those recognised as cones (drill points, chamfers of round edges) as
    /// `CONICAL_SURFACE`, bounded by `CIRCLE` and `LINE` edges instead of facets
    /// (ADR-0022). Off by default so that existing outputs stay byte for byte identical.
    pub analytic_surfaces: bool,
}

impl Default for ExportOptions {
    fn default() -> Self {
        Self {
            schema: Schema::Ap214,
            brep: BrepKind::Advanced,
            merge_faces: true,
            file_name: "part.step".into(),
            product_name: "part".into(),
            author: String::new(),
            organization: String::new(),
            originating_system: "Gustave".into(),
            time_stamp: None,
            uncertainty: 1e-7,
            analytic_surfaces: false,
        }
    }
}

/// A solid to export: a closed, outward-oriented triangle mesh in millimetres.
#[derive(Debug, Clone, Copy)]
pub struct ExportSolid<'a> {
    /// Product / solid name.
    pub name: &'a str,
    /// The boundary mesh (face names are used to merge coplanar triangles).
    pub mesh: &'a Mesh,
    /// Surface colour (linear RGB in `[0, 1]`).
    pub colour: Option<[f64; 3]>,
}

/// Statistics of an export.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct ExportStats {
    /// Solids written.
    pub solids: usize,
    /// B-rep faces written.
    pub faces: usize,
    /// Edges written (advanced B-reps).
    pub edges: usize,
    /// Vertices written.
    pub vertices: usize,
    /// Entity instances in the file.
    pub instances: u64,
    /// Faces written as `CYLINDRICAL_SURFACE` ([`ExportOptions::analytic_surfaces`]).
    pub cylindrical_faces: usize,
    /// Faces written as `CONICAL_SURFACE` (drill points, chamfers of round edges;
    /// [`ExportOptions::analytic_surfaces`]).
    pub conical_faces: usize,
    /// Curved surfaces of the model (connected facets of a same named face that are not
    /// coplanar) written as planar facets: the file approximates them.
    pub faceted_curved: usize,
}

/// A planar polygonal face: loops of vertex indices, the first one outer (counter-
/// clockwise about `normal`), the others holes.
#[derive(Debug, Clone, PartialEq)]
pub struct PolyFace {
    /// Unit outward normal.
    pub normal: Vec3,
    /// Vertex loops (indices into [`PolyFaces::positions`]).
    pub loops: Vec<Vec<u32>>,
    /// Index of the mesh face name the face comes from.
    pub source: u32,
}

/// Planar faces reconstructed from a closed mesh.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct PolyFaces {
    /// Welded vertex positions.
    pub positions: Vec<Point3>,
    /// Faces.
    pub faces: Vec<PolyFace>,
}

struct Dsu {
    parent: Vec<usize>,
}

impl Dsu {
    fn new(n: usize) -> Self {
        Self {
            parent: (0..n).collect(),
        }
    }
    fn find(&mut self, mut x: usize) -> usize {
        while self.parent[x] != x {
            self.parent[x] = self.parent[self.parent[x]];
            x = self.parent[x];
        }
        x
    }
    fn union(&mut self, a: usize, b: usize) {
        let (ra, rb) = (self.find(a), self.find(b));
        if ra != rb {
            self.parent[ra.max(rb)] = ra.min(rb);
        }
    }
}

fn frame_for(n: Vec3) -> (Vec3, Vec3) {
    let x = n.any_orthogonal().normalized().unwrap_or(Vec3::X);
    let y = n.cross(x);
    (x, y)
}

fn loop_area(pts: &[Point3], lp: &[u32], n: Vec3) -> f64 {
    let mut s = Vec3::ZERO;
    for i in 0..lp.len() {
        let a = pts[lp[i] as usize].to_vec();
        let b = pts[lp[(i + 1) % lp.len()] as usize].to_vec();
        s += a.cross(b);
    }
    0.5 * s.dot(n)
}

/// Reconstructs planar polygonal faces from a closed, consistently oriented mesh.
///
/// With `merge`, adjacent coplanar triangles with the same face name are merged;
/// otherwise each triangle is a face.
pub fn planar_faces(mesh: &Mesh, merge: bool) -> StepResult<PolyFaces> {
    if mesh
        .positions
        .iter()
        .any(|p| !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()))
    {
        return Err(StepError::Input("mesh has non-finite coordinates".into()));
    }
    let remap = weld_map(&mesh.positions, 0.0);
    let mut tris: Vec<[u32; 3]> = Vec::with_capacity(mesh.triangles.len());
    let mut tri_face: Vec<u32> = Vec::with_capacity(mesh.triangles.len());
    for (i, t) in mesh.triangles.iter().enumerate() {
        let Some(m) = t
            .iter()
            .map(|&v| remap.get(v as usize).copied())
            .collect::<Option<Vec<u32>>>()
        else {
            return Err(StepError::Input("triangle index out of range".into()));
        };
        if m[0] == m[1] || m[1] == m[2] || m[0] == m[2] {
            continue;
        }
        tris.push([m[0], m[1], m[2]]);
        tri_face.push(mesh.face_ids.get(i).copied().unwrap_or(0));
    }
    if tris.is_empty() {
        return Err(StepError::Input("mesh has no triangle".into()));
    }
    let pts = &mesh.positions;
    // Directed edge → triangle.
    let mut edge_tri: HashMap<(u32, u32), usize> = HashMap::with_capacity(tris.len() * 3);
    for (ti, t) in tris.iter().enumerate() {
        for k in 0..3 {
            if edge_tri.insert((t[k], t[(k + 1) % 3]), ti).is_some() {
                return Err(StepError::Input(
                    "mesh is not a consistently oriented 2-manifold (an edge is used twice \
                     in the same direction)"
                        .into(),
                ));
            }
        }
    }
    for &(a, b) in edge_tri.keys() {
        if !edge_tri.contains_key(&(b, a)) {
            return Err(StepError::Input(
                "mesh is not closed (boundary edges): only closed solids can be exported \
                 as B-reps"
                    .into(),
            ));
        }
    }
    let bbox = kernel_api::gustave_math::BBox3::from_points(pts.iter().copied());
    let size = (bbox.max - bbox.min).length().max(1e-9);
    let plane_tol = 1e-9 * size + 1e-9;
    let tri_normal = |t: &[u32; 3]| -> Option<Vec3> {
        let (a, b, c) = (pts[t[0] as usize], pts[t[1] as usize], pts[t[2] as usize]);
        let n = (b - a).cross(c - a);
        if n.length() <= 1e-14 * size * size {
            None
        } else {
            n.normalized()
        }
    };
    let normals: Vec<Option<Vec3>> = tris.iter().map(tri_normal).collect();
    let mut dsu = Dsu::new(tris.len());
    if merge {
        for (ti, t) in tris.iter().enumerate() {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                let Some(&u) = edge_tri.get(&(b, a)) else {
                    continue;
                };
                if u <= ti || tri_face[u] != tri_face[ti] {
                    continue;
                }
                let coplanar = match (normals[ti], normals[u]) {
                    (Some(n1), Some(n2)) => {
                        let o = tris[u]
                            .iter()
                            .find(|&&v| v != a && v != b)
                            .copied()
                            .unwrap_or(a);
                        n1.dot(n2) > 1.0 - 1e-12
                            && (pts[o as usize] - pts[a as usize]).dot(n1).abs() <= plane_tol
                    }
                    // Zero-area triangles lie on the line of the shared edge: always in
                    // the neighbour's plane.
                    _ => true,
                };
                if coplanar {
                    dsu.union(ti, u);
                }
            }
        }
    }
    // Groups.
    let mut group_of: Vec<usize> = (0..tris.len()).map(|t| dsu.find(t)).collect();
    let mut members: HashMap<usize, Vec<usize>> = HashMap::new();
    for (t, &g) in group_of.iter().enumerate() {
        members.entry(g).or_default().push(t);
    }
    let mut next_group = tris.len();
    let mut split =
        |g: usize, group_of: &mut Vec<usize>, members: &mut HashMap<usize, Vec<usize>>| {
            if let Some(ts) = members.remove(&g) {
                for t in ts {
                    let ng = next_group;
                    next_group += 1;
                    group_of[t] = ng;
                    members.insert(ng, vec![t]);
                }
            }
        };
    // Group planes; non-planar groups are split back into triangles.
    let mut group_normal: HashMap<usize, Vec3> = HashMap::new();
    let keys: Vec<usize> = members.keys().copied().collect();
    for g in keys {
        let ts = members[&g].clone();
        let mut acc = Vec3::ZERO;
        for &t in &ts {
            let tr = &tris[t];
            let (a, b, c) = (
                pts[tr[0] as usize],
                pts[tr[1] as usize],
                pts[tr[2] as usize],
            );
            acc += (b - a).cross(c - a);
        }
        let Some(n) = acc.normalized() else {
            // A group of zero-area triangles only: cannot be a face.
            return Err(StepError::Input(
                "mesh contains a region of zero-area triangles".into(),
            ));
        };
        let p0 = pts[tris[ts[0]][0] as usize];
        let planar = ts.iter().all(|&t| {
            tris[t]
                .iter()
                .all(|&v| (pts[v as usize] - p0).dot(n).abs() <= 1e3 * plane_tol)
        });
        if planar || ts.len() == 1 {
            group_normal.insert(g, n);
        } else {
            split(g, &mut group_of, &mut members);
        }
    }
    for (&g, ts) in &members {
        group_normal
            .entry(g)
            .or_insert_with(|| normals[ts[0]].unwrap_or(Vec3::Z));
    }
    // Boundary loops of each group.
    let build_loops =
        |ts: &[usize], g: usize, group_of: &[usize], n: Vec3| -> Option<Vec<Vec<u32>>> {
            let mut out_edges: HashMap<u32, Vec<u32>> = HashMap::new();
            let mut count = 0usize;
            for &t in ts {
                let tr = &tris[t];
                for k in 0..3 {
                    let (a, b) = (tr[k], tr[(k + 1) % 3]);
                    let other = edge_tri.get(&(b, a)).copied()?;
                    if group_of[other] != g {
                        out_edges.entry(a).or_default().push(b);
                        count += 1;
                    }
                }
            }
            let (fx, fy) = frame_for(n);
            let to2 = |v: u32| {
                let q = pts[v as usize].to_vec();
                (q.dot(fx), q.dot(fy))
            };
            let mut used: HashSet<(u32, u32)> = HashSet::with_capacity(count);
            let mut loops = Vec::new();
            let mut starts: Vec<u32> = out_edges.keys().copied().collect();
            starts.sort_unstable();
            for s in starts {
                let outs = out_edges.get(&s).cloned().unwrap_or_default();
                for first in outs {
                    if used.contains(&(s, first)) {
                        continue;
                    }
                    let mut lp = vec![s];
                    used.insert((s, first));
                    let (mut prev, mut cur) = (s, first);
                    let mut guard = 0usize;
                    while cur != s {
                        guard += 1;
                        if guard > count + 1 {
                            return None;
                        }
                        lp.push(cur);
                        let cands: Vec<u32> = out_edges
                            .get(&cur)?
                            .iter()
                            .copied()
                            .filter(|&n| !used.contains(&(cur, n)))
                            .collect();
                        let next = match cands.as_slice() {
                            [] => return None,
                            [one] => *one,
                            many => {
                                // Smallest clockwise angle from the reversed incoming edge.
                                let (cx, cy) = to2(cur);
                                let (px, py) = to2(prev);
                                let back = (py - cy).atan2(px - cx);
                                let mut best = many[0];
                                let mut best_a = f64::INFINITY;
                                for &c in many {
                                    let (qx, qy) = to2(c);
                                    let ang = (qy - cy).atan2(qx - cx);
                                    let mut cw = back - ang;
                                    while cw <= 0.0 {
                                        cw += std::f64::consts::TAU;
                                    }
                                    while cw > std::f64::consts::TAU {
                                        cw -= std::f64::consts::TAU;
                                    }
                                    if cw < best_a {
                                        best_a = cw;
                                        best = c;
                                    }
                                }
                                best
                            }
                        };
                        used.insert((cur, next));
                        prev = cur;
                        cur = next;
                    }
                    loops.push(lp);
                }
            }
            Some(loops)
        };
    let mut group_loops: HashMap<usize, Vec<Vec<u32>>> = HashMap::new();
    let mut gkeys: Vec<usize> = members.keys().copied().collect();
    gkeys.sort_unstable();
    let mut to_split = Vec::new();
    for &g in &gkeys {
        let n = group_normal[&g];
        let ok = build_loops(&members[&g], g, &group_of, n).and_then(|mut loops| {
            let areas: Vec<f64> = loops.iter().map(|l| loop_area(pts, l, n)).collect();
            let outers: Vec<usize> = (0..loops.len()).filter(|&i| areas[i] > 0.0).collect();
            if outers.len() != 1 || loops.iter().any(|l| l.len() < 3) {
                return None;
            }
            loops.swap(0, outers[0]);
            Some(loops)
        });
        match ok {
            Some(l) => {
                group_loops.insert(g, l);
            }
            None => to_split.push(g),
        }
    }
    for g in to_split {
        let ts = members.get(&g).cloned().unwrap_or_default();
        split(g, &mut group_of, &mut members);
        for t in ts {
            let ng = group_of[t];
            group_normal.insert(ng, normals[t].unwrap_or(Vec3::Z));
            group_loops.insert(ng, vec![tris[t].to_vec()]);
        }
    }
    // Vertices shared by exactly two faces and collinear with their loop neighbours are
    // removed from both loops.
    let mut vertex_groups: HashMap<u32, HashSet<usize>> = HashMap::new();
    for (&g, loops) in &group_loops {
        for l in loops {
            for &v in l {
                vertex_groups.entry(v).or_default().insert(g);
            }
        }
    }
    let mut removable: HashSet<u32> = HashSet::new();
    for loops in group_loops.values() {
        for l in loops {
            let m = l.len();
            let mut seen: HashMap<u32, usize> = HashMap::new();
            for &v in l {
                *seen.entry(v).or_insert(0) += 1;
            }
            for i in 0..m {
                let v = l[i];
                if seen[&v] != 1 || vertex_groups.get(&v).map_or(0, HashSet::len) != 2 {
                    continue;
                }
                let a = pts[l[(i + m - 1) % m] as usize];
                let b = pts[v as usize];
                let c = pts[l[(i + 1) % m] as usize];
                let (u, w) = (b - a, c - b);
                let cr = u.cross(w).length();
                if u.dot(w) > 0.0 && cr <= 1e-12 * u.length() * w.length() {
                    removable.insert(v);
                }
            }
        }
    }
    // A vertex is removable only if it was found removable in both of its faces.
    let mut confirmed: HashSet<u32> = HashSet::new();
    for &v in &removable {
        let gs = &vertex_groups[&v];
        let mut ok = true;
        for g in gs {
            let loops = &group_loops[g];
            let mut found = false;
            for l in loops {
                let m = l.len();
                if let Some(i) = l.iter().position(|&x| x == v) {
                    let a = pts[l[(i + m - 1) % m] as usize];
                    let b = pts[v as usize];
                    let c = pts[l[(i + 1) % m] as usize];
                    let (u, w) = (b - a, c - b);
                    found =
                        u.dot(w) > 0.0 && u.cross(w).length() <= 1e-12 * u.length() * w.length();
                }
            }
            ok &= found;
        }
        if ok {
            confirmed.insert(v);
        }
    }
    let mut faces = Vec::with_capacity(group_loops.len());
    let mut order: Vec<usize> = group_loops.keys().copied().collect();
    order.sort_by_key(|g| {
        members
            .get(g)
            .and_then(|t| t.iter().min().copied())
            .unwrap_or(0)
    });
    for g in order {
        let mut loops = group_loops.remove(&g).unwrap_or_default();
        for l in &mut loops {
            let kept: Vec<u32> = l
                .iter()
                .copied()
                .filter(|v| !confirmed.contains(v))
                .collect();
            if kept.len() >= 3 {
                *l = kept;
            }
        }
        let first = members
            .get(&g)
            .and_then(|t| t.first().copied())
            .unwrap_or(0);
        faces.push(PolyFace {
            normal: group_normal[&g],
            loops,
            source: tri_face.get(first).copied().unwrap_or(0),
        });
    }
    group_of.clear();
    Ok(PolyFaces {
        positions: pts.clone(),
        faces,
    })
}

/// Current UTC time as ISO 8601 (`YYYY-MM-DDThh:mm:ss`).
pub fn utc_timestamp() -> String {
    let secs = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_secs()) as i64;
    let days = secs.div_euclid(86_400);
    let rem = secs.rem_euclid(86_400);
    // Civil date from days since 1970-01-01 (proleptic Gregorian calendar).
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let y = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = if m <= 2 { y + 1 } else { y };
    format!(
        "{y:04}-{m:02}-{d:02}T{:02}:{:02}:{:02}",
        rem / 3600,
        (rem / 60) % 60,
        rem % 60
    )
}

struct Emitter {
    w: Part21Writer,
    stats: ExportStats,
}

impl Emitter {
    fn point(&mut self, q: Point3) -> u64 {
        self.w.add(
            "CARTESIAN_POINT",
            vec![p::s(""), p::reals(&[q.x, q.y, q.z])],
        )
    }

    fn direction(&mut self, d: Vec3) -> u64 {
        let d = d.normalized().unwrap_or(Vec3::Z);
        self.w
            .add("DIRECTION", vec![p::s(""), p::reals(&[d.x, d.y, d.z])])
    }

    fn placement(&mut self, origin: Point3, z: Vec3, x: Vec3) -> u64 {
        let o = self.point(origin);
        let dz = self.direction(z);
        let dx = self.direction(x);
        self.w.add(
            "AXIS2_PLACEMENT_3D",
            vec![p::s(""), p::id(o), p::id(dz), p::id(dx)],
        )
    }

    /// Writes the B-rep of one solid; returns its id.
    fn solid(&mut self, name: &str, mesh: &Mesh, opts: &ExportOptions) -> StepResult<u64> {
        let pf = planar_faces(mesh, opts.merge_faces)?;
        if opts.analytic_surfaces && opts.brep == BrepKind::Advanced {
            return Ok(self.solid_analytic(name, &pf));
        }
        self.stats.faceted_curved += crate::analytic::curved_groups(&pf).len();
        let pos = &pf.positions;
        let mut cps: HashMap<u32, u64> = HashMap::new();
        let mut vps: HashMap<u32, u64> = HashMap::new();
        let mut edges: HashMap<(u32, u32), (u64, u32)> = HashMap::new();
        let mut face_ids = Vec::with_capacity(pf.faces.len());
        for f in &pf.faces {
            let mut bounds = Vec::with_capacity(f.loops.len());
            for (li, lp) in f.loops.iter().enumerate() {
                let loop_id = match opts.brep {
                    BrepKind::Faceted => {
                        let mut ids = Vec::with_capacity(lp.len());
                        for &v in lp {
                            let id = match cps.get(&v) {
                                Some(&c) => c,
                                None => {
                                    let c = self.point(pos[v as usize]);
                                    cps.insert(v, c);
                                    c
                                }
                            };
                            ids.push(id);
                        }
                        self.w.add("POLY_LOOP", vec![p::s(""), p::ids(&ids)])
                    }
                    BrepKind::Advanced => {
                        let mut oes = Vec::with_capacity(lp.len());
                        for i in 0..lp.len() {
                            let (a, b) = (lp[i], lp[(i + 1) % lp.len()]);
                            let key = (a.min(b), a.max(b));
                            let (edge, start) = match edges.get(&key) {
                                Some(&e) => e,
                                None => {
                                    let mut vertex = |v: u32, me: &mut Self| -> u64 {
                                        if let Some(&id) = vps.get(&v) {
                                            return id;
                                        }
                                        let c = match cps.get(&v) {
                                            Some(&c) => c,
                                            None => {
                                                let c = me.point(pos[v as usize]);
                                                cps.insert(v, c);
                                                c
                                            }
                                        };
                                        let id = me.w.add("VERTEX_POINT", vec![p::s(""), p::id(c)]);
                                        vps.insert(v, id);
                                        id
                                    };
                                    let va = vertex(a, self);
                                    let vb = vertex(b, self);
                                    let d = pos[b as usize] - pos[a as usize];
                                    let len = d.length();
                                    let dir = self.direction(d);
                                    let vec =
                                        self.w.add("VECTOR", vec![p::s(""), p::id(dir), p::r(len)]);
                                    let line = self
                                        .w
                                        .add("LINE", vec![p::s(""), p::id(cps[&a]), p::id(vec)]);
                                    let e = self.w.add(
                                        "EDGE_CURVE",
                                        vec![
                                            p::s(""),
                                            p::id(va),
                                            p::id(vb),
                                            p::id(line),
                                            p::b(true),
                                        ],
                                    );
                                    edges.insert(key, (e, a));
                                    (e, a)
                                }
                            };
                            oes.push(self.w.add(
                                "ORIENTED_EDGE",
                                vec![
                                    p::s(""),
                                    Param::Derived,
                                    Param::Derived,
                                    p::id(edge),
                                    p::b(start == a),
                                ],
                            ));
                        }
                        self.w.add("EDGE_LOOP", vec![p::s(""), p::ids(&oes)])
                    }
                };
                let kind = if li == 0 {
                    "FACE_OUTER_BOUND"
                } else {
                    "FACE_BOUND"
                };
                bounds.push(self.w.add(kind, vec![p::s(""), p::id(loop_id), p::b(true)]));
            }
            let outer = &f.loops[0];
            let origin = pos[outer[0] as usize];
            let along = pos[outer[1 % outer.len()] as usize] - origin;
            let x = (along - f.normal * along.dot(f.normal))
                .normalized()
                .unwrap_or_else(|| f.normal.any_orthogonal());
            let pl = self.placement(origin, f.normal, x);
            let plane = self.w.add("PLANE", vec![p::s(""), p::id(pl)]);
            let face_kind = match opts.brep {
                BrepKind::Advanced => "ADVANCED_FACE",
                BrepKind::Faceted => "FACE_SURFACE",
            };
            face_ids.push(self.w.add(
                face_kind,
                vec![p::s(""), p::ids(&bounds), p::id(plane), p::b(true)],
            ));
        }
        let shell = self
            .w
            .add("CLOSED_SHELL", vec![p::s(""), p::ids(&face_ids)]);
        let kind = match opts.brep {
            BrepKind::Advanced => "MANIFOLD_SOLID_BREP",
            BrepKind::Faceted => "FACETED_BREP",
        };
        self.stats.solids += 1;
        self.stats.faces += face_ids.len();
        self.stats.edges += edges.len();
        self.stats.vertices += vps.len().max(cps.len());
        Ok(self.w.add(kind, vec![p::s(name), p::id(shell)]))
    }

    /// Writes the B-rep of one solid with analytic surfaces (planes and recognised
    /// cylinders, [`crate::analytic`]); returns its id.
    fn solid_analytic(&mut self, name: &str, pf: &PolyFaces) -> u64 {
        use crate::analytic::{EdgeGeom, Surface};
        let bbox = kernel_api::gustave_math::BBox3::from_points(pf.positions.iter().copied());
        let size = (bbox.max - bbox.min).length().max(1e-9);
        let plan = crate::analytic::plan(pf, size);
        // Positions du plan : sommets de coupe des cylindres posés sur leur cercle.
        let pos = &plan.positions;
        let mut vps: HashMap<u32, u64> = HashMap::new();
        let mut vertex = |v: u32, me: &mut Self| -> u64 {
            if let Some(&id) = vps.get(&v) {
                return id;
            }
            let c = me.point(pos[v as usize]);
            let id = me.w.add("VERTEX_POINT", vec![p::s(""), p::id(c)]);
            vps.insert(v, id);
            id
        };
        let mut edge_ids = Vec::with_capacity(plan.edges.len());
        for e in &plan.edges {
            let (a, b) = (e.verts[0], e.verts[e.verts.len() - 1]);
            let va = vertex(a, self);
            let vb = vertex(b, self);
            let curve = match e.geom {
                EdgeGeom::Line => {
                    let d = pos[b as usize] - pos[a as usize];
                    let len = d.length();
                    let start = self.point(pos[a as usize]);
                    let dir = self.direction(d);
                    let vec = self.w.add("VECTOR", vec![p::s(""), p::id(dir), p::r(len)]);
                    self.w.add("LINE", vec![p::s(""), p::id(start), p::id(vec)])
                }
                EdgeGeom::Circle {
                    center,
                    normal,
                    radius,
                } => {
                    let rel = pos[a as usize] - center;
                    let x = (rel - normal * rel.dot(normal))
                        .normalized()
                        .unwrap_or_else(|| normal.any_orthogonal());
                    let pl = self.placement(center, normal, x);
                    self.w
                        .add("CIRCLE", vec![p::s(""), p::id(pl), p::r(radius)])
                }
            };
            edge_ids.push(self.w.add(
                "EDGE_CURVE",
                vec![p::s(""), p::id(va), p::id(vb), p::id(curve), p::b(true)],
            ));
        }
        let mut face_ids = Vec::with_capacity(plan.faces.len());
        for (f, loops) in plan.faces.iter().zip(&plan.loops) {
            let planar = matches!(f.surface, Surface::Plane(_));
            let mut bounds = Vec::with_capacity(loops.len());
            for (li, lp) in loops.iter().enumerate() {
                let oes: Vec<u64> = lp
                    .iter()
                    .map(|&(e, forward)| {
                        self.w.add(
                            "ORIENTED_EDGE",
                            vec![
                                p::s(""),
                                Param::Derived,
                                Param::Derived,
                                p::id(edge_ids[e]),
                                p::b(forward),
                            ],
                        )
                    })
                    .collect();
                let el = self.w.add("EDGE_LOOP", vec![p::s(""), p::ids(&oes)]);
                let kind = if planar && li == 0 {
                    "FACE_OUTER_BOUND"
                } else {
                    "FACE_BOUND"
                };
                bounds.push(self.w.add(kind, vec![p::s(""), p::id(el), p::b(true)]));
            }
            let (surface, same_sense) = match f.surface {
                Surface::Plane(n) => {
                    let outer = &f.loops[0];
                    let origin = pos[outer[0] as usize];
                    let along = pos[outer[1 % outer.len()] as usize] - origin;
                    let x = (along - n * along.dot(n))
                        .normalized()
                        .unwrap_or_else(|| n.any_orthogonal());
                    let pl = self.placement(origin, n, x);
                    (self.w.add("PLANE", vec![p::s(""), p::id(pl)]), true)
                }
                Surface::Cylinder(c, _) => {
                    let pl = self.placement(c.origin, c.axis, c.axis.any_orthogonal());
                    self.stats.cylindrical_faces += 1;
                    (
                        self.w.add(
                            "CYLINDRICAL_SURFACE",
                            vec![p::s(""), p::id(pl), p::r(c.radius)],
                        ),
                        c.outward,
                    )
                }
                Surface::Cone(k, _) => {
                    let pl = self.placement(k.origin, k.axis, k.axis.any_orthogonal());
                    self.stats.conical_faces += 1;
                    (
                        self.w.add(
                            "CONICAL_SURFACE",
                            vec![p::s(""), p::id(pl), p::r(k.radius), p::r(k.tan.atan())],
                        ),
                        k.outward,
                    )
                }
            };
            face_ids.push(self.w.add(
                "ADVANCED_FACE",
                vec![p::s(""), p::ids(&bounds), p::id(surface), p::b(same_sense)],
            ));
        }
        let shell = self
            .w
            .add("CLOSED_SHELL", vec![p::s(""), p::ids(&face_ids)]);
        self.stats.solids += 1;
        self.stats.faces += face_ids.len();
        self.stats.edges += plan.edges.len();
        self.stats.vertices += vps.len();
        self.stats.faceted_curved += plan.faceted_curved;
        self.w
            .add("MANIFOLD_SOLID_BREP", vec![p::s(name), p::id(shell)])
    }
}

/// Writes solids as a STEP file. One solid gives a single product; several solids give
/// an assembly (root product named [`ExportOptions::product_name`]) with one part per
/// solid, placed by identity transforms (meshes are already in world coordinates).
pub fn write_step(
    solids: &[ExportSolid<'_>],
    opts: &ExportOptions,
) -> StepResult<(String, ExportStats)> {
    if solids.is_empty() {
        return Err(StepError::Input("nothing to export".into()));
    }
    if !(opts.uncertainty.is_finite() && opts.uncertainty > 0.0) {
        return Err(StepError::Input("uncertainty must be positive".into()));
    }
    let header = Header {
        description: vec!["Gustave STEP export".into()],
        implementation_level: "2;1".into(),
        name: opts.file_name.clone(),
        time_stamp: opts.time_stamp.clone().unwrap_or_else(utc_timestamp),
        author: vec![opts.author.clone()],
        organization: vec![opts.organization.clone()],
        preprocessor_version: concat!("Gustave kernel-step ", env!("CARGO_PKG_VERSION")).into(),
        originating_system: opts.originating_system.clone(),
        authorization: String::new(),
        schemas: vec![opts.schema.identifier().into()],
    };
    let mut em = Emitter {
        w: Part21Writer::new(&header),
        stats: ExportStats::default(),
    };
    let (ctx_name, apd_name, year) = opts.schema.application();
    let app = em.w.add("APPLICATION_CONTEXT", vec![p::s(ctx_name)]);
    em.w.add(
        "APPLICATION_PROTOCOL_DEFINITION",
        vec![
            p::s("international standard"),
            p::s(apd_name),
            p::i(year),
            p::id(app),
        ],
    );
    let pc = em.w.add(
        "PRODUCT_CONTEXT",
        vec![p::s(""), p::id(app), p::s("mechanical")],
    );
    let pdc = em.w.add(
        "PRODUCT_DEFINITION_CONTEXT",
        vec![p::s("part definition"), p::id(app), p::s("design")],
    );
    // Units and representation context.
    let len_unit = em.w.add_complex(vec![
        Record::new("LENGTH_UNIT", vec![]),
        Record::new("NAMED_UNIT", vec![Param::Derived]),
        Record::new("SI_UNIT", vec![p::e("MILLI"), p::e("METRE")]),
    ]);
    let ang_unit = em.w.add_complex(vec![
        Record::new("NAMED_UNIT", vec![Param::Derived]),
        Record::new("PLANE_ANGLE_UNIT", vec![]),
        Record::new("SI_UNIT", vec![Param::Unset, p::e("RADIAN")]),
    ]);
    let sol_unit = em.w.add_complex(vec![
        Record::new("NAMED_UNIT", vec![Param::Derived]),
        Record::new("SI_UNIT", vec![Param::Unset, p::e("STERADIAN")]),
        Record::new("SOLID_ANGLE_UNIT", vec![]),
    ]);
    let unc = em.w.add(
        "UNCERTAINTY_MEASURE_WITH_UNIT",
        vec![
            p::typed("LENGTH_MEASURE", p::r(opts.uncertainty)),
            p::id(len_unit),
            p::s("distance_accuracy_value"),
            p::s("confusion accuracy"),
        ],
    );
    let ctx = em.w.add_complex(vec![
        Record::new("GEOMETRIC_REPRESENTATION_CONTEXT", vec![p::i(3)]),
        Record::new("GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT", vec![p::ids(&[unc])]),
        Record::new(
            "GLOBAL_UNIT_ASSIGNED_CONTEXT",
            vec![p::ids(&[len_unit, ang_unit, sol_unit])],
        ),
        Record::new(
            "REPRESENTATION_CONTEXT",
            vec![p::s("Context3D"), p::s("3D context, millimetre, radian")],
        ),
    ]);
    let rep_kind = match opts.brep {
        BrepKind::Advanced => "ADVANCED_BREP_SHAPE_REPRESENTATION",
        BrepKind::Faceted => "FACETED_BREP_SHAPE_REPRESENTATION",
    };
    let mut products = Vec::new();
    let mut part = |em: &mut Emitter, name: &str, rep: u64| -> u64 {
        let prod = em.w.add(
            "PRODUCT",
            vec![p::s(name), p::s(name), p::s(""), p::ids(&[pc])],
        );
        products.push(prod);
        let pdf = em.w.add(
            "PRODUCT_DEFINITION_FORMATION",
            vec![p::s(""), p::s(""), p::id(prod)],
        );
        let pd = em.w.add(
            "PRODUCT_DEFINITION",
            vec![p::s("design"), p::s(""), p::id(pdf), p::id(pdc)],
        );
        let pds = em.w.add(
            "PRODUCT_DEFINITION_SHAPE",
            vec![p::s(""), p::s(""), p::id(pd)],
        );
        em.w.add(
            "SHAPE_DEFINITION_REPRESENTATION",
            vec![p::id(pds), p::id(rep)],
        );
        pd
    };
    let mut styled = Vec::new();
    let mut child_reps = Vec::new();
    for s in solids {
        let brep = em.solid(s.name, s.mesh, opts)?;
        if let Some(c) = s.colour {
            let c = c.map(|v| {
                if v.is_finite() {
                    v.clamp(0.0, 1.0)
                } else {
                    0.5
                }
            });
            let rgb = em.w.add(
                "COLOUR_RGB",
                vec![p::s(""), p::r(c[0]), p::r(c[1]), p::r(c[2])],
            );
            let fasc =
                em.w.add("FILL_AREA_STYLE_COLOUR", vec![p::s(""), p::id(rgb)]);
            let fas = em.w.add("FILL_AREA_STYLE", vec![p::s(""), p::ids(&[fasc])]);
            let ssfa = em.w.add("SURFACE_STYLE_FILL_AREA", vec![p::id(fas)]);
            let sss =
                em.w.add("SURFACE_SIDE_STYLE", vec![p::s(""), p::ids(&[ssfa])]);
            let ssu =
                em.w.add("SURFACE_STYLE_USAGE", vec![p::e("BOTH"), p::id(sss)]);
            let psa =
                em.w.add("PRESENTATION_STYLE_ASSIGNMENT", vec![p::ids(&[ssu])]);
            styled.push(em.w.add(
                "STYLED_ITEM",
                vec![p::s("color"), p::ids(&[psa]), p::id(brep)],
            ));
        }
        let origin = em.placement(Point3::ORIGIN, Vec3::Z, Vec3::X);
        let rep = em.w.add(
            rep_kind,
            vec![p::s(s.name), p::ids(&[brep, origin]), p::id(ctx)],
        );
        child_reps.push((s.name, rep, origin));
    }
    if let [(name, rep, _)] = child_reps.as_slice() {
        part(&mut em, name, *rep);
    } else {
        let root_origin = em.placement(Point3::ORIGIN, Vec3::Z, Vec3::X);
        let mut items = vec![root_origin];
        let mut placements = Vec::new();
        for _ in &child_reps {
            let a = em.placement(Point3::ORIGIN, Vec3::Z, Vec3::X);
            items.push(a);
            placements.push(a);
        }
        let root_rep = em.w.add(
            "SHAPE_REPRESENTATION",
            vec![p::s(&opts.product_name), p::ids(&items), p::id(ctx)],
        );
        let root_pd = part(&mut em, &opts.product_name, root_rep);
        for (i, (name, rep, origin)) in child_reps.iter().enumerate() {
            let pd = part(&mut em, name, *rep);
            let nauo = em.w.add(
                "NEXT_ASSEMBLY_USAGE_OCCURRENCE",
                vec![
                    p::s(&format!("NAUO{}", i + 1)),
                    p::s(name),
                    p::s(""),
                    p::id(root_pd),
                    p::id(pd),
                    Param::Unset,
                ],
            );
            let pds = em.w.add(
                "PRODUCT_DEFINITION_SHAPE",
                vec![p::s(""), p::s(""), p::id(nauo)],
            );
            let idt = em.w.add(
                "ITEM_DEFINED_TRANSFORMATION",
                vec![p::s(""), p::s(""), p::id(*origin), p::id(placements[i])],
            );
            let rel = em.w.add_complex(vec![
                Record::new(
                    "REPRESENTATION_RELATIONSHIP",
                    vec![p::s(""), p::s(""), p::id(*rep), p::id(root_rep)],
                ),
                Record::new(
                    "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION",
                    vec![p::id(idt)],
                ),
                Record::new("SHAPE_REPRESENTATION_RELATIONSHIP", vec![]),
            ]);
            em.w.add(
                "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION",
                vec![p::id(rel), p::id(pds)],
            );
        }
    }
    em.w.add(
        "PRODUCT_RELATED_PRODUCT_CATEGORY",
        vec![p::s("part"), Param::Unset, p::ids(&products)],
    );
    if !styled.is_empty() {
        em.w.add(
            "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION",
            vec![p::s(""), p::ids(&styled), p::id(ctx)],
        );
    }
    let mut stats = em.stats;
    stats.instances = em.w.count();
    Ok((em.w.finish(), stats))
}
