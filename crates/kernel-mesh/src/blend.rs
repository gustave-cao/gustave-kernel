//! Chamfers and fillets of the straight edges of polyhedral solids.
//!
//! Conception (français) : dans un solide polyédrique, toute arête nommée est une
//! chaîne d'arêtes droites entre deux faces planes (une face latérale facettée donne
//! une chaîne de segments). Le chanfrein / congé est construit comme un **outil**
//! qu'on retire (arête convexe) ou qu'on ajoute (arête concave) par booléen :
//!
//! - **Section** : dans le plan perpendiculaire à un segment, le coin entre les deux
//!   faces est délimité par la corde du chanfrein (distances égales, ou distance +
//!   angle mesuré depuis la face de référence : `λ = d·sin α / sin(φ + α)` sur l'autre
//!   face, `φ` = angle du dièdre) ou par l'arc du congé (boule roulante de rayon `r`
//!   tangente aux deux plans : recul `r / tan(φ/2)`, centre sur la bissectrice), arc
//!   discrétisé en `N` cordes inscrites (écart cordal ≤ tolérance) ; la section est
//!   prolongée d'une marge `m` hors de la matière (arête convexe) ou dans la matière
//!   (arête concave) pour qu'aucune face de l'outil ne soit coplanaire avec le solide.
//! - **Chaînes** : les segments sélectionnés qui se suivent en partageant une face et la
//!   même convexité forment une chaîne balayée d'un seul tenant, avec des **onglets**
//!   aux jonctions (plan bissecteur des deux faces non partagées, sinon plan bissecteur
//!   des directions) : arêtes tangentes facettées, contour supérieur d'une boîte…
//! - **Extrémités** : une chaîne qui s'arrête sur un sommet où une seule autre face
//!   arrive est coupée par le plan de cette face (prolongée de `m` au-delà si cette
//!   face est « devant », coupée exactement si elle forme un mur) ; sinon par le plan
//!   perpendiculaire au segment.
//! - **Coins** (congé seulement) : à un sommet convexe où trois arêtes congées de même
//!   rayon se rencontrent (coin de boîte), les trois tubes s'arrêtent sur les plans
//!   perpendiculaires aux arêtes passant par le centre `c` de la boule tangente aux
//!   trois faces, et la cellule de coin (« cône polaire » de sommet `c`, privé de la
//!   boule) est ajoutée : le coin est un triangle sphérique maillé en grille de même
//!   pas que les arcs. Ailleurs (chanfreins, rayons différents, convexités mêlées), les
//!   outils se recoupent simplement (coin en onglet / pointe de diamant), ce qui est
//!   documenté comme approximation.
//!
//! Le maillage obtenu est fermé et 2-variété (garanti par les booléens). Les faces
//! modifiées gardent leur nom ; les nouvelles faces s'appellent
//! `<fonction>/fillet[<arête>]`, `<fonction>/chamfer[<arête>]` et
//! `<fonction>/corner[<sommet>]`.

use crate::csg::{self, CsgTolerances};
use crate::triangulate::triangulate;
use kernel_api::gustave_math::{Point2, Point3, Vec3};
use kernel_api::{
    BooleanKind, EdgeId, FaceRole, KResult, KernelError, Mesh, MeshTopology, TopoHistory, TopoId,
};
use std::collections::{HashMap, HashSet, VecDeque};

/// What to build along the edges.
#[derive(Debug, Clone, Copy)]
pub(crate) enum BlendShape<'a> {
    /// Planar bevel.
    Chamfer {
        /// Setback on the reference face (on both faces without `angle`).
        distance: f64,
        /// Angle between the reference face and the bevel.
        angle: Option<f64>,
        /// Reference face for `angle` (default: first face of each edge name).
        reference: Option<&'a TopoId>,
    },
    /// Rolling-ball round, faceted.
    Fillet {
        /// Radius.
        radius: f64,
        /// Maximum chordal deviation of the facets.
        chordal: f64,
    },
}

impl BlendShape<'_> {
    fn is_fillet(&self) -> bool {
        matches!(self, BlendShape::Fillet { .. })
    }
}

#[derive(Debug, Clone, Copy)]
struct Plane {
    n: Vec3,
    w: f64,
}

impl Plane {
    fn through(n: Vec3, p: Point3) -> Self {
        Plane {
            n,
            w: n.dot(p.to_vec()),
        }
    }
    fn dist(&self, p: Point3) -> f64 {
        self.n.dot(p.to_vec()) - self.w
    }
    fn same(&self, o: &Plane, eps: f64) -> bool {
        self.n.dot(o.n) > 1.0 - 1e-9 && (self.w - o.w).abs() <= eps
    }
}

fn project(p: Point3, t: Vec3, pl: &Plane) -> Option<Point3> {
    let d = pl.n.dot(t);
    if d.abs() < 1e-9 {
        return None;
    }
    Some(p + t * (-pl.dist(p) / d))
}

fn slerp(a: Vec3, b: Vec3, t: f64) -> Vec3 {
    let th = a.dot(b).clamp(-1.0, 1.0).acos();
    let s = th.sin();
    if s < 1e-12 {
        return (a * (1.0 - t) + b * t).normalized().unwrap_or(a);
    }
    (a * ((1.0 - t) * th).sin() + b * (t * th).sin()) / s
}

fn centroid(t: [Point3; 3]) -> Point3 {
    Point3::new(
        (t[0].x + t[1].x + t[2].x) / 3.0,
        (t[0].y + t[1].y + t[2].y) / 3.0,
        (t[0].z + t[1].z + t[2].z) / 3.0,
    )
}

/// Solves `n_i · x = w_i` for three planes.
fn intersect3(p: [Plane; 3]) -> Option<Point3> {
    let (a, b, c) = (p[0].n, p[1].n, p[2].n);
    let det = a.dot(b.cross(c));
    if det.abs() < 1e-9 {
        return None;
    }
    let v = (b.cross(c) * p[0].w + c.cross(a) * p[1].w + a.cross(b) * p[2].w) / det;
    Some(Point3::new(v.x, v.y, v.z))
}

/// A straight piece of a selected edge, between two planar faces.
#[derive(Debug, Clone)]
struct Seg {
    /// Index of the named edge in the selection.
    edge: usize,
    /// Mesh vertices at both ends (in the named edge's direction).
    v: [u32; 2],
    p: [Point3; 2],
    /// Face index (into the mesh face table) on each side; side 0 is the first face of
    /// the edge name.
    face: [u32; 2],
    plane: [Plane; 2],
    /// Unit direction `p[0] → p[1]`.
    t: Vec3,
    /// In-plane unit directions from the edge into each face.
    u: [Vec3; 2],
    convex: bool,
    /// Angle of the wedge in which the blend lies (material for a convex edge, air for a
    /// concave one), in `(0, π)`.
    phi: f64,
    flat: bool,
    /// Setback of the bevel / tangent line on each side.
    setback: [f64; 2],
}

impl Seg {
    fn length(&self) -> f64 {
        self.p[0].distance(self.p[1])
    }

    /// Direction pointing away from the wedge across each face.
    fn away(&self, side: usize) -> Vec3 {
        if self.convex {
            self.plane[side].n
        } else {
            -self.plane[side].n
        }
    }

    /// Section polygon at `at` (a point of the edge line): profile from side `o[0]` to
    /// side `o[1]` (bevel chord or fillet arc), then the margin points outside the
    /// wedge.
    fn section(
        &self,
        o: [usize; 2],
        at: Point3,
        shape: &BlendShape,
        n_arc: usize,
        m: f64,
    ) -> Vec<Point3> {
        let ta = at + self.u[o[0]] * self.setback[o[0]];
        let tb = at + self.u[o[1]] * self.setback[o[1]];
        let mut pts = vec![ta];
        if let BlendShape::Fillet { radius, .. } = shape {
            let g = (self.u[0] + self.u[1]).normalized().unwrap_or(self.u[0]);
            let c = at + g * (radius / (0.5 * self.phi).sin());
            let (ea, eb) = ((ta - c) / *radius, (tb - c) / *radius);
            for k in 1..n_arc {
                pts.push(c + slerp(ea, eb, k as f64 / n_arc as f64) * *radius);
            }
        }
        pts.push(tb);
        let (aa, ab) = (self.away(o[0]), self.away(o[1]));
        pts.push(tb + ab * m);
        pts.push(at + (aa + ab) * (m / (1.0 + aa.dot(ab))));
        pts.push(ta + aa * m);
        pts
    }
}

/// A chain of segments swept as one tube.
#[derive(Debug, Clone)]
struct Chain {
    /// `(segment, forward)` in traversal order.
    segs: Vec<(usize, bool)>,
    /// Side order of each segment (`[A, B]`, consistent along the chain).
    order: Vec<[usize; 2]>,
    closed: bool,
}

/// A vertex blend at a corner where three filleted edges meet.
#[derive(Debug, Clone)]
struct Corner {
    vertex: u32,
    center: Point3,
    planes: [Plane; 3],
    /// Segments and the feet of the perpendiculars from the centre on them.
    segs: [(usize, Point3); 3],
}

/// How a chain end is closed.
#[derive(Debug, Clone)]
enum EndCap {
    /// Planar cap named after a face.
    Cap(TopoId),
    /// Open: joined to a corner cell.
    Corner,
}

struct Ctx<'a> {
    mesh: &'a Mesh,
    shape: BlendShape<'a>,
    feature: &'a str,
    eps: f64,
    scale: f64,
}

/// Blends the selected edges of `mesh`.
pub(crate) fn blend(
    mesh: &Mesh,
    topo: &MeshTopology,
    requested: &[EdgeId],
    shape: BlendShape,
    feature: &str,
    tol: CsgTolerances,
) -> KResult<(Mesh, TopoHistory)> {
    if feature.is_empty() {
        return Err(KernelError::InvalidParameter(
            "feature name must not be empty".into(),
        ));
    }
    if requested.is_empty() {
        return Err(KernelError::InvalidParameter("no edge selected".into()));
    }
    match shape {
        BlendShape::Chamfer {
            distance, angle, ..
        } => {
            if !(distance.is_finite() && distance > 0.0) {
                return Err(KernelError::InvalidParameter(
                    "chamfer distance must be positive".into(),
                ));
            }
            if let Some(a) = angle
                && !(a.is_finite() && a > 0.0 && a < std::f64::consts::PI)
            {
                return Err(KernelError::InvalidParameter(
                    "chamfer angle must be between 0 and 180 degrees (exclusive)".into(),
                ));
            }
        }
        BlendShape::Fillet { radius, chordal } => {
            if !(radius.is_finite() && radius > 0.0) {
                return Err(KernelError::InvalidParameter(
                    "fillet radius must be positive".into(),
                ));
            }
            if !(chordal.is_finite() && chordal > 0.0) {
                return Err(KernelError::InvalidParameter(
                    "chordal tolerance must be positive".into(),
                ));
            }
        }
    }
    let bb = mesh.bbox();
    let diag = (bb.max - bb.min).length();
    let scale = if diag.is_finite() && diag > 0.0 {
        diag
    } else {
        1.0
    };
    let ctx = Ctx {
        mesh,
        shape,
        feature,
        eps: 1e-9 * scale.max(1.0),
        scale,
    };
    let selected = select_edges(topo, requested)?;
    // Concave and convex edges together: the concave ones are blended first, then the
    // convex ones on the result, continued over the new concave blends (two-phase).
    let convexity: Vec<Option<bool>> = selected
        .iter()
        .map(|&e| topo.edges[e].descriptor.convex)
        .collect();
    if convexity.contains(&Some(false)) && convexity.iter().any(|c| *c != Some(false)) {
        return blend_two_phase(mesh, topo, &selected, shape, feature, tol);
    }
    let tri_planes: Vec<Plane> = (0..mesh.triangles.len())
        .map(|t| {
            Plane::through(
                mesh.normals[t],
                mesh.positions[mesh.triangles[t][0] as usize],
            )
        })
        .collect();
    let mut emap: HashMap<(u32, u32), Vec<usize>> = HashMap::new();
    for (t, tri) in mesh.triangles.iter().enumerate() {
        for k in 0..3 {
            let (a, b) = (tri[k], tri[(k + 1) % 3]);
            emap.entry((a.min(b), a.max(b))).or_default().push(t);
        }
    }
    let face_index = |t: usize| -> &TopoId { &mesh.faces[mesh.face_ids[t] as usize] };
    // 1. Segments.
    let mut segs: Vec<Seg> = Vec::new();
    for (ei, e) in selected.iter().enumerate() {
        let id = &topo.edges[*e].descriptor.id;
        let chain = &topo.edges[*e].chain;
        let start = segs.len();
        for w in chain.windows(2) {
            let tris = emap
                .get(&(w[0].min(w[1]), w[0].max(w[1])))
                .filter(|t| t.len() == 2)
                .ok_or_else(|| KernelError::InvalidShape(format!("edge {id} is not manifold")))?;
            let (t0, t1) = if face_index(tris[0]) == &id.faces[0] {
                (tris[0], tris[1])
            } else {
                (tris[1], tris[0])
            };
            let planes = [tri_planes[t0], tri_planes[t1]];
            let (pa, pb) = (mesh.positions[w[0] as usize], mesh.positions[w[1] as usize]);
            let has_prev = segs.len() > start;
            if let Some(last) = segs.last_mut().filter(|_| has_prev) {
                let dir_ok = (pb - pa)
                    .normalized()
                    .is_some_and(|d| d.dot(last.t) > 1.0 - 1e-12);
                if dir_ok
                    && last.plane[0].same(&planes[0], ctx.eps)
                    && last.plane[1].same(&planes[1], ctx.eps)
                {
                    last.v[1] = w[1];
                    last.p[1] = pb;
                    continue;
                }
            }
            let t = (pb - pa).normalized().ok_or_else(|| {
                KernelError::Degenerate(format!("edge {id} has a zero-length piece"))
            })?;
            let centroids = [centroid(mesh.triangle(t0)), centroid(mesh.triangle(t1))];
            let mut u = [Vec3::ZERO; 2];
            for s in 0..2 {
                let mut d = planes[s].n.cross(t).normalized().unwrap_or(Vec3::ZERO);
                if (centroids[s] - pa).dot(d) < 0.0 {
                    d = -d;
                }
                u[s] = d;
            }
            let convex = planes[0].n.dot(centroids[1] - pa) < 0.0;
            let phi = u[0].dot(u[1]).clamp(-1.0, 1.0).acos();
            segs.push(Seg {
                edge: ei,
                v: [w[0], w[1]],
                p: [pa, pb],
                face: [mesh.face_ids[t0], mesh.face_ids[t1]],
                plane: planes,
                t,
                u,
                convex,
                phi,
                flat: std::f64::consts::PI - phi < 1e-4,
                setback: [0.0; 2],
            });
        }
    }
    // 2. Setbacks and checks.
    let names: Vec<EdgeId> = selected
        .iter()
        .map(|&e| topo.edges[e].descriptor.id.clone())
        .collect();
    for s in segs.iter_mut().filter(|s| !s.flat) {
        let name = &names[s.edge];
        if s.phi < 1e-3 {
            return Err(KernelError::Degenerate(format!(
                "edge {name} is a knife edge"
            )));
        }
        let (aa, ab) = (s.away(0), s.away(1));
        if 1.0 + aa.dot(ab) < 0.05 {
            return Err(KernelError::Unsupported {
                backend: crate::BACKEND_NAME.into(),
                what: format!("blend of edge {name}: the faces meet at less than 18 degrees"),
            });
        }
        s.setback = match shape {
            BlendShape::Chamfer {
                distance,
                angle: None,
                ..
            } => [distance; 2],
            BlendShape::Chamfer {
                distance,
                angle: Some(a),
                reference,
            } => {
                let k = match reference {
                    None => 0,
                    Some(f) => {
                        if &mesh.faces[s.face[0] as usize] == f {
                            0
                        } else if &mesh.faces[s.face[1] as usize] == f {
                            1
                        } else {
                            return Err(KernelError::InvalidParameter(format!(
                                "reference face {f} is not a face of edge {name}"
                            )));
                        }
                    }
                };
                let den = (s.phi + a).sin();
                if s.phi + a >= std::f64::consts::PI - 1e-6 || den <= 1e-9 {
                    return Err(KernelError::BlendFailed {
                        edge: name.to_string(),
                        message: format!(
                            "chamfer angle too large for edge {name}: the bevel would not \
                             reach the other face (the faces meet at {:.1} degrees)",
                            s.phi.to_degrees()
                        ),
                    });
                }
                let other = distance * a.sin() / den;
                let mut sb = [other; 2];
                sb[k] = distance;
                sb
            }
            BlendShape::Fillet { radius, .. } => [radius / (0.5 * s.phi).tan(); 2],
        };
    }
    let live: Vec<usize> = (0..segs.len()).filter(|&i| !segs[i].flat).collect();
    if live.is_empty() {
        return Err(KernelError::Degenerate(
            "the selected edges are flat (tangent faces): nothing to blend".into(),
        ));
    }
    check_extent(&ctx, &segs, &live, &names, &tri_planes)?;
    let margin = 0.5
        * live
            .iter()
            .map(|&i| segs[i].setback[0].min(segs[i].setback[1]))
            .fold(f64::INFINITY, f64::min);
    let n_arc = match shape {
        BlendShape::Fillet { radius, chordal } => {
            let step = if chordal >= radius {
                std::f64::consts::FRAC_PI_2
            } else {
                2.0 * (1.0 - chordal / radius).acos()
            };
            let beta = live
                .iter()
                .map(|&i| std::f64::consts::PI - segs[i].phi)
                .fold(0.0, f64::max);
            ((beta / step.max(1e-6)).ceil() as usize).clamp(1, 512)
        }
        BlendShape::Chamfer { .. } => 1,
    };
    // 3. Chains and corners.
    let chains = build_chains(&segs, &live)?;
    let vplanes = vertex_planes(mesh, &tri_planes, ctx.eps);
    let corners = find_corners(&ctx, &segs, &live, &vplanes);
    // 4. Tools.
    let mut tools = build_tools(
        &ctx, &segs, &chains, &corners, &vplanes, &names, topo, n_arc, margin,
    )?;
    // Differences first (convex edges), then unions (concave edges); when edges of
    // both kinds meet and that order fails, the unions are tried first.
    tools.sort_by_key(|t| t.1);
    let mixed = tools.iter().any(|t| t.1) && tools.iter().any(|t| !t.1);
    let cur = match apply_tools(mesh, &tools, feature, tol) {
        Err(KernelError::BooleanFailed(_)) if mixed => {
            tools.sort_by_key(|t| !t.1);
            apply_tools(mesh, &tools, feature, tol)
        }
        other => other,
    }
    .map_err(|e| match e {
        KernelError::BooleanFailed(m) => KernelError::BooleanFailed(format!(
            "blend of {}: {m} (try a smaller size or fewer edges)",
            names
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(", ")
        )),
        other => other,
    })?;
    let history = history_between(mesh, &cur, feature);
    Ok((cur, history))
}

/// History of a blend: new faces generated, kept faces modified onto themselves, the
/// others deleted.
fn history_between(input: &Mesh, output: &Mesh, feature: &str) -> TopoHistory {
    let present: HashSet<&TopoId> = output.faces.iter().collect();
    let mut history = TopoHistory::default();
    for f in &output.faces {
        if f.feature == feature && !input.faces.contains(f) {
            history.generated.push(f.clone());
        }
    }
    for f in &input.faces {
        if present.contains(f) {
            history.modified.push((f.clone(), f.clone()));
        } else {
            history.deleted.push(f.clone());
        }
    }
    history
}

/// Blends the concave edges, then the convex ones (by name) on the result. A convex
/// chain interrupted by a concave edge `P & Q` continues over its new blend face `B`:
/// the edge `X & B` is added when `X & P` and `X & Q` are both selected.
fn blend_two_phase(
    mesh: &Mesh,
    topo: &MeshTopology,
    selected: &[usize],
    shape: BlendShape,
    feature: &str,
    tol: CsgTolerances,
) -> KResult<(Mesh, TopoHistory)> {
    let (mut concave, mut convex): (Vec<EdgeId>, Vec<EdgeId>) = (Vec::new(), Vec::new());
    for &e in selected {
        let d = &topo.edges[e].descriptor;
        if d.convex == Some(false) {
            concave.push(d.id.clone());
        } else {
            convex.push(d.id.clone());
        }
    }
    let (m1, _) = blend(mesh, topo, &concave, shape, feature, tol)?;
    let topo1 = m1.topology();
    let selected_pair = |x: &TopoId, y: &TopoId| {
        convex
            .iter()
            .any(|e| e.faces.contains(x) && e.faces.contains(y))
    };
    let mut second: Vec<EdgeId> = Vec::new();
    for e in &convex {
        // Pieces may have been renumbered: select by face pair.
        let id = if topo1.edges.iter().any(|x| x.descriptor.id == *e) {
            e.clone()
        } else {
            e.clone().with_index(None)
        };
        if !topo1.find_edges(&id).is_empty() && !second.contains(&id) {
            second.push(id);
        }
    }
    for c in &concave {
        let edge = Box::new(c.clone());
        let role = if shape.is_fillet() {
            FaceRole::Fillet { edge }
        } else {
            FaceRole::Chamfer { edge }
        };
        let b = TopoId::new(feature, role);
        for e in topo1
            .edges
            .iter()
            .filter(|e| e.descriptor.convex == Some(true))
        {
            let Some(x) = e.descriptor.id.other(&b) else {
                continue;
            };
            if selected_pair(x, &c.faces[0])
                && selected_pair(x, &c.faces[1])
                && !second.contains(&e.descriptor.id)
            {
                second.push(e.descriptor.id.clone());
            }
        }
    }
    if second.is_empty() {
        let h = history_between(mesh, &m1, feature);
        return Ok((m1, h));
    }
    let (m2, _) = blend(&m1, &topo1, &second, shape, feature, tol)?;
    let h = history_between(mesh, &m2, feature);
    Ok((m2, h))
}

/// Applies the tools in order (difference for convex edges, union for concave ones).
fn apply_tools(
    mesh: &Mesh,
    tools: &[(Mesh, bool)],
    feature: &str,
    tol: CsgTolerances,
) -> KResult<Mesh> {
    let mut cur = mesh.clone();
    for (tool, union) in tools {
        let kind = if *union {
            BooleanKind::Union
        } else {
            BooleanKind::Difference
        };
        let (m, _) = csg::boolean(&cur, tool, kind, feature, tol)?;
        cur = unwrap_names(m, feature);
    }
    Ok(cur)
}

/// Resolves the requested edge names to topology edges.
fn select_edges(topo: &MeshTopology, requested: &[EdgeId]) -> KResult<Vec<usize>> {
    let mut out: Vec<usize> = Vec::new();
    for id in requested {
        let found: Vec<usize> = topo
            .find_edges(id)
            .into_iter()
            .filter_map(|e| topo.edges.iter().position(|x| std::ptr::eq(x, e)))
            .collect();
        if found.is_empty() {
            return Err(KernelError::InvalidParameter(format!(
                "edge {id} does not exist in the shape ({} edges)",
                topo.edges.len()
            )));
        }
        for f in found {
            if !out.contains(&f) {
                out.push(f);
            }
        }
    }
    Ok(out)
}

/// The bevel / tangent lines must stay on their faces (checked at mid-segment). On a
/// faceted face (a chain of narrow planar facets) the line may cross onto the
/// neighbouring facets: it must then stay close to the named face.
fn check_extent(
    ctx: &Ctx,
    segs: &[Seg],
    live: &[usize],
    names: &[EdgeId],
    _tri_planes: &[Plane],
) -> KResult<()> {
    let mesh = ctx.mesh;
    let mut by_face: HashMap<u32, Vec<usize>> = HashMap::new();
    for (t, &f) in mesh.face_ids.iter().enumerate() {
        by_face.entry(f).or_default().push(t);
    }
    let what = if ctx.shape.is_fillet() {
        "fillet radius"
    } else {
        "chamfer size"
    };
    let tol = 1e-7 * ctx.scale.max(1.0);
    for &i in live {
        let s = &segs[i];
        let mid = s.p[0].midpoint(s.p[1]);
        for side in 0..2 {
            let q = mid + s.u[side] * s.setback[side];
            let reach = 0.2 * s.setback[side] + tol;
            let inside = by_face.get(&s.face[side]).into_iter().flatten().any(|&t| {
                let [a, b, c] = mesh.triangle(t);
                let n = mesh.normals[t];
                if (q - a).dot(n).abs() > reach {
                    return false;
                }
                let e = |p: Point3, q1: Point3, x: Point3| (q1 - p).cross(x - p).dot(n);
                let lim = -tol * (b - a).length().max((c - a).length());
                e(a, b, q) >= lim && e(b, c, q) >= lim && e(c, a, q) >= lim
            });
            if !inside {
                return Err(KernelError::BlendFailed {
                    edge: names[s.edge].to_string(),
                    message: format!(
                        "the {what} is too large for edge {}: it would run off face {}",
                        names[s.edge], mesh.faces[s.face[side] as usize]
                    ),
                });
            }
        }
    }
    check_overlaps(ctx, segs, live, names, what, tol)
}

/// Blends of separate edge groups must not overlap on a face they share: the tangent
/// line of one must stay out of the strip covered by the other (e.g. two opposite
/// vertical edges of a 40 mm wide plate with a 30 mm radius would make a "lens" instead
/// of a rounded plate — review R-007). Segments connected through shared vertices
/// (a chain, a box corner) meet by construction and are not compared.
fn check_overlaps(
    ctx: &Ctx,
    segs: &[Seg],
    live: &[usize],
    names: &[EdgeId],
    what: &str,
    tol: f64,
) -> KResult<()> {
    // Composantes connexes des segments vivants (sommets partagés), par union-find.
    let mut group: Vec<usize> = (0..live.len()).collect();
    fn root(g: &mut [usize], mut i: usize) -> usize {
        while g[i] != i {
            g[i] = g[g[i]];
            i = g[i];
        }
        i
    }
    for a in 0..live.len() {
        for b in a + 1..live.len() {
            let (sa, sb) = (&segs[live[a]], &segs[live[b]]);
            if sa.v.iter().any(|v| sb.v.contains(v)) {
                let (ra, rb) = (root(&mut group, a), root(&mut group, b));
                group[ra.max(rb)] = ra.min(rb);
            }
        }
    }
    let comp: Vec<usize> = (0..live.len()).map(|k| root(&mut group, k)).collect();
    let seg_dist = |q: Point3, s: &Seg| {
        let d = s.p[1] - s.p[0];
        let len2 = d.dot(d);
        let t = if len2 > 0.0 {
            ((q - s.p[0]).dot(d) / len2).clamp(0.0, 1.0)
        } else {
            0.0
        };
        q.distance(s.p[0] + d * t)
    };
    for (a, &i) in live.iter().enumerate() {
        let s = &segs[i];
        let mid = s.p[0].midpoint(s.p[1]);
        for side in 0..2 {
            let q = mid + s.u[side] * s.setback[side];
            for (b, &j) in live.iter().enumerate() {
                if comp[a] == comp[b] {
                    continue;
                }
                let o = &segs[j];
                for oside in 0..2 {
                    if o.face[oside] != s.face[side] {
                        continue;
                    }
                    if seg_dist(q, o) < o.setback[oside] - tol {
                        return Err(KernelError::BlendFailed {
                            edge: names[s.edge].to_string(),
                            message: format!(
                                "the {what} is too large for edges {} and {}: their blends \
                                 overlap on face {}",
                                names[s.edge],
                                names[o.edge],
                                ctx.mesh.faces[s.face[side] as usize]
                            ),
                        });
                    }
                }
            }
        }
    }
    Ok(())
}

/// Builds chains of joinable segments.
fn build_chains(segs: &[Seg], live: &[usize]) -> KResult<Vec<Chain>> {
    let mut inc: HashMap<u32, Vec<usize>> = HashMap::new();
    for &i in live {
        for v in segs[i].v {
            inc.entry(v).or_default().push(i);
        }
    }
    let joinable = |a: usize, b: usize| {
        let (sa, sb) = (&segs[a], &segs[b]);
        sa.convex == sb.convex && sa.face.iter().any(|f| sb.face.contains(f))
    };
    // Other segment through a joint node, if the node is a joint.
    let joint = |node: u32, from: usize| -> Option<usize> {
        let l = inc.get(&node)?;
        if l.len() != 2 {
            return None;
        }
        let o = if l[0] == from { l[1] } else { l[0] };
        (o != from && joinable(from, o)).then_some(o)
    };
    let mut used = vec![false; segs.len()];
    let mut chains = Vec::new();
    for &s0 in live {
        if used[s0] {
            continue;
        }
        // Walk backwards to the chain start.
        let (mut cur, mut fwd) = (s0, true);
        let mut closed = false;
        for _ in 0..=segs.len() {
            let node = if fwd { segs[cur].v[0] } else { segs[cur].v[1] };
            match joint(node, cur) {
                Some(o) if o == s0 => {
                    closed = true;
                    break;
                }
                Some(o) if !used[o] => {
                    fwd = segs[o].v[1] == node;
                    cur = o;
                }
                _ => break,
            }
        }
        if closed {
            (cur, fwd) = (s0, true);
        }
        let first = cur;
        let mut list = vec![(cur, fwd)];
        used[cur] = true;
        for _ in 0..=segs.len() {
            let node = if fwd { segs[cur].v[1] } else { segs[cur].v[0] };
            match joint(node, cur) {
                Some(o) if o == first => break,
                Some(o) if !used[o] => {
                    fwd = segs[o].v[0] == node;
                    cur = o;
                    used[o] = true;
                    list.push((cur, fwd));
                }
                _ => break,
            }
        }
        // Side orders.
        let mut order = vec![[0usize, 1usize]];
        for k in 1..list.len() {
            let (prev, cur) = (&segs[list[k - 1].0], &segs[list[k].0]);
            let po = order[k - 1];
            order.push(side_order(prev, po, cur).ok_or_else(|| {
                KernelError::InvalidShape("chained edges do not share a face".into())
            })?);
        }
        if closed && list.len() > 1 {
            let (last, first) = (&segs[list[list.len() - 1].0], &segs[list[0].0]);
            if side_order(last, order[list.len() - 1], first) != Some(order[0]) {
                return Err(KernelError::Unsupported {
                    backend: crate::BACKEND_NAME.into(),
                    what: "blend of a closed chain of edges with alternating sides".into(),
                });
            }
        }
        chains.push(Chain {
            segs: list,
            order,
            closed,
        });
    }
    Ok(chains)
}

/// Side order of `cur` continuing `prev` (with order `po`) through a shared face.
fn side_order(prev: &Seg, po: [usize; 2], cur: &Seg) -> Option<[usize; 2]> {
    let (a, b) = (prev.face[po[0]], prev.face[po[1]]);
    if cur.face[0] == a || cur.face[1] == b {
        Some([0, 1])
    } else if cur.face[1] == a || cur.face[0] == b {
        Some([1, 0])
    } else {
        None
    }
}

/// Distinct planes (and their face) around every mesh vertex.
fn vertex_planes(mesh: &Mesh, tri_planes: &[Plane], eps: f64) -> HashMap<u32, Vec<(Plane, u32)>> {
    let mut out: HashMap<u32, Vec<(Plane, u32)>> = HashMap::new();
    for (t, tri) in mesh.triangles.iter().enumerate() {
        for &v in tri {
            let list = out.entry(v).or_default();
            if !list.iter().any(|(p, _)| p.same(&tri_planes[t], eps)) {
                list.push((tri_planes[t], mesh.face_ids[t]));
            }
        }
    }
    out
}

/// Box-like corners where three filleted convex edges of equal radius meet.
fn find_corners(
    ctx: &Ctx,
    segs: &[Seg],
    live: &[usize],
    vplanes: &HashMap<u32, Vec<(Plane, u32)>>,
) -> Vec<Corner> {
    let BlendShape::Fillet { radius, .. } = ctx.shape else {
        return Vec::new();
    };
    let mut inc: HashMap<u32, Vec<usize>> = HashMap::new();
    for &i in live {
        for v in segs[i].v {
            inc.entry(v).or_default().push(i);
        }
    }
    let mut out = Vec::new();
    let mut nodes: Vec<&u32> = inc.keys().collect();
    nodes.sort_unstable();
    for &v in nodes {
        let list = &inc[&v];
        if list.len() != 3 || list.iter().any(|&i| !segs[i].convex) {
            continue;
        }
        let Some(pl) = vplanes.get(&v).filter(|p| p.len() == 3) else {
            continue;
        };
        let planes = [pl[0].0, pl[1].0, pl[2].0];
        // Each segment must lie on two of the three planes, all pairs distinct.
        let mut pairs: Vec<(usize, usize)> = Vec::new();
        for &i in list {
            let on: Vec<usize> = (0..3)
                .filter(|&k| segs[i].plane.iter().any(|p| p.same(&planes[k], ctx.eps)))
                .collect();
            if on.len() == 2 {
                pairs.push((on[0], on[1]));
            }
        }
        pairs.sort_unstable();
        pairs.dedup();
        if pairs.len() != 3 {
            continue;
        }
        let inner = planes.map(|p| Plane {
            n: p.n,
            w: p.w - radius,
        });
        let Some(c) = intersect3(inner) else {
            continue;
        };
        let vp = ctx.mesh.positions[v as usize];
        let mut feet = Vec::with_capacity(3);
        for &i in list {
            let s = &segs[i];
            let away = if s.v[0] == v { s.t } else { -s.t };
            let along = (c - vp).dot(away);
            if along <= ctx.eps || along >= s.length() - ctx.eps {
                break;
            }
            feet.push((i, vp + away * along));
        }
        if feet.len() != 3 {
            continue;
        }
        out.push(Corner {
            vertex: v,
            center: c,
            planes,
            segs: [feet[0], feet[1], feet[2]],
        });
    }
    out
}

/// Accumulates triangles of one tool component.
#[derive(Default)]
struct Soup {
    pts: Vec<Point3>,
    tris: Vec<[u32; 3]>,
    face: Vec<u32>,
    names: Vec<TopoId>,
    index: HashMap<TopoId, u32>,
}

impl Soup {
    fn name(&mut self, id: TopoId) -> u32 {
        if let Some(&i) = self.index.get(&id) {
            return i;
        }
        let i = self.names.len() as u32;
        self.index.insert(id.clone(), i);
        self.names.push(id);
        i
    }
    fn tri(&mut self, a: Point3, b: Point3, c: Point3, f: u32) {
        let base = self.pts.len() as u32;
        self.pts.extend([a, b, c]);
        self.tris.push([base, base + 1, base + 2]);
        self.face.push(f);
    }
    fn polygon(&mut self, poly: &[Point3], f: u32) {
        if poly.len() < 3 {
            return;
        }
        // Newell normal and an in-plane basis.
        let mut n = Vec3::ZERO;
        for i in 0..poly.len() {
            let (p, q) = (poly[i], poly[(i + 1) % poly.len()]);
            n += Vec3::new(
                (p.y - q.y) * (p.z + q.z),
                (p.z - q.z) * (p.x + q.x),
                (p.x - q.x) * (p.y + q.y),
            );
        }
        let n = n.normalized().unwrap_or(Vec3::Z);
        let e1 = n.any_orthogonal();
        let e2 = n.cross(e1);
        let o = poly[0];
        let flat: Vec<Point2> = poly
            .iter()
            .map(|p| Point2::new((*p - o).dot(e1), (*p - o).dot(e2)))
            .collect();
        match triangulate(&flat, &[]) {
            Ok(tris) => {
                for t in tris {
                    self.tri(
                        poly[t[0] as usize],
                        poly[t[1] as usize],
                        poly[t[2] as usize],
                        f,
                    );
                }
            }
            Err(_) => {
                for k in 1..poly.len() - 1 {
                    self.tri(poly[0], poly[k], poly[k + 1], f);
                }
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn build_tools(
    ctx: &Ctx,
    segs: &[Seg],
    chains: &[Chain],
    corners: &[Corner],
    vplanes: &HashMap<u32, Vec<(Plane, u32)>>,
    names: &[EdgeId],
    topo: &MeshTopology,
    n_arc: usize,
    margin: f64,
) -> KResult<Vec<(Mesh, bool)>> {
    let mesh = ctx.mesh;
    let blend_name = |s: &Seg| -> TopoId {
        let edge = Box::new(names[s.edge].clone());
        let role = if ctx.shape.is_fillet() {
            FaceRole::Fillet { edge }
        } else {
            FaceRole::Chamfer { edge }
        };
        TopoId::new(ctx.feature, role)
    };
    // Chain index of every segment and component union-find (chains joined by corners).
    let mut chain_of: HashMap<usize, usize> = HashMap::new();
    for (ci, c) in chains.iter().enumerate() {
        for &(s, _) in &c.segs {
            chain_of.insert(s, ci);
        }
    }
    let mut parent: Vec<usize> = (0..chains.len()).collect();
    fn find(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    let mut corner_at: HashMap<u32, usize> = HashMap::new();
    for (k, c) in corners.iter().enumerate() {
        corner_at.insert(c.vertex, k);
        let r0 = find(&mut parent, chain_of[&c.segs[0].0]);
        for (s, _) in &c.segs[1..] {
            let r = find(&mut parent, chain_of[s]);
            parent[r] = r0;
        }
    }
    let mut soups: HashMap<usize, (Soup, bool)> = HashMap::new();
    // Side order of each segment (needed by corners).
    let mut order_of: HashMap<usize, [usize; 2]> = HashMap::new();
    for c in chains {
        for (k, &(s, _)) in c.segs.iter().enumerate() {
            order_of.insert(s, c.order[k]);
        }
    }
    for (ci, chain) in chains.iter().enumerate() {
        let root = find(&mut parent, ci);
        let union = !segs[chain.segs[0].0].convex;
        let (soup, _) = soups
            .entry(root)
            .or_insert_with(|| (Soup::default(), union));
        let n = chain.segs.len();
        let dir = |k: usize| {
            let (s, f) = chain.segs[k];
            if f { segs[s].t } else { -segs[s].t }
        };
        let start_node = |k: usize| {
            let (s, f) = chain.segs[k];
            if f { segs[s].v[0] } else { segs[s].v[1] }
        };
        let end_node = |k: usize| {
            let (s, f) = chain.segs[k];
            if f { segs[s].v[1] } else { segs[s].v[0] }
        };
        let nodes = if chain.closed { n } else { n + 1 };
        let mut rings: Vec<Vec<Point3>> = Vec::with_capacity(nodes);
        let mut caps: [Option<EndCap>; 2] = [None, None];
        for j in 0..nodes {
            let interior = chain.closed || (j > 0 && j < n);
            if interior {
                let kin = (j + n - 1) % n;
                let kout = j % n;
                let (sin, sout) = (&segs[chain.segs[kin].0], &segs[chain.segs[kout].0]);
                let (oin, oout) = (chain.order[kin], chain.order[kout]);
                let v = start_node(kout);
                let vp = mesh.positions[v as usize];
                let (tin, tout) = (dir(kin), dir(kout));
                // Mitre plane: bisector of the non-shared faces, else of the directions.
                let shared_a = sin.face[oin[0]] == sout.face[oout[0]];
                let (na, nb) = if shared_a {
                    (sin.plane[oin[1]].n, sout.plane[oout[1]].n)
                } else {
                    (sin.plane[oin[0]].n, sout.plane[oout[0]].n)
                };
                let cand = na - nb;
                let normal = match cand.normalized() {
                    Some(m) if cand.length() > 1e-6 && m.dot(tin).abs() > 0.05 => {
                        if m.dot(tin) < 0.0 { -m } else { m }
                    }
                    _ => (tin + tout).normalized().unwrap_or(tin),
                };
                if normal.dot(tin) < 0.05 || normal.dot(tout) < 0.05 {
                    return Err(KernelError::Unsupported {
                        backend: crate::BACKEND_NAME.into(),
                        what: format!(
                            "blend of edges {} and {}: the chain turns back on itself",
                            names[sin.edge], names[sout.edge]
                        ),
                    });
                }
                let plane = Plane::through(normal, vp);
                let qa = sin.section(oin, vp, &ctx.shape, n_arc, margin);
                let qb = sout.section(oout, vp, &ctx.shape, n_arc, margin);
                let mut ring = Vec::with_capacity(qa.len());
                for (a, b) in qa.iter().zip(&qb) {
                    let pa = project(*a, tin, &plane);
                    let pb = project(*b, tout, &plane);
                    match (pa, pb) {
                        (Some(x), Some(y)) => ring.push(x.midpoint(y)),
                        _ => {
                            return Err(KernelError::Degenerate(
                                "mitre plane parallel to edge".into(),
                            ));
                        }
                    }
                }
                rings.push(ring);
            } else {
                let at_start = j == 0;
                let k = if at_start { 0 } else { n - 1 };
                let (si, _) = chain.segs[k];
                let s = &segs[si];
                let o = chain.order[k];
                let v = if at_start { start_node(k) } else { end_node(k) };
                let vp = mesh.positions[v as usize];
                let t_out = if at_start { -dir(k) } else { dir(k) };
                if let Some(&ck) = corner_at.get(&v) {
                    let foot = corners[ck]
                        .segs
                        .iter()
                        .find(|(i, _)| *i == si)
                        .map(|(_, f)| *f)
                        .unwrap_or(vp);
                    rings.push(s.section(o, foot, &ctx.shape, n_arc, margin));
                    caps[usize::from(!at_start)] = Some(EndCap::Corner);
                    continue;
                }
                let others: Vec<(Plane, u32)> = vplanes
                    .get(&v)
                    .map(|l| {
                        l.iter()
                            .filter(|(p, _)| !s.plane.iter().any(|q| q.same(p, ctx.eps)))
                            .copied()
                            .collect()
                    })
                    .unwrap_or_default();
                let sec = s.section(o, vp, &ctx.shape, n_arc, margin);
                let (plane, cap) = match others.as_slice() {
                    [(c, f)] if !s.convex && c.n.dot(t_out).abs() > 0.2 => {
                        (*c, mesh.faces[*f as usize].clone())
                    }
                    [(c, f)] if s.convex && c.n.dot(t_out) > 0.2 => (
                        Plane {
                            n: c.n,
                            w: c.w + margin,
                        },
                        mesh.faces[*f as usize].clone(),
                    ),
                    [(c, f)] if s.convex && c.n.dot(t_out) < -0.2 => {
                        (*c, mesh.faces[*f as usize].clone())
                    }
                    _ => (Plane::through(t_out, vp), blend_name(s)),
                };
                let mut ring = Vec::with_capacity(sec.len());
                for q in sec {
                    ring.push(project(q, t_out, &plane).ok_or_else(|| {
                        KernelError::Degenerate("end plane parallel to edge".into())
                    })?);
                }
                rings.push(ring);
                caps[usize::from(!at_start)] = Some(EndCap::Cap(cap));
            }
        }
        // Rings must advance along each segment (otherwise the tube folds).
        for k in 0..n {
            let (a, b) = (&rings[k], &rings[(k + 1) % nodes]);
            let t = dir(k);
            if a.iter()
                .zip(b)
                .any(|(p, q)| (*q - *p).dot(t) <= 1e-9 * ctx.scale)
            {
                let s = &segs[chain.segs[k].0];
                return Err(KernelError::BlendFailed {
                    edge: names[s.edge].to_string(),
                    message: format!(
                        "the {} is too large for edge {} (the blend would fold over \
                         itself; the edge piece is {:.3} mm long)",
                        if ctx.shape.is_fillet() {
                            "fillet radius"
                        } else {
                            "chamfer size"
                        },
                        names[s.edge],
                        s.length()
                    ),
                });
            }
        }
        // Side strips.
        let kk = rings[0].len();
        for k in 0..n {
            let s = &segs[chain.segs[k].0];
            let f = soup.name(blend_name(s));
            let (a, b) = (rings[k].clone(), rings[(k + 1) % nodes].clone());
            for i in 0..kk {
                let i2 = (i + 1) % kk;
                soup.tri(a[i], a[i2], b[i2], f);
                soup.tri(a[i], b[i2], b[i], f);
            }
        }
        if !chain.closed {
            for (end, cap) in caps.iter().enumerate() {
                if let Some(EndCap::Cap(name)) = cap {
                    let f = soup.name(name.clone());
                    let ring = if end == 0 {
                        &rings[0]
                    } else {
                        &rings[nodes - 1]
                    };
                    soup.polygon(ring, f);
                }
            }
        }
    }
    // Corner cells.
    let BlendShape::Fillet { radius, .. } = ctx.shape else {
        return finish_tools(soups, ctx);
    };
    for c in corners {
        let root = find(&mut parent, chain_of[&c.segs[0].0]);
        let (soup, _) = soups
            .get_mut(&root)
            .ok_or_else(|| KernelError::InvalidShape("corner without tube".into()))?;
        let vid = topo
            .vertices
            .iter()
            .find(|v| v.vertex == c.vertex)
            .map(|v| v.descriptor.id.clone());
        let name = match vid {
            Some(vertex) => TopoId::new(
                ctx.feature,
                FaceRole::Corner {
                    vertex: Box::new(vertex),
                },
            ),
            None => blend_name(&segs[c.segs[0].0]),
        };
        let f = soup.name(name);
        // Sphere patch.
        let d: Vec<Vec3> = c.planes.iter().map(|p| p.n).collect();
        let pt = |i: usize, j: usize| -> Point3 {
            if i == 0 {
                return c.center + d[0] * radius;
            }
            let a = slerp(d[0], d[1], i as f64 / n_arc as f64);
            let b = slerp(d[0], d[2], i as f64 / n_arc as f64);
            c.center + slerp(a, b, j as f64 / i as f64) * radius
        };
        for i in 0..n_arc {
            for j in 0..=i {
                soup.tri(pt(i, j), pt(i + 1, j), pt(i + 1, j + 1), f);
                if j < i {
                    soup.tri(pt(i, j), pt(i + 1, j + 1), pt(i, j + 1), f);
                }
            }
        }
        // Offset quads on the three face planes.
        let offset = c.planes.map(|p| Plane {
            n: p.n,
            w: p.w + margin,
        });
        let apex = intersect3(offset)
            .ok_or_else(|| KernelError::Degenerate("corner planes are not independent".into()))?;
        for px in &c.planes {
            let g = c.center + px.n * (radius + margin);
            // The two corner edges lying on plane x, and their margin apex points.
            let mut ws: Vec<Point3> = Vec::new();
            for (si, foot) in &c.segs {
                let s = &segs[*si];
                if !s.plane.iter().any(|q| q.same(px, ctx.eps)) {
                    continue;
                }
                let o = order_of.get(si).copied().unwrap_or([0, 1]);
                let sec = s.section(o, *foot, &ctx.shape, n_arc, margin);
                ws.push(sec[sec.len() - 2]);
            }
            if ws.len() != 2 {
                return Err(KernelError::InvalidShape("inconsistent corner".into()));
            }
            soup.polygon(&[g, ws[0], apex, ws[1]], f);
        }
    }
    finish_tools(soups, ctx)
}

/// Welds, orients and validates every tool component.
fn finish_tools(soups: HashMap<usize, (Soup, bool)>, ctx: &Ctx) -> KResult<Vec<(Mesh, bool)>> {
    let mut keys: Vec<usize> = soups.keys().copied().collect();
    keys.sort_unstable();
    let mut soups = soups;
    let mut out = Vec::new();
    for k in keys {
        let Some((soup, union)) = soups.remove(&k) else {
            continue;
        };
        let mut m = Mesh::new(soup.pts, soup.tris, soup.face, soup.names)?;
        m.merge_vertices(1e-9 * ctx.scale.max(1.0));
        orient(&mut m);
        let st = m.edge_stats();
        if !st.is_closed_manifold() {
            return Err(KernelError::BooleanFailed(format!(
                "could not build the blend tool ({} open, {} non-manifold edges): the \
                 configuration of the selected edges is not supported",
                st.boundary + st.inconsistent,
                st.non_manifold
            )));
        }
        out.push((m, union));
    }
    Ok(out)
}

/// Makes triangle orientations consistent and outward.
fn orient(m: &mut Mesh) {
    let mut emap: HashMap<(u32, u32), Vec<usize>> = HashMap::new();
    for (t, tri) in m.triangles.iter().enumerate() {
        for k in 0..3 {
            let (a, b) = (tri[k], tri[(k + 1) % 3]);
            emap.entry((a.min(b), a.max(b))).or_default().push(t);
        }
    }
    let has = |tri: &[u32; 3], a: u32, b: u32| (0..3).any(|k| tri[k] == a && tri[(k + 1) % 3] == b);
    let mut seen = vec![false; m.triangles.len()];
    for s in 0..m.triangles.len() {
        if seen[s] {
            continue;
        }
        seen[s] = true;
        let mut q = VecDeque::from([s]);
        while let Some(t) = q.pop_front() {
            let tri = m.triangles[t];
            for k in 0..3 {
                let (a, b) = (tri[k], tri[(k + 1) % 3]);
                for &n in &emap[&(a.min(b), a.max(b))] {
                    if n == t || seen[n] {
                        continue;
                    }
                    seen[n] = true;
                    if has(&m.triangles[n], a, b) {
                        m.triangles[n].swap(1, 2);
                    }
                    q.push_back(n);
                }
            }
        }
    }
    m.recompute_normals();
    if m.volume() < 0.0 {
        m.flip();
    }
}

/// Removes the `in<k>(…)` wrappers added by the blend's own booleans.
fn unwrap_names(mut m: Mesh, feature: &str) -> Mesh {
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
