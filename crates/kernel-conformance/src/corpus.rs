//! Regression corpus of topological naming.
//!
//! Conception (français) : chaque scénario construit une pièce, mémorise des
//! références (faces, arêtes, sommets avec leur signature géométrique), applique une
//! modification paramétrique typique, puis vérifie **quelles références survivent et à
//! quelle étape** de la résolution ([`Expect`]) : changer une cote, ajouter / retirer un
//! segment d'esquisse, réordonner des booléens, scinder une face par un enlèvement de
//! matière, arrondir une arête. Le corpus est générique : il s'exécute sur tout
//! [`Kernel`] (les opérations non prises en charge donnent `Skip`).

use super::{CaseError, CaseResult, Outcome, finish, make_box};
use kernel_api::gustave_geom::{Curve2, Line2};
use kernel_api::gustave_math::{Point2, Point3, Tolerance, Transform3, Vec3};
use kernel_api::{
    BooleanKind, EdgeDescriptor, EdgeId, EdgeReference, EntityId, ExtrudeParams, FaceDescriptor,
    FaceReference, FaceRole, FilletParams, Kernel, NeedsRepair, Profile, ProfileLoop,
    ProfileSegment, ResolutionStep, Resolved, Resolver, TopoHistory, TopoId, VertexDescriptor,
    VertexReference,
};
use std::fmt;

/// Expected outcome of resolving a stored reference.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Expect {
    /// Step 1: same name.
    Exact,
    /// Step 2: same generator lineage (split, merge, reordering).
    Lineage,
    /// Step 1 or 2.
    Survives,
    /// Step 3: geometric match.
    Geometric,
    /// Step 4: the user must repair the reference.
    Repair,
}

impl fmt::Display for Expect {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Expect::Exact => "exact",
            Expect::Lineage => "lineage",
            Expect::Survives => "exact or lineage",
            Expect::Geometric => "geometric",
            Expect::Repair => "needs repair",
        })
    }
}

/// Faces, edges and vertices of a shape.
struct Snap {
    faces: Vec<FaceDescriptor>,
    edges: Vec<EdgeDescriptor>,
    vertices: Vec<VertexDescriptor>,
}

impl Snap {
    fn of<K: Kernel>(k: &K, s: &K::Shape) -> Result<Self, CaseError> {
        Ok(Self {
            faces: k.faces(s)?,
            edges: k.edges(s)?,
            vertices: k.vertices(s)?,
        })
    }

    fn resolver<'a>(&'a self, histories: &[&'a TopoHistory]) -> Resolver<'a> {
        Resolver::new(&self.faces, &self.edges, &self.vertices).with_histories(histories)
    }

    fn face(&self, id: &TopoId) -> Result<FaceReference, CaseError> {
        self.faces
            .iter()
            .find(|f| &f.id == id)
            .map(FaceReference::from_descriptor)
            .ok_or_else(|| CaseError::Fail(format!("face {id} missing before the change")))
    }

    fn edge(&self, a: &TopoId, b: &TopoId) -> Result<EdgeReference, CaseError> {
        let id = EdgeId::new(a.clone(), b.clone());
        self.edges
            .iter()
            .find(|e| e.id == id)
            .map(EdgeReference::from_descriptor)
            .ok_or_else(|| CaseError::Fail(format!("edge {id} missing before the change")))
    }

    fn vertex(&self, faces: &[&TopoId]) -> Result<VertexReference, CaseError> {
        let id = kernel_api::VertexId::new(faces.iter().map(|f| (*f).clone()).collect());
        self.vertices
            .iter()
            .find(|v| v.id == id)
            .map(VertexReference::from_descriptor)
            .ok_or_else(|| CaseError::Fail(format!("vertex {id} missing before the change")))
    }
}

fn check<T: fmt::Display>(
    what: &str,
    got: Result<Resolved<T>, Box<NeedsRepair>>,
    want: Expect,
    count: Option<usize>,
) -> CaseResult {
    let step = match &got {
        Ok(r) => Some(r.step),
        Err(_) => None,
    };
    let ok = matches!(
        (want, step),
        (Expect::Exact, Some(ResolutionStep::Exact))
            | (Expect::Lineage, Some(ResolutionStep::Lineage))
            | (
                Expect::Survives,
                Some(ResolutionStep::Exact | ResolutionStep::Lineage)
            )
            | (Expect::Geometric, Some(ResolutionStep::Geometric))
            | (Expect::Repair, None)
    );
    let describe = match &got {
        Ok(r) => format!(
            "{} → [{}]",
            r.step.as_str(),
            r.ids
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(", ")
        ),
        Err(e) => e.to_string(),
    };
    if !ok {
        return Err(CaseError::Fail(format!(
            "{what}: expected {want}, got {describe}"
        )));
    }
    if let (Some(n), Ok(r)) = (count, &got) {
        if r.ids.len() != n {
            return Err(CaseError::Fail(format!(
                "{what}: expected {n} entities, got {describe}"
            )));
        }
    }
    if let (Expect::Repair, Err(e)) = (want, &got) {
        if e.candidates.is_empty() {
            return Err(CaseError::Fail(format!(
                "{what}: no repair candidate offered"
            )));
        }
    }
    Ok(())
}

fn side(f: &str, l: u32, s: u32) -> TopoId {
    TopoId::new(
        f,
        FaceRole::Side {
            loop_index: l,
            segment_index: s,
        },
    )
}

fn end(f: &str) -> TopoId {
    TopoId::new(f, FaceRole::EndCap)
}

fn start(f: &str) -> TopoId {
    TopoId::new(f, FaceRole::StartCap)
}

fn line(a: (f64, f64), b: (f64, f64)) -> Curve2 {
    Curve2::Line(Line2 {
        start: Point2::new(a.0, a.1),
        end: Point2::new(b.0, b.1),
    })
}

/// A closed polygon loop with explicit segment tags (as sketch entity ids).
fn tagged(points: &[(f64, f64)], tags: &[u32]) -> Result<Profile, CaseError> {
    let n = points.len();
    let segs = (0..n)
        .map(|i| ProfileSegment::new(line(points[i], points[(i + 1) % n]), tags[i]))
        .collect();
    Ok(Profile::new(
        Transform3::IDENTITY,
        ProfileLoop::new(segs, 0),
        Vec::new(),
        &Tolerance::default(),
    )?)
}

/// Change a dimension: every face, edge and vertex keeps its exact name.
pub fn corpus_dimension_change<K: Kernel>(k: &K) -> Outcome {
    finish((|| {
        let a = k.extrude(
            &tagged(
                &[(0.0, 0.0), (40.0, 0.0), (40.0, 20.0), (0.0, 20.0)],
                &[0, 1, 2, 3],
            )?,
            &ExtrudeParams::new("Ext", 10.0),
        )?;
        let b = k.extrude(
            &tagged(
                &[(0.0, 0.0), (55.0, 0.0), (55.0, 20.0), (0.0, 20.0)],
                &[0, 1, 2, 3],
            )?,
            &ExtrudeParams::new("Ext", 12.0),
        )?;
        let (sa, sb) = (Snap::of(k, &a.shape)?, Snap::of(k, &b.shape)?);
        let res = sb.resolver(&[&b.history]);
        for f in &sa.faces {
            check(
                &format!("face {}", f.id),
                res.resolve_face(&FaceReference::from_descriptor(f)),
                Expect::Exact,
                Some(1),
            )?;
        }
        for e in &sa.edges {
            check(
                &format!("edge {}", e.id),
                res.resolve_edge(&EdgeReference::from_descriptor(e)),
                Expect::Exact,
                Some(1),
            )?;
        }
        for v in &sa.vertices {
            check(
                &format!("vertex {}", v.id),
                res.resolve_vertex(&VertexReference::from_descriptor(v)),
                Expect::Exact,
                Some(1),
            )?;
        }
        if (sa.faces.len(), sa.edges.len(), sa.vertices.len()) != (6, 12, 8) {
            return Err(CaseError::Fail(
                "a box must have 6 faces, 12 edges and 8 vertices".into(),
            ));
        }
        Ok(())
    })())
}

/// Add a sketch segment (a corner cut), then remove it again.
pub fn corpus_add_remove_segment<K: Kernel>(k: &K) -> Outcome {
    finish((|| {
        let rect = tagged(
            &[(0.0, 0.0), (40.0, 0.0), (40.0, 20.0), (0.0, 20.0)],
            &[0, 1, 2, 3],
        )?;
        // Segment 4 cuts the (40, 20) corner; segments 1 and 2 get shorter.
        let cut = tagged(
            &[
                (0.0, 0.0),
                (40.0, 0.0),
                (40.0, 16.0),
                (36.0, 20.0),
                (0.0, 20.0),
            ],
            &[0, 1, 4, 2, 3],
        )?;
        let a = k.extrude(&rect, &ExtrudeParams::new("Ext", 10.0))?;
        let b = k.extrude(&cut, &ExtrudeParams::new("Ext", 10.0))?;
        let (sa, sb) = (Snap::of(k, &a.shape)?, Snap::of(k, &b.shape)?);
        let s = |i| side("Ext", 0, i);
        // Added segment: references made before.
        let res = sb.resolver(&[&b.history]);
        for f in &sa.faces {
            check(
                &format!("add: face {}", f.id),
                res.resolve_face(&FaceReference::from_descriptor(f)),
                Expect::Exact,
                Some(1),
            )?;
        }
        check(
            "add: edge side1 & side2",
            res.resolve_edge(&sa.edge(&s(1), &s(2))?),
            Expect::Repair,
            None,
        )?;
        for (x, y) in [
            (end("Ext"), s(1)),
            (end("Ext"), s(2)),
            (start("Ext"), s(0)),
            (s(0), s(1)),
            (s(2), s(3)),
            (s(3), s(0)),
        ] {
            check(
                &format!("add: edge {x} & {y}"),
                res.resolve_edge(&sa.edge(&x, &y)?),
                Expect::Exact,
                Some(1),
            )?;
        }
        check(
            "add: vertex end & side1 & side2",
            res.resolve_vertex(&sa.vertex(&[&end("Ext"), &s(1), &s(2)])?),
            Expect::Repair,
            None,
        )?;
        check(
            "add: vertex end & side0 & side1",
            res.resolve_vertex(&sa.vertex(&[&end("Ext"), &s(0), &s(1)])?),
            Expect::Exact,
            Some(1),
        )?;
        // The lost edge proposes the edges of the new segment first.
        if let Err(e) = res.resolve_edge(&sa.edge(&s(1), &s(2))?) {
            let best = &e.candidates[0];
            let EntityId::Edge(id) = &best.entity else {
                return Err(CaseError::Fail("edge candidate expected".into()));
            };
            if !(best.related && id.touches(&s(4))) {
                return Err(CaseError::Fail(format!("unexpected first candidate {id}")));
            }
        }
        // Removed segment: references made on the cut corner.
        let res = sa.resolver(&[&a.history]);
        check(
            "remove: face side4",
            res.resolve_face(&sb.face(&s(4))?),
            Expect::Repair,
            None,
        )?;
        check(
            "remove: edge end & side4",
            res.resolve_edge(&sb.edge(&end("Ext"), &s(4))?),
            Expect::Repair,
            None,
        )?;
        check(
            "remove: edge side1 & side4",
            res.resolve_edge(&sb.edge(&s(1), &s(4))?),
            Expect::Repair,
            None,
        )?;
        check(
            "remove: face side1",
            res.resolve_face(&sb.face(&s(1))?),
            Expect::Exact,
            Some(1),
        )?;
        check(
            "remove: edge start & side2",
            res.resolve_edge(&sb.edge(&start("Ext"), &s(2))?),
            Expect::Exact,
            Some(1),
        )?;
        Ok(())
    })())
}

/// Reorder two booleans (join a boss, cut a pocket): every reference made on one order
/// resolves on the other through the generator lineage, to the same geometry.
pub fn corpus_reorder_booleans<K: Kernel>(k: &K) -> Outcome {
    finish((|| {
        let base = make_box(k, Point3::ORIGIN, Vec3::new(40.0, 20.0, 10.0), "Base")?;
        let boss = make_box(
            k,
            Point3::new(5.0, 5.0, 10.0),
            Vec3::new(10.0, 10.0, 5.0),
            "Boss",
        )?;
        let pocket = make_box(
            k,
            Point3::new(25.0, 5.0, 4.0),
            Vec3::new(10.0, 10.0, 10.0),
            "Pocket",
        )?;
        let u = k.boolean(&base, &boss, BooleanKind::Union, "Join")?;
        let r1 = k.boolean(&u.shape, &pocket, BooleanKind::Difference, "Cut")?;
        let c = k.boolean(&base, &pocket, BooleanKind::Difference, "Cut")?;
        let r2 = k.boolean(&c.shape, &boss, BooleanKind::Union, "Join")?;
        let (s1, s2) = (Snap::of(k, &r1.shape)?, Snap::of(k, &r2.shape)?);
        let res = s2.resolver(&[&c.history, &r2.history]);
        for f in &s1.faces {
            let r = res.resolve_face(&FaceReference::from_descriptor(f));
            check(
                &format!("face {}", f.id),
                r.clone(),
                Expect::Lineage,
                Some(1),
            )?;
            if let Ok(r) = r {
                let d = s2.faces.iter().find(|x| x.id == r.ids[0]);
                if d.is_none_or(|d| d.centroid.distance(f.centroid) > 1e-6) {
                    return Err(CaseError::Fail(format!("face {} resolved elsewhere", f.id)));
                }
            }
        }
        for e in &s1.edges {
            let r = res.resolve_edge(&EdgeReference::from_descriptor(e));
            check(
                &format!("edge {}", e.id),
                r.clone(),
                Expect::Survives,
                Some(1),
            )?;
            if let Ok(r) = r {
                let d = s2.edges.iter().find(|x| x.id == r.ids[0]);
                if d.is_none_or(|d| d.midpoint.distance(e.midpoint) > 1e-6) {
                    return Err(CaseError::Fail(format!("edge {} resolved elsewhere", e.id)));
                }
            }
        }
        for v in &s1.vertices {
            check(
                &format!("vertex {}", v.id),
                res.resolve_vertex(&VertexReference::from_descriptor(v)),
                Expect::Survives,
                Some(1),
            )?;
        }
        Ok(())
    })())
}

/// Split the top face (and two of its edges) with a slot cut across the part.
pub fn corpus_split_face_by_cut<K: Kernel>(k: &K) -> Outcome {
    finish((|| {
        let b = make_box(k, Point3::ORIGIN, Vec3::new(40.0, 20.0, 10.0), "Box")?;
        let slot = make_box(
            k,
            Point3::new(18.0, -1.0, 6.0),
            Vec3::new(4.0, 22.0, 10.0),
            "Slot",
        )?;
        let before = Snap::of(k, &b)?;
        let cut = k.boolean(&b, &slot, BooleanKind::Difference, "Cut")?;
        let after = Snap::of(k, &cut.shape)?;
        let res = after.resolver(&[&cut.history]);
        let s = |i| side("Box", 0, i);
        check(
            "face top",
            res.resolve_face(&before.face(&end("Box"))?),
            Expect::Lineage,
            Some(1),
        )?;
        check(
            "face front",
            res.resolve_face(&before.face(&s(0))?),
            Expect::Lineage,
            Some(1),
        )?;
        // The front-top and back-top edges are split in two pieces.
        check(
            "edge top & front",
            res.resolve_edge(&before.edge(&end("Box"), &s(0))?),
            Expect::Lineage,
            Some(2),
        )?;
        check(
            "edge top & back",
            res.resolve_edge(&before.edge(&end("Box"), &s(2))?),
            Expect::Lineage,
            Some(2),
        )?;
        // The others are carried over whole.
        check(
            "edge top & right",
            res.resolve_edge(&before.edge(&end("Box"), &s(1))?),
            Expect::Lineage,
            Some(1),
        )?;
        check(
            "edge front & right",
            res.resolve_edge(&before.edge(&s(0), &s(1))?),
            Expect::Lineage,
            Some(1),
        )?;
        check(
            "edge bottom & front",
            res.resolve_edge(&before.edge(&start("Box"), &s(0))?),
            Expect::Lineage,
            Some(1),
        )?;
        check(
            "vertex top-front-right",
            res.resolve_vertex(&before.vertex(&[&end("Box"), &s(0), &s(1)])?),
            Expect::Lineage,
            Some(1),
        )?;
        // The pieces are ranked and each one resolves exactly on a rebuild.
        let pieces: Vec<&EdgeDescriptor> = after
            .edges
            .iter()
            .filter(|e| {
                e.id.faces
                    .iter()
                    .all(|f| f.root() == &end("Box") || f.root() == &s(0))
            })
            .collect();
        if pieces.len() != 2 || pieces.iter().any(|p| p.id.index.is_none()) {
            return Err(CaseError::Fail(
                "the split edge must have two ranked pieces".into(),
            ));
        }
        let again = Snap::of(
            k,
            &k.boolean(&b, &slot, BooleanKind::Difference, "Cut")?.shape,
        )?;
        let res2 = again.resolver(&[]);
        for p in pieces {
            check(
                &format!("piece {}", p.id),
                res2.resolve_edge(&EdgeReference::from_descriptor(p)),
                Expect::Exact,
                Some(1),
            )?;
        }
        Ok(())
    })())
}

/// Round an edge, then change the radius: the faces keep their names, the rounded edge
/// needs repair (with the round's edges as candidates), the round's own edges survive
/// a radius change.
pub fn corpus_fillet_edges<K: Kernel>(k: &K) -> Outcome {
    finish((|| {
        let b = make_box(k, Point3::ORIGIN, Vec3::new(40.0, 20.0, 10.0), "Box")?;
        let s = |i| side("Box", 0, i);
        let edge = EdgeId::new(end("Box"), s(0));
        let before = Snap::of(k, &b)?;
        let f2 = k.fillet_edges(&b, &FilletParams::new("F", vec![edge.clone()], 2.0))?;
        let f3 = k.fillet_edges(&b, &FilletParams::new("F", vec![edge.clone()], 3.0))?;
        let (a2, a3) = (Snap::of(k, &f2.shape)?, Snap::of(k, &f3.shape)?);
        let res = a2.resolver(&[&f2.history]);
        for f in &before.faces {
            check(
                &format!("face {}", f.id),
                res.resolve_face(&FaceReference::from_descriptor(f)),
                Expect::Exact,
                Some(1),
            )?;
        }
        let lost = res.resolve_edge(&before.edge(&end("Box"), &s(0))?);
        check("rounded edge", lost.clone(), Expect::Repair, None)?;
        if let Err(e) = lost {
            let round = TopoId::new(
                "F",
                FaceRole::Fillet {
                    edge: Box::new(edge.clone()),
                },
            );
            let EntityId::Edge(best) = &e.candidates[0].entity else {
                return Err(CaseError::Fail("edge candidate expected".into()));
            };
            if !best.touches(&round) {
                return Err(CaseError::Fail(format!(
                    "first candidate {best} is not on the round"
                )));
            }
        }
        check(
            "edge top & right",
            res.resolve_edge(&before.edge(&end("Box"), &s(1))?),
            Expect::Exact,
            Some(1),
        )?;
        check(
            "corner vertex",
            res.resolve_vertex(&before.vertex(&[&end("Box"), &s(0), &s(1)])?),
            Expect::Repair,
            None,
        )?;
        // Radius change: everything made on the 2 mm round resolves exactly at 3 mm.
        let res3 = a3.resolver(&[&f3.history]);
        for f in &a2.faces {
            check(
                &format!("r3 face {}", f.id),
                res3.resolve_face(&FaceReference::from_descriptor(f)),
                Expect::Exact,
                Some(1),
            )?;
        }
        for e in &a2.edges {
            check(
                &format!("r3 edge {}", e.id),
                res3.resolve_edge(&EdgeReference::from_descriptor(e)),
                Expect::Exact,
                Some(1),
            )?;
        }
        for v in &a2.vertices {
            check(
                &format!("r3 vertex {}", v.id),
                res3.resolve_vertex(&VertexReference::from_descriptor(v)),
                Expect::Exact,
                Some(1),
            )?;
        }
        Ok(())
    })())
}

/// The scenarios of the corpus.
pub fn corpus<K: Kernel>() -> Vec<super::Case<K>> {
    vec![
        ("corpus_dimension_change", corpus_dimension_change::<K>),
        ("corpus_add_remove_segment", corpus_add_remove_segment::<K>),
        ("corpus_reorder_booleans", corpus_reorder_booleans::<K>),
        ("corpus_split_face_by_cut", corpus_split_face_by_cut::<K>),
        ("corpus_fillet_edges", corpus_fillet_edges::<K>),
    ]
}
