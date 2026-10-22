//! Persistent topological naming for the Gustave CAD suite.
//!
//! - [`TopoId`]: face names derived from the feature history (creating feature + role
//!   of the generating entity: `Extrude1/side[2:5]`, `Extrude1/end`,
//!   `Cut1/in0(Extrude1/side[2:5])`, `Fillet1/fillet[Extrude1/end & Extrude1/side[2:5]]`).
//! - [`EdgeId`] (two adjacent faces + piece rank) and [`VertexId`] (incident faces).
//! - [`TopoHistory`]: what an operation generated, modified (split/merged) and deleted.
//! - Descriptors ([`FaceDescriptor`], [`EdgeDescriptor`], [`VertexDescriptor`]): the
//!   geometric signature of the current entities.
//! - [`Resolver`]: four-step resolution of stored references — exact name → same
//!   generator lineage (splits, merges, reordered booleans) → geometric matching →
//!   [`NeedsRepair`] with ranked candidates. [`resolve`] is the original face-only
//!   resolution, kept for compatibility.
//!
//! Text forms round-trip through `Display` / `FromStr` (see [`parse`] for the grammar).
//!
//! This crate is backend-independent: the kernel interface (`kernel-api`) re-exports it
//! and derives edges and vertices from its meshes.

mod history;
mod id;
pub mod parse;
mod resolve;

pub use history::{EdgeDescriptor, FaceDescriptor, TopoHistory, VertexDescriptor};
pub use id::{EdgeId, EdgeRef, EntityId, FaceRole, ThreadPart, TopoId, VertexId};
pub use parse::ParseIdError;
pub use resolve::{
    EdgeReference, FaceRef, FaceReference, MatchTolerance, NeedsRepair, RepairCandidate,
    Resolution, ResolutionStep, ResolveOptions, Resolved, Resolver, VertexReference, resolve,
};

/// Re-export of the math crate used in the public API.
pub use gustave_math;

#[cfg(test)]
mod tests {
    use super::*;
    use gustave_math::{Point3, Vec3};

    fn side(f: &str, s: u32) -> TopoId {
        TopoId::new(
            f,
            FaceRole::Side {
                loop_index: 0,
                segment_index: s,
            },
        )
    }

    fn desc(id: TopoId, n: Vec3, c: Point3) -> FaceDescriptor {
        FaceDescriptor {
            id,
            normal: n,
            centroid: c,
            area: 1.0,
        }
    }

    fn edge(a: TopoId, b: TopoId, p0: Point3, p1: Point3) -> EdgeDescriptor {
        EdgeDescriptor {
            id: EdgeId::new(a, b),
            points: vec![p0, p1],
            closed: false,
            length: p0.distance(p1),
            midpoint: p0.midpoint(p1),
            start: None,
            end: None,
            convex: Some(true),
        }
    }

    #[test]
    fn exact_then_descendant_then_geometric() {
        let id = side("E1", 2);
        let wrapped = TopoId::from_input("B1", 0, id.clone());
        let cur = vec![desc(wrapped.clone(), Vec3::X, Point3::ORIGIN)];
        let r = FaceRef::by_id(id.clone());
        assert_eq!(
            resolve(&r, &cur, &[], &MatchTolerance::default()),
            Resolution::Descendants(vec![wrapped])
        );
        let cur2 = vec![desc(id.clone(), Vec3::X, Point3::ORIGIN)];
        assert_eq!(
            resolve(&r, &cur2, &[], &MatchTolerance::default()),
            Resolution::Exact(id.clone())
        );
        let other = side("E9", 7);
        let cur3 = vec![desc(other.clone(), Vec3::X, Point3::new(0.0, 0.0, 1e-4))];
        let rg = FaceRef {
            id: id.clone(),
            normal: Some(Vec3::X),
            centroid: Some(Point3::ORIGIN),
        };
        assert_eq!(
            resolve(&rg, &cur3, &[], &MatchTolerance::default()),
            Resolution::Geometric(other)
        );
        let cur4 = vec![desc(side("E9", 7), Vec3::Y, Point3::ORIGIN)];
        assert!(!resolve(&rg, &cur4, &[], &MatchTolerance::default()).is_resolved());
    }

    #[test]
    fn descendant_through_history() {
        let a = side("E1", 0);
        let b1 = side("S1", 10);
        let b2 = side("S1", 11);
        let h = TopoHistory {
            generated: vec![],
            modified: vec![(a.clone(), b1.clone()), (a.clone(), b2.clone())],
            deleted: vec![],
        };
        let cur = vec![
            desc(b1.clone(), Vec3::X, Point3::ORIGIN),
            desc(b2.clone(), Vec3::X, Point3::ORIGIN),
        ];
        let r = resolve(
            &FaceRef::by_id(a.clone()),
            &cur,
            &[&h],
            &MatchTolerance::default(),
        );
        assert_eq!(r, Resolution::Descendants(vec![b1.clone(), b2.clone()]));
        let res = Resolver::new(&cur, &[], &[]).with_histories(&[&h]);
        let r2 = res.resolve_face(&FaceReference::by_id(a)).expect("lineage");
        assert_eq!(r2.step, ResolutionStep::Lineage);
        assert_eq!(r2.ids, vec![b1, b2]);
    }

    #[test]
    fn display_and_serde() {
        let id = TopoId::from_input("B1", 1, side("E1", 3));
        assert_eq!(id.to_string(), "B1/in1(E1/side[0:3])");
        let json = serde_json::to_string(&id).expect("ser");
        let back: TopoId = serde_json::from_str(&json).expect("de");
        assert_eq!(back, id);
        assert_eq!(id.root(), &side("E1", 3));
        assert_eq!(id.unwrapped_from("B1"), side("E1", 3));
        assert_eq!(id.unwrapped_from("X"), id);
        let e = EdgeId::new(side("E1", 3), TopoId::new("E1", FaceRole::EndCap));
        let json = serde_json::to_string(&EntityId::Edge(e.clone())).expect("ser");
        let back: EntityId = serde_json::from_str(&json).expect("de");
        assert_eq!(back, EntityId::Edge(e));
    }

    #[test]
    fn generator_lineage_survives_reordered_booleans() {
        // Stored under the order Union then Cut, resolved after Cut then Union.
        let root = side("Base", 1);
        let stored = TopoId::from_input("Cut", 0, TopoId::from_input("Union", 0, root.clone()));
        let now = TopoId::from_input("Union", 0, TopoId::from_input("Cut", 0, root));
        let faces = vec![desc(now.clone(), Vec3::Y, Point3::ORIGIN)];
        let r = Resolver::new(&faces, &[], &[])
            .resolve_face(&FaceReference::by_id(stored))
            .expect("lineage");
        assert_eq!((r.step, r.ids), (ResolutionStep::Lineage, vec![now]));
    }

    #[test]
    fn edges_split_resolve_to_every_piece_and_lost_edges_need_repair() {
        let top = TopoId::new("B", FaceRole::EndCap);
        let front = side("B", 0);
        let right = side("B", 1);
        let p = |x: f64| Point3::new(x, 0.0, 1.0);
        let whole = edge(top.clone(), front.clone(), p(0.0), p(10.0));
        let stored = EdgeReference::from_descriptor(&whole);
        // Split in two pieces by a cut (faces wrapped by the cut).
        let ct = TopoId::from_input("Cut", 0, top.clone());
        let cf = TopoId::from_input("Cut", 0, front.clone());
        let mut e1 = edge(ct.clone(), cf.clone(), p(0.0), p(4.0));
        e1.id.index = Some(0);
        let mut e2 = edge(ct.clone(), cf.clone(), p(6.0), p(10.0));
        e2.id.index = Some(1);
        let edges = vec![e1.clone(), e2.clone()];
        let res = Resolver::new(&[], &edges, &[]);
        let r = res.resolve_edge(&stored).expect("split");
        assert_eq!(r.step, ResolutionStep::Lineage);
        assert_eq!(r.ids, vec![e1.id.clone(), e2.id.clone()]);
        // A reference to one piece keeps that piece.
        let one = EdgeReference::from_descriptor(&e2);
        let r = res.resolve_edge(&one).expect("exact");
        assert_eq!(r.ids, vec![e2.id.clone()]);
        // Lost edge: faces still exist but no longer meet → repair with candidates.
        let faces = vec![
            desc(top.clone(), Vec3::Z, Point3::new(5.0, 2.0, 1.0)),
            desc(front.clone(), -Vec3::Y, Point3::new(5.0, 0.0, 0.5)),
        ];
        let other = vec![edge(
            top.clone(),
            right.clone(),
            Point3::new(10.0, 0.0, 1.0),
            Point3::new(10.0, 4.0, 1.0),
        )];
        let err = Resolver::new(&faces, &other, &[])
            .resolve_edge(&stored)
            .expect_err("lost");
        assert!(err.reason.contains("no longer meet"), "{}", err.reason);
        assert_eq!(err.candidates.len(), 1);
        assert!(err.candidates[0].related);
        assert!(err.to_string().starts_with("needs repair: edge"));
        // Geometric fallback when the names changed completely.
        let renamed = vec![edge(side("Z", 7), side("Z", 8), p(0.0), p(10.0))];
        let r = Resolver::new(&[], &renamed, &[])
            .resolve_edge(&stored)
            .expect("geo");
        assert_eq!(r.step, ResolutionStep::Geometric);
    }

    #[test]
    fn vertices_resolve_by_lineage_then_position() {
        let faces = vec![
            side("B", 0),
            side("B", 1),
            TopoId::new("B", FaceRole::EndCap),
        ];
        let v = VertexDescriptor {
            id: VertexId::new(faces.clone()),
            position: Point3::new(1.0, 2.0, 3.0),
        };
        let stored = VertexReference::from_descriptor(&v);
        let wrapped = VertexDescriptor {
            id: VertexId::new(
                faces
                    .iter()
                    .map(|f| TopoId::from_input("Cut", 0, f.clone()))
                    .collect(),
            ),
            position: Point3::new(1.0, 2.0, 3.0),
        };
        let all = vec![wrapped.clone()];
        let r = Resolver::new(&[], &[], &all)
            .resolve_vertex(&stored)
            .expect("lineage");
        assert_eq!(r.step, ResolutionStep::Lineage);
        let moved = vec![VertexDescriptor {
            id: VertexId::new(vec![side("Q", 0), side("Q", 1), side("Q", 2)]),
            position: Point3::new(1.0, 2.0, 3.1),
        }];
        let r = Resolver::new(&[], &[], &moved)
            .resolve_vertex(&stored)
            .expect("geo");
        assert_eq!(r.step, ResolutionStep::Geometric);
        let far = vec![VertexDescriptor {
            id: VertexId::new(vec![side("Q", 0), side("Q", 1), side("Q", 2)]),
            position: Point3::new(9.0, 2.0, 3.0),
        }];
        let err = Resolver::new(&[], &[], &far)
            .resolve_vertex(&stored)
            .expect_err("lost");
        assert_eq!(err.candidates.len(), 1);
    }
}
