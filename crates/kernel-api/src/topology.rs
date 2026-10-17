//! Named edges and vertices of a mesh (the B-rep topology the mesh approximates).
//!
//! Conception (français) : un maillage du noyau porte un nom de face par triangle. Les
//! **arêtes nommées** sont les composantes connexes des arêtes de maillage qui séparent
//! deux faces nommées différentes, coupées aux **sommets nommés** (sommets de maillage où
//! se rencontrent au moins trois faces). Une arête nommée peut donc être une polyligne
//! (bord d'une face latérale facettée : « chaîne » d'arêtes droites) ou une boucle fermée
//! (bord d'un cylindre). Quand deux faces se touchent en plusieurs morceaux, chaque
//! morceau reçoit un rang déterminé par les noms de ses sommets d'extrémité, donc par la
//! topologie et non par la position.

use crate::mesh::Mesh;
use crate::naming::{EdgeDescriptor, EdgeId, TopoId, VertexDescriptor, VertexId};
use gustave_math::Point3;
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

/// A named edge of a mesh.
#[derive(Debug, Clone, PartialEq)]
pub struct TopoEdge {
    /// Name and geometric signature.
    pub descriptor: EdgeDescriptor,
    /// Indices into [`Mesh::faces`] of the two faces, in the order of
    /// `descriptor.id.faces`.
    pub faces: [u32; 2],
    /// Mesh vertex indices along the edge, in the order of `descriptor.points` (a closed
    /// edge repeats its first vertex at the end).
    pub chain: Vec<u32>,
}

/// A named vertex of a mesh.
#[derive(Debug, Clone, PartialEq)]
pub struct TopoVertex {
    /// Name and position.
    pub descriptor: VertexDescriptor,
    /// Mesh vertex index.
    pub vertex: u32,
    /// Indices into [`Mesh::faces`] of the incident faces.
    pub faces: Vec<u32>,
}

/// Named edges and vertices of a mesh (see [`Mesh::topology`]).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct MeshTopology {
    /// Named edges, sorted by name.
    pub edges: Vec<TopoEdge>,
    /// Named vertices, sorted by name.
    pub vertices: Vec<TopoVertex>,
}

impl MeshTopology {
    /// Edge descriptors (for [`crate::Resolver`]).
    pub fn edge_descriptors(&self) -> Vec<EdgeDescriptor> {
        self.edges.iter().map(|e| e.descriptor.clone()).collect()
    }

    /// Vertex descriptors (for [`crate::Resolver`]).
    pub fn vertex_descriptors(&self) -> Vec<VertexDescriptor> {
        self.vertices.iter().map(|v| v.descriptor.clone()).collect()
    }

    /// Edges matching a requested name: the exact piece, or every piece of the face
    /// pair when the request has no rank.
    pub fn find_edges(&self, id: &EdgeId) -> Vec<&TopoEdge> {
        if let Some(e) = self.edges.iter().find(|e| &e.descriptor.id == id) {
            return vec![e];
        }
        if id.index.is_none() {
            return self
                .edges
                .iter()
                .filter(|e| e.descriptor.id.faces == id.faces)
                .collect();
        }
        Vec::new()
    }

    /// Edges bounding a face.
    pub fn edges_of_face(&self, face: &TopoId) -> Vec<&TopoEdge> {
        self.edges
            .iter()
            .filter(|e| e.descriptor.id.touches(face))
            .collect()
    }
}

fn lex(a: Point3, b: Point3) -> Ordering {
    a.x.total_cmp(&b.x)
        .then(a.y.total_cmp(&b.y))
        .then(a.z.total_cmp(&b.z))
}

fn polyline_length(pts: &[Point3]) -> f64 {
    pts.windows(2).map(|w| w[0].distance(w[1])).sum()
}

fn point_at_half(pts: &[Point3]) -> Point3 {
    let total = polyline_length(pts);
    let mut acc = 0.0;
    for w in pts.windows(2) {
        let l = w[0].distance(w[1]);
        if acc + l >= 0.5 * total && l > 0.0 {
            return w[0].lerp(w[1], (0.5 * total - acc) / l);
        }
        acc += l;
    }
    pts.first().copied().unwrap_or(Point3::ORIGIN)
}

struct RawEdge {
    pair: (u32, u32),
    chain: Vec<u32>,
    closed: bool,
}

impl Mesh {
    /// Named edges and vertices of the mesh.
    ///
    /// The mesh must be indexed (shared vertices); non-manifold mesh edges are ignored.
    pub fn topology(&self) -> MeshTopology {
        let nv = self.positions.len();
        // Canonical face index per name (a face table may repeat a name).
        let mut first: HashMap<&TopoId, u32> = HashMap::new();
        let canon: Vec<u32> = self
            .faces
            .iter()
            .enumerate()
            .map(|(i, f)| *first.entry(f).or_insert(i as u32))
            .collect();
        let tface = |t: usize| canon[self.face_ids[t] as usize];
        let mut emap: HashMap<(u32, u32), Vec<u32>> = HashMap::new();
        let mut vfaces: Vec<BTreeSet<u32>> = vec![BTreeSet::new(); nv];
        for (t, tri) in self.triangles.iter().enumerate() {
            for k in 0..3 {
                let (a, b) = (tri[k], tri[(k + 1) % 3]);
                emap.entry((a.min(b), a.max(b))).or_default().push(t as u32);
                vfaces[a as usize].insert(tface(t));
            }
        }
        // Vertex names.
        let mut groups: BTreeMap<Vec<u32>, Vec<u32>> = BTreeMap::new();
        for (v, fs) in vfaces.iter().enumerate() {
            if fs.len() >= 3 {
                groups
                    .entry(fs.iter().copied().collect())
                    .or_default()
                    .push(v as u32);
            }
        }
        let mut vname: HashMap<u32, VertexId> = HashMap::new();
        let mut vertices = Vec::new();
        for (fs, mut vs) in groups {
            vs.sort_by(|&a, &b| lex(self.positions[a as usize], self.positions[b as usize]));
            let base = VertexId::new(fs.iter().map(|&f| self.faces[f as usize].clone()).collect());
            let many = vs.len() > 1;
            for (rank, &v) in vs.iter().enumerate() {
                let id = base.clone().with_index(many.then_some(rank as u32));
                vname.insert(v, id.clone());
                vertices.push(TopoVertex {
                    descriptor: VertexDescriptor {
                        id,
                        position: self.positions[v as usize],
                    },
                    vertex: v,
                    faces: fs.clone(),
                });
            }
        }
        vertices.sort_by(|a, b| a.descriptor.id.cmp(&b.descriptor.id));
        // Feature mesh edges grouped by face pair.
        let mut pairs: BTreeMap<(u32, u32), Vec<(u32, u32)>> = BTreeMap::new();
        for (&(a, b), tris) in &emap {
            if tris.len() != 2 {
                continue;
            }
            let (fa, fb) = (tface(tris[0] as usize), tface(tris[1] as usize));
            if fa != fb {
                pairs
                    .entry((fa.min(fb), fa.max(fb)))
                    .or_default()
                    .push((a, b));
            }
        }
        let mut raw: Vec<RawEdge> = Vec::new();
        for (pair, mut list) in pairs {
            list.sort_unstable();
            let mut adj: HashMap<u32, Vec<u32>> = HashMap::new();
            for &(a, b) in &list {
                adj.entry(a).or_default().push(b);
                adj.entry(b).or_default().push(a);
            }
            for nb in adj.values_mut() {
                nb.sort_unstable();
            }
            let is_break =
                |v: u32| vname.contains_key(&v) || adj.get(&v).is_none_or(|n| n.len() != 2);
            let mut visited: HashSet<(u32, u32)> = HashSet::new();
            let key = |a: u32, b: u32| (a.min(b), a.max(b));
            let mut starts: Vec<u32> = adj.keys().copied().filter(|&v| is_break(v)).collect();
            starts.sort_unstable();
            for &s in &starts {
                for &nb in &adj[&s] {
                    if visited.contains(&key(s, nb)) {
                        continue;
                    }
                    visited.insert(key(s, nb));
                    let mut chain = vec![s];
                    let (mut prev, mut cur) = (s, nb);
                    loop {
                        chain.push(cur);
                        if is_break(cur) {
                            break;
                        }
                        let Some(&next) = adj[&cur].iter().find(|&&n| n != prev) else {
                            break;
                        };
                        if !visited.insert(key(cur, next)) {
                            break;
                        }
                        prev = cur;
                        cur = next;
                    }
                    raw.push(RawEdge {
                        pair,
                        chain,
                        closed: false,
                    });
                }
            }
            // Remaining edges form closed loops.
            for &(a, b) in &list {
                if visited.contains(&(a, b)) {
                    continue;
                }
                visited.insert((a, b));
                let mut chain = vec![a];
                let (mut prev, mut cur) = (a, b);
                while cur != a {
                    chain.push(cur);
                    let Some(&next) = adj[&cur].iter().find(|&&n| n != prev) else {
                        break;
                    };
                    if !visited.insert(key(cur, next)) && next != a {
                        break;
                    }
                    visited.insert(key(cur, next));
                    prev = cur;
                    cur = next;
                }
                let closed = cur == a;
                if closed {
                    chain.push(a);
                }
                raw.push(RawEdge {
                    pair,
                    chain,
                    closed,
                });
            }
        }
        // Canonical direction.
        for e in &mut raw {
            if e.closed {
                let n = e.chain.len() - 1;
                let ring = &e.chain[..n];
                let (imin, _) = ring.iter().enumerate().fold((0, ring[0]), |acc, (i, &v)| {
                    if lex(self.positions[v as usize], self.positions[acc.1 as usize])
                        == Ordering::Less
                    {
                        (i, v)
                    } else {
                        acc
                    }
                });
                let mut r: Vec<u32> = ring[imin..].iter().chain(&ring[..imin]).copied().collect();
                if n > 2
                    && lex(
                        self.positions[r[n - 1] as usize],
                        self.positions[r[1] as usize],
                    ) == Ordering::Less
                {
                    r[1..].reverse();
                }
                r.push(r[0]);
                e.chain = r;
            } else {
                let (s, t) = (e.chain[0], e.chain[e.chain.len() - 1]);
                let order = match (vname.get(&s), vname.get(&t)) {
                    (Some(a), Some(b)) => a.cmp(b),
                    _ => Ordering::Equal,
                }
                .then_with(|| lex(self.positions[s as usize], self.positions[t as usize]));
                if order == Ordering::Greater {
                    e.chain.reverse();
                }
            }
        }
        // Names and descriptors.
        let mut by_pair: BTreeMap<(u32, u32), Vec<usize>> = BTreeMap::new();
        for (i, e) in raw.iter().enumerate() {
            by_pair.entry(e.pair).or_default().push(i);
        }
        let mut edges = Vec::with_capacity(raw.len());
        for (pair, mut idx) in by_pair {
            let sort_key = |i: &usize| {
                let e = &raw[*i];
                let s = vname.get(&e.chain[0]).cloned();
                let t = vname.get(&e.chain[e.chain.len() - 1]).cloned();
                (s, t)
            };
            idx.sort_by(|a, b| {
                sort_key(a).cmp(&sort_key(b)).then_with(|| {
                    lex(
                        self.positions[raw[*a].chain[0] as usize],
                        self.positions[raw[*b].chain[0] as usize],
                    )
                })
            });
            let many = idx.len() > 1;
            let (fa, fb) = (&self.faces[pair.0 as usize], &self.faces[pair.1 as usize]);
            for (rank, &i) in idx.iter().enumerate() {
                let e = &raw[i];
                let id =
                    EdgeId::new(fa.clone(), fb.clone()).with_index(many.then_some(rank as u32));
                let faces = if &id.faces[0] == fa {
                    [pair.0, pair.1]
                } else {
                    [pair.1, pair.0]
                };
                let points: Vec<Point3> = e
                    .chain
                    .iter()
                    .map(|&v| self.positions[v as usize])
                    .collect();
                let convex = self.edge_convexity(&e.chain, faces[0], &emap, &tface);
                let (start, end) = if e.closed {
                    (None, None)
                } else {
                    (
                        vname.get(&e.chain[0]).cloned(),
                        vname.get(&e.chain[e.chain.len() - 1]).cloned(),
                    )
                };
                edges.push(TopoEdge {
                    descriptor: EdgeDescriptor {
                        id,
                        length: polyline_length(&points),
                        midpoint: point_at_half(&points),
                        points,
                        closed: e.closed,
                        start,
                        end,
                        convex,
                    },
                    faces,
                    chain: e.chain.clone(),
                });
            }
        }
        edges.sort_by(|a, b| a.descriptor.id.cmp(&b.descriptor.id));
        MeshTopology { edges, vertices }
    }

    /// Convexity along a chain of mesh edges between face `fa` and another face.
    fn edge_convexity(
        &self,
        chain: &[u32],
        fa: u32,
        emap: &HashMap<(u32, u32), Vec<u32>>,
        tface: &dyn Fn(usize) -> u32,
    ) -> Option<bool> {
        let b = self.bbox();
        let diag = (b.max - b.min).length();
        let scale = if diag.is_finite() && diag > 0.0 {
            diag
        } else {
            1.0
        };
        let mut convex = 0usize;
        let mut concave = 0usize;
        for w in chain.windows(2) {
            let Some(tris) = emap.get(&(w[0].min(w[1]), w[0].max(w[1]))) else {
                continue;
            };
            if tris.len() != 2 {
                continue;
            }
            let (ta, tb) = if tface(tris[0] as usize) == fa {
                (tris[0] as usize, tris[1] as usize)
            } else {
                (tris[1] as usize, tris[0] as usize)
            };
            let n = self.normals.get(ta).copied().unwrap_or_default();
            let [p, q, r] = self.triangle(tb);
            let c = Point3::new(
                (p.x + q.x + r.x) / 3.0,
                (p.y + q.y + r.y) / 3.0,
                (p.z + q.z + r.z) / 3.0,
            );
            let s = n.dot(c - self.positions[w[0] as usize]);
            if s < -1e-12 * scale {
                convex += 1;
            } else if s > 1e-12 * scale {
                concave += 1;
            }
        }
        match (convex, concave) {
            (c, 0) if c > 0 => Some(true),
            (0, c) if c > 0 => Some(false),
            _ => None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::naming::FaceRole;

    /// Unit cube with one name per side (two triangles each).
    fn cube() -> Mesh {
        let p = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
        let positions = vec![
            p(0.0, 0.0, 0.0),
            p(1.0, 0.0, 0.0),
            p(1.0, 1.0, 0.0),
            p(0.0, 1.0, 0.0),
            p(0.0, 0.0, 1.0),
            p(1.0, 0.0, 1.0),
            p(1.0, 1.0, 1.0),
            p(0.0, 1.0, 1.0),
        ];
        let quads = [
            [0, 3, 2, 1], // bottom
            [4, 5, 6, 7], // top
            [0, 1, 5, 4], // front y=0
            [1, 2, 6, 5], // right x=1
            [2, 3, 7, 6], // back y=1
            [3, 0, 4, 7], // left x=0
        ];
        let mut triangles = Vec::new();
        let mut face_ids = Vec::new();
        for (f, q) in quads.iter().enumerate() {
            triangles.push([q[0], q[1], q[2]]);
            triangles.push([q[0], q[2], q[3]]);
            face_ids.extend([f as u32, f as u32]);
        }
        let faces = (0..6)
            .map(|i| {
                TopoId::new(
                    "C",
                    FaceRole::Side {
                        loop_index: 0,
                        segment_index: i,
                    },
                )
            })
            .collect();
        Mesh::new(positions, triangles, face_ids, faces).expect("cube")
    }

    #[test]
    fn cube_has_12_convex_edges_and_8_vertices() {
        let m = cube();
        let t = m.topology();
        assert_eq!(t.edges.len(), 12);
        assert_eq!(t.vertices.len(), 8);
        for e in &t.edges {
            let d = &e.descriptor;
            assert_eq!(d.convex, Some(true), "{}", d.id);
            assert!((d.length - 1.0).abs() < 1e-12);
            assert!(d.is_straight(1e-12));
            assert!(d.start.is_some() && d.end.is_some() && !d.closed);
            assert!(d.id.index.is_none());
            assert_eq!(t.find_edges(&d.id).len(), 1);
            // Text form round-trips.
            assert_eq!(d.id.to_string().parse::<EdgeId>().as_ref(), Ok(&d.id));
        }
        assert_eq!(t.edges_of_face(&m.faces[1]).len(), 4);
        for v in &t.vertices {
            assert_eq!(v.faces.len(), 3);
        }
        // Deterministic.
        assert_eq!(m.topology(), t);
    }
}
