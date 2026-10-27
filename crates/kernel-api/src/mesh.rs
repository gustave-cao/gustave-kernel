//! Indexed triangle meshes with per-triangle persistent face names.

use crate::error::{KResult, KernelError};
use crate::naming::{FaceDescriptor, TopoId};
use gustave_math::{BBox3, Point3, Transform3, Vec3};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// An indexed triangle mesh in `f64`, with a per-triangle face name.
///
/// Triangles are counter-clockwise seen from outside (outward normals) for solids.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Mesh {
    /// Vertex positions.
    pub positions: Vec<Point3>,
    /// Triangles as indices into `positions`.
    pub triangles: Vec<[u32; 3]>,
    /// Unit normal of each triangle (zero for degenerate triangles).
    pub normals: Vec<Vec3>,
    /// For each triangle, index into `faces`.
    pub face_ids: Vec<u32>,
    /// Face name table.
    pub faces: Vec<TopoId>,
}

/// Edge-use statistics of a mesh (see [`Mesh::edge_stats`]).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct EdgeStats {
    /// Number of distinct undirected edges.
    pub edges: usize,
    /// Edges used by exactly one triangle (holes in the surface).
    pub boundary: usize,
    /// Edges used by more than two triangles.
    pub non_manifold: usize,
    /// Edges used twice in the same direction (inconsistent orientation).
    pub inconsistent: usize,
}

impl EdgeStats {
    /// `true` for a closed, consistently oriented, 2-manifold edge structure.
    pub fn is_closed_manifold(&self) -> bool {
        self.boundary == 0 && self.non_manifold == 0 && self.inconsistent == 0
    }
}

/// Largest angle (degrees) between two triangle normals of one face that are still
/// averaged into a smooth vertex normal ([`Mesh::render_buffers`]); a sharper crease
/// inside a face stays a visible edge in the shading.
pub const SMOOTH_CREASE_DEG: f64 = 40.0;

/// `f32` buffers ready for GPU upload or exchange formats: vertices are split where
/// faces meet (sharp edges) and shared within a face (smooth shading inside a face,
/// except across creases sharper than [`SMOOTH_CREASE_DEG`]).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct RenderBuffers {
    /// Vertex positions.
    pub positions: Vec<[f32; 3]>,
    /// Vertex normals (unit).
    pub normals: Vec<[f32; 3]>,
    /// Triangle indices (3 per triangle).
    pub indices: Vec<u32>,
    /// Face index (into [`Mesh::faces`]) of each triangle.
    pub triangle_faces: Vec<u32>,
}

fn tri_normal(a: Point3, b: Point3, c: Point3) -> Vec3 {
    (b - a).cross(c - a).normalized().unwrap_or(Vec3::ZERO)
}

fn det3(t: &Transform3) -> f64 {
    let m = &t.m;
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

impl Mesh {
    /// Builds a mesh, checking indices and computing triangle normals.
    pub fn new(
        positions: Vec<Point3>,
        triangles: Vec<[u32; 3]>,
        face_ids: Vec<u32>,
        faces: Vec<TopoId>,
    ) -> KResult<Self> {
        if face_ids.len() != triangles.len() {
            return Err(KernelError::InvalidShape(
                "face_ids and triangles differ in length".into(),
            ));
        }
        let nv = positions.len();
        if triangles.iter().flatten().any(|&i| i as usize >= nv) {
            return Err(KernelError::InvalidShape(
                "vertex index out of range".into(),
            ));
        }
        if face_ids.iter().any(|&f| f as usize >= faces.len()) {
            return Err(KernelError::InvalidShape("face index out of range".into()));
        }
        if positions
            .iter()
            .any(|p| !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()))
        {
            return Err(KernelError::InvalidShape("non-finite vertex".into()));
        }
        let mut m = Mesh {
            positions,
            triangles,
            normals: Vec::new(),
            face_ids,
            faces,
        };
        m.recompute_normals();
        Ok(m)
    }

    /// Number of triangles.
    pub fn triangle_count(&self) -> usize {
        self.triangles.len()
    }

    /// Number of vertices.
    pub fn vertex_count(&self) -> usize {
        self.positions.len()
    }

    /// Corner positions of triangle `i`.
    pub fn triangle(&self, i: usize) -> [Point3; 3] {
        let t = self.triangles[i];
        [
            self.positions[t[0] as usize],
            self.positions[t[1] as usize],
            self.positions[t[2] as usize],
        ]
    }

    /// Face name of triangle `i`.
    pub fn face_of(&self, i: usize) -> Option<&TopoId> {
        self.face_ids
            .get(i)
            .and_then(|&f| self.faces.get(f as usize))
    }

    /// Recomputes all triangle normals from the positions.
    pub fn recompute_normals(&mut self) {
        self.normals = (0..self.triangles.len())
            .map(|i| {
                let [a, b, c] = self.triangle(i);
                tri_normal(a, b, c)
            })
            .collect();
    }

    /// Total surface area.
    pub fn area(&self) -> f64 {
        (0..self.triangles.len())
            .map(|i| {
                let [a, b, c] = self.triangle(i);
                0.5 * (b - a).cross(c - a).length()
            })
            .sum()
    }

    /// Signed enclosed volume (divergence theorem; positive for outward-oriented closed
    /// meshes). Computed relative to the bounding-box centre for numerical accuracy.
    pub fn volume(&self) -> f64 {
        let c = self.bbox();
        if c.is_empty() {
            return 0.0;
        }
        let o = c.center();
        let mut v = 0.0;
        for i in 0..self.triangles.len() {
            let [a, b, d] = self.triangle(i);
            v += (a - o).dot((b - o).cross(d - o));
        }
        v / 6.0
    }

    /// Bounding box of the referenced vertices.
    pub fn bbox(&self) -> BBox3 {
        BBox3::from_points(self.positions.iter().copied())
    }

    /// Counts edge uses (see [`EdgeStats`]).
    pub fn edge_stats(&self) -> EdgeStats {
        let mut uses: HashMap<(u32, u32), (u32, u32)> =
            HashMap::with_capacity(self.triangles.len() * 2);
        for t in &self.triangles {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                if a == b {
                    continue;
                }
                let e = uses.entry((a.min(b), a.max(b))).or_insert((0, 0));
                if a < b {
                    e.0 += 1;
                } else {
                    e.1 += 1;
                }
            }
        }
        let mut s = EdgeStats {
            edges: uses.len(),
            ..EdgeStats::default()
        };
        for &(f, b) in uses.values() {
            match f + b {
                1 => s.boundary += 1,
                2 if f != 1 => s.inconsistent += 1,
                2 => {}
                _ => s.non_manifold += 1,
            }
        }
        s
    }

    /// `true` if the mesh is closed, 2-manifold and consistently oriented.
    pub fn is_closed(&self) -> bool {
        !self.triangles.is_empty() && self.edge_stats().is_closed_manifold()
    }

    /// Number of triangles whose area is (numerically) zero.
    pub fn degenerate_triangles(&self) -> usize {
        self.normals.iter().filter(|n| n.length() < 0.5).count()
    }

    /// Merges vertices closer than `tol` (exact duplicates when `tol == 0`), drops
    /// triangles that collapse and unused vertices. Returns the number of removed
    /// vertices.
    pub fn merge_vertices(&mut self, tol: f64) -> usize {
        let before = self.positions.len();
        let remap = weld_map(&self.positions, tol);
        let mut new_index = vec![u32::MAX; self.positions.len()];
        let mut positions = Vec::new();
        for (i, &r) in remap.iter().enumerate() {
            let r = r as usize;
            if new_index[r] == u32::MAX {
                new_index[r] = positions.len() as u32;
                positions.push(self.positions[r]);
            }
            new_index[i] = new_index[r];
        }
        let mut triangles = Vec::with_capacity(self.triangles.len());
        let mut face_ids = Vec::with_capacity(self.triangles.len());
        for (t, &f) in self.triangles.iter().zip(&self.face_ids) {
            let m = [
                new_index[t[0] as usize],
                new_index[t[1] as usize],
                new_index[t[2] as usize],
            ];
            if m[0] != m[1] && m[1] != m[2] && m[0] != m[2] {
                triangles.push(m);
                face_ids.push(f);
            }
        }
        self.positions = positions;
        self.triangles = triangles;
        self.face_ids = face_ids;
        self.compact_vertices();
        self.recompute_normals();
        before - self.positions.len()
    }

    /// Removes vertices not referenced by any triangle.
    pub fn compact_vertices(&mut self) {
        let mut used = vec![u32::MAX; self.positions.len()];
        let mut positions = Vec::new();
        for t in &mut self.triangles {
            for i in t.iter_mut() {
                let u = &mut used[*i as usize];
                if *u == u32::MAX {
                    *u = positions.len() as u32;
                    positions.push(self.positions[*i as usize]);
                }
                *i = *u;
            }
        }
        self.positions = positions;
    }

    /// Applies an affine transform in place. Orientation-reversing transforms flip the
    /// triangle winding so that normals stay outward.
    pub fn transform(&mut self, t: &Transform3) {
        for p in &mut self.positions {
            *p = t.apply_point(*p);
        }
        if det3(t) < 0.0 {
            for tri in &mut self.triangles {
                tri.swap(1, 2);
            }
        }
        self.recompute_normals();
    }

    /// Transformed copy (see [`Mesh::transform`]).
    pub fn transformed(&self, t: &Transform3) -> Mesh {
        let mut m = self.clone();
        m.transform(t);
        m
    }

    /// Renames every face with `rename`; faces that end up with the same name are
    /// merged (the face table keeps the first-seen order, so the result is
    /// deterministic).
    pub fn rename_faces(&mut self, mut rename: impl FnMut(&TopoId) -> TopoId) {
        let mut table: Vec<TopoId> = Vec::with_capacity(self.faces.len());
        let mut index: HashMap<TopoId, u32> = HashMap::with_capacity(self.faces.len());
        let remap: Vec<u32> = self
            .faces
            .iter()
            .map(|f| {
                let u = rename(f);
                *index.entry(u.clone()).or_insert_with(|| {
                    table.push(u);
                    table.len() as u32 - 1
                })
            })
            .collect();
        for f in &mut self.face_ids {
            *f = remap[*f as usize];
        }
        self.faces = table;
    }

    /// Flips the orientation of every triangle.
    pub fn flip(&mut self) {
        for tri in &mut self.triangles {
            tri.swap(1, 2);
        }
        for n in &mut self.normals {
            *n = -*n;
        }
    }

    /// Appends another mesh (face tables are concatenated, equal names are shared).
    pub fn append(&mut self, other: &Mesh) {
        let base = self.positions.len() as u32;
        let mut face_map = Vec::with_capacity(other.faces.len());
        for f in &other.faces {
            let idx = match self.faces.iter().position(|g| g == f) {
                Some(i) => i,
                None => {
                    self.faces.push(f.clone());
                    self.faces.len() - 1
                }
            };
            face_map.push(idx as u32);
        }
        self.positions.extend_from_slice(&other.positions);
        self.triangles.extend(
            other
                .triangles
                .iter()
                .map(|t| [t[0] + base, t[1] + base, t[2] + base]),
        );
        self.normals.extend_from_slice(&other.normals);
        self.face_ids
            .extend(other.face_ids.iter().map(|&f| face_map[f as usize]));
    }

    /// Area, area-weighted normal and centroid of every named face that has triangles.
    pub fn face_descriptors(&self) -> Vec<FaceDescriptor> {
        let n = self.faces.len();
        let mut area = vec![0.0; n];
        let mut normal = vec![Vec3::ZERO; n];
        let mut centroid = vec![Vec3::ZERO; n];
        for i in 0..self.triangles.len() {
            let f = self.face_ids[i] as usize;
            let [a, b, c] = self.triangle(i);
            let cr = (b - a).cross(c - a);
            let ar = 0.5 * cr.length();
            area[f] += ar;
            normal[f] += cr * 0.5;
            centroid[f] += (a.to_vec() + b.to_vec() + c.to_vec()) * (ar / 3.0);
        }
        (0..n)
            .filter(|&f| area[f] > 0.0)
            .map(|f| FaceDescriptor {
                id: self.faces[f].clone(),
                normal: (normal[f] / area[f]),
                centroid: Point3::from(centroid[f] / area[f]),
                area: area[f],
            })
            .collect()
    }

    /// Builds `f32` render buffers: one vertex per (position, face, smoothing group) with
    /// a normal averaged over that face's incident triangles (angle-weighted). Triangles
    /// of one face meeting at a sharp crease (more than [`SMOOTH_CREASE_DEG`] between
    /// their normals: the corners of a loft between two squares, a coarse polygon) are
    /// not averaged together, so a faceted face is not shaded as a smeared curve.
    pub fn render_buffers(&self) -> RenderBuffers {
        // Lissage par sommet borné par un angle de pli (revue doc 19, R-1153) : une
        // moyenne sur toute la face mélangeait les pans d'un lissage carré → carré et
        // produisait des bandes claires et sombres.
        let crease_cos = SMOOTH_CREASE_DEG.to_radians().cos();
        // Fondu (revue doc 19, R-1801) : entre la moitié de l'angle de pli et l'angle de
        // pli, le poids d'un voisin décroît continûment au lieu de tomber d'un coup. Un
        // pli qui s'efface peu à peu (lissage d'un coin vif vers un arrondi) ne montre
        // plus de cassure nette dans l'ombrage là où il passe sous le seuil.
        let full_cos = (SMOOTH_CREASE_DEG / 2.0).to_radians().cos();
        let blend = |c: f64| ((c - crease_cos) / (full_cos - crease_cos)).clamp(0.0, 1.0);
        let nt = self.triangles.len();
        let unit: Vec<Vec3> = (0..nt)
            .map(|ti| {
                self.normals
                    .get(ti)
                    .copied()
                    .and_then(Vec3::normalized)
                    .unwrap_or(Vec3::ZERO)
            })
            .collect();
        // Coins de triangles groupés par (sommet, face), avec leur poids angulaire.
        let mut corners: HashMap<(u32, u32), Vec<(usize, f64)>> =
            HashMap::with_capacity(self.positions.len() * 2);
        for (ti, t) in self.triangles.iter().enumerate() {
            let f = self.face_ids.get(ti).copied().unwrap_or(0);
            let p = [
                self.positions[t[0] as usize],
                self.positions[t[1] as usize],
                self.positions[t[2] as usize],
            ];
            for k in 0..3 {
                let e1 = p[(k + 1) % 3] - p[k];
                let e2 = p[(k + 2) % 3] - p[k];
                let w = match (e1.normalized(), e2.normalized()) {
                    (Some(u), Some(v)) => u.dot(v).clamp(-1.0, 1.0).acos(),
                    _ => 0.0,
                };
                corners.entry((t[k], f)).or_default().push((ti, w));
            }
        }
        let mut map: HashMap<(u32, u32, [u32; 3]), u32> =
            HashMap::with_capacity(self.positions.len() * 2);
        let mut out = RenderBuffers::default();
        for (ti, t) in self.triangles.iter().enumerate() {
            let f = self.face_ids.get(ti).copied().unwrap_or(0);
            let own = unit[ti];
            for &v in t {
                let mut acc = Vec3::ZERO;
                for &(tj, w) in &corners[&(v, f)] {
                    let k = if tj == ti {
                        1.0
                    } else {
                        blend(unit[tj].dot(own))
                    };
                    if k > 0.0 {
                        acc += self.normals.get(tj).copied().unwrap_or(Vec3::ZERO) * (w * k);
                    }
                }
                let u = acc.normalized().unwrap_or(Vec3::Z);
                let n = [u.x as f32, u.y as f32, u.z as f32];
                let key = (v, f, n.map(f32::to_bits));
                let idx = *map.entry(key).or_insert_with(|| {
                    let q = self.positions[v as usize];
                    out.positions.push([q.x as f32, q.y as f32, q.z as f32]);
                    out.normals.push(n);
                    (out.positions.len() - 1) as u32
                });
                out.indices.push(idx);
            }
            out.triangle_faces.push(f);
        }
        out
    }
}

/// Maps each point to the index of a representative within `tol` (grid hashing).
/// With `tol <= 0`, only bit-identical points are merged.
pub fn weld_map(points: &[Point3], tol: f64) -> Vec<u32> {
    let mut remap = Vec::with_capacity(points.len());
    if !(tol > 0.0 && tol.is_finite()) {
        let mut seen: HashMap<[u64; 3], u32> = HashMap::with_capacity(points.len());
        for (i, p) in points.iter().enumerate() {
            let key = [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()];
            remap.push(*seen.entry(key).or_insert(i as u32));
        }
        return remap;
    }
    let cell = |v: f64| (v / tol).floor() as i64;
    let mut grid: HashMap<(i64, i64, i64), Vec<u32>> = HashMap::with_capacity(points.len());
    for (i, p) in points.iter().enumerate() {
        let (cx, cy, cz) = (cell(p.x), cell(p.y), cell(p.z));
        let mut found = None;
        'search: for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(list) = grid.get(&(
                        cx.wrapping_add(dx),
                        cy.wrapping_add(dy),
                        cz.wrapping_add(dz),
                    )) {
                        for &r in list {
                            if points[r as usize].distance(*p) <= tol {
                                found = Some(r);
                                break 'search;
                            }
                        }
                    }
                }
            }
        }
        match found {
            Some(r) => remap.push(r),
            None => {
                grid.entry((cx, cy, cz)).or_default().push(i as u32);
                remap.push(i as u32);
            }
        }
    }
    remap
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::naming::FaceRole;

    /// Axis-aligned box mesh `[0,a]×[0,b]×[0,c]` with outward normals.
    pub(crate) fn box_mesh(a: f64, b: f64, c: f64) -> Mesh {
        let p = |x: f64, y: f64, z: f64| Point3::new(x * a, y * b, z * c);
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
        let triangles = vec![
            [0, 2, 1],
            [0, 3, 2],
            [4, 5, 6],
            [4, 6, 7],
            [0, 1, 5],
            [0, 5, 4],
            [1, 2, 6],
            [1, 6, 5],
            [2, 3, 7],
            [2, 7, 6],
            [3, 0, 4],
            [3, 4, 7],
        ];
        let faces = vec![TopoId::new("box", FaceRole::Imported { index: 0 })];
        Mesh::new(positions, triangles, vec![0; 12], faces).expect("valid")
    }

    #[test]
    fn weld_map_survives_huge_coordinates() {
        let p = [
            Point3::new(1e300, -1e300, 0.0),
            Point3::new(1e300, -1e300, 0.0),
            Point3::new(f64::MAX, f64::MIN, 1.0),
        ];
        assert_eq!(weld_map(&p, 1e-6), vec![0, 0, 2]);
    }

    #[test]
    fn box_volume_area_closed() {
        let m = box_mesh(2.0, 3.0, 4.0);
        assert!((m.volume() - 24.0).abs() < 1e-12);
        assert!((m.area() - 2.0 * (6.0 + 8.0 + 12.0)).abs() < 1e-12);
        assert!(m.is_closed());
        let mut open = m.clone();
        open.triangles.pop();
        open.face_ids.pop();
        assert_eq!(open.edge_stats().boundary, 3);
    }

    #[test]
    fn mirror_keeps_volume_positive() {
        let m = box_mesh(1.0, 2.0, 3.0);
        let mut t = Transform3::IDENTITY;
        t.m[0][0] = -1.0;
        let mm = m.transformed(&t);
        assert!((mm.volume() - 6.0).abs() < 1e-12);
        assert!(mm.is_closed());
    }

    #[test]
    fn merge_duplicates() {
        let m = box_mesh(1.0, 1.0, 1.0);
        // Unweld: one vertex per triangle corner.
        let mut positions = Vec::new();
        let mut triangles = Vec::new();
        for i in 0..m.triangle_count() {
            let [a, b, c] = m.triangle(i);
            let base = positions.len() as u32;
            positions.extend([a, b, Point3::new(c.x + 1e-9, c.y, c.z)]);
            triangles.push([base, base + 1, base + 2]);
        }
        let mut u = Mesh::new(positions, triangles, vec![0; 12], m.faces.clone()).expect("ok");
        assert!(!u.is_closed());
        u.merge_vertices(1e-6);
        assert_eq!(u.vertex_count(), 8);
        assert!(u.is_closed());
    }

    #[test]
    fn render_buffers_split_by_face() {
        let m = box_mesh(1.0, 1.0, 1.0);
        let rb = m.render_buffers();
        // Single face id, but 90° creases (R-1153): each corner gets one vertex per
        // flat side meeting there.
        assert_eq!(rb.positions.len(), 24);
        assert_eq!(rb.indices.len(), 36);
    }
}
