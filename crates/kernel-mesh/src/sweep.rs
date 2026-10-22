//! Extrusion and revolution of profiles into closed, outward-oriented meshes.

use crate::triangulate::{TriangulationError, triangulate};
use kernel_api::gustave_math::{Point2, Point3, Transform3, Vec3};
use kernel_api::{
    ExtrudeParams, FaceRole, KResult, KernelError, LoopPolygon, Mesh, Profile, RevolveParams,
    TopoHistory, TopoId,
};
use std::collections::HashMap;
use std::f64::consts::TAU;

/// Polygonized profile: concatenated 2D points, per-loop offsets and edge face indices.
struct Flat {
    pts: Vec<Point2>,
    /// `(offset, len)` of every loop in `pts`.
    loops: Vec<(usize, usize)>,
    /// Polygons (outer first) as given by the profile.
    polys: Vec<LoopPolygon>,
}

fn flatten(profile: &Profile, chord: f64) -> KResult<Flat> {
    let polys = profile.polygons(chord);
    let mut pts = Vec::new();
    let mut loops = Vec::new();
    for p in &polys {
        if p.points.len() < 3 {
            return Err(KernelError::InvalidProfile(
                "loop collapses to fewer than 3 points".into(),
            ));
        }
        loops.push((pts.len(), p.points.len()));
        pts.extend_from_slice(&p.points);
    }
    Ok(Flat { pts, loops, polys })
}

fn cap_triangles(flat: &Flat) -> KResult<Vec<[u32; 3]>> {
    let holes: Vec<Vec<Point2>> = flat.polys[1..].iter().map(|p| p.points.clone()).collect();
    triangulate(&flat.polys[0].points, &holes).map_err(|e| match e {
        TriangulationError::TooFewPoints => {
            KernelError::InvalidProfile("outer loop has fewer than 3 points".into())
        }
        TriangulationError::BridgeFailed(h) => {
            KernelError::InvalidProfile(format!("hole {h} could not be triangulated"))
        }
    })
}

/// Face table builder that deduplicates names.
#[derive(Default)]
struct Faces {
    table: Vec<TopoId>,
    index: HashMap<TopoId, u32>,
}

impl Faces {
    fn id(&mut self, t: TopoId) -> u32 {
        if let Some(&i) = self.index.get(&t) {
            return i;
        }
        let i = self.table.len() as u32;
        self.index.insert(t.clone(), i);
        self.table.push(t);
        i
    }
}

fn check_feature(name: &str) -> KResult<()> {
    if name.is_empty() {
        return Err(KernelError::InvalidParameter(
            "feature name must not be empty".into(),
        ));
    }
    Ok(())
}

/// Builds the extrusion mesh.
pub(crate) fn extrude(
    profile: &Profile,
    params: &ExtrudeParams,
    chord: f64,
) -> KResult<(Mesh, TopoHistory)> {
    check_feature(&params.feature)?;
    let mut draft = 0.0;
    if let Some(a) = params.draft_angle {
        if !a.is_finite() {
            return Err(KernelError::InvalidParameter(
                "draft angle is not finite".into(),
            ));
        }
        if a.abs() >= 89.0_f64.to_radians() {
            return Err(KernelError::InvalidParameter(
                "draft angle must be between -89 and 89 degrees".into(),
            ));
        }
        if a.abs() > 1e-12 {
            draft = a;
        }
    }
    let d = params.distance;
    if !d.is_finite() {
        return Err(KernelError::InvalidParameter(
            "distance is not finite".into(),
        ));
    }
    if d.abs() <= 1e-9 {
        return Err(KernelError::Degenerate("extrusion distance is zero".into()));
    }
    let normal = profile.normal();
    let dir = match params.direction {
        None => normal,
        Some(v) => {
            if !(v.x.is_finite() && v.y.is_finite() && v.z.is_finite()) {
                return Err(KernelError::InvalidParameter(
                    "direction is not finite".into(),
                ));
            }
            v.normalized()
                .ok_or_else(|| KernelError::Degenerate("zero extrusion direction".into()))?
        }
    };
    let along = dir.dot(normal);
    if along.abs() < 1e-6 {
        return Err(KernelError::Degenerate(
            "extrusion direction is parallel to the sketch plane".into(),
        ));
    }
    let (d0, d1) = if params.symmetric {
        (-0.5 * d, 0.5 * d)
    } else {
        (0.0, d)
    };
    let flat = flatten(profile, chord)?;
    if draft != 0.0 {
        return extrude_drafted(profile, params, &flat, dir, along, d0, d1, draft);
    }
    let cap = cap_triangles(&flat)?;
    let n = flat.pts.len() as u32;
    let mut positions = Vec::with_capacity(2 * n as usize);
    for k in [d0, d1] {
        let off = dir * k;
        positions.extend(flat.pts.iter().map(|p| profile.to_world(*p) + off));
    }
    let mut faces = Faces::default();
    let f_start = faces.id(TopoId::new(&params.feature, FaceRole::StartCap));
    let f_end = faces.id(TopoId::new(&params.feature, FaceRole::EndCap));
    let mut triangles = Vec::with_capacity(2 * cap.len() + 2 * n as usize);
    let mut face_ids = Vec::with_capacity(triangles.capacity());
    for t in &cap {
        triangles.push([t[0], t[2], t[1]]);
        face_ids.push(f_start);
    }
    for t in &cap {
        triangles.push([t[0] + n, t[1] + n, t[2] + n]);
        face_ids.push(f_end);
    }
    let loops: Vec<_> = profile.loops().collect();
    for (li, &(off, len)) in flat.loops.iter().enumerate() {
        let lp = loops[li];
        for i in 0..len {
            let a = (off + i) as u32;
            let b = (off + (i + 1) % len) as u32;
            let seg = &lp.segments[flat.polys[li].edge_segment[i]];
            let f = faces.id(TopoId::new(
                &params.feature,
                FaceRole::Side {
                    loop_index: lp.tag,
                    segment_index: seg.tag,
                },
            ));
            triangles.push([a, b, b + n]);
            triangles.push([a, b + n, a + n]);
            face_ids.push(f);
            face_ids.push(f);
        }
    }
    let mut mesh = Mesh::new(positions, triangles, face_ids, faces.table.clone())?;
    if (d1 - d0) * along < 0.0 {
        mesh.flip();
    }
    let history = TopoHistory {
        generated: faces.table,
        ..TopoHistory::default()
    };
    Ok((mesh, history))
}

/// Inward offset (towards the material) of every loop of a flattened profile by
/// `delta` (negative = outward). The edges stay parallel to the original ones (mitred
/// corners); fails when an edge would vanish or turn over, or when loops would cross.
fn offset_loops(flat: &Flat, delta: f64) -> KResult<Vec<Point2>> {
    let mut out = flat.pts.clone();
    if delta == 0.0 {
        return Ok(out);
    }
    let too_large = || {
        KernelError::InvalidParameter(
            "the draft angle is too large for this profile and distance (a side of the \
             section would vanish)"
                .into(),
        )
    };
    for (li, &(off, len)) in flat.loops.iter().enumerate() {
        let pts = &flat.pts[off..off + len];
        let area = polygon_signed(pts);
        // Material on the left of the edges for a CCW outer loop / CW hole.
        let side = if (li == 0) == (area > 0.0) { 1.0 } else { -1.0 };
        let normal = |i: usize| -> Option<Vec2> {
            let a = pts[i];
            let b = pts[(i + 1) % len];
            let (dx, dy) = (b.x - a.x, b.y - a.y);
            let l = (dx * dx + dy * dy).sqrt();
            (l > 1e-15).then(|| Vec2 {
                x: -dy / l * side,
                y: dx / l * side,
            })
        };
        for i in 0..len {
            let n1 = normal((i + len - 1) % len).ok_or_else(too_large)?;
            let n2 = normal(i).ok_or_else(too_large)?;
            let c = 1.0 + n1.x * n2.x + n1.y * n2.y;
            if c < 1e-6 {
                return Err(too_large());
            }
            let p = pts[i];
            out[off + i] = Point2::new(
                p.x + delta * (n1.x + n2.x) / c,
                p.y + delta * (n1.y + n2.y) / c,
            );
        }
        // Every edge keeps its direction (no edge vanished or turned over).
        for i in 0..len {
            let (a, b) = (pts[i], pts[(i + 1) % len]);
            let (p, q) = (out[off + i], out[off + (i + 1) % len]);
            if (b.x - a.x) * (q.x - p.x) + (b.y - a.y) * (q.y - p.y) <= 0.0 {
                return Err(too_large());
            }
        }
    }
    // No two edges of the offset section cross (quadratic check, bounded).
    let total = out.len();
    if total <= 4000 {
        let mut edges = Vec::with_capacity(total);
        for &(off, len) in &flat.loops {
            for i in 0..len {
                edges.push((off + i, off + (i + 1) % len));
            }
        }
        for (x, &(a, b)) in edges.iter().enumerate() {
            for &(c, e) in &edges[x + 1..] {
                if a == c || a == e || b == c || b == e {
                    continue;
                }
                if kernel_api::segments_intersect(out[a], out[b], out[c], out[e]) {
                    return Err(too_large());
                }
            }
        }
    }
    Ok(out)
}

#[derive(Clone, Copy)]
struct Vec2 {
    x: f64,
    y: f64,
}

fn polygon_signed(pts: &[Point2]) -> f64 {
    kernel_api::polygon_signed_area(pts)
}

/// Extrusion with a draft (taper) angle: every section is the profile offset towards
/// the material by `|k| · tan(draft)` at the distance `k` from the sketch plane (a
/// positive angle narrows the solid away from the sketch plane; a symmetric extrusion
/// narrows towards both ends). Side faces are planar trapezoids.
#[allow(clippy::too_many_arguments)]
fn extrude_drafted(
    profile: &Profile,
    params: &ExtrudeParams,
    flat: &Flat,
    dir: Vec3,
    along: f64,
    d0: f64,
    d1: f64,
    draft: f64,
) -> KResult<(Mesh, TopoHistory)> {
    let t = draft.tan();
    let mut levels = vec![d0];
    if d0 * d1 < 0.0 {
        levels.push(0.0);
    }
    levels.push(d1);
    let n = flat.pts.len() as u32;
    let mut positions = Vec::with_capacity(levels.len() * n as usize);
    let mut sections = Vec::with_capacity(levels.len());
    for &k in &levels {
        let sec = offset_loops(flat, k.abs() * t)?;
        let off = dir * k;
        positions.extend(sec.iter().map(|p| profile.to_world(*p) + off));
        sections.push(sec);
    }
    let cap_of = |sec: &[Point2]| -> KResult<Vec<[u32; 3]>> {
        let polys: Vec<Vec<Point2>> = flat
            .loops
            .iter()
            .map(|&(off, len)| sec[off..off + len].to_vec())
            .collect();
        triangulate(&polys[0], &polys[1..]).map_err(|_| {
            KernelError::InvalidParameter(
                "the draft angle is too large for this profile and distance".into(),
            )
        })
    };
    let start_cap = cap_of(&sections[0])?;
    let last = levels.len() - 1;
    let end_cap = cap_of(&sections[last])?;
    let mut faces = Faces::default();
    let f_start = faces.id(TopoId::new(&params.feature, FaceRole::StartCap));
    let f_end = faces.id(TopoId::new(&params.feature, FaceRole::EndCap));
    let mut triangles = Vec::new();
    let mut face_ids = Vec::new();
    for t in &start_cap {
        triangles.push([t[0], t[2], t[1]]);
        face_ids.push(f_start);
    }
    let base = last as u32 * n;
    for t in &end_cap {
        triangles.push([t[0] + base, t[1] + base, t[2] + base]);
        face_ids.push(f_end);
    }
    let loops: Vec<_> = profile.loops().collect();
    for (li, &(off, len)) in flat.loops.iter().enumerate() {
        let lp = loops[li];
        for i in 0..len {
            let seg = &lp.segments[flat.polys[li].edge_segment[i]];
            let f = faces.id(TopoId::new(
                &params.feature,
                FaceRole::Side {
                    loop_index: lp.tag,
                    segment_index: seg.tag,
                },
            ));
            for l in 0..last as u32 {
                let a = (off + i) as u32 + l * n;
                let b = (off + (i + 1) % len) as u32 + l * n;
                triangles.push([a, b, b + n]);
                triangles.push([a, b + n, a + n]);
                face_ids.push(f);
                face_ids.push(f);
            }
        }
    }
    let mut mesh = Mesh::new(positions, triangles, face_ids, faces.table.clone())?;
    if (d1 - d0) * along < 0.0 {
        mesh.flip();
    }
    let history = TopoHistory {
        generated: faces.table,
        ..TopoHistory::default()
    };
    Ok((mesh, history))
}

/// Builds the revolution mesh.
pub(crate) fn revolve(
    profile: &Profile,
    params: &RevolveParams,
    chord: f64,
) -> KResult<(Mesh, TopoHistory)> {
    check_feature(&params.feature)?;
    let angle = params.angle;
    if !angle.is_finite() {
        return Err(KernelError::InvalidParameter("angle is not finite".into()));
    }
    if angle.abs() <= 1e-9 {
        return Err(KernelError::Degenerate("revolution angle is zero".into()));
    }
    if angle.abs() > TAU + 1e-9 {
        return Err(KernelError::InvalidParameter(
            "revolution angle exceeds a full turn".into(),
        ));
    }
    let full = (angle.abs() - TAU).abs() <= 1e-9;
    let ax = &params.axis;
    let finite = |v: Vec3| v.x.is_finite() && v.y.is_finite() && v.z.is_finite();
    if !finite(ax.direction) || !finite(ax.origin.to_vec()) {
        return Err(KernelError::InvalidParameter("axis is not finite".into()));
    }
    let u = ax
        .direction
        .normalized()
        .ok_or_else(|| KernelError::Degenerate("zero axis direction".into()))?;
    let normal = profile.normal();
    let plane_origin = profile.to_world(Point2::ORIGIN);
    if u.dot(normal).abs() > 1e-9 || (ax.origin - plane_origin).dot(normal).abs() > 1e-6 {
        return Err(KernelError::InvalidParameter(
            "revolution axis must lie in the sketch plane".into(),
        ));
    }
    // The profile and the angular sampling each get half of the chordal budget, so the
    // swept surface stays within `chord` of the exact one.
    let chord = 0.5 * chord;
    let flat = flatten(profile, chord)?;
    let world: Vec<Point3> = flat.pts.iter().map(|p| profile.to_world(*p)).collect();
    let o = ax.origin;
    let radial = |p: Point3| {
        let v = p - o;
        v - u * v.dot(u)
    };
    let on_axis_tol = 1e-9_f64.max(chord * 1e-6);
    let mut side_min = 0.0f64;
    let mut side_max = 0.0f64;
    let mut r_max = 0.0f64;
    for &p in &world {
        let s = (p - o).cross(u).dot(normal);
        side_min = side_min.min(s);
        side_max = side_max.max(s);
        r_max = r_max.max(radial(p).length());
    }
    if side_min < -on_axis_tol && side_max > on_axis_tol {
        return Err(KernelError::InvalidProfile(
            "profile crosses the revolution axis".into(),
        ));
    }
    if r_max <= on_axis_tol {
        return Err(KernelError::Degenerate("profile lies on the axis".into()));
    }
    // Angular steps from the chordal tolerance at the largest radius.
    let max_step = 2.0 * (1.0 - (chord / r_max).min(1.0)).acos();
    let steps = ((angle.abs() / max_step.max(1e-4)).ceil() as usize)
        .max(if full { 3 } else { 1 })
        .min(100_000);
    let rings = if full { steps } else { steps + 1 };
    // Vertex numbering: on-axis points once, other points once per ring.
    let np = world.len();
    let on_axis: Vec<bool> = world
        .iter()
        .map(|&p| radial(p).length() <= on_axis_tol)
        .collect();
    let mut axis_index = vec![u32::MAX; np];
    let mut ring_slot = vec![u32::MAX; np];
    let mut positions: Vec<Point3> = Vec::new();
    for i in 0..np {
        if on_axis[i] {
            axis_index[i] = positions.len() as u32;
            // Project exactly onto the axis.
            let v = world[i] - o;
            positions.push(o + u * v.dot(u));
        }
    }
    let n_off = on_axis.iter().filter(|&&a| !a).count();
    let mut slot = 0u32;
    for i in 0..np {
        if !on_axis[i] {
            ring_slot[i] = slot;
            slot += 1;
        }
    }
    let base = positions.len() as u32;
    let to_origin = Transform3::translation(-o.to_vec());
    let back = Transform3::translation(o.to_vec());
    for k in 0..rings {
        let a = angle * k as f64 / steps as f64;
        let rot = to_origin.then(&Transform3::rotation(u, a)).then(&back);
        for i in 0..np {
            if !on_axis[i] {
                positions.push(rot.apply_point(world[i]));
            }
        }
    }
    let vid = |i: usize, k: usize| -> u32 {
        if on_axis[i] {
            axis_index[i]
        } else {
            let k = if full { k % steps } else { k };
            base + (k * n_off) as u32 + ring_slot[i]
        }
    };
    let mut faces = Faces::default();
    let mut triangles = Vec::new();
    let mut face_ids = Vec::new();
    let push = |t: [u32; 3], f: u32, triangles: &mut Vec<[u32; 3]>, face_ids: &mut Vec<u32>| {
        if t[0] != t[1] && t[1] != t[2] && t[0] != t[2] {
            triangles.push(t);
            face_ids.push(f);
        }
    };
    if !full {
        let cap = cap_triangles(&flat)?;
        let fs = faces.id(TopoId::new(&params.feature, FaceRole::StartCap));
        let fe = faces.id(TopoId::new(&params.feature, FaceRole::EndCap));
        for t in &cap {
            let [a, b, c] = t.map(|i| i as usize);
            push(
                [vid(a, 0), vid(c, 0), vid(b, 0)],
                fs,
                &mut triangles,
                &mut face_ids,
            );
            push(
                [vid(a, steps), vid(b, steps), vid(c, steps)],
                fe,
                &mut triangles,
                &mut face_ids,
            );
        }
    }
    let loops: Vec<_> = profile.loops().collect();
    for (li, &(off, len)) in flat.loops.iter().enumerate() {
        let lp = loops[li];
        for e in 0..len {
            let (ia, ib) = (off + e, off + (e + 1) % len);
            if on_axis[ia] && on_axis[ib] {
                continue;
            }
            let seg = &lp.segments[flat.polys[li].edge_segment[e]];
            let f = faces.id(TopoId::new(
                &params.feature,
                FaceRole::Revolved {
                    loop_index: lp.tag,
                    segment_index: seg.tag,
                },
            ));
            for k in 0..steps {
                let (a0, b0, a1, b1) = (vid(ia, k), vid(ib, k), vid(ia, k + 1), vid(ib, k + 1));
                push([a0, b0, b1], f, &mut triangles, &mut face_ids);
                push([a0, b1, a1], f, &mut triangles, &mut face_ids);
            }
        }
    }
    let mut mesh = Mesh::new(positions, triangles, face_ids, faces.table.clone())?;
    if mesh.volume() < 0.0 {
        mesh.flip();
    }
    let history = TopoHistory {
        generated: faces.table,
        ..TopoHistory::default()
    };
    Ok((mesh, history))
}
