//! Planar profiles: the 2D regions that feed extrusions and revolutions.
//!
//! A [`Profile`] is an outer loop plus zero or more hole loops, each made of
//! [`gustave_geom::Curve2`] segments, placed in 3D by a sketch-plane frame
//! ([`Transform3`], local → world, local XY = sketch plane, local Z = plane normal).
//!
//! Profiles are validated on construction: loops are closed within tolerance, simple,
//! do not intersect each other, holes lie inside the outer loop and are not nested.
//! Orientation is normalized (outer counter-clockwise, holes clockwise in local
//! coordinates) without changing the stable segment *tags* used for persistent naming.

use crate::error::{KResult, KernelError};
use gustave_geom::Curve2;
use gustave_math::{BBox2, Orientation, Point2, Point3, Tolerance, Transform3, Vec3, orient2d};
use serde::{Deserialize, Serialize};

/// One curve of a profile loop, oriented in traversal order, with its stable tag.
///
/// Conception (français) : la courbe est stockée **dans le sens de parcours** de la
/// boucle (un arc parcouru en sens horaire est un [`Curve2::ArcCw`], obtenu par
/// [`Curve2::reversed`], exact). L'ancien drapeau `reversed`, qui contournait
/// l'absence d'arcs horaires dans `gustave-geom`, n'est plus utilisé : il est replié
/// dans la courbe à la construction des boucles et des profils, et à la lecture des
/// données sérialisées qui le portent encore (compatibilité des fichiers).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(from = "SegmentRepr", into = "SegmentRepr")]
pub struct ProfileSegment {
    /// The underlying curve, oriented in traversal order.
    pub curve: Curve2,
    /// Legacy traversal flag: `true` when the loop traverses `curve` from its end to its
    /// start. Always `false` for segments built or normalized by this crate.
    #[deprecated(
        since = "0.1.0",
        note = "curves are stored in traversal order (`Curve2::reversed`, `Curve2::ArcCw`); \
                use `ProfileSegment::normalized` to fold a legacy flag into the curve"
    )]
    pub reversed: bool,
    /// Stable identifier of the segment (typically the sketch entity index). Used in
    /// persistent face names such as [`crate::FaceRole::Side`].
    pub tag: u32,
}

/// Serialized form of a [`ProfileSegment`] (the legacy `reversed` flag is read, never
/// written).
#[derive(Serialize, Deserialize)]
struct SegmentRepr {
    curve: Curve2,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    reversed: bool,
    tag: u32,
}

impl From<SegmentRepr> for ProfileSegment {
    fn from(r: SegmentRepr) -> Self {
        let curve = if r.reversed {
            r.curve.reversed()
        } else {
            r.curve
        };
        ProfileSegment::new(curve, r.tag)
    }
}

impl From<ProfileSegment> for SegmentRepr {
    fn from(s: ProfileSegment) -> Self {
        let s = s.normalized();
        SegmentRepr {
            curve: s.curve,
            reversed: false,
            tag: s.tag,
        }
    }
}

#[allow(deprecated)]
impl ProfileSegment {
    /// Creates a segment traversing `curve` in its own direction.
    pub fn new(curve: Curve2, tag: u32) -> Self {
        Self {
            curve,
            reversed: false,
            tag,
        }
    }

    /// Folds a legacy `reversed` flag into the curve (exact reversal, tag kept).
    pub fn normalized(self) -> Self {
        if self.reversed {
            Self::new(self.curve.reversed(), self.tag)
        } else {
            self
        }
    }

    /// The same segment traversed in the opposite direction (tag kept).
    pub fn reversed_segment(&self) -> Self {
        let s = self.clone().normalized();
        Self::new(s.curve.reversed(), s.tag)
    }

    /// First point in traversal order.
    pub fn start(&self) -> Point2 {
        if self.reversed {
            self.curve.end()
        } else {
            self.curve.start()
        }
    }

    /// Last point in traversal order.
    pub fn end(&self) -> Point2 {
        if self.reversed {
            self.curve.start()
        } else {
            self.curve.end()
        }
    }

    /// Points approximating the segment in traversal order, with a maximum chordal
    /// deviation `tol`. The first and last points are the segment end points.
    pub fn tessellate(&self, tol: f64) -> Vec<Point2> {
        let mut pts = self.curve.tessellate(tol);
        if self.reversed {
            pts.reverse();
        }
        pts
    }

    fn is_finite(&self) -> bool {
        let ok = |p: Point2| p.x.is_finite() && p.y.is_finite();
        ok(self.curve.start()) && ok(self.curve.end()) && self.curve.length().is_finite()
    }
}

/// A closed chain of segments.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ProfileLoop {
    /// Segments in traversal order; the end of each one is the start of the next.
    pub segments: Vec<ProfileSegment>,
    /// Stable identifier of the loop (used in persistent face names).
    pub tag: u32,
}

/// A loop approximated by a polygon, remembering which segment each edge comes from.
#[derive(Debug, Clone, PartialEq)]
pub struct LoopPolygon {
    /// Polygon vertices (implicitly closed, no repeated last point).
    pub points: Vec<Point2>,
    /// For each edge `points[i] → points[(i + 1) % n]`, the index of the originating
    /// segment in [`ProfileLoop::segments`].
    pub edge_segment: Vec<usize>,
}

impl LoopPolygon {
    /// Signed area (positive = counter-clockwise).
    pub fn signed_area(&self) -> f64 {
        polygon_signed_area(&self.points)
    }
}

impl ProfileLoop {
    /// Creates a loop from already oriented segments.
    pub fn new(segments: Vec<ProfileSegment>, tag: u32) -> Self {
        let segments = segments
            .into_iter()
            .map(ProfileSegment::normalized)
            .collect();
        Self { segments, tag }
    }

    /// Builds a loop from curves given in chain order, inferring each curve's traversal
    /// direction from its neighbours. Segment tags are the indices in `curves`.
    pub fn from_chain(curves: Vec<Curve2>, tag: u32, tol: f64) -> KResult<Self> {
        let flags = orient_chain(&curves, tol).ok_or_else(|| {
            KernelError::InvalidProfile(format!("loop {tag}: curves do not form a closed chain"))
        })?;
        let segments = curves
            .into_iter()
            .zip(flags)
            .enumerate()
            .map(|(i, (curve, reversed))| {
                let curve = if reversed { curve.reversed() } else { curve };
                ProfileSegment::new(curve, i as u32)
            })
            .collect();
        Ok(Self { segments, tag })
    }

    /// Reverses the traversal direction (tags are preserved).
    pub fn reverse(&mut self) {
        self.segments.reverse();
        for s in &mut self.segments {
            *s = s.reversed_segment();
        }
    }

    /// Approximates the loop by a polygon with a maximum chordal deviation `tol`.
    ///
    /// Consecutive points closer than `1e-12` are merged; the edges keep the index of
    /// the segment they approximate.
    pub fn polygon(&self, tol: f64) -> LoopPolygon {
        let mut points = Vec::new();
        let mut edge_segment = Vec::new();
        for (si, seg) in self.segments.iter().enumerate() {
            let pts = seg.tessellate(tol);
            // Drop the last point: it is the start of the next segment.
            let keep = pts.len().saturating_sub(1).max(1);
            for p in pts.into_iter().take(keep) {
                if let Some(&last) = points.last() {
                    if p.distance(last) <= 1e-12 {
                        // Zero-length edge: the previous edge now ends here.
                        continue;
                    }
                }
                points.push(p);
                edge_segment.push(si);
            }
        }
        // Remove a duplicated closing point.
        while points.len() > 1 {
            let (first, last) = (points[0], points[points.len() - 1]);
            if first.distance(last) <= 1e-12 {
                points.pop();
                edge_segment.pop();
            } else {
                break;
            }
        }
        LoopPolygon {
            points,
            edge_segment,
        }
    }

    /// Bounding box of the loop's curves.
    pub fn bbox(&self) -> BBox2 {
        self.segments
            .iter()
            .fold(BBox2::EMPTY, |b, s| b.union(s.curve.bbox()))
    }
}

/// Infers traversal directions so that `curves` form a closed chain in the given order.
/// Returns `None` if no consistent orientation exists.
pub fn orient_chain(curves: &[Curve2], tol: f64) -> Option<Vec<bool>> {
    if curves.is_empty() {
        return None;
    }
    if curves.len() == 1 {
        let c = &curves[0];
        return (c.start().distance(c.end()) <= tol).then(|| vec![false]);
    }
    'first: for first_rev in [false, true] {
        let mut flags = vec![first_rev];
        let (s0, e0) = (curves[0].start(), curves[0].end());
        let start = if first_rev { e0 } else { s0 };
        let mut end = if first_rev { s0 } else { e0 };
        for c in &curves[1..] {
            let (s, e) = (c.start(), c.end());
            if s.distance(end) <= tol {
                flags.push(false);
                end = e;
            } else if e.distance(end) <= tol {
                flags.push(true);
                end = s;
            } else {
                continue 'first;
            }
        }
        if end.distance(start) <= tol {
            return Some(flags);
        }
    }
    None
}

/// A validated planar region: outer loop, holes, and the sketch-plane frame.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Profile {
    frame: Transform3,
    outer: ProfileLoop,
    holes: Vec<ProfileLoop>,
}

impl Profile {
    /// Validates and builds a profile. Loop orientations are normalized (outer CCW, holes
    /// CW); the frame must be a rigid (orthonormal) transform.
    pub fn new(
        frame: Transform3,
        outer: ProfileLoop,
        holes: Vec<ProfileLoop>,
        tol: &Tolerance,
    ) -> KResult<Self> {
        check_frame(&frame)?;
        let lin = if tol.linear.is_finite() && tol.linear > 0.0 {
            tol.linear
        } else {
            return Err(KernelError::InvalidParameter(
                "linear tolerance must be positive and finite".into(),
            ));
        };
        // Loops built field by field may still carry legacy `reversed` flags.
        let normalize = |l: ProfileLoop| ProfileLoop::new(l.segments, l.tag);
        let mut p = Profile {
            frame,
            outer: normalize(outer),
            holes: holes.into_iter().map(normalize).collect(),
        };
        p.validate(lin)?;
        Ok(p)
    }

    /// Convenience constructor from curve chains: the outer loop gets tag 0 and hole `i`
    /// gets tag `i + 1`; segment tags are the indices within each chain.
    pub fn from_chains(
        frame: Transform3,
        outer: Vec<Curve2>,
        holes: Vec<Vec<Curve2>>,
        tol: &Tolerance,
    ) -> KResult<Self> {
        let outer = ProfileLoop::from_chain(outer, 0, tol.linear)?;
        let holes = holes
            .into_iter()
            .enumerate()
            .map(|(i, h)| ProfileLoop::from_chain(h, i as u32 + 1, tol.linear))
            .collect::<KResult<Vec<_>>>()?;
        Self::new(frame, outer, holes, tol)
    }

    /// Axis-aligned rectangle `[x0, x0 + w] × [y0, y0 + h]` in the frame's XY plane.
    /// Segment tags: 0 bottom, 1 right, 2 top, 3 left.
    pub fn rectangle(frame: Transform3, x0: f64, y0: f64, w: f64, h: f64) -> KResult<Self> {
        let p = [
            Point2::new(x0, y0),
            Point2::new(x0 + w, y0),
            Point2::new(x0 + w, y0 + h),
            Point2::new(x0, y0 + h),
        ];
        Self::from_chains(frame, polygon_curves(&p), Vec::new(), &Tolerance::default())
    }

    /// Circle of radius `r` centred at `(cx, cy)` in the frame's XY plane.
    pub fn circle(frame: Transform3, cx: f64, cy: f64, r: f64) -> KResult<Self> {
        let c = Curve2::Circle(gustave_geom::Circle2 {
            center: Point2::new(cx, cy),
            radius: r,
        });
        Self::from_chains(frame, vec![c], Vec::new(), &Tolerance::default())
    }

    /// Finds closed loops in an unordered set of curves (endpoint matching within
    /// `tol.linear`), nests them by containment and returns one profile per outer loop
    /// (holes are the loops directly inside it; islands inside holes become new
    /// profiles). Segment tags are the indices in `curves`; a loop's tag is its smallest
    /// segment tag. Curves that belong to no closed loop are ignored.
    pub fn from_curves(
        frame: Transform3,
        curves: &[Curve2],
        tol: &Tolerance,
    ) -> KResult<Vec<Profile>> {
        check_frame(&frame)?;
        let detection = detect_loops(curves, tol.linear);
        if detection.loops.is_empty() {
            return Err(KernelError::InvalidProfile(
                "no closed loop found in the curves".into(),
            ));
        }
        let chord = validation_chord(&detection.loops, tol.linear);
        let polys: Vec<LoopPolygon> = detection.loops.iter().map(|l| l.polygon(chord)).collect();
        let mut order: Vec<usize> = (0..polys.len()).collect();
        let areas: Vec<f64> = polys.iter().map(|p| p.signed_area().abs()).collect();
        order.sort_by(|&a, &b| areas[b].total_cmp(&areas[a]));
        // parent[i] / depth[i] by containment, processing larger loops first.
        let mut parent: Vec<Option<usize>> = vec![None; polys.len()];
        let mut depth = vec![0usize; polys.len()];
        for (k, &i) in order.iter().enumerate() {
            let Some(&probe) = polys[i].points.first() else {
                continue;
            };
            let mut best: Option<usize> = None;
            for &j in &order[..k] {
                if point_in_polygon(probe, &polys[j].points)
                    && best.is_none_or(|b| areas[j] < areas[b])
                {
                    best = Some(j);
                }
            }
            parent[i] = best;
            depth[i] = best.map_or(0, |b| depth[b] + 1);
        }
        let mut profiles = Vec::new();
        for &i in &order {
            if depth[i] % 2 != 0 {
                continue;
            }
            let holes: Vec<ProfileLoop> = order
                .iter()
                .filter(|&&j| parent[j] == Some(i))
                .map(|&j| detection.loops[j].clone())
                .collect();
            profiles.push(Profile::new(frame, detection.loops[i].clone(), holes, tol)?);
        }
        Ok(profiles)
    }

    /// Sketch-plane frame (local → world).
    pub fn frame(&self) -> &Transform3 {
        &self.frame
    }

    /// Outer loop (counter-clockwise in local coordinates).
    pub fn outer(&self) -> &ProfileLoop {
        &self.outer
    }

    /// Hole loops (clockwise in local coordinates).
    pub fn holes(&self) -> &[ProfileLoop] {
        &self.holes
    }

    /// All loops, outer first.
    pub fn loops(&self) -> impl Iterator<Item = &ProfileLoop> {
        std::iter::once(&self.outer).chain(self.holes.iter())
    }

    /// Unit normal of the sketch plane in world coordinates (local +Z).
    pub fn normal(&self) -> Vec3 {
        self.frame
            .apply_vec(Vec3::Z)
            .normalized()
            .unwrap_or(Vec3::Z)
    }

    /// Maps a local 2D point to world coordinates.
    pub fn to_world(&self, p: Point2) -> Point3 {
        self.frame.apply_point(Point3::new(p.x, p.y, 0.0))
    }

    /// Polygons of all loops (outer first) at chordal tolerance `tol`, with the
    /// normalized orientations (outer CCW, holes CW).
    pub fn polygons(&self, tol: f64) -> Vec<LoopPolygon> {
        self.loops().map(|l| l.polygon(tol)).collect()
    }

    /// Exact-curve area estimate from a fine polygonization (holes subtracted).
    pub fn area(&self) -> f64 {
        let chord = validation_chord(
            std::slice::from_ref(&self.outer),
            Tolerance::default().linear,
        ) * 0.01;
        self.polygons(chord).iter().map(|p| p.signed_area()).sum()
    }

    fn validate(&mut self, tol: f64) -> KResult<()> {
        let mut all: Vec<&mut ProfileLoop> = Vec::with_capacity(1 + self.holes.len());
        all.push(&mut self.outer);
        all.extend(self.holes.iter_mut());
        for l in all.iter() {
            check_loop(l, tol)?;
        }
        let loops_ro: Vec<ProfileLoop> = all.iter().map(|l| (**l).clone()).collect();
        let chord = validation_chord(&loops_ro, tol);
        let mut polys = Vec::with_capacity(all.len());
        for (i, l) in all.iter_mut().enumerate() {
            let mut poly = l.polygon(chord);
            if poly.points.len() < 3 {
                return Err(KernelError::InvalidProfile(format!(
                    "loop {} has fewer than 3 distinct points",
                    l.tag
                )));
            }
            let area = poly.signed_area();
            if area.abs() <= tol * tol {
                return Err(KernelError::InvalidProfile(format!(
                    "loop {} has zero area",
                    l.tag
                )));
            }
            let want_ccw = i == 0;
            if (area > 0.0) != want_ccw {
                l.reverse();
                poly = l.polygon(chord);
            }
            polys.push(poly);
        }
        // Simplicity and mutual intersections.
        let edges: Vec<(usize, usize)> = polys
            .iter()
            .enumerate()
            .flat_map(|(li, p)| (0..p.points.len()).map(move |ei| (li, ei)))
            .collect();
        if let Some((a, b)) = find_intersection(&polys, &edges) {
            let ta = all[a].tag;
            let tb = all[b].tag;
            return Err(KernelError::InvalidProfile(if a == b {
                format!("loop {ta} self-intersects")
            } else {
                format!("loops {ta} and {tb} intersect")
            }));
        }
        // Containment.
        for (hi, hole) in polys.iter().enumerate().skip(1) {
            let probe = hole.points[0];
            if !point_in_polygon(probe, &polys[0].points) {
                return Err(KernelError::InvalidProfile(format!(
                    "hole {} is outside the outer loop",
                    all[hi].tag
                )));
            }
            for (hj, other) in polys.iter().enumerate().skip(1) {
                if hj != hi && point_in_polygon(probe, &other.points) {
                    return Err(KernelError::InvalidProfile(format!(
                        "hole {} is inside hole {}",
                        all[hi].tag, all[hj].tag
                    )));
                }
            }
        }
        Ok(())
    }
}

/// Builds straight line curves through the vertices of a closed polygon.
pub fn polygon_curves(points: &[Point2]) -> Vec<Curve2> {
    let n = points.len();
    (0..n)
        .map(|i| {
            Curve2::Line(gustave_geom::Line2 {
                start: points[i],
                end: points[(i + 1) % n],
            })
        })
        .collect()
}

fn check_frame(frame: &Transform3) -> KResult<()> {
    let m = &frame.m;
    if m.iter().flatten().any(|v| !v.is_finite()) {
        return Err(KernelError::InvalidProfile(
            "frame has non-finite entries".into(),
        ));
    }
    let col = |j: usize| Vec3::new(m[0][j], m[1][j], m[2][j]);
    let (x, y, z) = (col(0), col(1), col(2));
    let ok = |v: f64, t: f64| (v - t).abs() <= 1e-9;
    if !(ok(x.length(), 1.0)
        && ok(y.length(), 1.0)
        && ok(z.length(), 1.0)
        && ok(x.dot(y), 0.0)
        && ok(x.dot(z), 0.0)
        && ok(y.dot(z), 0.0)
        && x.cross(y).dot(z) > 0.0)
    {
        return Err(KernelError::InvalidProfile(
            "frame must be a rigid right-handed transform".into(),
        ));
    }
    Ok(())
}

fn check_loop(l: &ProfileLoop, tol: f64) -> KResult<()> {
    if l.segments.is_empty() {
        return Err(KernelError::InvalidProfile(format!(
            "loop {} is empty",
            l.tag
        )));
    }
    for s in &l.segments {
        if !s.is_finite() {
            return Err(KernelError::InvalidProfile(format!(
                "segment {} of loop {} has non-finite geometry",
                s.tag, l.tag
            )));
        }
        if s.curve.length() <= tol {
            return Err(KernelError::InvalidProfile(format!(
                "segment {} of loop {} has zero length",
                s.tag, l.tag
            )));
        }
    }
    let n = l.segments.len();
    for i in 0..n {
        let a = &l.segments[i];
        let b = &l.segments[(i + 1) % n];
        let gap = a.end().distance(b.start());
        if gap > tol {
            return Err(KernelError::InvalidProfile(format!(
                "loop {} is open between segments {} and {} (gap {gap:.3e})",
                l.tag, a.tag, b.tag
            )));
        }
    }
    Ok(())
}

/// Chordal tolerance used for validation polygons: fine relative to the loop size.
fn validation_chord(loops: &[ProfileLoop], tol: f64) -> f64 {
    let b = loops.iter().fold(BBox2::EMPTY, |b, l| b.union(l.bbox()));
    let diag = if b.is_empty() {
        1.0
    } else {
        (b.max - b.min).length()
    };
    (diag * 1e-4).max(tol * 10.0).max(1e-9)
}

/// Signed area of a closed polygon (shoelace formula, positive = CCW).
pub fn polygon_signed_area(points: &[Point2]) -> f64 {
    let n = points.len();
    if n < 3 {
        return 0.0;
    }
    let o = points[0];
    let mut a = 0.0;
    for i in 1..n - 1 {
        a += (points[i] - o).cross(points[i + 1] - o);
    }
    0.5 * a
}

/// Even–odd point-in-polygon test (points on the boundary may go either way).
pub fn point_in_polygon(p: Point2, poly: &[Point2]) -> bool {
    let n = poly.len();
    let mut inside = false;
    let mut j = n.wrapping_sub(1);
    for i in 0..n {
        let (a, b) = (poly[i], poly[j]);
        if (a.y > p.y) != (b.y > p.y) {
            let x = a.x + (p.y - a.y) * (b.x - a.x) / (b.y - a.y);
            if p.x < x {
                inside = !inside;
            }
        }
        j = i;
    }
    inside
}

/// Exact test for intersection of closed segments `[a, b]` and `[c, d]`.
pub fn segments_intersect(a: Point2, b: Point2, c: Point2, d: Point2) -> bool {
    let o1 = orient2d(a, b, c);
    let o2 = orient2d(a, b, d);
    let o3 = orient2d(c, d, a);
    let o4 = orient2d(c, d, b);
    if o1 != o2 && o3 != o4 {
        return true;
    }
    let on = |p: Point2, q: Point2, r: Point2| {
        r.x >= p.x.min(q.x) && r.x <= p.x.max(q.x) && r.y >= p.y.min(q.y) && r.y <= p.y.max(q.y)
    };
    (o1 == Orientation::Collinear && on(a, b, c))
        || (o2 == Orientation::Collinear && on(a, b, d))
        || (o3 == Orientation::Collinear && on(c, d, a))
        || (o4 == Orientation::Collinear && on(c, d, b))
}

/// Sweep over x-sorted edges; returns the loops of the first intersecting pair.
fn find_intersection(polys: &[LoopPolygon], edges: &[(usize, usize)]) -> Option<(usize, usize)> {
    let seg = |&(l, e): &(usize, usize)| {
        let pts = &polys[l].points;
        (pts[e], pts[(e + 1) % pts.len()])
    };
    let mut sorted: Vec<(f64, f64, usize)> = edges
        .iter()
        .enumerate()
        .map(|(k, e)| {
            let (a, b) = seg(e);
            (a.x.min(b.x), a.x.max(b.x), k)
        })
        .collect();
    sorted.sort_by(|a, b| a.0.total_cmp(&b.0));
    for i in 0..sorted.len() {
        let (_, max_x, ki) = sorted[i];
        let ei = edges[ki];
        let (a, b) = seg(&ei);
        let (ay0, ay1) = (a.y.min(b.y), a.y.max(b.y));
        for &(min_x2, _, kj) in &sorted[i + 1..] {
            if min_x2 > max_x {
                break;
            }
            let ej = edges[kj];
            let (c, d) = seg(&ej);
            if c.y.max(d.y) < ay0 || c.y.min(d.y) > ay1 {
                continue;
            }
            if ei.0 == ej.0 {
                let n = polys[ei.0].points.len();
                let adjacent = (ei.1 + 1) % n == ej.1 || (ej.1 + 1) % n == ei.1;
                if adjacent {
                    // Adjacent edges share one vertex; they only conflict if they fold
                    // back onto each other (collinear and overlapping beyond the vertex).
                    let (shared, p, q) = if (ei.1 + 1) % n == ej.1 {
                        (b, a, d)
                    } else {
                        (a, b, c)
                    };
                    if orient2d(p, shared, q) == Orientation::Collinear
                        && (p - shared).dot(q - shared) > 0.0
                    {
                        return Some((ei.0, ej.0));
                    }
                    continue;
                }
            }
            if segments_intersect(a, b, c, d) {
                return Some((ei.0, ej.0));
            }
        }
    }
    None
}

/// Result of [`detect_loops`].
#[derive(Debug, Clone, PartialEq)]
pub struct LoopDetection {
    /// Closed loops found (segment tags = curve indices; loop tag = smallest segment tag).
    pub loops: Vec<ProfileLoop>,
    /// Indices of curves that belong to no closed loop (dangling, branching, degenerate).
    pub unused: Vec<usize>,
}

/// Finds closed loops in an unordered curve set by matching end points within `tol`.
///
/// Closed curves (circles, closed polylines…) form loops on their own. Open curves are
/// chained through end points shared by exactly two curve ends; components containing a
/// dangling or branching point are reported in [`LoopDetection::unused`].
pub fn detect_loops(curves: &[Curve2], tol: f64) -> LoopDetection {
    let tol = if tol.is_finite() && tol > 0.0 {
        tol
    } else {
        1e-6
    };
    let mut loops = Vec::new();
    let mut unused = Vec::new();
    let mut open: Vec<usize> = Vec::new();
    for (i, c) in curves.iter().enumerate() {
        let (s, e) = (c.start(), c.end());
        let finite = s.x.is_finite() && s.y.is_finite() && e.x.is_finite() && e.y.is_finite();
        if !finite || c.length() <= tol || !c.length().is_finite() {
            unused.push(i);
        } else if s.distance(e) <= tol {
            loops.push(ProfileLoop::new(
                vec![ProfileSegment::new(c.clone(), i as u32)],
                i as u32,
            ));
        } else {
            open.push(i);
        }
    }
    // Cluster end points (simple sort-and-sweep on x).
    let mut ends: Vec<(Point2, usize)> = Vec::with_capacity(open.len() * 2);
    for (k, &i) in open.iter().enumerate() {
        ends.push((curves[i].start(), 2 * k));
        ends.push((curves[i].end(), 2 * k + 1));
    }
    let mut node_of_end = vec![usize::MAX; ends.len()];
    let mut order: Vec<usize> = (0..ends.len()).collect();
    order.sort_by(|&a, &b| ends[a].0.x.total_cmp(&ends[b].0.x));
    let mut node_pos: Vec<Point2> = Vec::new();
    for (oi, &a) in order.iter().enumerate() {
        if node_of_end[a] != usize::MAX {
            continue;
        }
        let id = node_pos.len();
        node_pos.push(ends[a].0);
        node_of_end[a] = id;
        for &b in &order[oi + 1..] {
            if ends[b].0.x - ends[a].0.x > tol {
                break;
            }
            if node_of_end[b] == usize::MAX && ends[b].0.distance(ends[a].0) <= tol {
                node_of_end[b] = id;
            }
        }
    }
    let mut incident: Vec<Vec<usize>> = vec![Vec::new(); node_pos.len()];
    for (end, &node) in node_of_end.iter().enumerate() {
        incident[node].push(end);
    }
    // Walk components.
    let mut visited = vec![false; open.len()];
    for k0 in 0..open.len() {
        if visited[k0] {
            continue;
        }
        // Collect the component.
        let mut comp = Vec::new();
        let mut stack = vec![k0];
        visited[k0] = true;
        let mut ok = true;
        while let Some(k) = stack.pop() {
            comp.push(k);
            for end in [2 * k, 2 * k + 1] {
                let node = node_of_end[end];
                if incident[node].len() != 2 {
                    ok = false;
                }
                for &e2 in &incident[node] {
                    let k2 = e2 / 2;
                    if !visited[k2] {
                        visited[k2] = true;
                        stack.push(k2);
                    }
                }
            }
        }
        // A curve whose two ends hit the same node alone is a (closed) loop handled above.
        if !ok {
            unused.extend(comp.iter().map(|&k| open[k]));
            continue;
        }
        // Chain the cycle starting from k0, forward.
        let mut segments = Vec::with_capacity(comp.len());
        let mut k = k0;
        let mut reversed = false;
        for _ in 0..comp.len() {
            let i = open[k];
            let curve = if reversed {
                curves[i].reversed()
            } else {
                curves[i].clone()
            };
            segments.push(ProfileSegment::new(curve, i as u32));
            let exit_end = if reversed { 2 * k } else { 2 * k + 1 };
            let node = node_of_end[exit_end];
            let Some(&next_end) = incident[node].iter().find(|&&e| e != exit_end) else {
                break;
            };
            k = next_end / 2;
            reversed = next_end % 2 == 1;
            if k == k0 {
                break;
            }
        }
        if segments.len() == comp.len() {
            let tag = segments.iter().map(|s| s.tag).min().unwrap_or(0);
            loops.push(ProfileLoop::new(segments, tag));
        } else {
            unused.extend(comp.iter().map(|&k| open[k]));
        }
    }
    unused.sort_unstable();
    LoopDetection { loops, unused }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gustave_geom::{Arc2, Circle2, Line2};

    fn line(a: (f64, f64), b: (f64, f64)) -> Curve2 {
        Curve2::Line(Line2 {
            start: Point2::new(a.0, a.1),
            end: Point2::new(b.0, b.1),
        })
    }

    #[test]
    fn rectangle_is_ccw() {
        let p = Profile::rectangle(Transform3::IDENTITY, 0.0, 0.0, 10.0, 5.0).expect("ok");
        let polys = p.polygons(0.01);
        assert!((polys[0].signed_area() - 50.0).abs() < 1e-12);
    }

    #[test]
    fn clockwise_outer_is_normalized_and_tags_kept() {
        let pts = [
            Point2::new(0.0, 0.0),
            Point2::new(0.0, 5.0),
            Point2::new(10.0, 5.0),
            Point2::new(10.0, 0.0),
        ];
        let p = Profile::from_chains(
            Transform3::IDENTITY,
            polygon_curves(&pts),
            vec![],
            &Tolerance::default(),
        )
        .expect("ok");
        assert!(p.polygons(0.01)[0].signed_area() > 0.0);
        let mut tags: Vec<u32> = p.outer().segments.iter().map(|s| s.tag).collect();
        tags.sort_unstable();
        assert_eq!(tags, vec![0, 1, 2, 3]);
    }

    #[test]
    #[allow(deprecated)]
    fn curves_are_stored_in_traversal_order_without_flag() {
        // Outer square with a clockwise hole circle and an arc traversed clockwise.
        let arc = Curve2::Arc(Arc2 {
            center: Point2::new(5.0, 10.0),
            radius: 5.0,
            start_angle: 0.0,
            end_angle: std::f64::consts::PI,
        });
        let outer = vec![
            line((0.0, 0.0), (10.0, 0.0)),
            line((10.0, 0.0), (10.0, 10.0)),
            arc,
            line((0.0, 10.0), (0.0, 0.0)),
        ];
        let hole = vec![Curve2::Circle(Circle2 {
            center: Point2::new(5.0, 5.0),
            radius: 2.0,
        })];
        let p = Profile::from_chains(
            Transform3::IDENTITY,
            outer,
            vec![hole],
            &Tolerance::default(),
        )
        .expect("profile");
        for l in p.loops() {
            let n = l.segments.len();
            for (i, s) in l.segments.iter().enumerate() {
                assert!(!s.reversed, "no legacy flag");
                let next = &l.segments[(i + 1) % n];
                assert!(s.curve.end().distance(next.curve.start()) < 1e-9);
            }
        }
        // The CCW arc from (10,10) to (0,10) is traversed as given: still CCW.
        assert!(matches!(p.outer().segments[2].curve, Curve2::Arc(_)));
        // The hole is clockwise: an exact clockwise full circle.
        assert!(p.holes()[0].segments[0].curve.is_clockwise_arc());
        assert!(p.polygons(0.01)[1].signed_area() < 0.0);
        let area = 100.0 + 0.5 * std::f64::consts::PI * 25.0 - std::f64::consts::PI * 4.0;
        assert!((p.area() - area).abs() < 1e-3, "{}", p.area());
    }

    #[test]
    #[allow(deprecated)]
    fn legacy_reversed_flag_is_folded_on_read_and_never_written() {
        let c = line((0.0, 0.0), (1.0, 0.0));
        let legacy = serde_json::json!({
            "curve": serde_json::to_value(&c).expect("curve"),
            "reversed": true,
            "tag": 7,
        });
        let s: ProfileSegment = serde_json::from_value(legacy).expect("legacy");
        assert!(!s.reversed);
        assert_eq!(s.tag, 7);
        assert_eq!(s.start(), Point2::new(1.0, 0.0));
        assert_eq!(s.curve.start(), Point2::new(1.0, 0.0));
        let json = serde_json::to_value(&s).expect("ser");
        assert!(json.get("reversed").is_none(), "{json}");
        let back: ProfileSegment = serde_json::from_value(json).expect("de");
        assert_eq!(back, s);
        // A loop built field by field with legacy flags is normalized by Profile::new.
        let pts = [(0.0, 0.0), (0.0, 4.0), (3.0, 4.0), (3.0, 0.0)];
        let segs: Vec<ProfileSegment> = (0..4)
            .map(|i| ProfileSegment {
                // Each line given backwards, flagged as traversed end → start.
                curve: line(pts[(i + 1) % 4], pts[i]),
                reversed: true,
                tag: i as u32,
            })
            .collect();
        let lp = ProfileLoop {
            segments: segs,
            tag: 0,
        };
        let p = Profile::new(Transform3::IDENTITY, lp, vec![], &Tolerance::default())
            .expect("legacy loop");
        assert!(p.outer().segments.iter().all(|s| !s.reversed));
        assert!((p.area() - 12.0).abs() < 1e-9);
    }

    #[test]
    fn open_loop_rejected() {
        let c = vec![line((0.0, 0.0), (1.0, 0.0)), line((1.0, 0.0), (1.0, 1.0))];
        assert!(matches!(
            Profile::from_chains(Transform3::IDENTITY, c, vec![], &Tolerance::default()),
            Err(KernelError::InvalidProfile(_))
        ));
    }

    #[test]
    fn bow_tie_rejected() {
        let pts = [
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 1.0),
            Point2::new(1.0, 0.0),
            Point2::new(0.0, 1.0),
        ];
        let r = Profile::from_chains(
            Transform3::IDENTITY,
            polygon_curves(&pts),
            vec![],
            &Tolerance::default(),
        );
        assert!(matches!(r, Err(KernelError::InvalidProfile(_))), "{r:?}");
    }

    #[test]
    fn hole_outside_rejected() {
        let outer = polygon_curves(&[
            Point2::new(0.0, 0.0),
            Point2::new(10.0, 0.0),
            Point2::new(10.0, 10.0),
            Point2::new(0.0, 10.0),
        ]);
        let hole = vec![Curve2::Circle(Circle2 {
            center: Point2::new(20.0, 5.0),
            radius: 1.0,
        })];
        let r = Profile::from_chains(
            Transform3::IDENTITY,
            outer,
            vec![hole],
            &Tolerance::default(),
        );
        assert!(matches!(r, Err(KernelError::InvalidProfile(_))));
    }

    #[test]
    fn hole_crossing_rejected() {
        let outer = polygon_curves(&[
            Point2::new(0.0, 0.0),
            Point2::new(10.0, 0.0),
            Point2::new(10.0, 10.0),
            Point2::new(0.0, 10.0),
        ]);
        let hole = vec![Curve2::Circle(Circle2 {
            center: Point2::new(9.5, 5.0),
            radius: 1.0,
        })];
        let r = Profile::from_chains(
            Transform3::IDENTITY,
            outer,
            vec![hole],
            &Tolerance::default(),
        );
        assert!(matches!(r, Err(KernelError::InvalidProfile(_))));
    }

    #[test]
    fn non_rigid_frame_rejected() {
        let mut f = Transform3::IDENTITY;
        f.m[0][0] = 2.0;
        assert!(Profile::rectangle(f, 0.0, 0.0, 1.0, 1.0).is_err());
    }

    #[test]
    fn slot_with_arcs_from_unordered_curves() {
        // Stadium: two lines and two half-circle arcs, given shuffled and mixed in
        // direction, plus a circle hole and a dangling line.
        let top = line((10.0, 5.0), (0.0, 5.0));
        let bottom = line((0.0, -5.0), (10.0, -5.0));
        let right = Curve2::Arc(Arc2 {
            center: Point2::new(10.0, 0.0),
            radius: 5.0,
            start_angle: -std::f64::consts::FRAC_PI_2,
            end_angle: std::f64::consts::FRAC_PI_2,
        });
        let left = Curve2::Arc(Arc2 {
            center: Point2::new(0.0, 0.0),
            radius: 5.0,
            start_angle: std::f64::consts::FRAC_PI_2,
            end_angle: 3.0 * std::f64::consts::FRAC_PI_2,
        });
        let hole = Curve2::Circle(Circle2 {
            center: Point2::new(5.0, 0.0),
            radius: 2.0,
        });
        let dangling = line((50.0, 50.0), (60.0, 50.0));
        let curves = vec![right, dangling, top, hole, left, bottom];
        let det = detect_loops(&curves, 1e-6);
        assert_eq!(det.loops.len(), 2);
        assert_eq!(det.unused, vec![1]);
        let profiles =
            Profile::from_curves(Transform3::IDENTITY, &curves, &Tolerance::default()).expect("ok");
        assert_eq!(profiles.len(), 1);
        assert_eq!(profiles[0].holes().len(), 1);
        let expected = 10.0 * 10.0 + std::f64::consts::PI * 25.0 - std::f64::consts::PI * 4.0;
        assert!(
            (profiles[0].area() - expected).abs() < 1e-3,
            "{}",
            profiles[0].area()
        );
    }

    #[test]
    fn island_in_hole_becomes_profile() {
        let sq = |s: f64| {
            polygon_curves(&[
                Point2::new(-s, -s),
                Point2::new(s, -s),
                Point2::new(s, s),
                Point2::new(-s, s),
            ])
        };
        let mut curves = sq(10.0);
        curves.extend(sq(5.0));
        curves.extend(sq(2.0));
        let profiles =
            Profile::from_curves(Transform3::IDENTITY, &curves, &Tolerance::default()).expect("ok");
        assert_eq!(profiles.len(), 2);
        assert!((profiles[0].area() - (400.0 - 100.0)).abs() < 1e-9);
        assert!((profiles[1].area() - 16.0).abs() < 1e-9);
    }
}
