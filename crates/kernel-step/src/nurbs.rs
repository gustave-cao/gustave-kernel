//! Non-uniform rational B-spline curves and surfaces, evaluated with de Boor's
//! algorithm in homogeneous coordinates.
//!
//! Conception (français) : implémentation directe de l'algorithme de de Boor (insertion
//! répétée du paramètre dans l'intervalle nodal), en coordonnées homogènes
//! `(w·x, w·y, w·z, w)` pour les formes rationnelles. Une surface s'évalue en appliquant
//! l'algorithme dans la direction `v` sur les `p + 1` rangées utiles, puis dans la
//! direction `u` sur les points obtenus. Les projections (point → paramètre) partent
//! d'un échantillonnage grossier puis raffinent par Gauss-Newton, dérivées par
//! différences finies.

use kernel_api::gustave_math::{Point3, Vec3};

type H = [f64; 4];

/// Maximum number of control points accepted per curve or surface.
pub const MAX_CONTROL_POINTS: usize = 1 << 20;

fn lerp(a: H, b: H, t: f64) -> H {
    [
        a[0] + (b[0] - a[0]) * t,
        a[1] + (b[1] - a[1]) * t,
        a[2] + (b[2] - a[2]) * t,
        a[3] + (b[3] - a[3]) * t,
    ]
}

fn project(h: H) -> Point3 {
    if h[3].abs() < 1e-300 {
        Point3::new(h[0], h[1], h[2])
    } else {
        Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3])
    }
}

/// Knot span index `k` with `knots[k] <= t < knots[k + 1]`, restricted to
/// `degree <= k < n` (`n` = number of control points).
fn find_span(knots: &[f64], degree: usize, n: usize, t: f64) -> usize {
    if t >= knots[n] {
        let mut k = n - 1;
        while k > degree && knots[k] >= knots[n] {
            k -= 1;
        }
        return k;
    }
    if t <= knots[degree] {
        let mut k = degree;
        while k + 1 < n && knots[k + 1] <= knots[degree] {
            k += 1;
        }
        return k;
    }
    let (mut lo, mut hi) = (degree, n);
    while hi - lo > 1 {
        let mid = (lo + hi) / 2;
        if knots[mid] <= t { lo = mid } else { hi = mid }
    }
    lo
}

/// de Boor's algorithm on the `degree + 1` control points `d` of span `k`.
fn de_boor(degree: usize, knots: &[f64], k: usize, t: f64, d: &mut [H]) -> H {
    for r in 1..=degree {
        for j in (r..=degree).rev() {
            let i = j + k - degree;
            let denom = knots[i + degree + 1 - r] - knots[i];
            let a = if denom.abs() < 1e-300 {
                0.0
            } else {
                (t - knots[i]) / denom
            };
            d[j] = lerp(d[j - 1], d[j], a);
        }
    }
    d[degree]
}

/// Expands STEP-style (distinct knots + multiplicities) knot vectors.
pub fn expand_knots(knots: &[f64], mults: &[i64]) -> Result<Vec<f64>, String> {
    if knots.len() != mults.len() {
        return Err("knot and multiplicity lists differ in length".into());
    }
    let mut out = Vec::new();
    for (&k, &m) in knots.iter().zip(mults) {
        if !(1..=64).contains(&m) || !k.is_finite() {
            return Err(format!("invalid knot {k} with multiplicity {m}"));
        }
        for _ in 0..m {
            out.push(k);
        }
        if out.len() > MAX_CONTROL_POINTS + 64 {
            return Err("too many knots".into());
        }
    }
    Ok(out)
}

fn check_knots(knots: &[f64], degree: usize, n: usize) -> Result<(), String> {
    if degree == 0 || degree > 32 {
        return Err(format!("unsupported degree {degree}"));
    }
    if n < degree + 1 {
        return Err(format!(
            "{n} control points are too few for degree {degree}"
        ));
    }
    if knots.len() != n + degree + 1 {
        return Err(format!(
            "{} knots for {n} control points of degree {degree} (expected {})",
            knots.len(),
            n + degree + 1
        ));
    }
    if knots.windows(2).any(|w| w[1] < w[0] || !w[0].is_finite()) {
        return Err("knots are not non-decreasing".into());
    }
    if knots[n] <= knots[degree] {
        return Err("empty parameter domain".into());
    }
    Ok(())
}

fn homogeneous(points: &[Point3], weights: Option<&[f64]>) -> Result<Vec<H>, String> {
    if let Some(w) = weights {
        if w.len() != points.len() {
            return Err("weight count differs from control point count".into());
        }
        if w.iter().any(|x| !(x.is_finite() && *x > 0.0)) {
            return Err("weights must be positive".into());
        }
    }
    Ok(points
        .iter()
        .enumerate()
        .map(|(i, p)| {
            let w = weights.map_or(1.0, |w| w[i]);
            [p.x * w, p.y * w, p.z * w, w]
        })
        .collect())
}

/// A NURBS curve.
#[derive(Debug, Clone, PartialEq)]
pub struct NurbsCurve {
    degree: usize,
    knots: Vec<f64>,
    ctrl: Vec<H>,
}

impl NurbsCurve {
    /// Builds a curve from control points, optional weights and a full knot vector.
    pub fn new(
        degree: usize,
        points: &[Point3],
        weights: Option<&[f64]>,
        knots: Vec<f64>,
    ) -> Result<Self, String> {
        if points.len() > MAX_CONTROL_POINTS {
            return Err("too many control points".into());
        }
        check_knots(&knots, degree, points.len())?;
        Ok(Self {
            degree,
            knots,
            ctrl: homogeneous(points, weights)?,
        })
    }

    /// Parameter domain.
    pub fn domain(&self) -> (f64, f64) {
        (self.knots[self.degree], self.knots[self.ctrl.len()])
    }

    /// Distinct knots inside the domain (span boundaries).
    pub fn breakpoints(&self) -> Vec<f64> {
        let (a, b) = self.domain();
        let mut v: Vec<f64> = self
            .knots
            .iter()
            .copied()
            .filter(|&k| k >= a && k <= b)
            .collect();
        v.dedup();
        v
    }

    /// Degree.
    pub fn degree(&self) -> usize {
        self.degree
    }

    /// Point at parameter `t` (clamped to the domain).
    pub fn eval(&self, t: f64) -> Point3 {
        let (a, b) = self.domain();
        let t = t.clamp(a, b);
        let n = self.ctrl.len();
        let k = find_span(&self.knots, self.degree, n, t);
        let mut d: Vec<H> = self.ctrl[k - self.degree..=k].to_vec();
        project(de_boor(self.degree, &self.knots, k, t, &mut d))
    }

    /// Parameter of the point of the curve closest to `p`.
    pub fn closest_param(&self, p: Point3) -> f64 {
        let (a, b) = self.domain();
        let samples = (self.ctrl.len() * 8).clamp(16, 4096);
        let mut best = (f64::INFINITY, a);
        for i in 0..=samples {
            let t = a + (b - a) * i as f64 / samples as f64;
            let d = (self.eval(t) - p).length_squared();
            if d < best.0 {
                best = (d, t);
            }
        }
        let mut t = best.1;
        let h = (b - a) * 1e-7;
        for _ in 0..30 {
            let c = self.eval(t);
            let d1 = (self.eval((t + h).min(b)) - self.eval((t - h).max(a))) / (2.0 * h);
            let r = c - p;
            let f = r.dot(d1);
            // Gauss-Newton step (second derivative neglected: robust near the solution).
            let df = d1.dot(d1);
            if df.abs() < 1e-300 {
                break;
            }
            let step = f / df;
            let nt = (t - step).clamp(a, b);
            if (nt - t).abs() < 1e-14 * (b - a) {
                t = nt;
                break;
            }
            t = nt;
        }
        if (self.eval(t) - p).length_squared() <= best.0 {
            t
        } else {
            best.1
        }
    }
}

/// A NURBS surface; control points are indexed `[i][j]` with `i` along `u`.
#[derive(Debug, Clone, PartialEq)]
pub struct NurbsSurface {
    pu: usize,
    pv: usize,
    ku: Vec<f64>,
    kv: Vec<f64>,
    nu: usize,
    nv: usize,
    ctrl: Vec<H>,
    grid: Vec<(f64, f64, Point3)>,
}

impl NurbsSurface {
    /// Builds a surface from a grid of control points (`points[i][j]`, `i` along `u`),
    /// optional weights with the same layout and full knot vectors.
    pub fn new(
        pu: usize,
        pv: usize,
        points: &[Vec<Point3>],
        weights: Option<&[Vec<f64>]>,
        ku: Vec<f64>,
        kv: Vec<f64>,
    ) -> Result<Self, String> {
        let nu = points.len();
        let nv = points.first().map_or(0, Vec::len);
        if nu.saturating_mul(nv) > MAX_CONTROL_POINTS {
            return Err("too many control points".into());
        }
        if points.iter().any(|r| r.len() != nv) {
            return Err("control point rows differ in length".into());
        }
        check_knots(&ku, pu, nu).map_err(|e| format!("u: {e}"))?;
        check_knots(&kv, pv, nv).map_err(|e| format!("v: {e}"))?;
        let flat: Vec<Point3> = points.iter().flatten().copied().collect();
        let wflat: Option<Vec<f64>> = match weights {
            Some(w) => {
                if w.len() != nu || w.iter().any(|r| r.len() != nv) {
                    return Err("weight grid differs from the control grid".into());
                }
                Some(w.iter().flatten().copied().collect())
            }
            None => None,
        };
        let mut s = Self {
            pu,
            pv,
            ku,
            kv,
            nu,
            nv,
            ctrl: homogeneous(&flat, wflat.as_deref())?,
            grid: Vec::new(),
        };
        let ((u0, u1), (v0, v1)) = s.domain();
        let (gu, gv) = ((nu * 3).clamp(8, 64), (nv * 3).clamp(8, 64));
        for i in 0..=gu {
            for j in 0..=gv {
                let u = u0 + (u1 - u0) * i as f64 / gu as f64;
                let v = v0 + (v1 - v0) * j as f64 / gv as f64;
                s.grid.push((u, v, s.eval(u, v)));
            }
        }
        Ok(s)
    }

    /// Parameter domain `((u0, u1), (v0, v1))`.
    pub fn domain(&self) -> ((f64, f64), (f64, f64)) {
        (
            (self.ku[self.pu], self.ku[self.nu]),
            (self.kv[self.pv], self.kv[self.nv]),
        )
    }

    /// Point at `(u, v)` (clamped to the domain).
    pub fn eval(&self, u: f64, v: f64) -> Point3 {
        let ((u0, u1), (v0, v1)) = self.domain();
        let (u, v) = (u.clamp(u0, u1), v.clamp(v0, v1));
        let su = find_span(&self.ku, self.pu, self.nu, u);
        let sv = find_span(&self.kv, self.pv, self.nv, v);
        let mut col: Vec<H> = Vec::with_capacity(self.pu + 1);
        let mut row: Vec<H> = vec![[0.0; 4]; self.pv + 1];
        for i in su - self.pu..=su {
            let base = i * self.nv;
            row.copy_from_slice(&self.ctrl[base + sv - self.pv..=base + sv]);
            col.push(de_boor(self.pv, &self.kv, sv, v, &mut row));
        }
        project(de_boor(self.pu, &self.ku, su, u, &mut col))
    }

    /// Parameters of the point closest to `p`, starting from `hint` when given.
    pub fn closest_params(&self, p: Point3, hint: Option<(f64, f64)>) -> (f64, f64) {
        let refine = |start: (f64, f64)| -> ((f64, f64), f64) {
            let ((u0, u1), (v0, v1)) = self.domain();
            let (hu, hv) = ((u1 - u0) * 1e-7, (v1 - v0) * 1e-7);
            let (mut u, mut v) = start;
            for _ in 0..40 {
                let s = self.eval(u, v);
                let su: Vec3 =
                    (self.eval((u + hu).min(u1), v) - self.eval((u - hu).max(u0), v)) / (2.0 * hu);
                let sv: Vec3 =
                    (self.eval(u, (v + hv).min(v1)) - self.eval(u, (v - hv).max(v0))) / (2.0 * hv);
                let r = s - p;
                let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
                let (f, g) = (r.dot(su), r.dot(sv));
                let det = a * c - b * b;
                if det.abs() < 1e-300 {
                    break;
                }
                let du = (c * f - b * g) / det;
                let dv = (a * g - b * f) / det;
                let nu = (u - du).clamp(u0, u1);
                let nv = (v - dv).clamp(v0, v1);
                let done = (nu - u).abs() < 1e-13 * (u1 - u0) && (nv - v).abs() < 1e-13 * (v1 - v0);
                u = nu;
                v = nv;
                if done {
                    break;
                }
            }
            ((u, v), (self.eval(u, v) - p).length())
        };
        let from_grid = || {
            let mut best = (f64::INFINITY, (0.0, 0.0));
            for &(u, v, q) in &self.grid {
                let d = (q - p).length_squared();
                if d < best.0 {
                    best = (d, (u, v));
                }
            }
            refine(best.1)
        };
        match hint {
            Some(h) => {
                let (uv, d) = refine(h);
                let scale = self
                    .grid
                    .first()
                    .zip(self.grid.last())
                    .map_or(1.0, |(a, b)| (b.2 - a.2).length().max(1e-9));
                if d <= 1e-6 * scale {
                    uv
                } else {
                    let (uv2, d2) = from_grid();
                    if d2 < d { uv2 } else { uv }
                }
            }
            None => from_grid().0,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quadratic_rational_quarter_circle_is_exact() {
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let c = NurbsCurve::new(
            2,
            &[
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
            ],
            Some(&[1.0, w, 1.0]),
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        )
        .expect("curve");
        for i in 0..=20 {
            let p = c.eval(i as f64 / 20.0);
            assert!((p.to_vec().length() - 1.0).abs() < 1e-12, "{p:?}");
        }
        let t = c.closest_param(Point3::new(0.5f64.sqrt(), 0.5f64.sqrt(), 0.0));
        assert!((t - 0.5).abs() < 1e-6, "{t}");
    }

    #[test]
    fn cubic_bspline_matches_bernstein_on_one_span() {
        let pts = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 2.0, 0.0),
            Point3::new(3.0, 2.0, 1.0),
            Point3::new(4.0, 0.0, 0.0),
        ];
        let c = NurbsCurve::new(3, &pts, None, vec![0., 0., 0., 0., 1., 1., 1., 1.]).expect("c");
        let t: f64 = 0.3;
        let b = [
            (1.0 - t).powi(3),
            3.0 * t * (1.0 - t).powi(2),
            3.0 * t * t * (1.0 - t),
            t.powi(3),
        ];
        let mut e = Vec3::ZERO;
        for (k, p) in pts.iter().enumerate() {
            e += p.to_vec() * b[k];
        }
        assert!((c.eval(t).to_vec() - e).length() < 1e-12);
    }

    #[test]
    fn bilinear_surface_and_projection() {
        let s = NurbsSurface::new(
            1,
            1,
            &[
                vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 2.0, 0.0)],
                vec![Point3::new(4.0, 0.0, 0.0), Point3::new(4.0, 2.0, 1.0)],
            ],
            None,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
        )
        .expect("surface");
        let p = s.eval(0.25, 0.5);
        assert!((p.x - 1.0).abs() < 1e-12 && (p.y - 1.0).abs() < 1e-12);
        let (u, v) = s.closest_params(p, None);
        assert!((u - 0.25).abs() < 1e-7 && (v - 0.5).abs() < 1e-7, "{u} {v}");
        assert!(NurbsSurface::new(1, 1, &[vec![Point3::ORIGIN]], None, vec![], vec![]).is_err());
    }
}
