//! Curves and surfaces read from STEP files (evaluation, inversion, sampling).
//!
//! Conventions (français) : les paramétrages suivent les définitions publiques des
//! surfaces élémentaires d'ISO 10303-42, exprimées dans le repère local
//! `(x, y, z)` d'un AXIS2_PLACEMENT_3D :
//! - plan : `O + u·x + v·y` ;
//! - cylindre de rayon `r` : `O + r(cos u·x + sin u·y) + v·z` ;
//! - cône (rayon `r` à `v = 0`, demi-angle `α`) : `O + (r + v·tan α)(cos u·x + sin u·y) + v·z` ;
//! - sphère : `O + r cos v (cos u·x + sin u·y) + r sin v·z` ;
//! - tore : `O + (R + r cos v)(cos u·x + sin u·y) + r sin v·z`.
//!
//! La normale naturelle `∂S/∂u × ∂S/∂v` est sortante pour ces surfaces ; le drapeau
//! `same_sense` d'une face indique si la normale de la face lui est égale.

use crate::nurbs::{NurbsCurve, NurbsSurface};
use kernel_api::gustave_math::{Point3, Transform3, Vec3};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

/// An orthonormal right-handed frame.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Frame {
    /// Origin.
    pub o: Point3,
    /// Local x axis (ref_direction).
    pub x: Vec3,
    /// Local y axis.
    pub y: Vec3,
    /// Local z axis (axis).
    pub z: Vec3,
}

impl Frame {
    /// World frame.
    pub const WORLD: Frame = Frame {
        o: Point3::ORIGIN,
        x: Vec3::X,
        y: Vec3::Y,
        z: Vec3::Z,
    };

    /// Frame from an origin, an axis and an approximate reference direction (both
    /// optional, defaulting to Z and X; the reference is orthogonalised).
    pub fn new(o: Point3, axis: Option<Vec3>, reference: Option<Vec3>) -> Self {
        let z = axis.and_then(Vec3::normalized).unwrap_or(Vec3::Z);
        let r = reference.unwrap_or(Vec3::X);
        let x = (r - z * r.dot(z))
            .normalized()
            .or_else(|| {
                let a = if z.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
                (a - z * a.dot(z)).normalized()
            })
            .unwrap_or(Vec3::X);
        let y = z.cross(x);
        Self { o, x, y, z }
    }

    /// World point of local coordinates.
    pub fn at(&self, a: f64, b: f64, c: f64) -> Point3 {
        self.o + self.x * a + self.y * b + self.z * c
    }

    /// Local coordinates of a world point.
    pub fn local(&self, p: Point3) -> (f64, f64, f64) {
        let d = p - self.o;
        (d.dot(self.x), d.dot(self.y), d.dot(self.z))
    }

    /// Local → world transform.
    pub fn to_world(&self) -> Transform3 {
        Transform3 {
            m: [
                [self.x.x, self.y.x, self.z.x, self.o.x],
                [self.x.y, self.y.y, self.z.y, self.o.y],
                [self.x.z, self.y.z, self.z.z, self.o.z],
            ],
        }
    }

    /// Same frame with its origin scaled by `s` (unit conversion).
    pub fn scaled(&self, s: f64) -> Self {
        Self {
            o: Point3::from(self.o.to_vec() * s),
            ..*self
        }
    }
}

/// Sampling tolerances of [`Curve::sample`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SampleTolerance {
    /// Maximum distance between the polyline and the curve.
    pub chordal: f64,
    /// Maximum angle subtended by one segment of a circle or ellipse (radians).
    pub angular: f64,
    /// Maximum number of points of one polyline.
    pub max_points: usize,
}

/// A curve used as edge geometry.
#[derive(Debug, Clone, PartialEq)]
pub enum Curve {
    /// Straight line through `origin` along `dir`.
    Line {
        /// A point.
        origin: Point3,
        /// Direction (unit).
        dir: Vec3,
    },
    /// Circle in the frame's xy plane.
    Circle {
        /// Placement.
        frame: Frame,
        /// Radius.
        radius: f64,
    },
    /// Ellipse with semi-axes along the frame's x and y.
    Ellipse {
        /// Placement.
        frame: Frame,
        /// Semi-axis along x.
        a: f64,
        /// Semi-axis along y.
        b: f64,
    },
    /// B-spline curve.
    Nurbs(NurbsCurve),
    /// Polyline.
    Polyline(Vec<Point3>),
}

fn wrap_angle_near(a: f64, reference: f64) -> f64 {
    let mut x = a;
    while x - reference > PI {
        x -= TAU;
    }
    while reference - x > PI {
        x += TAU;
    }
    x
}

impl Curve {
    /// Samples the curve between two points lying on it, from `start` to `end`.
    /// `forward` tells whether this follows the curve's parametric direction;
    /// `closed` means the edge is a full loop (`start == end`). The first and last
    /// returned points are exactly `start` and `end`.
    pub fn sample(
        &self,
        start: Point3,
        end: Point3,
        forward: bool,
        closed: bool,
        tol: &SampleTolerance,
    ) -> Result<Vec<Point3>, String> {
        let SampleTolerance {
            chordal,
            angular,
            max_points,
        } = *tol;
        let arc_steps = |radius: f64, sweep: f64| -> usize {
            let r = radius.abs().max(1e-12);
            let by_chord = if chordal < r {
                2.0 * (1.0 - chordal / r).acos()
            } else {
                PI
            };
            let step = by_chord.min(angular).max(1e-4);
            ((sweep.abs() / step).ceil() as usize).clamp(1, max_points)
        };
        let mut pts = vec![start];
        match self {
            Curve::Line { .. } => {
                if closed {
                    return Err("a closed edge cannot lie on a line".into());
                }
            }
            Curve::Polyline(v) => {
                if v.len() < 2 {
                    return Err("polyline with fewer than 2 points".into());
                }
                let inner: Vec<Point3> = if forward {
                    v[1..v.len() - 1].to_vec()
                } else {
                    v[1..v.len() - 1].iter().rev().copied().collect()
                };
                pts.extend(inner);
            }
            Curve::Circle { frame, radius }
            | Curve::Ellipse {
                frame, a: radius, ..
            } => {
                let (ra, rb) = match self {
                    Curve::Ellipse { a, b, .. } => (*a, *b),
                    _ => (*radius, *radius),
                };
                let param = |p: Point3| {
                    let (x, y, _) = frame.local(p);
                    (y / rb).atan2(x / ra)
                };
                let t0 = param(start);
                let mut t1 = param(end);
                if forward {
                    if closed {
                        t1 = t0 + TAU;
                    } else {
                        while t1 <= t0 + 1e-12 {
                            t1 += TAU;
                        }
                        while t1 > t0 + TAU {
                            t1 -= TAU;
                        }
                    }
                } else if closed {
                    t1 = t0 - TAU;
                } else {
                    while t1 >= t0 - 1e-12 {
                        t1 -= TAU;
                    }
                    while t1 < t0 - TAU {
                        t1 += TAU;
                    }
                }
                let n = arc_steps(ra.max(rb), t1 - t0);
                for i in 1..n {
                    let t = t0 + (t1 - t0) * i as f64 / n as f64;
                    pts.push(frame.at(ra * t.cos(), rb * t.sin(), 0.0));
                }
            }
            Curve::Nurbs(c) => {
                let (a, b) = c.domain();
                let (t0, t1) = if closed {
                    if forward { (a, b) } else { (b, a) }
                } else {
                    let mut t0 = c.closest_param(start);
                    let mut t1 = c.closest_param(end);
                    // Snap to the domain ends when the vertex lies there (periodic
                    // curves whose seam is at the vertex).
                    if forward && t1 <= t0 {
                        if (c.eval(b) - end).length() <= (c.eval(t1) - end).length() + chordal {
                            t1 = b;
                        }
                        if t1 <= t0 && (c.eval(a) - start).length() <= chordal {
                            t0 = a;
                        }
                    } else if !forward && t1 >= t0 {
                        if (c.eval(a) - end).length() <= (c.eval(t1) - end).length() + chordal {
                            t1 = a;
                        }
                        if t1 >= t0 && (c.eval(b) - start).length() <= chordal {
                            t0 = b;
                        }
                    }
                    (t0, t1)
                };
                let (lo, hi) = (t0.min(t1), t0.max(t1));
                let mut ts: Vec<f64> = vec![lo];
                for k in c.breakpoints() {
                    if k > lo && k < hi {
                        ts.push(k);
                    }
                }
                ts.push(hi);
                // Uniform pre-split of each span, then adaptive midpoint refinement.
                let mut params = vec![lo];
                for w in ts.windows(2) {
                    let m = 2 * c.degree();
                    for i in 1..=m {
                        params.push(w[0] + (w[1] - w[0]) * i as f64 / m as f64);
                    }
                }
                let mut out = vec![params[0]];
                for w in params.windows(2) {
                    let mut stack = vec![(w[0], w[1], 0u32)];
                    let mut seg = Vec::new();
                    while let Some((x, y, depth)) = stack.pop() {
                        let pm = c.eval(0.5 * (x + y));
                        let chord = c.eval(x).midpoint(c.eval(y));
                        if depth < 14 && (pm - chord).length() > chordal {
                            stack.push((0.5 * (x + y), y, depth + 1));
                            stack.push((x, 0.5 * (x + y), depth + 1));
                        } else {
                            seg.push(y);
                        }
                        if out.len() + seg.len() > max_points {
                            return Err("curve needs too many points".into());
                        }
                    }
                    out.extend(seg);
                }
                if t0 > t1 {
                    out.reverse();
                }
                for &t in &out[1..out.len() - 1] {
                    pts.push(c.eval(t));
                }
            }
        }
        pts.push(end);
        Ok(pts)
    }
}

/// A surface used as face geometry.
#[derive(Debug, Clone, PartialEq)]
pub enum Surface {
    /// Plane (local xy).
    Plane(Frame),
    /// Cylinder about local z.
    Cylinder {
        /// Placement.
        frame: Frame,
        /// Radius.
        radius: f64,
    },
    /// Cone about local z.
    Cone {
        /// Placement.
        frame: Frame,
        /// Radius at `v = 0`.
        radius: f64,
        /// Tangent of the semi-angle.
        tan: f64,
    },
    /// Sphere.
    Sphere {
        /// Placement (centre).
        frame: Frame,
        /// Radius.
        radius: f64,
    },
    /// Torus about local z.
    Torus {
        /// Placement.
        frame: Frame,
        /// Major radius.
        major: f64,
        /// Minor radius.
        minor: f64,
    },
    /// B-spline surface.
    Nurbs(Box<NurbsSurface>),
}

impl Surface {
    /// Point at `(u, v)`.
    pub fn eval(&self, u: f64, v: f64) -> Point3 {
        match self {
            Surface::Plane(f) => f.at(u, v, 0.0),
            Surface::Cylinder { frame, radius } => frame.at(radius * u.cos(), radius * u.sin(), v),
            Surface::Cone { frame, radius, tan } => {
                let r = radius + v * tan;
                frame.at(r * u.cos(), r * u.sin(), v)
            }
            Surface::Sphere { frame, radius } => {
                if (v.abs() - FRAC_PI_2).abs() < 1e-15 {
                    return frame.at(0.0, 0.0, radius * v.signum());
                }
                let c = radius * v.cos();
                frame.at(c * u.cos(), c * u.sin(), radius * v.sin())
            }
            Surface::Torus {
                frame,
                major,
                minor,
            } => {
                let c = major + minor * v.cos();
                frame.at(c * u.cos(), c * u.sin(), minor * v.sin())
            }
            Surface::Nurbs(s) => s.eval(u, v),
        }
    }

    /// Periods in `u` and `v` (`None` = not periodic).
    pub fn periods(&self) -> (Option<f64>, Option<f64>) {
        match self {
            Surface::Plane(_) | Surface::Nurbs(_) => (None, None),
            Surface::Cylinder { .. } | Surface::Cone { .. } | Surface::Sphere { .. } => {
                (Some(TAU), None)
            }
            Surface::Torus { .. } => (Some(TAU), Some(TAU)),
        }
    }

    /// `v` of the singular points (poles where `u` is undefined), if any.
    pub fn poles(&self) -> Vec<f64> {
        match self {
            Surface::Sphere { .. } => vec![-FRAC_PI_2, FRAC_PI_2],
            Surface::Cone { radius, tan, .. } if tan.abs() > 1e-12 => vec![-radius / tan],
            _ => Vec::new(),
        }
    }

    /// `true` if `p` is (within `tol`) a point where `u` is undefined.
    pub fn is_pole(&self, p: Point3, tol: f64) -> bool {
        match self {
            Surface::Sphere { frame, .. } | Surface::Cone { frame, .. } => {
                let (x, y, _) = frame.local(p);
                (x * x + y * y).sqrt() <= tol
            }
            _ => false,
        }
    }

    /// Parameters of (the point closest to) `p`; `hint` is a nearby parameter pair
    /// (used for B-splines, and to pick `u` on the axis of revolution surfaces).
    pub fn invert(&self, p: Point3, hint: Option<(f64, f64)>) -> (f64, f64) {
        match self {
            Surface::Plane(f) => {
                let (x, y, _) = f.local(p);
                (x, y)
            }
            Surface::Cylinder { frame, .. } => {
                let (x, y, z) = frame.local(p);
                (y.atan2(x), z)
            }
            Surface::Cone { frame, radius, tan } => {
                let (x, y, z) = frame.local(p);
                // Closest point on the generatrix in the (ρ, z) half-plane.
                let rho = (x * x + y * y).sqrt();
                let u = if rho > 1e-300 {
                    y.atan2(x)
                } else {
                    hint.map_or(0.0, |h| h.0)
                };
                let d = (tan * tan + 1.0).sqrt();
                let v = ((rho - radius) * tan + z) / (d * d);
                (u, v)
            }
            Surface::Sphere { frame, .. } => {
                let (x, y, z) = frame.local(p);
                let rho = (x * x + y * y).sqrt();
                let u = if rho > 1e-300 {
                    y.atan2(x)
                } else {
                    hint.map_or(0.0, |h| h.0)
                };
                (u, z.atan2(rho))
            }
            Surface::Torus { frame, major, .. } => {
                let (x, y, z) = frame.local(p);
                let rho = (x * x + y * y).sqrt();
                (y.atan2(x), z.atan2(rho - major))
            }
            Surface::Nurbs(s) => s.closest_params(p, hint),
        }
    }

    /// Unwraps `(u, v)` periodic coordinates to be close to `reference`.
    pub fn unwrap_near(&self, uv: (f64, f64), reference: (f64, f64)) -> (f64, f64) {
        let (pu, pv) = self.periods();
        let u = if pu.is_some() {
            wrap_angle_near(uv.0, reference.0)
        } else {
            uv.0
        };
        let v = if pv.is_some() {
            wrap_angle_near(uv.1, reference.1)
        } else {
            uv.1
        };
        (u, v)
    }
}
