//! Rough timings of the polyhedral backend (run in release mode):
//!
//! ```text
//! cargo run --release -p kernel-mesh --example perf
//! ```

use kernel_api::gustave_geom::{Arc2, Curve2, Line2};
use kernel_api::gustave_math::{Point2, Point3, Tolerance, Transform3, Vec3};
use kernel_api::{Axis, BooleanKind, ExtrudeParams, Kernel, Profile, RevolveParams};
use kernel_mesh::{MeshKernel, MeshKernelOptions, MeshSolid};
use std::error::Error;
use std::f64::consts::{PI, TAU};
use std::time::Instant;

fn star(n: usize) -> Vec<Point2> {
    (0..n)
        .map(|i| {
            let a = TAU * i as f64 / n as f64;
            let r = if i % 2 == 0 {
                100.0
            } else {
                70.0 + 20.0 * (7.0 * a).sin()
            };
            Point2::new(r * a.cos(), r * a.sin())
        })
        .collect()
}

fn sphere(k: &MeshKernel, c: Point3, r: f64, name: &str) -> Result<MeshSolid, Box<dyn Error>> {
    let frame = Transform3::from_frame(c, Vec3::X, Vec3::Z).ok_or("frame")?;
    let arc = Curve2::Arc(Arc2 {
        center: Point2::ORIGIN,
        radius: r,
        start_angle: -PI / 2.0,
        end_angle: PI / 2.0,
    });
    let dia = Curve2::Line(Line2 {
        start: Point2::new(0.0, r),
        end: Point2::new(0.0, -r),
    });
    let p = Profile::from_chains(frame, vec![arc, dia], vec![], &Tolerance::default())?;
    Ok(k.revolve(
        &p,
        &RevolveParams {
            feature: name.into(),
            axis: Axis::new(c, Vec3::Z),
            angle: TAU,
        },
    )?
    .shape)
}

fn main() -> Result<(), Box<dyn Error>> {
    let k = MeshKernel::new();
    // Extrusion of a 1000-segment non-convex profile.
    let curves = kernel_api::polygon_curves(&star(1000));
    let t = Instant::now();
    let p = Profile::from_chains(Transform3::IDENTITY, curves, vec![], &Tolerance::default())?;
    let tv = t.elapsed();
    let t = Instant::now();
    let e = k.extrude(&p, &ExtrudeParams::new("E", 10.0))?;
    let te = t.elapsed();
    println!(
        "profile validation, 1000 segments : {:>8.2} ms",
        tv.as_secs_f64() * 1e3
    );
    println!(
        "extrude, 1000 segments            : {:>8.2} ms ({} triangles, closed: {})",
        te.as_secs_f64() * 1e3,
        e.shape.mesh().triangle_count(),
        e.shape.mesh().is_closed()
    );

    // Booleans of two ~10k-triangle spheres.
    let coarse = MeshKernel::with_options(MeshKernelOptions {
        chordal_tolerance: 0.0095,
        ..MeshKernelOptions::default()
    });
    let a = sphere(&coarse, Point3::ORIGIN, 10.0, "A")?;
    let b = sphere(&coarse, Point3::new(7.0, 3.0, 2.0), 10.0, "B")?;
    println!(
        "sphere meshes                     : {} and {} triangles",
        a.mesh().triangle_count(),
        b.mesh().triangle_count()
    );
    println!(
        "sphere volumes                    : {:.4} {:.4}",
        a.mesh().volume(),
        b.mesh().volume()
    );
    for kind in [
        BooleanKind::Union,
        BooleanKind::Difference,
        BooleanKind::Intersection,
    ] {
        let t = Instant::now();
        let r = coarse.boolean(&a, &b, kind, "B")?;
        let dt = t.elapsed();
        println!(
            "boolean {:<13}             : {:>8.2} ms ({} triangles, valid: {}, volume {:.4})",
            format!("{kind:?}"),
            dt.as_secs_f64() * 1e3,
            r.shape.mesh().triangle_count(),
            coarse.check(&r.shape).is_valid(),
            r.shape.mesh().volume()
        );
    }

    // Fillet / chamfer of the 12 edges of a 20 × 30 × 40 box.
    let bp = Profile::rectangle(Transform3::IDENTITY, 0.0, 0.0, 20.0, 30.0)?;
    let bx = k.extrude(&bp, &ExtrudeParams::new("Box", 40.0))?.shape;
    let edges: Vec<kernel_api::EdgeId> = k.edges(&bx)?.into_iter().map(|e| e.id).collect();
    let t = Instant::now();
    let f = k.fillet_edges(&bx, &kernel_api::FilletParams::new("F", edges.clone(), 4.0))?;
    println!(
        "fillet 12 box edges, r = 4        : {:>8.2} ms ({} triangles, valid: {})",
        t.elapsed().as_secs_f64() * 1e3,
        f.shape.mesh().triangle_count(),
        k.check(&f.shape).is_valid()
    );
    let t = Instant::now();
    let c = k.chamfer_edges(&bx, &kernel_api::ChamferParams::equal("C", edges, 2.0))?;
    println!(
        "chamfer 12 box edges, d = 2       : {:>8.2} ms (valid: {})",
        t.elapsed().as_secs_f64() * 1e3,
        k.check(&c.shape).is_valid()
    );
    Ok(())
}
