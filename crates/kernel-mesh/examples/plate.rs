//! Builds a 100 × 50 × 10 mm plate with four Ø8 holes, subtracts a slot, prints the
//! mass properties and writes `plate.stl`, `plate.glb`, `plate.3mf` and `plate.obj`.
//!
//! ```text
//! cargo run --release -p kernel-mesh --example plate -- <output-dir>
//! ```

use kernel_api::gustave_geom::{Arc2, Circle2, Curve2, Line2};
use kernel_api::gustave_math::{Point2, Tolerance, Transform3, Vec3};
use kernel_api::io::{GlbOptions, write_3mf, write_glb, write_obj, write_stl_binary};
use kernel_api::{BooleanKind, ExtrudeParams, Kernel, Profile, TessellationTolerance};
use kernel_mesh::MeshKernel;
use std::error::Error;
use std::f64::consts::FRAC_PI_2;
use std::fs::File;
use std::io::BufWriter;
use std::path::PathBuf;
use std::time::Instant;

fn main() -> Result<(), Box<dyn Error>> {
    let out = PathBuf::from(std::env::args().nth(1).unwrap_or_else(|| {
        std::env::temp_dir()
            .join("gustave-plate")
            .display()
            .to_string()
    }));
    std::fs::create_dir_all(&out)?;
    let t0 = Instant::now();
    let kernel = MeshKernel::new();
    let tol = Tolerance::default();

    // Sketch: outer rectangle and four holes, given as an unordered curve set.
    let mut curves = kernel_api::polygon_curves(&[
        Point2::new(0.0, 0.0),
        Point2::new(100.0, 0.0),
        Point2::new(100.0, 50.0),
        Point2::new(0.0, 50.0),
    ]);
    for (x, y) in [(10.0, 10.0), (90.0, 10.0), (90.0, 40.0), (10.0, 40.0)] {
        curves.push(Curve2::Circle(Circle2 {
            center: Point2::new(x, y),
            radius: 4.0,
        }));
    }
    let profiles = Profile::from_curves(Transform3::IDENTITY, &curves, &tol)?;
    let plate = kernel.extrude(&profiles[0], &ExtrudeParams::new("Plate", 10.0))?;

    // Slot: stadium 40 × 10 centred on the plate, cut through.
    let (cx, cy, half, r) = (50.0, 25.0, 15.0, 5.0);
    let slot_curves = vec![
        Curve2::Line(Line2 {
            start: Point2::new(cx - half, cy - r),
            end: Point2::new(cx + half, cy - r),
        }),
        Curve2::Arc(Arc2 {
            center: Point2::new(cx + half, cy),
            radius: r,
            start_angle: -FRAC_PI_2,
            end_angle: FRAC_PI_2,
        }),
        Curve2::Line(Line2 {
            start: Point2::new(cx + half, cy + r),
            end: Point2::new(cx - half, cy + r),
        }),
        Curve2::Arc(Arc2 {
            center: Point2::new(cx - half, cy),
            radius: r,
            start_angle: FRAC_PI_2,
            end_angle: 3.0 * FRAC_PI_2,
        }),
    ];
    let slot_frame = Transform3::translation(Vec3::new(0.0, 0.0, -1.0));
    let slot_profile = Profile::from_chains(slot_frame, slot_curves, vec![], &tol)?;
    let slot = kernel.extrude(&slot_profile, &ExtrudeParams::new("Slot", 12.0))?;
    let part = kernel.boolean(&plate.shape, &slot.shape, BooleanKind::Difference, "Cut")?;
    let elapsed = t0.elapsed();

    let report = kernel.check(&part.shape);
    let mp = kernel.mass_properties(&part.shape, 2.7e-6)?; // aluminium, kg/mm³
    let mesh = kernel.tessellate(&part.shape, &TessellationTolerance::default())?;
    println!("Plate 100 × 50 × 10 mm, 4 × Ø8 holes, 40 × 10 slot (aluminium)");
    println!("  build time      : {:.1} ms", elapsed.as_secs_f64() * 1e3);
    println!("  valid           : {}", report.is_valid());
    println!("  triangles       : {}", mesh.triangle_count());
    println!("  faces           : {}", mesh.faces.len());
    println!("  volume          : {:.3} mm³", mp.volume);
    println!("  area            : {:.3} mm²", mp.area);
    println!("  mass            : {:.6} kg", mp.mass);
    println!(
        "  centroid        : ({:.4}, {:.4}, {:.4}) mm",
        mp.centroid.x, mp.centroid.y, mp.centroid.z
    );
    println!("  inertia (kg·mm²) about centroid:");
    for row in mp.inertia {
        println!("    [{:>12.4} {:>12.4} {:>12.4}]", row[0], row[1], row[2]);
    }
    let exact = 100.0 * 50.0 * 10.0
        - 4.0 * std::f64::consts::PI * 16.0 * 10.0
        - (30.0 * 10.0 + std::f64::consts::PI * 25.0) * 10.0;
    println!(
        "  exact volume    : {exact:.3} mm³ (difference {:.3e})",
        mp.volume - exact
    );

    write_stl_binary(&mesh, BufWriter::new(File::create(out.join("plate.stl"))?))?;
    write_glb(
        &mesh,
        "plate",
        &GlbOptions::default(),
        BufWriter::new(File::create(out.join("plate.glb"))?),
    )?;
    write_3mf(
        &mesh,
        "plate",
        BufWriter::new(File::create(out.join("plate.3mf"))?),
    )?;
    write_obj(
        &mesh,
        "plate",
        BufWriter::new(File::create(out.join("plate.obj"))?),
    )?;
    println!("  written to      : {}", out.display());
    Ok(())
}
