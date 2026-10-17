//! Prints what a STEP file contains once imported: solids, volumes, issues.
//!
//! `cargo run --release -p kernel-step --example step_info -- part.stp [tolerance_mm]`

use kernel_step::{ImportOptions, StepFile, read_step};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let path = args
        .next()
        .ok_or("usage: step_info <file.stp> [tolerance_mm]")?;
    let tol: f64 = args.next().map_or(Ok(0.01), |t| t.parse())?;
    let bytes = std::fs::read(&path)?;
    let file = StepFile::parse(&bytes)?;
    let v = file.validate();
    println!(
        "{path}: {} instances, schema {:?}, {} malformed, {} dangling references",
        v.instances,
        file.schemas(),
        v.malformed.len(),
        v.dangling.len()
    );
    let t0 = std::time::Instant::now();
    let rep = read_step(
        &bytes,
        &ImportOptions {
            chordal_tolerance: tol,
            ..ImportOptions::default()
        },
    )?;
    println!(
        "imported in {:.1} ms, length unit {} mm, {} assembly occurrences",
        t0.elapsed().as_secs_f64() * 1e3,
        rep.length_unit_mm,
        rep.assembly_occurrences
    );
    for s in &rep.solids {
        let b = s.mesh.bbox();
        println!(
            "- {} [{}] faces {} ({} failed), {} triangles, closed {}, volume {:.4} mm³, area {:.4} mm², bbox {:?} – {:?}",
            s.name,
            s.occurrence,
            s.faces,
            s.failed_faces,
            s.mesh.triangle_count(),
            s.closed,
            s.mesh.volume(),
            s.mesh.area(),
            [b.min.x, b.min.y, b.min.z],
            [b.max.x, b.max.y, b.max.z]
        );
    }
    for (k, n) in &rep.unsupported {
        println!("unsupported: {k} ×{n}");
    }
    for i in &rep.issues {
        println!("issue: {i}");
    }
    Ok(())
}
