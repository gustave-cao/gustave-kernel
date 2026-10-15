//! Runs the conformance suite on the polyhedral backend.

use kernel_conformance::{Outcome, run_all};
use kernel_mesh::MeshKernel;

#[test]
fn mesh_kernel_is_conformant() {
    let report = run_all(&MeshKernel::new());
    for r in &report {
        println!("{r}");
    }
    let failures: Vec<String> = report
        .iter()
        .filter(|r| r.outcome.is_failure())
        .map(|r| r.to_string())
        .collect();
    assert!(failures.is_empty(), "{failures:#?}");
    // The mesh backend supports every mandatory operation: nothing is skipped.
    assert!(report.iter().all(|r| r.outcome == Outcome::Pass));
}
