//! Parses, validates and imports arbitrary bytes as a STEP file: must return (Ok or
//! Err), never panic, and stay within the configured limits.
#![no_main]

use kernel_step::{ImportOptions, Limits, StepFile, read_step};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    if let Ok(f) = StepFile::parse(data) {
        let _ = f.validate();
    }
    let opts = ImportOptions {
        max_triangles: 200_000,
        chordal_tolerance: 0.05,
        limits: Limits {
            max_bytes: 1 << 20,
            ..Limits::default()
        },
        ..ImportOptions::default()
    };
    let _ = read_step(data, &opts);
});
