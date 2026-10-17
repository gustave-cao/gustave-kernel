//! The reader never panics: random bytes, truncations and token mutations of valid files
//! (hand-written fixtures and exported solids) end in a typed error or a report.

use kernel_api::gustave_math::{Transform3, Vec3};
use kernel_api::{ExtrudeParams, Kernel, Profile};
use kernel_mesh::MeshKernel;
use kernel_step::{
    ExportOptions, ExportSolid, ImportOptions, Limits, StepFile, read_step, write_step,
};
use proptest::prelude::*;
use std::sync::OnceLock;

fn corpus() -> &'static Vec<String> {
    static C: OnceLock<Vec<String>> = OnceLock::new();
    C.get_or_init(|| {
        let dir = format!("{}/tests/fixtures", env!("CARGO_MANIFEST_DIR"));
        let mut v: Vec<String> = [
            "cylinder",
            "sphere",
            "cone",
            "torus",
            "bspline_box",
            "assembly",
        ]
        .iter()
        .map(|n| std::fs::read_to_string(format!("{dir}/{n}.stp")).expect("fixture"))
        .collect();
        let k = MeshKernel::new();
        let p = Profile::circle(Transform3::translation(Vec3::ZERO), 0.0, 0.0, 5.0).expect("p");
        let s = k
            .extrude(&p, &ExtrudeParams::new("E", 3.0))
            .expect("e")
            .shape;
        let (text, _) = write_step(
            &[ExportSolid {
                name: "disc",
                mesh: s.mesh(),
                colour: Some([0.2, 0.4, 0.6]),
            }],
            &ExportOptions {
                time_stamp: Some("t".into()),
                ..ExportOptions::default()
            },
        )
        .expect("export");
        v.push(text);
        v
    })
}

fn opts() -> ImportOptions {
    ImportOptions {
        max_triangles: 200_000,
        chordal_tolerance: 0.05,
        limits: Limits {
            max_bytes: 1 << 20,
            ..Limits::default()
        },
        ..ImportOptions::default()
    }
}

fn exercise(bytes: &[u8]) {
    if let Ok(f) = StepFile::parse(bytes) {
        let _ = f.validate();
    }
    let _ = read_step(bytes, &opts());
}

const TOKENS: &[&str] = &[
    "(",
    ")",
    ",",
    ";",
    "=",
    "$",
    "*",
    "#1",
    "#999999",
    "#0",
    "'",
    "''",
    "\\X2\\",
    "\\X0\\",
    ".T.",
    ".F.",
    ".U.",
    "1E400",
    "-1.",
    "0.",
    "1e-300",
    "NaN",
    "/*",
    "*/",
    "ENDSEC;",
    "DATA;",
    "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.KILO.,.METRE.))",
    "CIRCLE",
    "PLANE",
    "-",
    "\"0F\"",
    "B_SPLINE_SURFACE_WITH_KNOTS",
    "1000000000",
    "-7",
    "((",
    "))",
];

proptest! {
    #![proptest_config(ProptestConfig::with_cases(256))]

    #[test]
    fn arbitrary_bytes(data in prop::collection::vec(any::<u8>(), 0..400)) {
        exercise(&data);
        let mut framed = b"ISO-10303-21;HEADER;ENDSEC;DATA;".to_vec();
        framed.extend_from_slice(&data);
        framed.extend_from_slice(b"ENDSEC;END-ISO-10303-21;");
        exercise(&framed);
    }

    #[test]
    fn truncations(which in 0usize..8, cut in 0.0f64..1.0) {
        let text = &corpus()[which % corpus().len()];
        let n = ((text.len() as f64) * cut) as usize;
        exercise(&text.as_bytes()[..n.min(text.len())]);
    }

    #[test]
    fn token_mutations(
        which in 0usize..8,
        edits in prop::collection::vec((0.0f64..1.0, 0usize..TOKENS.len(), 0usize..3), 1..6),
    ) {
        let mut bytes = corpus()[which % corpus().len()].as_bytes().to_vec();
        for (pos, tok, kind) in edits {
            let at = ((bytes.len() as f64) * pos) as usize;
            let at = at.min(bytes.len());
            let t = TOKENS[tok].as_bytes();
            match kind {
                0 => {
                    bytes.splice(at..at, t.iter().copied());
                }
                1 => {
                    let end = (at + t.len()).min(bytes.len());
                    bytes.splice(at..end, t.iter().copied());
                }
                _ => {
                    let end = (at + 1 + tok % 7).min(bytes.len());
                    bytes.drain(at..end);
                }
            }
        }
        exercise(&bytes);
    }

    #[test]
    fn numeric_mutations(which in 0usize..8, pos in 0.0f64..1.0, digit in 0u8..10) {
        // Change one digit: geometry changes but must never make the reader panic.
        let mut bytes = corpus()[which % corpus().len()].as_bytes().to_vec();
        let start = ((bytes.len() as f64) * pos) as usize;
        if let Some(i) = (start..bytes.len()).find(|&i| bytes[i].is_ascii_digit()) {
            bytes[i] = b'0' + digit;
        }
        exercise(&bytes);
    }
}

#[test]
fn limits_are_enforced() {
    let text = &corpus()[0];
    let small = Limits {
        max_instances: 10,
        ..Limits::default()
    };
    assert!(StepFile::parse_with_limits(text.as_bytes(), small).is_err());
    let r = read_step(
        corpus()[1].as_bytes(),
        &ImportOptions {
            max_triangles: 50,
            ..ImportOptions::default()
        },
    );
    assert!(r.is_err() || r.is_ok_and(|r| r.solids.iter().any(|s| !s.closed)));
}
