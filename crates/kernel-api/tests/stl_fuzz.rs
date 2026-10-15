//! The STL reader never panics, whatever the input.

use kernel_api::io::{StlLimits, read_stl};
use proptest::prelude::*;

proptest! {
    #![proptest_config(ProptestConfig::with_cases(512))]
    #[test]
    fn arbitrary_bytes(data in prop::collection::vec(any::<u8>(), 0..600)) {
        let _ = read_stl(&data, "fuzz", &StlLimits::default());
    }

    #[test]
    fn binary_header_with_random_count(count in any::<u32>(), tail in prop::collection::vec(any::<u8>(), 0..300)) {
        let mut data = vec![0u8; 80];
        data.extend_from_slice(&count.to_le_bytes());
        data.extend_from_slice(&tail);
        let _ = read_stl(&data, "fuzz", &StlLimits::default());
    }

    #[test]
    fn ascii_like_text(lines in prop::collection::vec(
        prop::sample::select(vec![
            "solid x", "facet normal 0 0 1", "outer loop", "vertex 0 0 0", "vertex 1 0 0",
            "vertex 0 1 0", "vertex 1e400 0 0", "vertex a b c", "endloop", "endfacet",
            "endsolid x", "", "garbage",
        ]), 0..40)) {
        let text = lines.join("\n");
        let _ = read_stl(text.as_bytes(), "fuzz", &StlLimits::default());
    }
}
