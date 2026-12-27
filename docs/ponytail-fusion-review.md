# Ponytail mini-review

1. `min_r2` is an opt-in argument. That keeps older direct `fuse()` calls unchanged, but the CLI now uses a chosen threshold of `-0.02`; this number still needs biological/benchmark calibration.
2. `coverage` has two modes: exact Rust resolved-read coverage when stats contain `motif_hits`; otherwise a denominator over all attempted enzyme rows. Without raw stats, that fallback is approximate and depends on the fit table carrying every attempted enzyme.
