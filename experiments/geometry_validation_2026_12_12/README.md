# Geometry validation benchmark (2026-12-12)

Executed exploratory experiment scripts, configuration summaries and source/raw-data checksums. See [evidence and decision memo](../../research/notes/2026-12-12-geometry-validation-benchmark.md). All residuals normalized to [-1,1]. Public datasets are finite empirical populations, not external deployment tests.

## Reproduce

Use a clean working copy of this directory and copy the existing parent experiment dependencies (weighted_geometry_pilot.py, amplification_verification.py, frozen_tree_geometry_pilot.py, rare_cycle_verification.py) into that working directory. The downloadable archive includes these dependencies and all raw outputs. Exact Python/library versions are in the manifest. Use one BLAS/OMP thread. Run:

```sh
for group in partition circuit tree public; do python geometry_validation_benchmark.py "$group"; done
python refinement_baseline_benchmark.py
python geometry_allocation_benchmark.py
python geometry_stress_verification.py
for group in tree_uniform tree_corr diabetes; do
  python trained_residual_stress.py "$group"
  python portfolio_benchmark.py "$group"
done
python geometry_benchmark_summary.py
```

The allocation run can take longer than one interactive tool timeout. It was completed in two calls with the same configured seeds; uninterrupted main() reproduces the same configured cases. Do not overwrite evidence silently; reproduce in a fresh directory. Summary script asserts raw counts and uniqueness; raw checksums in manifest. Float64 rank and root decisions are not certified numerical arithmetic. No runtime comparison or publication-level claims.

The raw CSVs are not stored in Git; full archive SHA256 8bc2fde3c10def36b347074fc27b42330714d1fe059b7ce1b1ebf48d24e425e0. Grouped and per-configuration CSVs are included here. Portfolio draws reuse the 1200 stress draws and include 300 new actual-residual draws.
