# Support-free pooled inference benchmark

See [research note](../../research/notes/2026-12-12-support-free-pooled.md) for derivations, assumptions, negative results, and decisions. Run in a scratch directory containing the earlier consistency and geometry benchmark dependencies; executed scripts write CSV outputs to `/mnt/data`. Python/library versions and hashes in manifest. Use one BLAS/OMP thread. Reproduction sequence:

```sh
python occupancy_joint.py verify
python occupancy_joint.py circuit 0 9
python occupancy_joint.py tree 0 9
python conditional_control_variate.py
python aggregate_variance_control.py
python overlap_consistency.py
python observed_exact_basis.py
python summarize_support_free.py
```

The aggregate variance pilot reuses control-variate draws, not additional independent audits. Prior data generators are imported from earlier experiment folders; archive includes the required dependencies. Raw CSVs and exact source hashes in manifest, full archive in conversation; only summaries committed. Float64 calculations not rigorous numerical certificates. All new configurations exploratory. No external deployment or novelty claim.
