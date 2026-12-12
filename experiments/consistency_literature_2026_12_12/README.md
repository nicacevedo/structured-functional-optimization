# Literature and consistency benchmark, 2026-12-12

See [theory, references and evidence](../../research/notes/2026-12-12-literature-consistency.md). All experiments are exploratory on known allowable finite supports, unknown probability geometry, normalized residuals, float64. Scripts use `/mnt/data` for outputs; use a clean scratch location and adjust that path in a copy if necessary. Prior dependencies `weighted_geometry_pilot.py`, `amplification_verification.py`, `frozen_tree_geometry_pilot.py`, `geometry_validation_benchmark.py`, `refinement_baseline_benchmark.py`, `trained_residual_stress.py` are in the repository (last three under `experiments/geometry_validation_2026_12_12/`); archive includes exact copies. Python versions/hashes in manifest. Use one OpenBLAS/OMP thread. Run in a fresh working directory with these files on PYTHONPATH:

```
python consistency_benchmark.py circuit 0 9
python consistency_benchmark.py tree 0 9
python pooled_consistency_refinement.py circuit 0 9
python pooled_consistency_refinement.py tree 0 9
python exponential_consistency_benchmark.py circuit 0 9
python exponential_consistency_benchmark.py tree 0 9
python conditional_exponential_verification.py
python saa_block_sensitivity.py 0 2
python saa_block_sensitivity.py 2 3
python saa_block_sensitivity.py 3 5
```

Main can be split into case-index ranges to avoid timeout. Main replay methods use the same seeds, count only 3780 audit runs, not 47880 independent draws. SAA sensitivity 100 additional draws; raw archive and manifest preserve counts and hashes. Compact result files committed; raw results not duplicated in Git. No independent verification, external deployment, runtime or publication claims.
