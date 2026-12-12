# Training-frozen frame benchmark

See `research/notes/2026-12-12-frozen-frame-directional.md` for derivations, comparisons, assumptions and limitations. Public results are convenience holdouts; RAND HIE uses a declared finite row pool, not independent people. All results exploratory.

From the repository directory `experiments/frozen_frame_2026_12_12`, set `PYTHONPATH=../numerical_deployment_2026_12_12:../factorized_leverage_2026_12_12` and use one BLAS thread. In the archive, dependencies are included under `dependencies/`, so set `PYTHONPATH=dependencies`. Run:

```
python verify.py
python contract.py
python benchmark.py public
python benchmark.py synthetic
python finite_pool.py
python dimension.py
python summarize.py
```

This writes raw CSVs and summary tables. Use a clean output directory to avoid overwriting evidence. No private data or external dataset rows are included. The RAND dataset and small public datasets are loaded from installed packages. Full raw learned-model records, code and dependency copies are preserved in the downloadable archive, not duplicated in Git. Dimension benchmark has only summary records, reproduced by seed. Component timings are shared across pairs of computations, not end-to-end times. Package versions and file hashes in manifest. Core and alternatives input guards added after main valid-data experiment; separately tested. No formal production certification.
