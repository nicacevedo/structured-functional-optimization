# Known-geometry exact-null verification

Run `python verify_known_geometry.py` (Python 3 and NumPy). The script regenerates the aggregate `known_geometry_power.csv`. Exact rational checks use 48 partitions, 11,343 feasible grid comparisons, complete n=3 sample enumeration and 288 exact mixture moments (exponential inequality checked numerically). The 54,000 exploratory draws use fixed seeds and 216 configurations; each has 250 draws. Alternatives at gap b=.5 are boundary stress tests, not strict high alternatives under the certificate contract. See [consolidated proof and scope](../../research/notes/2026-12-12-consolidated-certification-frontier.md). No production or general deployment claims. Prior local exact-verification packages were replayed; their raw witness files remain in the conversation archives.

Executed output:
```
exact variance/waterfill cases 48 grid alternative comparisons 11343 exact mixture moments 288
power rows 216 draws 54000
uniform 1 worst error 0.412 d1024 samples 64
uniform 4 worst error 0.164 d1024 samples 256
uniform 16 worst error 0.004 d1024 samples 1024
heavy 1 worst error 0.408 d1024 samples 3
heavy 4 worst error 0.412 d1024 samples 10
heavy 16 worst error 0.104 d1024 samples 40
tail50 1 worst error 0.636 d1024 samples 64
tail50 4 worst error 0.184 d1024 samples 256
tail50 16 worst error 0.008 d1024 samples 1024
```
