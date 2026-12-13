# Paper 01 v0.6.1 — local agent handoff (manuscript excluded)

Owner requested 2026-12-13: enable local independent mathematical review and computational reproduction without committing the manuscript. Read root AGENTS.md first. Keep the complete PDF private and supply it separately. Do not upload historical ZIPs without recursive inspection: the original review ZIP includes manuscript TeX/PDFs at multiple depths. No G1/G2 pass or independent human validation.

## Artifact import status

A filtered artifact was constructed from the canonical v0.6.1 package in the review environment, outside Git. Its exact filename is `Paper_01_v061_Manuscript_Free_Review_Artifacts.zip`, SHA-256 `43ee7347bd308480bd3a85a0477cc1f3d76bfab91f4cac01ea5178054b7369dc`, 466940 bytes. It has 79 outer file entries (78 manifest entries). Obtain this file from the owner; it is not yet stored in Git. The GitHub text connector is available but direct Git transport from the artifact environment failed DNS resolution. The local agent can import it with the checked importer in this directory. Do not confuse these instructions or a checksum with the artifact itself.

The artifact includes the original experiment scripts, generated CSV/JSON records, exact incidence/basis witnesses, direct dependency pins, replay runner, reference logs, figure-generation script, proof-step audit, neutral reviewer brief, and data provenance. Historical nested computational archives are filtered recursively, and their manifests rebuilt. Manuscript files, TeX excerpts, generated figures and prior private review prose are excluded. No original dataset rows are redistributed. Retained experimental source and numerical records are unchanged; the derivative has a new manifest and is not the original 103-file private package.

## Local workflow

1. Check out the publication/paper-01 branch; keep the manuscript outside the checkout. Read the complete manuscript and form an independent assessment before opening internal proof audits.
2. Obtain the manuscript-free ZIP from the owner. From this directory run `python import_artifacts.py /absolute/path/to/Paper_01_v061_Manuscript_Free_Review_Artifacts.zip`. The importer validates the expected digest, recursively verifies manifests, rejects manuscript and unsafe paths, and extracts into a new `artifacts` directory. It does not push or overwrite.
3. In `artifacts`, read README.md and external_validation/DATA_PROVENANCE.md. Use Python 3.13.5 if available. Create a venv outside the artifact tree, install requirements-review.txt, then run:
   - `python replay_review.py --suite quick --output /absolute/new/path/review-quick`
   - `python replay_review.py --suite core --output /absolute/new/path/review-core`
   - `python replay_review.py --suite full --output /absolute/new/path/review-full`
   Full includes quick/core. Use new directories outside the source tree. Do not run Python with -O. Exit 2 means mismatched designated output. Record all failures, versions, hardware/BLAS and deviations; do not rewrite archived reference values.
4. Before committing the extracted materials to a public repository, check data permissions (including derived artifacts), remove no scientific failures, and inspect `git diff --cached --stat` and every staged path for manuscript, raw records, private reviewer material or credentials. Prefer private local review if uncertain. No automatic release or merge. Local agent may commit explicitly approved materials on this scoped branch; no force-push.
5. Follow LEAN_PLAN.md for optional formal verification. It is a work plan, not a verified formalization.

## Scientific review contract

The frozen paper is v0.6.1. The principal testing results require known positive reference p, s>=2, unknown sampling law q; transformed reverse divergence equals 1 at any zero denominator. Check Theorem 7 (exact null, 0<b<=1/2) and Theorem 9 (0<=a<=1/4, b=1/2), strict alternatives, fixed error probabilities with delta+gamma<1, uniformity of constants and total observation budget. The known-sign circuit is an application, not a requirement for abstract distribution testing. General unknown-label and composite minimax complexity remain open.

Return separate verdicts on correctness, originality, significance, and computational reproduction. Identify exact failing inequality or previous theorem/reduction. Record original paper references and version numbering; compare Broniatowski--Leorato arXiv:1101.4353 Proposition 3.1 and Theorems 3.2, 3.3, 3.7 with the two finite-sample rate statements. Prior internal comparison found direct problem-level overlap, but no direct implication of the complete rates in those checked results; not a novelty finding. Read artifact PRIOR_ART_ADDENDUM.md. The manuscript patch remains private.

## Evidence levels

Historical v0.6.1 same-runtime replay: 21 steps, 22 designated byte-identical comparisons, including 14 original fits and 42 frames. These are historical records in the artifact, not independent external reproduction. Integrity, exact instance algebra, full proof verification, and independent reproduction are different. Do not use AI scores as correctness evidence. Sample-dependent floating-point confidence implementations are not fully certified. No new theorem or experimental regime is requested. Missing historical archives and the recorded historical oracle failure remain unresolved.
