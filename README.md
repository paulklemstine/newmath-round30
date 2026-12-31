# newmath — Round 30A snapshot (under 100 MB)

This repository is a standalone, <100 MB importable snapshot of **Round 30A** of the
`newmath` research program (all deliverables completed before Track 3 finished).

- Source repository: https://github.com/paulklemstine/newmath
- Source commit packaged: `2b474aa3140055381a8284b39bfe9dccb2cd745b`
- Branch in this repository: `round30a`
- Zip archive: https://github.com/paulklemstine/newmath-round30/archive/refs/heads/round30a.zip

## Contents

- `round30/` — Round 30 directive (`directive.md`), interim synthesis (`SUMMARY.md`),
  baseline audit, Track 1 Lean report, Track 2/4/5 reports, Lean build/axiom logs.
- `experiments/` — all Round 30A scripts and outputs:
  - `round30_baseline_audit.py` / `output_round30_baseline_audit.txt`
  - `round30_leech24_rag_router.py` / `output_round30_leech24_rag_router.txt`
  - `pythagorean_zeta_round30_s28_gkp.py` / `output_round30_s28_gkp.txt`
  - `round30_cavity_ruelle_benchtop.py` / `output_round30_cavity_ruelle_benchtop.txt`
  - `round30_cavity_ruelle_sweep.json`
  - `measure_acoustic_tube.py`
  - `berggren_n2_acoustic_tube.scad`
- `lean/berggren-zeta/` — full Lean source including `DihedralForestD71.lean`.
- `lean/prove2me-bridge/` — full Lean source including `GenericPoleCancellation.lean`
  and expanded `NewmathLinks.lean`.
- `ERRATA.md` — §§10–11 contain Round-30 Track-1 Lean audit and Part-A corrections.

arXiv/Papers with complete results and references are in the source repository. Lean build artifacts
(`.lake/`) are omitted; build with Mathlib available using each project's `lakefile.toml`.

## Not included

Track 3 (Fractal Weyl law `T<=100` and large-`p` BGS gap) was still running when this
snapshot was made. Its report, JSON atlas, mandatory `round30_audit.py`, and final summary
will be added as Round 30B later.
