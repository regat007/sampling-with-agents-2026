# PRDX2 first steps: run record (2026-12-08)

Copied from the git-ignored challenges/prdx2/outputs/ for version control. Inputs unchanged. JSON results are in results/.

## Environment
- Windows 11, Intel Core Ultra 9 275HX (24 threads), NVIDIA RTX 5070 Laptop GPU
- Python 3.13.9 (README asks for 3.12; only 3.13 available), venv at challenges/prdx2/.venv
- openmm 8.2 (pip; platforms Reference, CPU, OpenCL; no CUDA platform), biopython 1.88, numpy 2.5.5

## Inputs
- data/7KIZ.cif.gz sha256 aea41b04...826ffc (matches README)
- data/5IJT.cif.gz sha256 49b387b0...a93f14 (matches README)
- md/models/{reduced,disulfide} as distributed (7KIZ-AB-reduced-2026-12-01, 5IJT-EF-grafted-2026-12-01)

## Commands and outcomes
1. `python challenges/prdx2/compare_structures.py` -> compare_structures.json (passed, ~2 s)
   5IJT E: core 1.258 A (124 Ca), loop 41-65 1.847 A (25 Ca); F: 1.169 / 1.882 A
2. `python challenges/prdx2/analysis/inspect_structures.py` -> inspect_structures.json (all 20 chains)
3. `python challenges/prdx2/md/run_md.py <model> --steps 100 --platform {CPU,OpenCL}` (seed 20261202) -> smoke_*.json, all passed
   reduced: E_pot -118477.6 (CPU), -118475.6 (OpenCL) kcal/mol; disulfide: -173202.4 (CPU), -173283.8 (OpenCL)
4. Throughput (OpenCL mixed, no reporters, startup subtracted from 2000 vs 12000 step runs):
   reduced ~0.73 ms/step = ~235 ns/day; disulfide ~0.96 ms/step = ~180 ns/day.
   CPU (4 threads, incl. startup): 500 steps in 7.9 s / 10.6 s.

## Not done
No equilibration, NPT, production or enhanced sampling. These are smoke tests and timings only.
