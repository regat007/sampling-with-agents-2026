# Energy Landscapes Examples: David Wales

**Question:** Can we find the FCC global minimum of LJ38, and what makes that a different task from finding a connection or estimating a transition rate?

## Run the short check

From the repository root after installing the scientific dependencies:

```sh
python3 challenges/lj38/fetch_coordinates.py
python3 challenges/lj38/energy_check.py challenges/lj38/data/38.txt
python3 -m unittest discover -s challenges/lj38 -p "test_*.py"
python3 challenges/lj38/compare_samplers.py --seeds 1 --budget 500 --methods metropolis --output outputs/smoke
```

The downloader retrieves only the two Cambridge Cluster Database point files from their original source and verifies their SHA-256 hashes. These files are ignored by Git and are not bundled. The 500-call run is a smoke test, not a success-rate comparison. The reference FCC energy is approximately **−173.928427 ε**. These are reduced LJ units, not kcal/mol.

## Examples for global optimisation, pathways, kinetic transition networks

## David Wales's original software

- [tarball download](https://www-wales.ch.cam.ac.uk/svn.tar.bz2) source for GMIN, OPTIM, PATHSAMPLE, disconnectionDPS.
- [GMIN](https://www-wales.ch.cam.ac.uk/GMIN/) for global optimisation and basin-hopping.
- [OPTIM](https://www-wales.ch.cam.ac.uk/OPTIM/) for geometry optimisation, transition states and pathways.
- [PATHSAMPLE](https://www-wales.ch.cam.ac.uk/PATHSAMPLE/) for stationary-point networks and kinetic analysis.
- [Wales group's original demonstration image](https://hub.docker.com/r/davidwales/ljc) and [Cambridge Cluster Database LJ references](https://www-wales.ch.cam.ac.uk/~wales/CCD/jon/structures/LJ/tables.html). An organiser should pre-stage the image or provide an authorised Linux runner. No image, native binary, lecture slides or copy of contributor-supplied files is included.

The official software pages link to their distributed source, documentation and example input. Confirm which native example David wants the tables to run and preserve his attribution and licence. The Python comparison here is **not** a substitute for native GMIN, OPTIM or PATHSAMPLE.

## Prior reference, not a fresh run

[Verified per-start data](reference/runs_verified.csv) and [summary](reference/summary.json) come from the organisers' 17 November 2026 repeat of David's first-encounter statistics. The two GMIN variants used the same 100 random starts. All starts reached the FCC target for both variants. Mean quenches were **1,617.46** for NOSYMM and **171.54** with SYMMETRISE. **27** NOSYMM starts exceeded 300,000 potential calls. These are optimisation costs, not rates.

To compare a new method, freeze starts or seeds, the scoring budget and the geometry/energy success checks first. Count initialisation, all evaluations and failed runs. Label runs still unsuccessful at a budget cutoff. Do not compare random-start, perturbed-icosahedral and symmetry-informed experiments as if they were the same task. A PATHSAMPLE rate additionally needs validated basin definitions, dynamics and convergence of the network.

[First-encounter distributions from the 100-start comparison](reference/first_encounter_distribution.png)
