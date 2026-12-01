# PRDX2 explicit-solvent MD starting systems

These are workshop-generated dimer models built independently from public structures, not the unpublished Nottingham group's models. Both depositions describe decamers. The workshop models deliberately extract one dimer to keep the first calculation small and do not test oligomeric equilibria.

- **7KIZ A/B, reduced:** the deposited construct comprises residues 2–198, resolved in both chains. Standard neutral cysteine thiols, including the peroxidatic and resolving sites, and no disulfides. This is a starting model for ordinary fixed-chemistry MD, not a claim about the catalytic thiolate population.
- **5IJT E/F, disulfide-linked:** the same residue range, with both deposited interchain Cys51–Cys172 disulfides retained. PDBFixer builds missing residues 2–3 in both chains. Missing C-terminal residues (E: 182–198, F: 181–198) are grafted from 7KIZ A and B after aligning the last observed N–Cα–C frame separately for each chain. This uses an explicit reduced-state template assumption for the missing tail geometry. The grafts are not experimentally observed or validated disulfide endpoint conformations.

## Files and first run

Each delivered model folder contains an atom-ordered gzipped mmCIF topology, an OpenMM system XML, a minimised state with thermal velocities, a preparation record and separate reload and geometry checks. Treat the three input files as a matched set. Participant-facing models are only distributed after the checks pass.

The [reduced system](models/reduced/preparation.json) contains 36,005 atoms. It ran 400 NVT steps (0.8 ps) after minimisation and a separate [100-step reload test](models/reduced/reload_check.json). The minimised dimer core differs from 7KIZ by [0.267 Å fitted Cα RMSD](models/reduced/geometry_check.json).

The [disulfide-linked system](models/disulfide/preparation.json) contains 51,155 atoms. It passed the same internal smoke test and a separate [100-step reload test](models/disulfide/reload_check.json). The minimised observed core differs from 5IJT by [0.293 Å fitted Cα RMSD](models/disulfide/geometry_check.json). The two S–S distances after the 400-step check were 1.98 and 2.04 Å.

From the repository root in an isolated Python 3.12 environment:

```sh
python3 -m pip install -r challenges/prdx2/md/requirements.txt
python3 challenges/prdx2/md/run_md.py challenges/prdx2/md/models/reduced --steps 100
python3 challenges/prdx2/md/run_md.py challenges/prdx2/md/models/disulfide --steps 100
```

The runner uses 300 K NVT with Langevin middle dynamics, a 2 fs step and 1/ps friction. Use `--platform CUDA` or `--platform OpenCL` only when your installation has a working compatible device. Use `--output challenges/prdx2/outputs/restart.xml.gz` to save a new restart without changing the reference input.

## Model assumptions

AMBER ff14SB, explicit TIP3P water, neutralising ions and approximately 0.15 M NaCl, 1 nm initial solute padding, PME and hydrogen-bond constraints. The reduced dimer uses a periodic dodecahedron. The disulfide-linked model is rotated along its principal axes and uses an orthorhombic box to accommodate the longer geometry without an oversized solvent shell. Nominal pH 7 was used for hydrogen placement. The preparation record lists the modeled residues, histidine variants, ions, seed, software version, minimisation and smoke-check outcome. For a rebuild, install [PDBFixer 1.12](https://github.com/openmm/pdbfixer) in addition to the runtime requirements:

```sh
python3 challenges/prdx2/md/prepare.py reduced challenges/prdx2/outputs/reduced
python3 challenges/prdx2/md/prepare.py disulfide challenges/prdx2/outputs/disulfide
```

## What these files do not establish

Minimisation, a sub-picosecond NVT run and a separate restart check establish that the inputs execute, not that equilibrium has been reached. Before production, design and validate an equilibration protocol, check structural drift and the reliability of the reconstructed 5IJT termini, and decide whether a dimer is sufficient for the question. Thiolate and sulfenic-acid variants are not supplied. A single conventional fixed-topology trajectory cannot oxidise the system or form the disulfides. Do not treat two differently parameterised states as endpoints of a pathway under one Hamiltonian without defining and validating a common chemical state.
