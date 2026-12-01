# PRDX2 conformational change

**Question:** How different is the active-site loop in deposited reduced and disulfide-linked human PRDX2 structures once we align a common core?

This challenge was proposed by Charles Laughton (University of Nottingham). PRDX2 is an active research project involving his group and Matteo Degiacomi. The deposited [7KIZ A/B](https://www.rcsb.org/structure/7KIZ) and [5IJT E/F](https://www.rcsb.org/structure/5IJT) structures are the reduced and disulfide-linked starting templates. Their archive-data licence is [CC0](https://www.rcsb.org/pages/policies). The team is withholding its unpublished models and comparison data during the workshop. Those files and correspondence are not included. Please check with the project team before distributing research outputs outside the workshop.

```sh
python3 challenges/prdx2/compare_structures.py
```

The script fits 5IJT chain E or F to 7KIZ chain A using common Cα positions in residues 8–40 and 70–160. It reports RMSD for the fitted core and the observed part of the 41–65 loop, plus observed Cα counts in residues 165–198. The fit does not infer missing atoms or alternate states. Distances are in Å.

The bundled snapshots have SHA-256 values `aea41b04a25237a9bbcdf07a02134e3b71ed6ef3d5f73e2d95b1722369826ffc` (7KIZ) and `49b387b09ab4394880a0373f37f33424333d7f48f685ee9ee6dfb8bf55a93f14` (5IJT).

Inspect matched residue identities, assembly and missing density before choosing a reaction coordinate. Challenge a claimed redox assignment with other chemically annotated structures rather than RMSD alone. A two-entry structural comparison cannot establish conformational populations, kinetics, causality or a validated pathway.

For the solvated starting systems and their scope, see [MD preparation](md/README.md).
