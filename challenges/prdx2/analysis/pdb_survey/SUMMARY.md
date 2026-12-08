# Multi-PDB Human PRDX2 Cross-Check (G2)

**Question:** Do other deposited human PRDX2 (`UniProt P32119`) structures support the FF vs LU assignment and CV ranges established from `7KIZ` and `5IJT`, and is there any deposited sulphenic acid (`CSO`) crystal structure?

**Provenance:**
- Script: [survey_prdx2_pdb.py](survey_prdx2_pdb.py)
- Command: `.\.venv\Scripts\python.exe analysis\pdb_survey\survey_prdx2_pdb.py`
- Environment: Python 3.13.9, NumPy 2.5.5, Biopython 1.88 (`runtime: 11.54 s`)
- Data: Public CC0 wwPDB mmCIFs (bundled `7KIZ.cif.gz`, `5IJT.cif.gz`; cached downloads in git-ignored `outputs/gemini/pdb_cache/`).
- Outputs: [pdb_survey_table.csv](pdb_survey_table.csv), [pdb_survey_results.json](pdb_survey_results.json).
- Revised rigid core used for alignment: `(8..40 ∪ 70..160) \ (90..96 ∪ 143..153)`.

---

## 1. Complete Human PRDX2 (`P32119`) PDB Inventory

Querying RCSB PDB for `P32119` returns **7 entries**: **5 genuine human PRDX2 crystal structures** (50 chains total) plus **2 *E. coli* AhpC chimeras** (`5B8A`, `5B8B`) carrying only a 6-residue human C-terminal `YFSKHN` graft (excluded from human PRDX2 statistics).

| PDB | Res (Å) | Year | pH | Cys51 Chem State | S–S links | Conformation (10 chains) | Revised Core RMSD (Å) | `O50–N54` (Å) | `local 48–55` RMSD (Å) | `Cys51.SG–Arg127.CZ` (Å) | `Arg127–Arg150` (Å) | `Cys51–Cys172'` (Å) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| **`7KIZ`** | 1.70 | 2020 | 8.5 | Reduced (`CYS`/thiolate) | 0 | **10/10 FF** | 0.100 | 3.160 | 0.057 | 3.856 | 6.154 | 13.401 |
| **`7KJ1`** | 2.15 | 2020 | ? | Reduced (`CYS`, C172S) | 0 | **10/10 FF** | 0.139 | 3.174 | 0.070 | 3.980 | 6.280 | — (Ser172) |
| **`1QMV`** | 1.70 | 1999 | 7.5 | Hyperoxidized (`CSD`, SO₂⁻) | 0 | **10/10 FF** | 0.165 | 3.152 | 0.145 | 4.281 | 6.117 | 13.528 |
| **`7KJ0`** | 2.29 | 2020 | ? | Hyperoxidized (`CSD`, SO₂⁻) | 0 | **10/10 FF** | 0.147 | 3.232 | 0.121 | 4.234 | 6.223 | 13.463 |
| **`5IJT`** | 2.15 | 2016 | 4.1 | Disulfide (`CYX`, S–S) | 6/10 | **10/10 LU** | 0.361 | 8.257 | 2.554 | 11.023 | 14.809 | 2.059 (n=6) |

*(Chimeras excluded from PRDX2 averages: `5B8A` oxidized and `5B8B` reduced *E. coli* `AhpC1-186-YFSKHN`.)*

---

## 2. Scientific Conclusions & Impact on Sampling Strategy

1. **Definitive answer to Charlie's Slide 8 "(?)":** There is **no deposited crystal structure of human PRDX2 in the sulphenic acid (`CSO`) intermediate state** (and no other LU human PRDX2 deposition besides `5IJT`).
2. **CV robustness validated across 50 chains / 5 independent crystal structures:**
   - Every single FF chain across all 4 FF depositions (`7KIZ`, `7KJ1`, `1QMV`, `7KJ0`; 40 chains spanning 21 years, pH 7.5–8.5, WT, C172S, and hyperoxidized `CSD`) clusters tightly: `revised_core_rmsd = 0.10–0.17 Å`, `O50–N54 = 3.15–3.23 Å`, `local 48–55 RMSD = 0.06–0.15 Å`, `Arg127–Arg150 = 6.12–6.28 Å`.
   - Every single LU chain (`5IJT`, 10 chains) sits cleanly separated: `O50–N54 = 8.26 Å`, `local 48–55 RMSD = 2.55 Å`, `Arg127–Arg150 = 10.0–20.1 Å`.
3. **Mechanistic insight — Why `CSD` stays FF and why `CYM` vs `CYS` vs `CSO` is the decisive experiment:**
   - Both **hyperoxidized sulfinate (`CSD`, Cys51-SO₂⁻, net charge −1)** structures (`1QMV` and `7KJ0`) remain **100% FF**, maintaining the `Cys51–Arg127` active-site electrostatic lock (`4.23–4.28 Å`) and buttressing `Arg150` (`6.12–6.22 Å`).
   - This reinforces the hypothesis that **electrostatic stabilization of a negatively charged `Cys51` (`CYM` thiolate `−1` or `CSD` sulfinate `−1`) by `Arg127⁺` locks the FF state**, whereas **loss of negative charge upon oxidation to neutral sulphenic acid (`CSO`, `Cys51-S-OH`, charge `0`)—or artificial neutralization to `CYS` (`0`) in the starter MD model—weakens the `Arg127` lock and may selectively promote FF $\to$ LU local unfolding**.
   - Testing **`CYM` (thiolate) vs `CYS` (neutral thiol) vs `CSO` (sulphenic acid)** under one matched simulation protocol directly tests this mechanism.
