# PRDX2 Structural, Interface, and Collective Variable Analysis

**Status:** (Moved by Claude on 2026-12-08 from outputs/structural/ to analysis/structural/ at the user's request; content otherwise unchanged; re-run reproduced analysis_results.json apart from timestamp/path/runtime.) Completed read-only analysis on approved CC0 inputs (`7KIZ.cif.gz`, `5IJT.cif.gz`) and [PEROX2 introduction.gif](../../PEROX2%20introduction.gif).  
**Provenance:**
- Script: [analyze_prdx2_structures.py](analyze_prdx2_structures.py)
- Raw JSON output: [analysis_results.json](analysis_results.json)
- Extracted intro slides: [gif_slides/](gif_slides/) (`slide_01.png`–`slide_09.png`)
- Command: `.\.venv\Scripts\python.exe analysis\structural\analyze_prdx2_structures.py` (originally run from outputs\structural\)
- Environment: Python 3.13.9, NumPy 2.5.5, Biopython 1.88 (`runtime: 3.281 s`)
- Inputs (unchanged, verified SHA-256):
  - `challenges/prdx2/data/7KIZ.cif.gz` (`aea41b04a25237a9bbcdf07a02134e3b71ed6ef3d5f73e2d95b1722369826ffc`) — `external_ai_use: approved`
  - `challenges/prdx2/data/5IJT.cif.gz` (`49b387b09ab4394880a0373f37f33424333d7f48f685ee9ee6dfb8bf55a93f14`) — `external_ai_use: approved`
- Note: Prebuilt MD models under `md/models/{reduced,disulfide}/` are marked `external_ai_use: pending` in [files.csv](../../files.csv) and were **not** read or modified by this analysis.

---

## 1. Challenge Framing from Charlie Laughton's Intro Slides

All 9 frames of [PEROX2 introduction.gif](../../PEROX2%20introduction.gif) were extracted to [gif_slides/](gif_slides/). The core framing:
- **Two-step catalytic mechanism (Slides 2–4):** Peroxidatic cysteine (`C_P`, Cys51) reacts with H₂O₂ to form a **sulphenic acid intermediate (`Cys51-SOH`)**, which then condenses with the resolving cysteine (`C_R`, partner Cys172) to form an interchain disulfide (`S–S`).
- **Dimer independence (Slide 5):** Each homodimer contains two catalytic sites (`C_P` from one chain paired with `C_R` from the partner chain), which appear to act largely independently.
- **Central scientific question (Slides 6 & 8):** *At what point in the reaction does the large conformational change between the reduced fully folded (FF) state and oxidized locally unfolded (LU) state occur?* There is no deposited crystal structure of the human PRDX2 sulphenic acid (`Cys51-SOH`) intermediate.
- **Oligomer context (Slide 7):** Both crystal structures are biological **decamers** (cyclic pentamers of dimers). All 5 reduced dimers are structurally uniform and fully resolved; the oxidized dimers are structurally diverse with disordered C-termini.
- **Stated workshop goals (Slide 9):**
  1. Produce atomically complete, validated models for all chemically relevant states (reduced, sulphenic acid intermediate, disulfide).
  2. Find a physically and chemically reasonable pathway converting reduced PRDX2 to its oxidized state and conformation.

---

## 2. Crystallographic & Chemical-State Audit (Challenging the Redox Assignment)

| Property | `7KIZ` (Reduced, FF) | `5IJT` (Disulfide, LU) | Implication for MD |
| --- | --- | --- | --- |
| Resolution / R_work / R_free | 1.70 Å / 0.183 / 0.221 | 2.15 Å / 0.207 / 0.257 | Good quality; `5IJT` has lower resolution & missing tails |
| Crystallization pH & buffer | **pH 8.5** (0.1 M Tris, 25% PEG 3350, 0.2 M (NH₄)₂SO₄) | **pH 4.1** (0.1 M NaOAc, 6.1% PEG 3350, **0.2 M Zn(OAc)₂**) | **Major chemical-state caveats** (see below) |
| Bound heterogens (non-water) | None | **4 × `ZN²⁺`** (`B:ZN201`, `F:ZN201`, `F:ZN202`, `H:ZN201`) | `F` has two `Zn²⁺` ions in the crystal; removed in MD prep |
| Modified residues (`CSO`/`CSD`) | None | None | No hyperoxidation in either deposition |
| Resolved `_struct_conn` disulfides | 0 | 6 of 10 (`A51–B172`, `E51–F172`, `E172–F51`, `G51–H172`, `I51–J172`, `I172–J51`) | Only dimers `E/F` and `I/J` resolve both disulfides |

**Key chemical-state caveats:**
1. **Catalytic thiolate (`CYM`) vs neutral thiol (`CYS`):** `7KIZ` was crystallized at **pH 8.5**, and in all 10 chains `Cys51.SG` forms tight polar contacts with `Arg127` (`3.14–3.26 Å` to nearest guanidinium N) and `Thr48.OG1` (`3.23–3.44 Å`). Typical 2-Cys Prx peroxidatic cysteines have pKa ≈ 5–6, so `7KIZ` is almost certainly **thiolate (`CYM`)**, whereas the starter MD model uses neutral **`CYS`**. Neutralizing Cys51 removes the Cys51⁻···Arg127⁺ salt bridge and may artificially bias FF vs LU energetics in MD.
2. **Acidic crystallization of `5IJT` (pH 4.1 + 0.2 M Zn²⁺):** Protonation states and Zn²⁺ crystal contacts at pH 4.1 differ markedly from neutral pH 7.0 MD.

---

## 3. Diagnosis of the `5IJT` Core RMSD Split & Dimer Hinging

Previous per-chain comparisons showed `5IJT` chains **E, F, J** had core RMSD **1.17–1.26 Å** vs `7KIZ A`, whereas chains **A–D, G–I** had **0.72–0.83 Å**. Per-residue core diagnostics resolve this completely:

1. **The `146–150` (`Arg150`) loop is NOT rigid core:**
   - Excluding residues `140–160` drops the core RMSD of `E`, `F`, and `J` from **1.258 / 1.169 / 1.243 Å** to **0.469 / 0.470 / 0.435 Å** (tighter than every other chain).
   - In `7KIZ`, `Arg150` sits beside `Arg127` (`Arg127.CZ–Arg150.CZ = 6.09–6.28 Å`).
   - In `5IJT E, F, J`, residues **146–150 flip out by 3.5–6.3 Å** (`Arg127.CZ–Arg150.CZ = 17.8–20.1 Å`). In chains `C, D, H, I`, residues `148–150` are missing density (masking their core RMSD), while in `A, B, G` they sit in an intermediate conformation (`10.0–12.2 Å`).
   - A secondary flexible loop in `CORE` is residues **90–95** (shifts 1.5–3.5 Å across all `5IJT` chains).
   - **Recommendation:** Exclude at least `143–153` (and ideally `90–96`) from rigid-core alignment and position-restraint masks.
2. **Large inter-subunit dimer hinge in `5IJT E/F`:**
   - Aligning chain `E` core to `7KIZ A` leaves partner chain `F` core **4.29 Å RMSD** away from `7KIZ B` (joint dimer core RMSD **2.39 Å**, vs **1.83 Å** for `I/J`, **1.24 Å** for `G/H`, **1.09 Å** for `A/B`, **0.89 Å** for `C/D`).
   - Intra-dimer heavy-atom contacts (< 4.5 Å) drop from **727–745** in `7KIZ` to **613** in `5IJT E/F` (and 179–514 in the other `5IJT` dimers).

---

## 4. Quantifying What Dimer Extraction Removes from the Decamer

| Model dimer | External heavy-atom contacts removed (< 4.5 Å) | Active-site / loop residues directly touching neighbouring dimer | C-tail residues touching neighbouring dimer |
| --- | --- | --- | --- |
| `7KIZ A/B` | **354** (`A←D: 163`, `B←E: 163`, minor `28`) | `Leu45, Asp46, Phe47, Thr48, Phe49` (both chains) → pack against neighbour `Ser79, Phe81, Thr82, Ala85` | `Val187` (both chains) → neighbour `Phe25, Phe81, Leu84` |
| `5IJT E/F` | **409** (`E←B: 197`, `F←H: 207`, minor `5`) | `Leu45, Asp46, Phe47, Thr48, Phe49` (both chains) → pack against neighbour `Phe25, Ser79, Phe81, Thr82, Leu84, Ala85` | `E:Gly179, E:Asp181, F:Gly179` → neighbour `Gly23, Leu84, Asn88` |

**Implication:** The N-terminal anchor of the Cp-loop (`Leu45–Phe49`, directly upstream of `Val50–Cys51`) is directly buttressed by **`Phe81`** of the adjacent dimer in the decamer ring. Extracting a single dimer exposes `45–49` to solvent; monitor `45–49` stability in unbiased dimer MD before attributing any rapid unfolding to intrinsic monomer/dimer thermodynamics.

---

## 5. Candidate Collective Variables (CVs) for FF ↔ LU Sampling

Across all 10 chains of `7KIZ` (FF) and all 10 chains of `5IJT` (LU, 6 chains with resolved partner `Cys172`), the conformational transition is sharply localized to unwinding the first turn of helix α2 (**residues 50–52** flip from α-helical `ψ ≈ -35° to -55°` to extended/PPII `ψ ≈ +120° to +139°`, with chain `G` unwinding one residue further through `53`):

| Candidate CV | `7KIZ` FF (mean [range]) | `5IJT` LU (mean [range]) | `LU − FF` | Role in Sampling |
| --- | --- | --- | --- | --- |
| **`hbond_O50–N54`** (Å) | `3.16` [3.05–3.26] | `8.26` [7.68–11.24] | **+5.10 Å** | Primary α2 turn-1 H-bond breaking |
| **`hbond_O51–N55`** (Å) | `2.94` [2.88–3.04] | `6.96` [6.43–9.01] | **+4.02 Å** | Coupled α2 turn-1 H-bond breaking (2/2 intact in all FF, 0/2 in all LU) |
| **`d(Cys51.CA – Pro44.CA)`** (Å) | `7.22` [7.17–7.24] | `12.53` [11.83–13.06] | **+5.31 Å** | Ultra-clean, sidechain-agnostic Cp-loop opening CV |
| **`d(Cys51.SG – Arg127.CZ)`** (Å) | `3.86` [3.82–3.90] | `11.02` [7.51–14.47] | **+7.17 Å** | Directly measures Cp leaving catalytic pocket (sensitive to `CYS` vs `CYM` vs `CSO`!) |
| **`d(Cys51.SG – Thr48.OG1)`** (Å) | `3.35` [3.23–3.44] | `9.08` [7.73–10.92] | **+5.74 Å** | Active-site catalytic triad H-bond breaking |
| **`local_internal_48_55_ca_rmsd`** (Å) | `0.06` [0.00–0.08] | `2.55` [2.40–3.25] | **+2.50 Å** | Alignment-free local α2 RMSD (trivial to bias via OpenMM `RMSDForce`) |
| **`d(Cys51.SG – partner Cys172.SG)`** (Å) | `13.40` [13.35–13.47] | `2.06` [2.04–2.09] (n=6) | **−11.34 Å** | Interchain reactive approach (`C_P`–`C_R`) |
| **`d(Cys51.CA – partner Cys172.CA)`** (Å) | `10.10` [10.03–10.16] | `6.03` [5.90–6.17] (n=6) | **−4.07 Å** | Backbone `C_P`–`C_R` approach |
| **`d(Arg127.CZ – Arg150.CZ)`** (Å) | `6.15` [6.09–6.28] | `10.0–20.1` (n=6) | **+3.8 to +14 Å** | Secondary coupled loop rearrangement (monitor, don't initially bias) |

### Recommended 2D CV Pair for Enhanced Sampling (OpenMM-native, zero extra dependencies)
To probe **FF ↔ LU free-energy landscapes under a single fixed chemical state** (e.g., comparing `CYS`, `CYM`, and `CSO` sulphenic acid — answering Charlie's Slide 6 question directly!):
1. **CV1 (Local Cp-helix unfolding / pocket exit):** Either `local_internal_48_55_ca_rmsd` (`0.06 → 2.55 Å`, via OpenMM `RMSDForce`) **or** a smooth combination of `O50–N54` + `O51–N55` distances (or `Cys51.CA–Pro44.CA`, `7.2 → 12.5 Å`).
2. **CV2 (Resolving-cysteine approach):** `d(Cys51.SG – partner Cys172.SG)` (`13.4 → ~3.5 Å`, via OpenMM `CustomBondForce`), while monitoring `d(Cys51.SG – Arg127.CZ)`, `d(Arg127.CZ – Arg150.CZ)`, and C-terminal tail (165–198) contacts as post-hoc diagnostics.

---

## 6. Limitations & Next Checks
- Two crystal structures cannot establish conformational free energies, populations, or rates in solution.
- A single fixed-topology classical MD simulation cannot make/break the covalent S–S bond or interconvert `CYS`/`CYM`/`CSO`; comparing chemical states requires separate, matched-box Hamiltonians (same residues, water/ion count, force field) for each chemical state (`CYS`, `CYM`, `CSO`), or QM/MM / reactive ML potentials for the bond-forming step itself.
- Optional next offline/web check: compare against other deposited human PRDX2 structures (e.g. hyperoxidized `1QMV`, decamer-interface mutants) to verify how `48–55` and `146–150` behave across independent crystal forms and pH values.
