# Experimental Prx Family Atlas and Crystal Validation (Gemini — ready for Report 02 / Final Report)

**Figure:** `challenges/prdx2/analysis/family_atlas/atlas_overlay.png`  
**Provenance:** RCSB sequence search against human PRDX2 (`7KIZ` chain A, identity $\ge 30\%$, $E \le 10^{-20}$; Claude's `analysis/family_atlas/build_atlas.py`, 133 PDB entries / 1,012 chains, 1,009 chains with both CVs resolved) + 2D CV overlay, quadrant audit, and `3TJJ` active-site superposition (`analysis/family_atlas/plot_atlas_overlay.py` -> `atlas_quadrant_audit.json`, `flagged_quadrants.csv`).

---

## Testing the Charge-Lock Prediction Across 1,009 Experimental Prx Crystal Chains

To test our simulation mechanism against experimental structural biology across the entire peroxiredoxin family, we mapped **1,009 chains from 133 homologous PDB entries** (sequence identity $\ge 30\%$ to human PRDX2) onto the two order parameters that separate our `CYM` and `SOH` TMD trajectories: helix $\alpha 2$ first-turn unwinding (`O50–N54`, open $> 4.5\text{ \AA}$) and peroxidatic side-chain release from the catalytic arginine (`Cp Sγ/Oγ – ArgI Cζ`, released $> 6.0\text{ \AA}$). Overlaying all 10 `CYM` (blue) and 10 `SOH` (orange) TMD paths alongside our 1 ns unbiased `SOH` release endpoints yields four independent experimental confirmations of our simulation findings:

1. **Negatively charged oxidised Cp states (`CSD`, `OCS`, $-1$) are 98.8% locked in FF on `ArgI`:**
   - **Sulfinic acid (`CSD`, $-1$):** `0 / 32` chains (`0 / 4` PDB entries, including human PRDX2 `1QMV`) release $> 6\text{ \AA}$ — 100% reside in `Q1` (FF locked).
   - **Sulfonic acid (`OCS`, $-1$):** `1 / 49` chains (`1 / 7` PDB entries) release $> 6\text{ \AA}$ (sole outlier: `4XS4` chain B, *S. typhimurium* AhpC `C165S` mixed crystal); `48 / 49` chains reside strictly in `Q1`.
   - This directly supports the electrostatic charge-lock mechanism: a $-1$ charge on Cp holds the active site tightly locked onto `ArgI`.

2. **Neutral sulfenic acid (`CSO`) populates *both* FF and full LU — including a human typical 2-Cys Prx (`3TJJ`):**
   - Searching the full PDB atlas uncovered **`3TJJ`** (*Homo sapiens* PRDX4 `C245A` Cr-knockout trapped in the sulfenylated `CSO124` state, $1.91\text{ \AA}$ resolution, 60% sequence identity to PRDX2) — a human typical 2-Cys `CSO` structure missed by targeted PRDX1/2/AhpC/Tsa1 literature searches.
   - All **5 / 5 chains of `3TJJ`** sit in `Q4` (full LU, Cp released: `O50–N54 = 8.09–8.33 Å`, `O51–N55 = 6.82–7.02 Å`, `CSO124.SG – Arg200.CZ = 10.87–12.32 Å`), right where our `SOH` TMD trajectories climb.
   - By contrast, full-length human PRDX4 `CSO` (`3TKS`, 2 chains, `O50–N54 = 3.18–3.20 Å`, `Cp–ArgI = 4.06–4.25 Å`), yeast mPrx (`5YKJ`, 1 chain), and archaeal *A. pernix* sulfurane (`2ZCT`, 10 chains) sit in `Q1` (FF locked). Thus **neutral `CSO` experimentally samples both FF and full LU** (`5 / 18` chains, `1 / 4` PDB entries in `Q4`), consistent with oxidation weakening the `ArgI` lock without rigidly forcing LU.

3. **Active-site superposition of `3TJJ` onto our pulled PRDX2 `SOH` endpoint validates the loop model and solves the `Arg150` question:**
   - Superposing `3TJJ` chain A onto `outputs/claude/structures/SOH_LU_pulled_end00.pdb` yields a local `48–55` C$\alpha$ RMSD of **`0.692 Å` (chain A) / `0.744 Å` (chain B)** (core C$\alpha$ RMSD `0.830 / 0.788 Å`; loop-in-core-frame RMSD `1.356 / 1.367 Å`), confirming our `SOH` TMD endpoint closely reproduces the experimental human `CSO` LU backbone.
   - **Crucially, `ArgII` (`Arg223` in PRDX4, equivalent to PRDX2 `Arg150`) does NOT flip out in `3TJJ`:** across all 5 chains of `3TJJ`, `ArgI–ArgII` (`CZ200–CZ223`) remains **`5.84–6.02 Å`**, matching our pulled PRDX2 `SOH` endpoints (`6.09 / 6.51 Å`). Thus `Arg150` flip-out (`17–18 Å` in disulfide `5IJT`) is **not** part of the human sulfenic-acid `FF → LU` transition; the remaining structural gap between our 150 ps pulled `SOH` endpoint and `3TJJ` is full side-chain swing-out (`SG51–CZ127 = 7.0 Å` vs `10.9–12.3 Å`).

4. **Quadrant occupancy confirms the contact-breaking sequence and the existence of the decoupled `Q3` intermediate:**
   - **`Q2` (FF loop, Cp released) is virtually empty (0 wild-type crystals):** only 2 PDB entries / 4 chains (`0.4%` of 1,009) fall in `Q2` — `3ZLP` (*S. mansoni* `C48P` Proline mutant) and `5UKA` (*S. typhimurium* AhpC `E49Q` mutant, borderline `O50–N54 = 4.00–4.09 Å`, `Cp–ArgI = 6.04–6.18 Å`). This independently confirms our TMD contact-breaking order: **helix $\alpha 2$ (`O50–N54`) must unwind before Cp can release from `ArgI`.**
   - **`Q3` (loop open, Cp still locked on `ArgI` — our `CYM` TMD zone) contains 11 PDB entries / 46 chains:** notably bovine PRDX3 (`1ZYE`, `4MH2`, 12 chains each, `2.20 Å`, 54% ID: partially unwound `O50–N54 = 4.95–5.67 Å` with `Cp–ArgI = 3.60–5.17 Å`), plus lower-resolution (`3.0–3.2 Å`) open-loop/Arg-bound `CYS` chains in `1E2Y` (*C. fasciculata*, 7 chains), `3ZVJ` (*S. mansoni*, 3 chains), `5JLY` (*S. japonicum*, 2 chains), inhibitor-bound human PRDX1 `9DEX` (`2.30 Å`, 2 chains), and three *Plasmodium* disulfides (`2C0D`, `2H66`, `4L0U`).
   - **Cp mutants (`C→S/A/P`, etc.):** `241 / 285` chains (`33 / 36` PDBs) sit in `Q1`, and excluding the `3ZLP` `C48P` mutant (`35` chains in `Q2/Q3/Q4`), `241 / 248` (`97%`) of `C→S/A` mimics sit locked in `Q1`, confirming the literature caveat (PMID 24175952) that `C→S` mutants over-stabilise FF.

### Summary Table (1,009 chains / 133 PDB entries)

| Cp chemistry category | Q1: FF locked (ch / PDB) | Q2: FF, Cp off (ch / PDB) | Q3: LU, Cp on Arg (ch / PDB) | Q4: Full LU, Cp off (ch / PDB) | % chains released ($> 6\text{ \AA}$) |
|---|---:|---:|---:|---:|---:|
| `CSD` (sulfinic, $-1$) | 32 / 4 | 0 / 0 | 0 / 0 | 0 / 0 | **0%** |
| `OCS` (sulfonic, $-1$) | 48 / 6 | 0 / 0 | 0 / 0 | 1 / 1 | **2%** |
| `CSO` (sulfenic, neutral) | 13 / 3 | 0 / 0 | 0 / 0 | 5 / 1 (`3TJJ`) | **28%** |
| `Cp mutant` (`Ser/Ala/Pro`, etc.) | 241 / 33 | 2 / 1 (`3ZLP`) | 2 / 1 (`3ZLP`) | 40 / 5 | **15%** (`3%` excl. `3ZLP`) |
| `CYS` (non-disulfide / Cr unresolved) | 234 / 36 | 2 / 1 (`5UKA`) | 40 / 7 | 252 / 51 | **48%** *(see caveat)* |
| `Disulfide` (`S–S ≤ 2.6 Å`) | 0 / 0 | 0 / 0 | 4 / 3 | 93 / 23 | **96%** |

### Explicit Caveats for the Crystal Atlas
- **Chain vs PDB-entry multiplicity:** Decameric crystals contribute 10 chains per PDB entry, so both per-chain and per-PDB-entry counts are reported.
- **`CYS` (non-disulfide) in `Q4` (`252` chains) is NOT purely reduced thiolate:** `75 / 252` chains lack a resolved partner `Cr` (disordered C-terminal tail typical of LU crystals) and `56 / 252` have `oxid` or `disulf` in their PDB title (oxidised/LU structures with unresolved `Cr` or radiation-cleaved/elongated `S···S`). Nonetheless, genuine reduced-enzyme LU chains exist in homologs, consistent with the pre-existing `FF ⇌ LU` equilibrium in the literature.
- **Mixed crystallisation pH, partial occupancies, and resolution:** Several `Q3` entries (`1E2Y`, `3ZVJ`, `5JLY`) are $3.0\text{–}3.2\text{ \AA}$ resolution; `4MH2` ($2.20\text{ \AA}$) and `9DEX` ($2.30\text{ \AA}$) provide higher-resolution support.
