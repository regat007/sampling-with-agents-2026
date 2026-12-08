# PROPOSAL: Enhanced Sampling Design for PRDX2 FF $\leftrightarrow$ LU Free Energies

**Status:** `PROPOSAL` (drafted by Gemini for Report 02 & user/table-lead decision; **no enhanced-sampling runs started**).  
**Scientific question:** Within a single fixed chemical state of the human PRDX2 dimer (`CYM` thiolate vs `SOH` sulphenic acid vs `CYS` neutral thiol), what is the free-energy profile $\Delta G(\xi)$ for locally unfolding the peroxidatic-cysteine turn (`residues 48–55`, FF $\to$ LU), and does oxidation from `CYM` (`−1e`) to neutral `SOH` (`0e`) lower the unfolding free-energy barrier/cost?

**Why enhanced sampling is needed alongside unbiased replicas (C2):**
- Unbiased 50 ns replicas test **local stability and sub-100 ns breathing** of the FF pocket, but the biological FF $\to$ LU unfolding + disulfide resolution step in human PRDX2 occurs on much slower timescales (ms–s in kinetics; likely > µs for spontaneous full turn unwinding even if `SOH` lowers the barrier).
- To quantify **$\Delta G_{\text{FF}\to\text{LU}}$** and compare **chemical states** rigorously on a workshop GPU budget (RTX 5070 Laptop OpenCL: **~235 ns/day** for 36k-atom reduced/CYM/SOH dimers $\approx$ **10 ns/hour**), we need enhanced sampling under **one fixed Hamiltonian per state**.

---

## 1. Agreed Observable, Physical System, and CVs

- **Physical system:** Matched `His83=HIP` PRDX2 dimer (`7KIZ` A/B, residues 2–198, AMBER `ff14SB` + TIP3P + 0.15 M NaCl, 300 K, 1 bar NPT, 2 fs step, PME 1.0 nm).
- **Chemical states compared (matched box/His protonation):**
  1. **`cym_hip`** (catalytic thiolate `Cys51⁻`, native `ff14SB`) — physiological pre-reaction FF reference.
  2. **`soh_bbmatched`** (sulphenic acid `Cys51–SOH`, `ff14SB` backbone + Charlie's AM1-BCC `−S−OH` + GAFF2 bonded, `CX/2C`) — primary catalytic intermediate.
  3. **`cys_hip`** (neutral thiol `Cys51–SH`, native `ff14SB`) — control separating pure electrostatics (`−1e` $\to$ `0e`) from `−SOH` sterics/H-bonding.
  4. *(Optional sensitivity check)* **`soh`** (verbatim AM1-BCC backbone charges) to measure sensitivity to the `O51` backbone charge.
- **Note on symmetry:** Because the two active sites (Chain A and Chain B) are chemically identical and weakly coupled (Charlie's Slide 5), bias **Chain A's active site only** (leaving Chain B unbiased as an internal structural control, or biasing both independently in separate windows/replicas).
- **Primary 1D/2D Collective Variables (OpenMM-native, zero PLUMED dependency):**
  - **CV1 (local α2 N-terminal unfolding):** `local_internal_48_55_ca_rmsd` (`0.06 Å` FF $\to$ `2.55 Å` LU) via OpenMM `RMSDForce` on Chain A `CA` atoms of residues `48–55` against `7KIZ A` (alignment-free, smooth, strictly monotonic from FF to LU across all 50 human PRDX2 crystal chains).
  - **Alternative CV1 (backbone opening):** `d(Cys51.CA – Pro44.CA)` (`7.22 Å` FF $\to$ `12.53 Å` LU) via `CustomBondForce` (even simpler to bias, zero RMSD derivative singularities near 0 Å!). *Important note:* OpenMM `RMSDForce` gradients can be stiff near $\text{RMSD} \to 0$; pairing a `CustomBondForce` distance CV (e.g., `d(Cys51.CA–Pro44.CA)` or `d(O50–N54)`) or placing the lowest US window at `RMSD = 0.25 Å` avoids near-zero gradient noise.
  - **CV2 (pocket exit / reactive approach, for 2D or post-hoc reweighting):** `d(Cys51.SG – Arg127.CZ)` (`3.86 Å` $\to$ `11.02 Å`) or `d(Cys51.SG – partner Cys172.SG)` (`13.4 Å` $\to$ `~3.5 Å`).
  - **Unbiased diagnostics always logged:** `O50–N54`, `O51–N55`, `SG51–OG1_48`, `CZ127–CZ150` (`146–150` loop coupling), `tail 165–198 RMSD`, `45–49` decamer-interface stability, and `min_self_image_CA_A > 22 Å`.

---

## 2. Candidate Sampling Methods & Compute Budgets (RTX 5070 OpenCL, ~10 ns/hr)

| Option | Method | CV(s) Biased | Budget per State | Wall Time (2 states: `cym_hip` vs `soh_bbmatched`) | Strengths | Risks / Limitations |
| --- | --- | --- | --- | --- | --- | --- |
| **Option A** | **Unbiased MD (C2)** | None | 3 seeds × 50 ns = **150 ns** | ~30 GPU-hr (~1.25 days) | Zero bias artifact; tests fast destabilization & grafted-tail / `45–49` drift | Unlikely to observe full FF $\to$ LU unfolding; no $\Delta G_{\text{FF}\to\text{LU}}$ |
| **Option B (Recommended)** | **1D Umbrella Sampling + MBAR** (seeded by slow steered MD from FF $\to$ LU, plus reverse check) | `d(Cys51.CA – Pro44.CA)` (`7.0 → 13.0 Å`, 16 windows × 0.4 Å, $k=1500\text{ kJ/mol/nm}^2$) **or** `local 48–55 RMSD` (`0.25 → 2.65 Å`) | 16 windows × 8–10 ns = **128–160 ns** | ~25–32 GPU-hr (~1 day) — or fast workshop pilot: 16 × 3 ns = **48 ns/state (~5 hr/state)** | Exact OpenMM-native (`CustomBondForce`/`RMSDForce`), embarrassment-free overlap/MBAR error bars, easy forward vs reverse hysteresis check | Hidden orthogonal barriers (`O50–N54` / `Arg150` / `C-tail` relaxation) can cause hysteresis if windows are too short |
| **Option C** | **Well-Tempered Metadynamics (`openmm.app.Metadynamics`)** | 2D: `(d(O50–N54), d(Cys51.SG–Arg127.CZ))` or 1D `d(CA51–CA44)` ($\gamma=12$, height `0.8 kJ/mol`, pace `1 ps`) | 2 replicas × 75–100 ns = **150–200 ns** | ~30–40 GPU-hr (pilot: 1 × 50 ns = **5 hr/state**) | Native in OpenMM 8.2; explores 2D pathways & coupled `Arg150`/tail rearrangements without pre-defining a steered path | Can drift into non-native unfolded states without upper wall restraints; convergence requires multiple recrossings |
| **Option D (Workshop benchmark)** | **Head-to-head US vs WT-MetaD at matched budget** | Same CV (`d(CA51–CA44)`, 1D) on **`cym_hip`** and **`soh_bbmatched`** | **50 ns/method/state** (pilot) or **150 ns/method/state** (full) | Pilot: **20 GPU-hr total** (4 runs × 50 ns) | Directly answers **both** Charlie's PRDX2 question ($\Delta\Delta G_{\text{FF}\to\text{LU}}$ for `SOH` vs `CYM`) **and** the workshop's sampling-method comparison goal | Requires disciplined convergence checks (overlap, recrossing count, block-averaged PMF uncertainty) |

---

## 3. Validation & Convergence Protocol (Required Before Reporting Free Energies)
1. **Separate free energies from kinetics:** PMFs give equilibrium $\Delta G(\xi)$ under fixed topology/protonation only—not physical transition rates or chemical bond-formation barriers.
2. **Hysteresis check:** For US, seed a subset of windows from both forward (FF $\to$ LU) and reverse (LU $\to$ FF) steered paths and compare first-half vs second-half PMFs.
3. **Orthogonal slow degrees of freedom:** Always plot `O50–N54`, `O51–N55`, `local 48–55 RMSD`, `CZ127–CZ150`, and `partner Cys172` distance as functions of the biased CV to verify the unfolded endpoint actually matches the `5IJT` LU helix unwinding rather than a distorted artifact.
4. **Dimer boundary check:** Monitor residues `45–49` (which lose `Phe81` decamer packing) and `min_self_image_CA_A > 22 Å` throughout every window/trajectory.
