# Redox-linked FF ↔ LU transition in human PRDX2 and typical 2-Cys peroxiredoxins: literature review for MD/metadynamics benchmarking

*Prepared 8 Dec 2026 for the PRDX2 challenge (Sampling with Agents workshop). Sources were retrieved and checked through PubMed (metadata, abstracts and, where marked, PMC full text) and RCSB PDB entry pages. Every claim cites a PMID, DOI or PDB ID. Where nothing was found, the review says "not found" and gives no guess.*

**Labels used throughout**
- **[H]** human PRDX2 · **[Hom]** homolog (species named) 
- **[Exp]** experimental measurement · **[Comp]** computational prediction 
- **FT** = checked in PMC full text; **Abs** = checked in the abstract only; **PDB** = checked on the RCSB entry page.

**Numbering caveat.** This review uses the workshop numbering (Cp = Cys51, Cr = Cys172, Arg127, Arg150). Peskin et al. 2021 (PMID 33667550, the 7KIZ paper) numbers the peroxidatic Cys as **C52**, an offset of 1 caused by counting the initiator Met. Check the numbering convention of each paper before you transfer residue numbers.

---

## 0. Key take-aways for the simulations

1. **Resolution in PRDX2 is slow and is limited by the conformational change, not by the chemistry.** k_res is about 0.2 to 2 s⁻¹ [H][Exp], compared with 9 to 13 s⁻¹ for PRDX1 and 75 to 105 s⁻¹ for AhpC. Portillo-Ledesma et al. attribute the slow rate to a "structural restriction that hinders the access to the LU conformation" (PMID 29553725, FT).
2. **No direct FF↔LU exchange rate has been measured for any typical 2-Cys Prx.** The only NMR exchange rate cited for a Prx comes from monomeric *A. thaliana* PrxQ, at about 1650 s⁻¹ (PMID 21798375, cited in PMID 29553725). That protein belongs to a different subfamily.
3. **Sulfenic acid probably destabilises FF, but in a 2-Cys Prx this is inferred, not observed.** The direct structural evidence comes from *X. campestris* PrxQ, where sulfenate formation "can strongly promote local unfolding" (PMID 27594682). In the reduced state, FF and LU are a finely balanced, thermodynamically linked equilibrium (StAhpC; PMID 24175952).
4. **Protonation states at pH 7.4 [H][Exp] (PMID 29553725, FT):** Cys51-SH has pKa 4.8, so it is a thiolate. Cys51-SOH has pKa 7.0, so the population is roughly 70% SO⁻ at pH 7.4 (our Henderson–Hasselbalch estimate). Cys172-SH has pKa 8.5 by alkylation, or 8.0 from kinetic fits, so it is mostly a thiol. **Both CSO (neutral) and CSO⁻ (sulfenate) are therefore physically relevant at pH 7.4.**
5. **No published free energy (ΔG_FF→LU) or barrier (ΔG‡) for any typical 2-Cys Prx was found.** The only enhanced-sampling FF↔LU study found is on *E. coli* Tpx, a monomeric atypical Prx (PMID 32319475). Your PRDX2 metadynamics would be a first, so it has no direct literature benchmark.

---

## 1. Timing and kinetics of FF → LU in the catalytic cycle

### 1a. Rate constants

| Step | Human PRDX2 [H] | Human PRDX1 [Hom] | *S. typhimurium* AhpC [Hom] | Method | Source |
|---|---|---|---|---|---|
| k_perox (H₂O₂), M⁻¹ s⁻¹ | 1.3 × 10⁷ | — | — | HRP competition, pH 7.4 [Exp] | PMID 17329258, DOI 10.1074/jbc.M700339200 (Abs) |
| | 1.0 × 10⁸ (25 °C, pH 7.4) | — | — | Competition kinetics, erythrocyte PRDX2 [Exp] | PMID 19061854, DOI 10.1016/j.abb.2008.11.017 (Abs) |
| | 1.59 × 10⁸ | 1.1 × 10⁸ | 1.36 × 10⁸ (H₂O₂ binding step k₁) | Trp fluorescence, stopped flow [Exp] | PMID 29553725 (FT); AhpC: PMID 25633283, DOI 10.1021/bi501515w (Abs) |
| Sulfenic acid formation after binding | — | — | 620 s⁻¹ | Trp fluorescence, 3-step model [Exp] | PMID 25633283 (Abs) |
| k_res (SOH → S–S), s⁻¹ | 2 (MS competition); 0.2 (fluorescence); 0.64 at pH 7.4 (interpolated) | 11; 12.9 at pH 7.4 | 75; 104.8 at pH 7.4 | MS competition / intrinsic fluorescence [Exp] | PMID 23543738 (Abs); PMID 30284335, DOI 10.1002/pro.3520 (Abs); PMID 29553725 (FT); PMID 25633283 (Abs) |
| k_res at pH 6.0, s⁻¹ | 0.15 | 4.61 | 11.8 | Interpolated from pH profiles [Exp] | PMID 29553725 (FT, Table 3) |
| k_hyperox (SOH + H₂O₂), M⁻¹ s⁻¹ | 1.2 × 10⁴ (MS); about 2 × 10³ (fluorescence) | about 2 × 10³ | AhpC: resistant (no value found) | MS / fluorescence [Exp] | PMID 23543738, DOI 10.1074/jbc.M113.460881 (Abs); PMID 30284335 (Abs) |
| Disulfide reduction (Trx/AhpF), M⁻¹ s⁻¹ | 10⁵–10⁶ (range across Trxs) | 10⁵–10⁶ | 2.3 × 10⁷ (AhpF) | Stopped-flow fluorescence [Exp] | PMID 37985387, DOI 10.1111/febs.17006 (Abs); PMID 25633283 (Abs) |
| FF ↔ LU exchange (k_LU, k_FF) | **Not measured (not found)** | **Not found** | **Not found** | — | — |
| FF ↔ LU exchange, other subfamily | — | — | *A. thaliana* PrxQ (monomer): about 1650 s⁻¹, µs–ms dynamics in the reduced state | NMR R₂ relaxation [Exp] | PMID 21798375, DOI 10.1016/j.bbapap.2011.07.011 (Abs; the number is as cited in PMID 29553725) |

**Kinetic model linking k_res to FF/LU [Exp interpretation] (PMID 29553725, FT, Table 4).** The authors write the reaction as (SOH)_FF ⇌ (SOH)_LU → S–S. Under prior equilibrium, k_res ≈ k_LU·k₂/(k_LU + k_FF). If FF is favoured (k_LU ≪ k_FF), resolution is slow even when the conformational change itself is fast. The rate is limited by the equilibrium LU population, not by the transition time.

*Benchmark implication (our inference, not a literature result):* to compare with experiment, compute ΔG_FF→LU in the CSO state rather than a transition time. A crude bound follows from the effective molarities in PMID 29553725 (Table 3), which put the PRDX2 LU population for productive encounter at about 10⁻⁴ or lower relative to a free cysteine pair. This assumes k₂ approximately equals the small-molecule condensation rate, so treat it only as an order-of-magnitude bracket.

**Other modulators of k_res [H][Exp]**
- Nitration of Tyr193 in the C-terminal YF motif makes PRDX2 faster at forming the disulfide and more resistant to hyperoxidation. This is consistent with destabilisation of FF and the C-terminus (PMID 24719319, DOI 10.1074/jbc.M113.539213, Abs).
- Cr mutations C172D and C172W cut both oxidation and hyperoxidation rates by about 100-fold and weaken the decamer. C172S has minimal kinetic effect but is more flexible and a weaker decamer (PMID 33667550, DOI 10.1016/j.jbc.2021.100494, Abs).

### 1b. When does FF → LU happen?

| Question | Evidence | System | Type | Source |
|---|---|---|---|---|
| Does a pre-existing FF ⇌ LU equilibrium exist in the reduced enzyme? | Yes. Reduced wild-type StAhpC crystals hold both FF and LU. Folding of the active-site loop and the C-terminus is thermodynamically linked. A Cp→Ser mutation stabilises FF, so C→S mimics overstate FF stability. | StAhpC [Hom] | Exp (X-ray) | PMID 24175952, DOI 10.1021/bi4011573 (Abs) |
| | Iodoacetamide alkylation of AhpC Cp gives an unperturbed pKa of 7.9–8.7, attributed to reaction with the LU, flipped-out conformation. This implies LU is populated in the reduced enzyme. | StAhpC [Hom] | Exp | PMID 18986167, DOI 10.1021/bi801718d (Abs) |
| | The reduced Cp-loop is dynamic, and these dynamics are needed for efficient catalysis. | *E. coli* AhpC [Hom] | Exp | PMID 29474868, DOI 10.1016/j.freeradbiomed.2018.02.027 (Abs) |
| Does sulfenic acid trigger LU? | Sulfenate shows a "highly non-standard geometry". The authors infer that its formation "can strongly promote local unfolding". When LU is blocked by crystal contacts, hyperoxidation happens readily. | *X. campestris* PrxQ [Hom, different subfamily] | Exp (X-ray) + Comp (QM) | PMID 27594682, DOI 10.1016/j.str.2016.07.012 (Abs + PMC text) |
| | pKa shifts for Cp-SOH and the Cr thiol on sulfenylation suggest that the active-site environment changes before LU. The authors propose that the bulkier, more H-bonding SOH "could result in a destabilization of the FF conformer". | PRDX1, PRDX2, PRDX5, AhpC | Exp + interpretation | PMID 29553725 (FT) |
| Human PRDX2 directly | **No experiment found that separates pre-existing LU from SOH-induced LU in PRDX2.** | [H] | — | — |

**Consensus, stated cautiously.** FF is the substrate-ready state, and LU is required for resolution. Homolog structures suggest that the reduced enzyme can sample LU, so FF⇌LU is a pre-existing but FF-biased equilibrium. Sulfenic acid formation is proposed, and in PrxQ structurally supported, to shift that equilibrium towards LU. For human PRDX2 the mechanism is inferred from homologs and kinetics, not observed directly.

---

## 2. Structural evidence for the sulfenic acid (CSO) intermediate

**Human PRDX2 [H]:** the deposits are reduced 7KIZ (WT) and 7KJ1 (C172S), from Peskin et al. 2021 (PMID 33667550); hyperoxidized 1QMV (Cys51-SO₂H, decamer, Schröder et al. 2000, PMID 10873855, DOI 10.1016/s0969-2126(00)00147-7); hyperoxidized 7KJ0; and disulfide 5IJT (Bolduc et al. 2018, PMID 29884768, DOI 10.1074/jbc.RA117.001690). **No PRDX2 CSO structure exists**, which agrees with the repo survey `challenges/prdx2/analysis/pdb_survey/SUMMARY.md`.

| PDB | Protein / organism | Prx class | Cp state | Cp-loop conformation | Arg (ArgI-equivalent) behaviour | Source |
|---|---|---|---|---|---|---|
| **5IMC** | PrxQ, *X. campestris* | PrxQ (intramolecular 2-Cys) | Sulfenate (CP-SO), occupancy about 0.5, pH 4.5 | FF | Arg123 gives the only standard H-bond to the SO oxygen | PMID 27594682 (PMC text) |
| **5IMF** | same | same | "Inverted" sulfenate, occupancy about 0.1 | FF | Arg123 flips out of the active site, away from Cp | PMID 27594682 |
| 5IIZ / 5INY | same | same | Thiolate / sulfinate | FF | Arg123 takes a third conformation coordinating SO₂ | PMID 27594682 |
| **2ZCT** | ApTPx, *Aeropyrum pernix* K1 | 2-Cys Prx (subfamily not verified here) | Annotated **CSO** on RCSB, 1.70 Å. The paper describes a "sulfenic acid derivative" that is a hypervalent sulfurane with Sγ bonded to His42 Nδ1 | Loop conformation **not stated** in the paper text checked | Arg126 swings away in the pre-oxidation form; not described for 2ZCT | PMID 18436649, DOI 10.1073/pnas.0709822105 (Abs + PMC text); PDB 2ZCT |
| 2NVL, 2E2G, 2E2M | same | same | Listed in the paper's deposition note alongside the forms; 2E2M is sulfinic (CSD), 2E2G is pre-oxidation | Not stated | — | PMID 18436649; PDB pages. *The state assignment of 2NVL vs 2ZCT is ambiguous in the paper text; check the mmCIF.* |
| **1XVW** | AhpE, *M. tuberculosis* | 1-Cys (AhpE subfamily) | Cys45-SOH (CSO in chains A, B) | In the reduced form (1XXU), an external loop changes conformation so that Arg116 stabilises the thiolate. The abstract implies Arg116 is not in that position in the CSO form. | Arg116 | PMID 15701515, DOI 10.1016/j.jmb.2004.12.046 (Abs); PDB 1XVW |
| **1PRX** | Human PRDX6 | 1-Cys (Prx6 subfamily) | Cys47 "exists as cysteine-sulfenic acid in the crystal" | Not extracted | Not extracted | Choi et al. 1998, *Nat Struct Biol* 5:400, DOI 10.1038/nsb0598-400 (abstract via publisher page) |
| AhpC, Tsa1, PRDX1 | — | Typical 2-Cys | **No CSO structure found** in this search | — | — | Tsa1 C47S decamer with DTT (FF-like), PMID 22985967, is a C→S mimic, not CSO |

**Takeaway.** No CSO structure of PRDX1, PRDX2, AhpC or Tsa1 was found. The closest 2-Cys example is archaeal ApTPx (2ZCT), and it is an unusual sulfurane. The best-characterised sulfenate geometry is in PrxQ (5IMC and 5IMF), where the active site stays FF in the crystal and the conserved Arg either H-bonds the SO oxygen or flips out. **The Arg-flip-out in the inverted sulfenate (5IMF) is the closest structural analogue to the "loss of the Arg127 lock" hypothesis in your repo.** It comes from a different Prx subfamily with an intramolecular Cr.

---

## 3. Protonation states and active-site electrostatics

### 3a. pKa values

| Group | Human PRDX2 [H][Exp] | Homologs [Hom][Exp] | Method | Source |
|---|---|---|---|---|
| Cp-SH (Cys51) | **4.8 ± 0.1** | AhpC 5.84–5.94; yeast typical 2-Cys Prxs 5.4 and 6.0 (as cited); AhpC by iodoacetamide 7.9–8.7, attributed to the LU conformer | Monobromobimane alkylation pH profile (PRDX2); HRP competition and ε₂₄₀ (AhpC) | PMID 29553725 (FT, Table 2); PMID 18986167 (Abs) |
| Cp-SOH (Cys51-SOH) | **7.0 ± 0.1** | PRDX1 6.8; AhpC 7.22 (WT), 6.1 (C165S, as cited); PRDX5 5.9; MtAhpE 6.6 (as cited) | Kinetic fit of the k_res pH profile | PMID 29553725 (FT, Table 2) |
| Cr-SH (Cys172) | **8.5 ± 0.2** (alkylation); 8.0 ± 0.2 (kinetic fit) | AhpC 8.7 / 8.3; PRDX1 7.4 (fit) | Alkylation / kinetic fit | PMID 29553725 (FT, Table 2) |
| Arg mutants shift Cp pKa | — | AhpC T43V, R119A, E49Q and decamer-breaking T77I raise the Cp pKa by 1–1.3 units | pH-dependent assays | PMID 28375740, DOI 10.1089/ars.2016.6922 (Abs) |

**Is -SOH or -SO⁻ dominant at pH 7?** With pKa 7.0, SOH and SO⁻ are about 50:50 at pH 7.0 and about 30:70 at pH 7.4. This is our Henderson–Hasselbalch arithmetic on the PMID 29553725 value. The kinetic analysis in that paper finds the productive resolution channel is **Cr-S⁻ + Cp-SOH** (k₂A), which is more than 30-fold faster than Cr-S⁻ + Cp-SO⁻ [Exp]. *Implication for MD:* the neutral CSO model represents the resolution-competent electrophile, and CSO⁻ (sulfenate) is the other major population at physiological pH. A charged-sulfenate run would test whether the −1 charge, rather than the oxygen, restores the Arg127 "lock". The literature does not settle this.

### 3b. Functional roles of specific residues

| Residue(s) (workshop numbering) | Finding | System | Type | Source |
|---|---|---|---|---|
| **Arg127 (ArgI) / Arg150 (ArgII)** | Mutating ArgI or ArgII costs about 5 orders of magnitude in k(H₂O₂), and the double mutant costs about 2 more. G4 calculations with guanidinium show ArgI activates peroxide, with ArgII H-bonding to it. *The paper gives Prx3 numbers (R123, R146); mapping to PRDX2 R127/R150 is by homology and is our inference.* | Human PRDX2 and PRDX3 [H] | Exp + Comp (G4 QM) | PMID 21385867, DOI 10.1074/jbc.M111.232355 (Abs) |
| ArgI equivalent | The Arg119 side chain "must be properly situated for efficient catalysis". Many active-site mutants alter FF loop stability in crystals. | StAhpC [Hom] | Exp | PMID 28375740 (Abs) |
| Conserved Thr/Arg/Pro/Cp tetrad | The H-bond network stabilises the SN2 transition state, an "oxygen track" for peroxide | Human PRDX5 and others [Hom] | Exp (X-ray) | PMID 20643143, DOI 10.1016/j.jmb.2010.07.022 (Abs); review PMID 20969484 |
| Glu50 / Arg146 (Tsa1) | Stabilise the Cp α-helix. Mutants keep H₂O₂ reactivity (about 10⁶ M⁻¹ s⁻¹) but lose Trx-dependent turnover. | *S. cerevisiae* Tsa1 [Hom] | Exp | PMID 22985967, DOI 10.1016/j.jmb.2012.09.008 (Abs) |
| GGLG and C-terminal YF motifs | These make eukaryotic 2-Cys Prxs sensitive to hyperoxidation by slowing LU (the "floodgate" hypothesis) | AhpC vs eukaryotic [Hom] | Exp (X-ray + sequence) | PMID 12714747, DOI 10.1126/science.1080405 (Abs) |
| Motifs A and B | Introducing them into PRDX1 makes it about 100-fold more resistant to hyperoxidation. Removing them from AhpC makes it about 800-fold more sensitive. Three regions rearrange in catalysis (from the 5IJT comparison). | PRDX1, PRDX2, AhpC | Exp | PMID 29884768 (Abs) |
| F45 in the Cp-loop (*E. coli* AhpC) | F45A and F45P change reduced Cp-loop dynamics, catalysis, oligomerisation and overoxidation | *E. coli* AhpC [Hom] | Exp | PMID 29474868 (Abs) |
| **His83–Asp46 pair** | **No study found** that addresses this pair in any 2-Cys Prx | — | — | — |

---

## 4. Dimer vs decamer coupling

| Finding | System | Type | Source |
|---|---|---|---|
| Reduced PRDX2 is a very tight decamer: K_d < 10⁻²³ M⁴ (five dimers), "confirms the enzyme exists as a decamer in vivo" | Erythrocyte PRDX2 [H] | Exp | PMID 19061854 (Abs) |
| Hyperoxidized PRDX2 crystallises as a stable decamer; "oxidation of Cys51 appears to have trapped the structure into a stable decamer" (sedimentation) | PRDX2 [H] (1QMV) | Exp | PMID 10873855 (Abs) |
| C172S, C172D and C172W are weaker decamers (SEC, AUC). C172D and C172W show C-terminal unfolding (SAXS) and about 100-fold lower H₂O₂ reactivity, which links C-terminal and decamer integrity to active-site geometry. | PRDX2 [H] | Exp | PMID 33667550 (Abs) |
| Oxidation (disulfide) favours the dimer. A loop containing Cp "acts to buttress the oligomerization interface in the reduced, decameric enzyme". | StAhpC [Hom] | Exp (AUC, DLS, X-ray) | PMID 11969410, DOI 10.1021/bi012173m (Abs) |
| Decamer-disrupting T77I/T77D lower catalytic efficiency about 100-fold, lower hyperoxidation susceptibility and raise active-site-loop B-factors. Decamer-stabilising T77V is slightly more active. The authors hypothesise that "decamer-building interactions serve to stabilize a loop that forms the peroxidatic active site". | StAhpC [Hom] | Exp | PMID 16060667, DOI 10.1021/bi050448i (Abs) |
| HDX-MS: T77I (decamer disruption) increases mobility of the α4 helix at the dimer–dimer interface and of regions around the Cp-loop. Disulfide formation modulates loop motility. | StAhpC [Hom] | Exp (HDX-MS) | PMID 21516234, DOI 10.1016/j.ijms.2010.08.018 (Abs) |
| HDX-MS of oxidised PRDX2: increased exchange in the C-terminal region | PRDX2 [H] | Exp (HDX-MS) | PMID 27703196, DOI 10.1038/srep34432 (Abs) |
| In living cells, the dimer–decamer equilibrium is "delicately balanced" and shifted by single-atom changes. Its relation to disulfide formation is "more complex than previously thought". | Human Prxs in cells | Exp (homo-FRET) | PMID 32601209, DOI 10.1073/pnas.1915275117 (Abs) |
| Disulfide formation induces µs-timescale dynamics ("structural frustration") in the Tsa1 decamer and in a designed dimeric mutant | *S. cerevisiae* Tsa1 [Hom] | Exp (MAS and solution NMR) | PMID 37140345, DOI 10.1021/jacs.3c01200 (Abs) |
| AhpC's reductant AhpF prefers decamers | StAhpC [Hom] | Exp | PMID 28375740 (Abs) |
| **Phe81 packing against Leu45–Phe49 in PRDX2** | **No residue-specific study found** | — | — |
| **Quantitative ΔΔG(FF→LU) between dimer and decamer** | **Not found for any 2-Cys Prx** | — | — |
| **Does Cys51-SOH itself trigger decamer → dimer dissociation?** | **Not found.** The evidence covers disulfide-driven dissociation (AhpC) and redox-linked oligomer changes in general. Hyperoxidised (SO₂H) PRDX2 stays decameric (1QMV). | — | — |

**Implication for the dimer approximation (our inference).** Homolog mutagenesis and HDX show that the dimer–dimer interface stabilises the FF Cp-loop. An isolated dimer is therefore expected to **overestimate the LU population**, so ΔG_FF→LU would come out less positive than in the decamer. The size of this bias has not been measured. A useful control is to run reduced Cys51-S⁻ dimers, where FF should dominate, as a baseline before you interpret CSO shifts.

---

## 5. Prior MD, enhanced sampling and QM/MM

| Study | System / oligomer | Method | Force field, CSO parameterisation, CVs | Reported energetics | Type | Source |
|---|---|---|---|---|---|---|
| Vazquez et al. 2020 | *E. coli* thiol peroxidase (Tpx, atypical 2-Cys, intramolecular); monomer in solution | Conventional MD plus "an enhanced conformational sampling technique"; several oxidation and protonation states of Cp and Cr | **Not extracted** (abstract only; full text not available here) | FF→LU barrier higher than LU→FF (qualitative in the abstract). In-silico αH3 point mutants increase LU events. | Comp | PMID 32319475, DOI 10.1039/d0cp00140f (Abs) |
| Perkins et al. 2016 | *X. campestris* PrxQ | Crystallography plus QM (Cheong lab coauthors) | Not extracted | Sulfenate geometry "highly non-standard", interpreted as high-energy and LU-promoting | Exp + Comp | PMID 27594682 |
| Nagy et al. 2011 | Guanidinium/thiolate/H₂O₂ cluster models of the PRDX2/3 site | Ab initio G4 | n/a (QM cluster) | Two transition structures with rate enhancements consistent with Arg-mutant data | Comp | PMID 21385867 |
| Zeida et al. 2014 | *M. tuberculosis* AhpE | QM/MM plus experimental activation parameters | Not extracted | Protein lowers ΔH‡ with an unfavourable entropic term; H-bond network activates both thiolate and peroxide | Exp + Comp | PMID 25045760, DOI 10.1039/c4cc02899f (Abs) |
| Zeida et al. 2015 | MtAhpE | MD plus QM/MM free-energy profile | Not extracted | Reaction free-energy profile favours fatty-acid hydroperoxides over H₂O₂ | Comp | PMID 26569371, DOI 10.1021/acs.biochem.5b00758 (Abs) |
| Semelak et al. 2020 | MtAhpE (sulfenic acid + H₂O₂) | DFT/AMBER QM/MM | Uses AMBER for the MM region (the CSO treatment in the QM region is not stated in the abstract) | The enzyme environment disfavours overoxidation | Comp | PMID 31718175, DOI 10.1021/acs.jcim.9b00817 (Abs) |
| Oláh et al. 2015 | Human 2-Cys Prx "Tpx-B" (= PRDX2) | QM/MM on sulfenylation thermodynamics | n/a | Active-site and second-shell residues tune thiol → sulfenate thermodynamics | Comp | PMID 24762169, DOI 10.1080/07391102.2014.907543 (Abs) |
| Cuevasanta et al. 2019 | MtAhpE-SSH | MD (persulfide) | Not extracted | Persulfide alters the active site | Comp | PMID 31311857 (Abs) |
| Troussicot et al. 2023 | Tsa1 decamer and designed dimer | NMR (experimental benchmark for dynamics) | — | µs dynamics in the disulfide state | Exp | PMID 37140345 |
| Villar et al. 2024 | PRDX1/PRDX2–Trx complexes | Stopped flow plus MD | Not extracted | Complex formation shifts the Trx Cys pKa | Exp + Comp | PMID 37985387 |
| Review | Prxs, GPxs | — | — | Survey of QM/MM on fast thiol oxidation | Review | Zeida et al. 2019 *Chem Rev*, PMID 31498605, DOI 10.1021/acs.chemrev.9b00371 |

**What was not found:**
- No umbrella sampling, metadynamics, string-method or Markov-state study of FF↔LU in **any typical 2-Cys Prx** (PRDX1/2/3, AhpC, Tsa1), in dimer or decamer.
- No reported numerical ΔG_FF→LU or ΔG‡ for a typical 2-Cys Prx.
- No published CSO force-field comparison (RESP vs AM1-BCC vs Forcefield_PTM) in a Prx context. CSO parameterisation choices in the Prx MD papers above were not visible in the abstracts.

**Suggested benchmarks in the absence of a direct ΔG (our proposals):**
1. Do qualitative ordering checks against experiment. The LU propensity should follow CSO > thiol > thiolate if the hypothesis holds, and C→S-like or reduced states should stay FF (PMID 24175952).
2. Use the experimental k_res hierarchy, with PRDX2 ≪ PRDX1 ≪ AhpC spanning about 2 orders of magnitude at matched pH (PMID 29553725). If the same protocol were applied to PRDX1, the CSO-state ΔG_FF→LU should be about RT·ln(20) ≈ 1.8 kcal/mol lower than in PRDX2, *provided* k₂ is similar. That proviso is an assumption.
3. Use CV ranges from the 50-chain PDB survey already in the repo (FF: O50–N54 3.15–3.23 Å; LU: 8.26 Å) as state definitions.
4. Use the Tsa1 NMR µs dynamics (PMID 37140345) as a timescale sanity check for disulfide-state simulations.

---

## Reference list (all retrieved via PubMed unless marked)

| # | Citation | PMID | DOI |
|---|---|---|---|
| 1 | Peskin AV et al. *J Biol Chem* 2007;282:11885 | 17329258 | 10.1074/jbc.M700339200 |
| 2 | Manta B et al. *Arch Biochem Biophys* 2009;484:146 | 19061854 | 10.1016/j.abb.2008.11.017 |
| 3 | Peskin AV et al. *J Biol Chem* 2013;288:14170 | 23543738 | 10.1074/jbc.M113.460881 |
| 4 | Portillo-Ledesma S et al. *Biochemistry* 2018;57:3416 | 29553725 | 10.1021/acs.biochem.8b00188 |
| 5 | Dalla Rizza J et al. *Protein Sci* 2019;28:191 | 30284335 | 10.1002/pro.3520 |
| 6 | Parsonage D et al. *Biochemistry* 2015;54:1567 | 25633283 | 10.1021/bi501515w |
| 7 | Villar SF et al. *FEBS J* 2024;291:778 | 37985387 | 10.1111/febs.17006 |
| 8 | Adén J et al. *Biochim Biophys Acta* 2011;1814:1880 | 21798375 | 10.1016/j.bbapap.2011.07.011 |
| 9 | Perkins A et al. *Biochemistry* 2013;52:8708 | 24175952 | 10.1021/bi4011573 |
| 10 | Perkins A et al. *Structure* 2016;24:1668 | 27594682 | 10.1016/j.str.2016.07.012 |
| 11 | Nelson KJ et al. *Biochemistry* 2008;47:12860 | 18986167 | 10.1021/bi801718d |
| 12 | Kamariah N et al. *Free Radic Biol Med* 2018;118:59 | 29474868 | 10.1016/j.freeradbiomed.2018.02.027 |
| 13 | Randall LM et al. *J Biol Chem* 2014;289:15536 | 24719319 | 10.1074/jbc.M113.539213 |
| 14 | Peskin AV et al. *J Biol Chem* 2021;296:100494 (PDB 7KIZ, 7KJ0, 7KJ1) | 33667550 | 10.1016/j.jbc.2021.100494 |
| 15 | Schröder E et al. *Structure* 2000;8:605 (PDB 1QMV) | 10873855 | 10.1016/s0969-2126(00)00147-7 |
| 16 | Bolduc JA et al. *J Biol Chem* 2018;293:11901 (PDB 5IJT) | 29884768 | 10.1074/jbc.RA117.001690 |
| 17 | Nakamura T et al. *PNAS* 2008;105:6238 (PDB 2ZCT, 2NVL, 2E2G, 2E2M) | 18436649 | 10.1073/pnas.0709822105 |
| 18 | Li S et al. *J Mol Biol* 2005;346:1035 (PDB 1XVW, 1XXU) | 15701515 | 10.1016/j.jmb.2004.12.046 |
| 19 | Choi HJ et al. *Nat Struct Biol* 1998;5:400 (PDB 1PRX); publisher page, PMID not retrieved | — | 10.1038/nsb0598-400 |
| 20 | Tairum CA et al. *J Mol Biol* 2012;424:28 | 22985967 | 10.1016/j.jmb.2012.09.008 |
| 21 | Nagy P et al. *J Biol Chem* 2011;286:18048 | 21385867 | 10.1074/jbc.M111.232355 |
| 22 | Nelson KJ et al. *Antioxid Redox Signal* 2018;28:521 | 28375740 | 10.1089/ars.2016.6922 |
| 23 | Hall A et al. *J Mol Biol* 2010;402:194 | 20643143 | 10.1016/j.jmb.2010.07.022 |
| 24 | Hall A et al. *Antioxid Redox Signal* 2011;15:795 (review) | 20969484 | 10.1089/ars.2010.3624 |
| 25 | Hall A et al. *FEBS J* 2009;276:2469 (review) | 19476488 | 10.1111/j.1742-4658.2009.06985.x |
| 26 | Wood ZA et al. *Science* 2003;300:650 | 12714747 | 10.1126/science.1080405 |
| 27 | Wood ZA et al. *Biochemistry* 2002;41:5493 | 11969410 | 10.1021/bi012173m |
| 28 | Parsonage D et al. *Biochemistry* 2005;44:10583 | 16060667 | 10.1021/bi050448i |
| 29 | Nirudodhi S et al. *Int J Mass Spectrom* 2011;302:93 | 21516234 | 10.1016/j.ijms.2010.08.018 |
| 30 | Song IK et al. *Sci Rep* 2016;6:34432 | 27703196 | 10.1038/srep34432 |
| 31 | Pastor-Flores D et al. *PNAS* 2020;117:16313 | 32601209 | 10.1073/pnas.1915275117 |
| 32 | Troussicot L et al. *J Am Chem Soc* 2023;145:10700 | 37140345 | 10.1021/jacs.3c01200 |
| 33 | Vazquez DS et al. *Phys Chem Chem Phys* 2020;22:9518 | 32319475 | 10.1039/d0cp00140f |
| 34 | Zeida A et al. *Chem Commun* 2014;50:10070 | 25045760 | 10.1039/c4cc02899f |
| 35 | Zeida A et al. *Biochemistry* 2015;54:7237 | 26569371 | 10.1021/acs.biochem.5b00758 |
| 36 | Semelak JA et al. *J Chem Inf Model* 2020;60:843 | 31718175 | 10.1021/acs.jcim.9b00817 |
| 37 | Oláh J et al. *J Biomol Struct Dyn* 2015;33:584 | 24762169 | 10.1080/07391102.2014.907543 |
| 38 | Cuevasanta E et al. *J Biol Chem* 2019;294:13593 | 31311857 | 10.1074/jbc.RA119.008883 |
| 39 | Zeida A et al. *Chem Rev* 2019;119:10829 (review) | 31498605 | 10.1021/acs.chemrev.9b00371 |

**Limitations of this review.** Most entries were checked at the abstract level. Only PMID 29553725 was read in full, and PMIDs 27594682 and 18436649 were partly read through PMC pages. Force-field and CV details for the MD papers need full-text extraction before anyone benchmarks against them. RCSB data APIs were blocked from the analysis environment, so PDB annotations come from the RCSB web entry pages. The search ran on PubMed and the web on 8 Dec 2026. Thesis work, conference abstracts and non-indexed preprints may have been missed.
