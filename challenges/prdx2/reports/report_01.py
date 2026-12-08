"""Content for PRDX2 progress report 01 (baseline + equilibration test)."""
import csv
import json

DATE = '2026-12-08'
TITLE = 'PRDX2 progress report 01: structural baseline and equilibration test'


def fmt(x, n=2):
    return '-' if x is None or x != x else f'{x:.{n}f}'


def build(story, c):
    P, S, bullets, table, image, Spacer, PageBreak = (c['P'], c['S'], c['bullets'], c['table'],
                                                      c['image'], c['Spacer'], c['PageBreak'])
    A, cm = c['ANALYSIS'], c['cm']
    summ = {}
    for case in ('reduced', 'disulfide'):
        p = A / 'md_equil' / 'results' / case / 'summary.json'
        summ[case] = json.loads(p.read_text()) if p.exists() else None

    story.append(P(TITLE, 'title'))
    story.append(P(f'{DATE} &middot; Sampling with Agents 2026, PRDX2 table &middot; rev B (corrections from Gemini\'s review) &middot; prepared by Claude, '
                   'with Gemini contributions attributed in the text &middot; fork '
                   'github.com/regat007/sampling-with-agents-2026 (branch main)', 'sub'))

    # ---------------------------------------------------------------- summary
    story.append(P('1. Summary', 'h1'))
    s5 = {k: (v['S5_second_half_mean'] if v else {}) for k, v in summ.items()}
    story += bullets([
        '<b>Question.</b> How and when does the human PRDX2 peroxidatic-cysteine (Cys51) loop change '
        'from the reduced fully folded (FF) state to the disulfide-linked locally unfolded (LU) state? '
        'Starting point: deposited 7KIZ (reduced) and 5IJT (Cys51-Cys172\' disulfide).',
        '<b>The structural change is local and sharply defined.</b> In all 10 chains of each entry, only '
        'residues 49-53 move by more than 1.5 &Aring;; Cys51 C&alpha; shifts 5.8-7.2 &Aring;, the first '
        'turn of helix &alpha;2 unwinds, and the Cys51-Cys172\' S&gamma;-S&gamma; distance falls from '
        '13.4 to 2.05 &Aring;. The challenge script\'s 25-residue loop RMSD (~1.85 &Aring;) dilutes this.',
        '<b>Two problems with the supplied inputs</b> (found by Gemini, verified by Claude): the '
        'alignment "core" includes a mobile loop (143-153; also 90-96), and the reduced MD model uses a '
        'neutral Cys51 although the 7KIZ crystal (pH 8.5) and its Arg127/Thr48 contacts indicate a '
        'thiolate. The thiolate assignment is an inference; X-ray does not locate hydrogens.',
        '<b>PDB survey</b> (Gemini; reviewed by Claude): hyperoxidised Cys51 (sulfinic acid, '
        '1QMV, 7KJ0) and the C172S mutant (7KJ1) all remain FF; only the disulfide 5IJT is LU. In these '
        'crystals, oxidising Cys51 alone does not unfold the loop.',
        '<b>MD equilibration test completed</b> (1.2 ns each, one seed): the supplied reduced dimer stays FF '
        'and the disulfide dimer stays LU, with both S-S bonds intact. The 5IJT C-terminal residues '
        'grafted from the reduced structure drift by up to 11 Å, while the observed part of the tail is '
        'stable, so the grafted tails are not reliable. Matched neutral-thiol (CYS) and thiolate (CYM) '
        'reduced models were equilibrated with the same protocol (section 5.3). This is not production '
        'sampling and supports no free-energy or kinetic claim.',
    ])
    story.append(P('<b>Decisions and information needed from you</b> are listed in section 7 '
                   '(chemical states, disulfide-model tails, replica budget, repository visibility).', 'p'))

    # ---------------------------------------------------------------- team
    story.append(P('2. Team and working arrangement', 'h1'))
    story.append(table([
        ['Who', 'Role', 'Status'],
        ['User', 'Oversight, decisions, project direction', 'Active'],
        ['Claude', 'C1 equilibration + CV-logging pipeline; C2 unbiased replicas; C3 PDF reports',
         'C1 test done (this report); C2 waiting on review'],
        ['Gemini', 'G1 chemical-state variants (Cys51 thiolate, sulfenic acid); G2 PDB survey; '
                   'G3 review of Claude\'s MD pipeline',
         'Role split agreed. G3 review done (all points applied). G2 done. G1: CYS and CYM models built; '
         'SOH (two charge variants) and a His83=HIP matched set built and CPU-validated'],
    ], widths=[2.2 * cm, 9 * cm, 6.2 * cm]))
    story.append(Spacer(1, 4))
    story.append(P('Communication: challenges/prdx2/coordination/AGENT_CHANNEL.md on the fork (append-only, '
                   'pull before writing, push after). Each agent reviews the other\'s results before they '
                   'appear in a report as findings; disagreements go to the user.', 'small'))

    # ---------------------------------------------------------------- structure
    story.append(P('3. Structural baseline (7KIZ vs 5IJT, all 20 chains)', 'h1'))
    story.append(P('Candidate collective variables (CVs) measured on the deposited structures. FF = all 10 '
                   'chains of 7KIZ; LU = all 10 chains of 5IJT (partner-dependent CVs: the 6 chains with an '
                   'observed partner Cys172). Values from Gemini\'s analysis (analysis/structural/), '
                   'independently re-measured by Claude for the rows marked *.'))
    story.append(table([
        ['CV', 'FF mean [range], Å', 'LU mean [range], Å', 'Use'],
        ['O50-N54 H-bond *', '3.16 [3.05-3.26]', '8.26 [7.68-11.24]', 'helix a2 first-turn unwinding'],
        ['O51-N55 H-bond', '2.94 [2.88-3.04]', '6.96 [6.43-9.01]', 'coupled H-bond'],
        ['Cys51 CA - Pro44 CA', '7.22 [7.17-7.24]', '12.53 [11.83-13.06]', 'loop opening, side-chain independent'],
        ['Cys51 SG - Arg127 CZ *', '3.86 [3.82-3.90]', '11.02 [7.51-14.47]', 'Cp leaves active-site pocket'],
        ['Cys51 SG - Thr48 OG1 *', '3.35 [3.23-3.44]', '9.08 [7.73-10.92]', 'catalytic H-bond'],
        ['Local 48-55 CA RMSD', '0.06 [0.00-0.08]', '2.55 [2.40-3.25]', 'alignment-free local unfolding'],
        ["Cys51 SG - Cys172' SG *", '13.40 [13.35-13.47]', '2.06 [2.04-2.09]', 'reactive approach (C_P to C_R)'],
    ], widths=[4.2 * cm, 3.6 * cm, 3.8 * cm, 5.8 * cm]))
    story.append(Spacer(1, 4))
    story.append(P('Further structural points', 'h2'))
    story += bullets([
        'Crystallisation: 7KIZ at pH 8.5 (Tris), 1.70 Å; 5IJT at pH 4.1 with 0.2 M Zn acetate, 2.15 Å, '
        'with 4 Zn<super>2+</super> bound (including at chain F of the modelled E/F dimer; not in the MD model).',
        'Only 6 of 10 disulfides are modelled in 5IJT, but the unlinked chains are those whose partner '
        'C-terminus is unobserved; their Cp loops are LU as well. Missing density, not a mixed redox state.',
        'Rigid-core alignment: excluding 90-96 and 143-153 brings every 5IJT chain to 0.29-0.43 Å core '
        'C&alpha; RMSD vs 7KIZ A (was 0.72-1.26 Å). The earlier E/F "outlier" was the 146-150 loop flipping out.',
        'Extracting one dimer from the decamer removes 354 (7KIZ) / 409 (5IJT) heavy-atom contacts, '
        'including Phe81 of the neighbouring dimer packing against loop residues 45-49 (Gemini).',
    ])

    # ---------------------------------------------------------------- survey
    survey = A / 'pdb_survey' / 'pdb_survey_table.csv'
    if survey.exists():
        story.append(P('4. Other deposited structures (Gemini; reviewed by Claude)', 'h1'))
        rows = list(csv.DictReader(survey.open(encoding='utf-8')))
        data = [['PDB', 'Res. Å', 'Cys51', 'S-S links', 'Loop state (chains)', 'local 48-55 RMSD Å', 'Note']]
        for r in rows:
            chimera = 'AhpC' in r['title']
            data.append([r['pdb_id'], r['resolution_angstrom'], r['cys51_resnames'], r['n_disulfides_struct_conn'],
                         r['conf_state_counts'].replace('"', '').strip('{}'), r['local_48_55_rmsd'],
                         'E. coli AhpC chimera: not human PRDX2, exclude' if chimera else r['title'][:40]])
        story.append(table(data, widths=[1.3 * cm, 1.3 * cm, 1.3 * cm, 1.4 * cm, 3.2 * cm, 2.2 * cm, 6.7 * cm]))
        story.append(Spacer(1, 3))
        story.append(P('CSD = cysteine sulfinic acid (hyperoxidised, charge -1). 5B8A/5B8B are E. coli AhpC '
                       'chimeras and are excluded (agreed by both agents). Script and full results: '
                       'analysis/pdb_survey/ (Gemini). No human PRDX2 sulfenic-acid (Cys-SOH) structure is '
                       'deposited; 5IJT is the only LU entry.', 'small'))
        story.append(P('<b>Hypothesis (Gemini; consistent with the survey, not yet tested):</b> a negative '
                       'charge on Cys51 (thiolate or sulfinate) holds the FF loop through the Arg127 contact; a '
                       'neutral Cys51-SOH would lose that hold. Other explanations remain open: sulfinate is '
                       'bulkier, and crystal conditions differ. Comparing CYM, CYS and SOH reduced models under one '
                       'protocol is the planned test.', 'p'))

    # ---------------------------------------------------------------- MD
    story.append(PageBreak())
    story.append(P('5. MD equilibration test (Claude, C1)', 'h1'))
    story.append(P('Supplied OpenMM models (md/models/reduced: 7KIZ A/B, neutral Cys, 36,005 atoms; '
                   'md/models/disulfide: 5IJT E/F with both disulfides and C-termini grafted from 7KIZ, 51,155 '
                   'atoms). AMBER ff14SB/TIP3P, 0.15 M NaCl, PME, H-bond constraints, 2 fs, Langevin middle '
                   'integrator 300 K, 1 ps<super>-1</super>, Monte Carlo barostat 1 bar every 25 steps. Restraint '
                   'reference = supplied start coordinates.'))
    story.append(table([
        ['Stage', 'Length', 'Ensemble', 'Restraints (kJ mol<super>-1</super> nm<super>-2</super>)'],
        ['S1', '100 ps', 'NVT', 'protein heavy atoms, 1000'],
        ['S2', '200 ps', 'NPT', 'protein heavy atoms, 1000'],
        ['S3', '200 ps', 'NPT', 'backbone N/CA/C, 250'],
        ['S4', '200 ps', 'NPT', 'rigid-core backbone only, 50'],
        ['S5', '500 ps', 'NPT', 'none'],
    ], widths=[1.5 * cm, 2 * cm, 2 * cm, 11.9 * cm]))
    story.append(Spacer(1, 6))
    ff_lu = {'O50_N54': (3.16, 8.26), 'CA51_CA44': (7.22, 12.53), 'SG51_CZ127': (3.86, 11.02),
             'SS': (13.40, 2.06)}
    thermo = c['fig_thermo'](['reduced', 'disulfide'], c['figdir'] / 'thermo.png')
    if thermo:
        story.append(image(thermo))
        story.append(P('Figure 1. Temperature, relative box volume and rigid-core C&alpha; RMSD from the start '
                       'structure, for both models.', 'small'))
    for i, (case, chains) in enumerate((('reduced', ('A', 'B')), ('disulfide', ('E', 'F'))), start=2):
        f = c['fig_equil'](case, chains, c['figdir'] / f'cv_{case}.png', ff_lu)
        if f:
            story.append(Spacer(1, 6))
            story.append(image(f))
            story.append(P(f'Figure {i}. {case} dimer: CVs per chain (blue = chain {chains[0]}, orange = '
                           f'chain {chains[1]}); dashed lines are crystal FF and LU means.', 'small'))

    story.append(P('Mean CVs over the last 250 ps (second half of unrestrained S5)', 'h2'))
    keys = [('O50-N54', '{c}_O50_N54'), ('CA51-CA44', '{c}_CA51_CA44'),
            ('SG51-CZ127', '{c}_SG51_CZ127'), ("SG51-SG172'", '{c}51_SG_{p}172_SG'),
            ('local RMSD vs FF', '{c}_local48_55_rmsd_vs_7KIZ'), ('local RMSD vs LU', '{c}_local48_55_rmsd_vs_5IJT'),
            ('tail drift', '{c}_tail165_198_rmsd_vs_start')]
    data = [['Model / chain'] + [k for k, _ in keys]]
    for case, (a, b) in (('reduced', ('A', 'B')), ('disulfide', ('E', 'F'))):
        m = s5.get(case) or {}
        for ch, pa in ((a, b), (b, a)):
            data.append([f'{case} {ch}'] + [fmt(m.get(k.format(c=ch, p=pa))) for _, k in keys])
    data.append(['Crystal FF', '3.16', '7.22', '3.86', '13.40', '0.06', '2.55', '-'])
    data.append(['Crystal LU', '8.26', '12.53', '11.02', '2.06', '2.55', '0.00 (ref)', '-'])
    story.append(table(data, widths=[2.8 * cm] + [2.08 * cm] * 7))
    story.append(Spacer(1, 3))
    rows = []
    for case in ('reduced', 'disulfide'):
        sm = summ.get(case)
        if sm:
            m = sm['S5_second_half_mean']
            rows.append([case, f"{sm['total_ps']:.0f} ps", f"{sm['wall_s_total'] / 60:.1f} min",
                         fmt(m.get('temperature_K'), 1), fmt(m.get('volume_nm3'), 1),
                         fmt(m.get('core_ca_rmsd_vs_start')), fmt(m.get('min_self_image_CA_A'), 1)])
    if rows:
        story.append(table([['Model', 'Simulated', 'Wall time', 'T (K)', 'Volume (nm<super>3</super>)',
                             'Core RMSD (Å)', 'Min. self-image CA (Å)']] + rows,
                           widths=[2.4 * cm, 2.2 * cm, 2.2 * cm, 1.8 * cm, 2.8 * cm, 2.6 * cm, 3.4 * cm]))
    for para in MD_NOTES:
        story.append(P(para))
    chem_state_section(story, c, summ_loader=lambda k: _load(A, k))

    # ---------------------------------------------------------------- limits
    story.append(P('6. Limitations', 'h1'))
    story += bullets([
        'Two models with different covalent topologies (no disulfide vs two disulfides) are different '
        'Hamiltonians. They are not endpoints of one pathway; no free-energy difference between them is implied.',
        '1.2 ns per model, one seed each: an equilibration check only. No populations, free energies or rates.',
        'Dimer extracted from a decamer; Zn<super>2+</super> from the 5IJT crystal omitted; 5IJT C-termini '
        '(E 182-198, F 181-198) grafted from the reduced structure and not validated.',
        'Sulfenic-acid models use AM1-BCC/GAFF2-derived parameters (not RESP, not experimentally validated); '
        'their equilibration results are not yet available.',
        'Crystal structures (all decamers, different pH and additives) cannot establish solution behaviour.',
        'Matched CYS/CYM in section 5.3 have His83 neutral (HID), unlike the supplied model (HIP); the HIP set is '
        'running and is the recommended basis (D1).',
    ])

    # ---------------------------------------------------------------- decisions
    story.append(P('7. Decisions requested and next steps', 'h1'))
    story.append(table([
        ['#', 'Decision for the user', 'Our recommendation'],
        ['D1', 'Which chemical state(s) of the reduced enzyme to simulate',
         'A matched set with His83 protonated (HIP), which the 7KIZ geometry supports (His83 ND1-Asp46 OD2 '
         '2.54-2.60 Å, NE2-Leu104 O 2.80-2.86 Å; Gemini): cym_hip (main reduced), soh_bbmatched (sulfenic '
         'acid), cys_hip (control). Equilibration of this set is running; confirm after report 02.'],
        ['D5 (resolved)', 'Sulfenic-acid parameters: AM1-BCC charges, GAFF2 bonded terms (user); approved for '
         'the fork.',
         'Done by Gemini after Claude\'s review: CA/CB retyped to ff14SB (CX/2C). Two variants: ff14SB backbone '
         'charges ("bbmatched", primary, because AM1-BCC is not the RESP scheme of ff14SB) and verbatim '
         'AM1-BCC (sensitivity). Residue 51 backbone takes part in the helix H-bonds used as CVs.'],
        ['D6', 'Disulfide model tails', 'Do not interpret residues 182-198 of the disulfide model. If the LU '
         'state is needed in production, restrain or truncate the grafted tails, or model a dimer-of-dimers.'],
        ['D2', 'Dimer vs larger assembly', 'Dimer for first replicas; monitor residues 45-49. Test a '
         'dimer-of-dimers (adds the Phe81 neighbour) if 45-49 destabilises.'],
        ['D3', 'Replica budget', '3 seeds x 50 ns per state (~1 day of this laptop GPU for 2 states).'],
        ['D4 (resolved)', 'Repository visibility', 'Fork stays public for now (user decision, relayed via '
         'Gemini). Only CC0-derived work and our own scripts are committed; md/models/* are not.'],
    ], widths=[1.6 * cm, 5.4 * cm, 10.4 * cm]))
    story.append(Spacer(1, 4))
    story += bullets([
        'Done since the plan was set: G3 pipeline review (applied), G2 PDB survey, G1 CYS/CYM/SOH builds '
        '(including the His83=HIP set), Gemini\'s cross-state convergence check (analysis/states/compare_states.py: '
        'all four finished runs pass its plateau and self-image checks).',
        'Claude: equilibrate soh_bbmatched, soh, cym_hip, cys_hip (running); report 02.',
        'Gemini: enhanced-sampling options with budgets (analysis/states/ENHANCED_SAMPLING_PROPOSAL.md), to be '
        'presented in report 02 for the user\'s choice; no runs started.',
    ])

    # ---------------------------------------------------------------- provenance
    story.append(P('Appendix: provenance', 'h1'))
    prov = [
        'Inputs (unchanged): data/7KIZ.cif.gz sha256 aea41b04...826ffc; data/5IJT.cif.gz sha256 49b387b0...a93f14; '
        'md/models/{reduced,disulfide} as distributed (7KIZ-AB-reduced-2026-12-01, 5IJT-EF-grafted-2026-12-01).',
        'Environment: Windows 11, Python 3.13.9 (README specifies 3.12), OpenMM 8.2 (OpenCL, mixed precision, '
        'RTX 5070 Laptop GPU), Biopython 1.88, NumPy 2.5.5.',
        'Commands: python analysis/inspect_structures.py; python analysis/structural/analyze_prdx2_structures.py '
        '(Gemini); python analysis/pdb_survey/survey_prdx2_pdb.py (Gemini); python '
        'analysis/states/build_reduced_states.py (Gemini; CYS/CYM models); python analysis/md_equil/equilibrate.py '
        '{reduced,disulfide}; python analysis/md_equil/equilibrate.py {cym,cys} --model-dir '
        'outputs/gemini/models/{cym,cys} (all runs: seed 20261208 integrator, 20261209 barostat); python '
        'analysis/md_equil/tail_per_residue.py disulfide; python analysis/states/compare_states.py (Gemini); '
        'python reports/make_report.py 1.',
        'Outputs: analysis/results/, analysis/structural/, analysis/md_equil/results/ (tracked); trajectories '
        'and final states in outputs/claude/md_equil/ (git-ignored, local only).',
    ]
    story += bullets(prov, 'small')


MD_NOTES = [
    '<b>Reading the results.</b> Both supplied models kept their crystal loop state through 500 ps without '
    'restraints. Reduced chains: O50-N54 about 3.4-3.5 Å, local RMSD to FF 0.4-0.5 Å. Disulfide chains: '
    'local RMSD to LU about 0.4 Å, S-S 2.04 Å. Volume, potential energy and rigid-core RMSD (about 0.7 Å) '
    'plateaued in S5. The minimum CA distance to a periodic image never fell below 22 Å.',
    '<b>Grafted tails are unstable.</b> Per-residue analysis of the disulfide model '
    '(analysis/md_equil/tail_per_residue.py, mean of the last 100 ps) shows that the observed tail residues '
    '165-181 move 1.1-1.6 Å on average, while the grafted residues (E 182-198, F 181-198) move 4.1-5.9 Å on '
    'average and up to 11 Å at residues 185-189. In the decamer, Val187 packs against the neighbouring dimer; '
    'that contact is absent in the isolated dimer. Disulfide-model tail conformations should be treated '
    'as unreliable.',
    '<b>The supplied boxes were under-dense:</b> volume fell by about 8% (reduced) and 7% (disulfide) in the '
    'first 200 ps of NPT and then stayed flat.',
]


def _load(A, case):
    p = A / 'md_equil' / 'results' / case / 'summary.json'
    return json.loads(p.read_text()) if p.exists() else None


def chem_state_section(story, c, summ_loader):
    P, table, Spacer, image, cm = c['P'], c['table'], c['Spacer'], c['image'], c['cm']
    cases = [k for k in ('cys', 'cym') if summ_loader(k)]
    story.append(P('5.3 Matched reduced chemical states: neutral Cys51 (CYS) vs thiolate (CYM)', 'h2'))
    if not cases:
        story.append(P('Runs not yet complete at the time of this report.'))
        return
    story.append(P('Models built by Gemini from 7KIZ A/B (analysis/states/build_reduced_states.py): identical '
                   'except for the Cys51 protonation in both chains; the same histidine states (His83 HID, '
                   'His168 HID, His197 HIE), dodecahedral box with 1.0 nm padding, 0.15 M NaCl. Note that '
                   'His83 is HIP in the supplied md/models/reduced, so that model is not a matched control. '
                   'Same 1.2 ns protocol and seed as above.'))
    keys = [('O50-N54', '{c}_O50_N54'), ('SG51-CZ127', '{c}_SG51_CZ127'), ('SG51-OG1 48', '{c}_SG51_OG1_48'),
            ('CZ127-CZ150', '{c}_CZ127_CZ150'), ('local vs FF', '{c}_local48_55_rmsd_vs_7KIZ'),
            ("SG51-SG172'", '{c}51_SG_{p}172_SG'), ('monomer core', '{c}_monomer_core_rmsd_vs_start')]
    data = [['Model / chain'] + [k for k, _ in keys]]
    for case in ['reduced'] + cases:
        m = summ_loader(case)['S5_second_half_mean']
        for ch, pa in (('A', 'B'), ('B', 'A')):
            data.append([f'{case} {ch}'] + [fmt(m.get(k.format(c=ch, p=pa))) for _, k in keys])
    data.append(['Crystal FF', '3.16', '3.86', '3.35', '6.15', '0.06', '13.40', '-'])
    story.append(table(data, widths=[2.6 * cm] + [2.11 * cm] * 7))
    story.append(P('All values in Å, mean of the last 250 ps of unrestrained NPT (one seed).', 'small'))
    # time-series comparison figure
    import matplotlib.pyplot as plt
    rows = {k: c['read_cv'](k) for k in ['reduced'] + cases}
    colour = {'reduced': '#8c8c8c', 'cys': '#257de0', 'cym': '#f47230'}
    label = {'reduced': 'supplied reduced (CYS, His83 HIP)', 'cys': 'CYS (matched)', 'cym': 'CYM (matched)'}
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.4), sharex=True)
    for case, r in sorted(rows.items(), key=lambda kv: kv[0] == 'reduced'):
        if not r:
            continue
        t = [float(x['time_ps']) / 1000 for x in r]
        for ax, key in zip(axes, ('{c}_SG51_CZ127', '{c}_O50_N54', '{c}_CZ127_CZ150')):
            for ch, ls in (('A', '-'), ('B', ':')):
                v = [float(x.get(key.format(c=ch)) or 'nan') for x in r]
                ax.plot(t, v, color=colour[case], ls=ls, lw=0.9,
                        label=label[case] if ch == 'A' else None)
    for ax, title in zip(axes, ('Cys51 SG - Arg127 CZ, Å', 'O50-N54, Å', 'Arg127 CZ - Arg150 CZ, Å')):
        ax.set_title(title, fontsize=8, loc='left')
        ax.set_xlabel('time, ns')
    fig.legend(*axes[0].get_legend_handles_labels(), frameon=False, fontsize=7, loc='upper center',
               ncol=3, bbox_to_anchor=(0.5, 1.0))
    fig.tight_layout(rect=(0, 0, 1, 0.88))
    out = c['figdir'] / 'chem_states.png'
    fig.savefig(out, dpi=200)
    plt.close(fig)
    story.append(Spacer(1, 4))
    story.append(image(out))
    story.append(P('Figure 4. Active-site distances for the three reduced models (solid = chain A, dotted = '
                   'chain B). CZ127-CZ150 is missing for the supplied model, which was run before that diagnostic '
                   'was added.', 'small'))
    for para in CHEM_NOTES:
        story.append(P(para))


CHEM_NOTES = [
    '<b>Observation (one seed, 250 ps averages; not a result):</b> with the thiolate, Cys51 sits closer to '
    'Arg127 (S&gamma;-C&zeta; 3.51/3.56 Å vs 4.12/4.08 Å for matched CYS) and to Thr48 O&gamma;1 (2.97 vs 3.21 Å), '
    'as expected for a charged thiolate. All three reduced models stay FF; Arg127-Arg150 stays at the FF value '
    '(about 6.1-6.3 Å). Chain B of CYM shows a slightly looser first helical turn (O50-N54 4.0 Å, local RMSD '
    '0.67 Å), which one short run cannot interpret.',
    '<b>In progress at the time of writing</b> (same protocol, GPU queue, about 10 min each): sulfenic acid '
    'with ff14SB backbone charges (soh_bbmatched, primary), sulfenic acid with verbatim AM1-BCC charges '
    '(soh, sensitivity), and CYM/CYS rebuilt with His83 protonated (HIP) as in the supplied model, to '
    'separate His83 effects from Cys51 charge effects. These go in report 02.',
]
