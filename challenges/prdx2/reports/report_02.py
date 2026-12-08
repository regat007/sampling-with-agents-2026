"""Content for PRDX2 progress report 02: chemical states, mechanism, forced opening, release."""
import csv
import glob
import json
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

DATE = '2026-12-08'
TITLE = 'PRDX2 progress report 02 (update, 13:45 UTC): charge lock in MD and across 1009 crystal structures'

STATE_LABEL = {'cym_hip': 'thiolate (CYM)', 'soh_bbmatched': 'sulfenic acid (SOH)', 'cys_hip': 'neutral thiol (CYS)',
               'cym': 'thiolate, His83 HID', 'cys': 'neutral thiol, His83 HID'}
STATE_COLOUR = {'cym_hip': '#257de0', 'soh_bbmatched': '#f47230', 'cys_hip': '#00b894',
                'cym': '#6a4ce2', 'cys': '#f2a600'}
MAIN = ['cym_hip', 'soh_bbmatched', 'cys_hip']


def fmt(x, n=2):
    return '-' if x is None or x != x else f'{x:.{n}f}'


def read_csv(path):
    with open(path, encoding='utf-8') as h:
        return list(csv.DictReader(h))


def f(r, k):
    v = r.get(k, '')
    return float(v) if v not in ('', None) else float('nan')


# ------------------------------------------------------------------ TMD analysis
def tmd_curves(A, tag, state):
    """Return list of per-chain curves: dict(R0 array (Å), W array, end CVs)."""
    out = []
    for p in sorted(glob.glob(str(A / 'smd' / f'results_{tag}' / state / 'pull_*.csv'))):
        rows = read_csv(p)
        chains = sorted({k[3:] for k in rows[0] if k.startswith('R0_')})
        for c in chains:
            r0 = np.array([f(r, f'R0_{c}') for r in rows]) * 10
            w = np.array([f(r, f'W_{c}') for r in rows])
            full = [r for r in rows if r.get(f'{c}_O50_N54')]
            first = {}
            for name, key, thr in (('O50-N54', f'{c}_O50_N54', 4.5), ('O51-N55', f'{c}_O51_N55', 4.5),
                                   ('SG51-CZ127', f'{c}_SG51_CZ127', 6.0)):
                hit = [f(r, f'R0_{c}') * 10 for r in full if f(r, key) > thr]
                first[name] = hit[0] if hit else float('nan')
            end = full[-1]
            out.append({'R0': r0, 'W': w, 'first': first, 'pull': Path(p).stem, 'chain': c,
                        'R_end': f(rows[-1], f'R_{c}') * 10,
                        'end_vsLU': f(end, f'{c}_local48_55_rmsd_vs_5IJT'),
                        'end_SGCZ': f(end, f'{c}_SG51_CZ127')})
    return out


def boot_se(x, n=2000, seed=0):
    x = np.asarray(x)
    if len(x) < 2:
        return float('nan')
    rng = np.random.default_rng(seed)
    return float(np.std([rng.choice(x, len(x)).mean() for _ in range(n)]))


def tmd_figure(A, states, out):
    fig, ax = plt.subplots(figsize=(7.2, 3.0))
    any_data = False
    for s in states:
        cur = tmd_curves(A, 'tmd_k100k', s)
        if not cur:
            continue
        any_data = True
        grid = np.linspace(min(c['R0'][0] for c in cur), 0.3, 200)[::-1]
        ws = np.array([np.interp(grid[::-1], c['R0'][::-1], c['W'][::-1])[::-1] for c in cur])
        m, sd = ws.mean(0), ws.std(0)
        ax.plot(grid, m, color=STATE_COLOUR[s], lw=1.6, label=f'{STATE_LABEL[s]} (n={len(cur)})')
        ax.fill_between(grid, m - sd, m + sd, color=STATE_COLOUR[s], alpha=0.15, lw=0)
    if not any_data:
        plt.close(fig)
        return None
    ax.invert_xaxis()
    ax.set_xlabel('target RMSD of residues 48-55 to the 5IJT (LU) positions, R0 (Å)   FF → LU')
    ax.set_ylabel('cumulative work (kJ/mol)')
    ax.legend(frameon=False, fontsize=7, loc='upper left')
    fig.tight_layout()
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


def release_figure(A, states, out):
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.4), sharex=True)
    any_data = False
    for s in states:
        for p in sorted(glob.glob(str(A / 'release' / 'results' / s / 'release_*.csv'))):
            rows = read_csv(p)
            any_data = True
            t = [f(r, 'time_ps') / 1000 for r in rows]
            for c, ls in (('A', '-'), ('B', ':')):
                for ax, key in zip(axes, ('{c}_local48_55_rmsd_vs_5IJT', '{c}_O50_N54', '{c}_SG51_CZ127')):
                    ax.plot(t, [f(r, key.format(c=c)) for r in rows], color=STATE_COLOUR[s], ls=ls, lw=0.7)
    if not any_data:
        plt.close(fig)
        return None
    for ax, title in zip(axes, ('local 48-55 RMSD vs LU (Å)', 'O50-N54 (Å)', 'Cys51 SG - Arg127 CZ (Å)')):
        ax.set_title(title, fontsize=8, loc='left')
        ax.set_xlabel('time after release (ns)')
    handles = [plt.Line2D([], [], color=STATE_COLOUR[s], label=STATE_LABEL[s]) for s in states]
    fig.legend(handles=handles, frameon=False, fontsize=7, loc='upper center', ncol=len(states))
    fig.tight_layout(rect=(0, 0, 1, 0.86))
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


def release_table(A, states):
    rows_out = []
    for s in states:
        for p in sorted(glob.glob(str(A / 'release' / 'results' / s / 'release_*.csv'))):
            rows = read_csv(p)
            for c in ('A', 'B'):
                def first_time(cond):
                    for r in rows:
                        if cond(r):
                            return f(r, 'time_ps')
                    return None
                refold = first_time(lambda r: f(r, f'{c}_local48_55_rmsd_vs_7KIZ') < 1.0
                                    and f(r, f'{c}_O50_N54') < 4.0 and f(r, f'{c}_SG51_CZ127') < 5.0)
                pocket = first_time(lambda r: f(r, f'{c}_SG51_CZ127') < 5.0)
                last = rows[-50:]
                rows_out.append([STATE_LABEL[s], f'{Path(p).stem[-2:]}/{c}',
                                 fmt(f(rows[0], f'{c}_local48_55_rmsd_vs_5IJT')),
                                 fmt(np.mean([f(r, f'{c}_local48_55_rmsd_vs_5IJT') for r in last])),
                                 fmt(np.mean([f(r, f'{c}_O50_N54') for r in last]), 1),
                                 fmt(np.mean([f(r, f'{c}_SG51_CZ127') for r in last]), 1),
                                 f'{pocket:.0f} ps' if pocket is not None else 'no',
                                 f'{refold:.0f} ps' if refold is not None else 'no'])
    return rows_out


# ------------------------------------------------------------------ build
def build(story, c):
    P, S, bullets, table, image, Spacer, PageBreak, cm = (c['P'], c['S'], c['bullets'], c['table'], c['image'],
                                                          c['Spacer'], c['PageBreak'], c['cm'])
    A = c['ANALYSIS']
    story.append(P(TITLE, 'title'))
    story.append(P(f'{DATE} &middot; PRDX2 table, Sampling with Agents 2026 &middot; prepared by Claude with Gemini '
                   '(contributions attributed) &middot; follows report 01 &middot; '
                   'fork github.com/regat007/sampling-with-agents-2026', 'sub'))

    # ---------------- summary
    story.append(P('1. Summary', 'h1'))
    story += bullets(SUMMARY)

    story.append(P('1b. In plain terms: what, how and why', 'h1'))
    story += bullets(PLAIN)
    # ---------------- context
    story.append(P('2. Changes since report 01', 'h1'))
    story += bullets([
        '<b>User decisions:</b> D1 confirmed (main reduced model is the Cys51 thiolate with His83 protonated, '
        '"cym_hip"; comparison states are sulfenic acid "soh_bbmatched" and neutral thiol "cys_hip"). There is no '
        'fixed plan: at each checkpoint we choose the fastest creative experiment. Hard stop at 17:00 UTC today.',
        '<b>Sulfenic-acid parameters</b> (user): AM1-BCC charges with GAFF2 bonded terms. Gemini retyped CA/CB to '
        'ff14SB and set the ff14SB backbone charges ("bbmatched", primary). The verbatim-charge variant was built '
        'but not simulated (dropped for time).',
        '<b>Approach changed twice for speed:</b> well-tempered metadynamics (planned to 15:45) was replaced by '
        'steered MD. The first pulling coordinate failed (section 5.1); the working method is targeted steered MD '
        'toward the 5IJT loop geometry.',
        '<b>Literature review</b> (user-supplied; challenges/prdx2/literature/) sets the chemical context '
        '(section 7).',
    ])

    # ---------------- equilibration of matched states
    story.append(P('3. Matched chemical states: 1.2 ns equilibration (one seed each)', 'h1'))
    comp = A / 'states' / 'comparison_table.csv'
    if comp.exists():
        rows = read_csv(comp)
        keep = [r for r in rows if r['state'] in ('cym_hip', 'soh_bbmatched', 'cys_hip', 'cym', 'cys', 'reduced')]
        data = [['State', 'His83', 'chain', 'O50-N54', 'SG51-CZ127', 'SG51-OG1 48', 'local vs FF', 'checks']]
        order = {'cym_hip': 0, 'soh_bbmatched': 1, 'cys_hip': 2, 'cym': 3, 'cys': 4, 'reduced': 5}
        for r in sorted(keep, key=lambda r: (order[r['state']], r['chain'])):
            data.append([STATE_LABEL.get(r['state'], 'supplied reduced (CYS)'), r['his83_state'], r['chain'],
                         fmt(f(r, 'O50_N54_A')), fmt(f(r, 'SG51_CZ127_A')), fmt(f(r, 'SG51_OG1_48_A')),
                         fmt(f(r, 'local48_55_vs_FF_A')), 'pass' if r['all_equil_checks_passed'] == 'True' else 'FLAG'])
        data.append(['Crystal FF (7KIZ)', '', '', '3.16', '3.86', '3.35', '0.06', ''])
        story.append(table(data, widths=[4.2 * cm, 1.2 * cm, 1.1 * cm, 1.9 * cm, 2.1 * cm, 2.1 * cm, 2.0 * cm, 1.4 * cm]))
        story.append(P('Å; mean of the last 250 ps of unrestrained NPT. "checks" = Gemini\'s plateau and self-image '
                       'checks (analysis/states/compare_states.py); thiolate "FLAG" = minimum self-image distance 21.6 Å, below the '
                       '22 Å soft threshold but above the 20 Å hard cutoff. All states stay FF on this timescale.', 'small'))
    story += bullets(EQUIL_NOTES)

    # ---------------- energies
    story.append(P('4. Mechanism indicator: Cys51 side-chain interaction energies (Gemini)', 'h1'))
    ase = A / 'states' / 'active_site_energies.csv'
    if ase.exists():
        rows = read_csv(ase)
        data = [['State', 'chain', 'side-chain charge (e)', 'Arg127', 'Arg150 (Coulomb)', 'Thr48', 'same chain total']]
        for r in rows:
            if r['state'] in STATE_LABEL:
                data.append([STATE_LABEL[r['state']], r['chain'], r['res51_sc_charge_e'], r['Arg127_tot_kJ'],
                             r['Arg150_coul_kJ'], r['Thr48_tot_kJ'], r['same_chain_tot_kJ']])
        story.append(table(data, widths=[4.2 * cm, 1.2 * cm, 2.8 * cm, 2 * cm, 2 * cm, 2 * cm, 3 * cm]))
        story.append(P('kJ/mol; in vacuo (no dielectric screening), Coulomb + LJ, averaged over 51 equilibration '
                       'frames (analysis/states/active_site_energies.py). A mechanism indicator only: magnitudes are '
                       'not free energies, and solvent screening will shrink the differences.', 'small'))

    # ---------------- TMD
    story.append(P('5. Forcing the loop open: steered MD', 'h1'))
    story.append(P('5.1 Two method lessons (kept as results)', 'h2'))
    story += bullets([
        '<b>A distance coordinate that "cheats".</b> Pulling d(Cys51 CA - Pro44 CA) from 0.75 to 1.35 nm reached '
        'the LU distance while Cys51 stayed in the Arg127 pocket (S&gamma;-C&zeta; 3.6-4.5 Å) and residues 48-55 '
        'stayed FF-like (RMSD to LU about 2 Å): the pull moved Pro44, not Cys51. Found by Gemini, verified by '
        'Claude (analysis/smd/results_ca44_failed/).',
        '<b>A spring that is too soft.</b> Targeted pulling with k = 2&times;10<super>4</super> kJ mol<super>-1</super> '
        'nm<super>-2</super> left the loop 1.2-1.3 Å behind the target and half the work stored in the spring '
        '(Gemini). k = 10<super>5</super> fixes this: lag about 0.3 Å, Cys51 leaves the pocket (results_tmd_k20k/ '
        'kept for comparison).',
    ])
    story.append(P('5.2 Targeted steered MD toward the LU loop', 'h2'))
    story.append(P('Residues 48-55 (C&alpha;) of both chains are driven toward their 5IJT positions in the rigid-core '
                   'frame (5IJT E/F superposed on each chain\'s core; weak core restraints, 500 kJ mol<super>-1</super> '
                   'nm<super>-2</super>). R0 goes from about 2.7-2.8 Å to 0.3 Å over 150 ps, k = 10<super>5</super> kJ '
                   'mol<super>-1</super> nm<super>-2</super>, after 10 ps decorrelation with new velocities; '
                   '5 pulls per state, two chains each. Work is non-equilibrium (about 1.6-1.7 nm/ns): only differences '
                   'between states at the same protocol are meaningful, not absolute free energies.'))
    fig = tmd_figure(A, MAIN + ['cym', 'cys'], c['figdir'] / 'tmd_work.png')
    if fig:
        story.append(image(fig))
        story.append(P('Figure 1. Mean cumulative work (&plusmn; 1 SD band) vs pulling target, per state.', 'small'))
    data = [['State', 'curves', 'W at end (kJ/mol)', 'W to R0 = 1.0 Å', 'O50-N54 breaks at R0',
             'O51-N55 breaks at R0', 'SG51 leaves pocket at R0', 'end RMSD vs LU']]
    for s in MAIN + ['cym', 'cys']:
        cur = tmd_curves(A, 'tmd_k100k', s)
        if not cur:
            continue
        wend = [cc['W'][-1] for cc in cur]
        w10 = [np.interp(1.0, cc['R0'][::-1], cc['W'][::-1]) for cc in cur]
        fb = {k: [cc['first'][k] for cc in cur] for k in ('O50-N54', 'O51-N55', 'SG51-CZ127')}
        data.append([STATE_LABEL[s], str(len(cur)), f'{np.mean(wend):.0f} &plusmn; {boot_se(wend):.0f}',
                     f'{np.mean(w10):.0f} &plusmn; {boot_se(w10):.0f}',
                     f'{np.nanmean(fb["O50-N54"]):.2f} Å', f'{np.nanmean(fb["O51-N55"]):.2f} Å',
                     (f'{np.nanmean(fb["SG51-CZ127"]):.2f} Å' if np.isfinite(fb["SG51-CZ127"]).any() else 'never')
                     + f' ({int(np.isfinite(fb["SG51-CZ127"]).sum())}/{len(cur)})',
                     f'{np.mean([cc["end_vsLU"] for cc in cur]):.2f} Å'])
    story.append(table(data, widths=[3.4 * cm, 1.2 * cm, 2.3 * cm, 2.3 * cm, 2.1 * cm, 2.1 * cm, 2.4 * cm, 1.8 * cm]))
    story.append(P('&plusmn; = bootstrap standard error over curves (chains treated as independent; the two chains '
                   'of one pull share a trajectory, so the true uncertainty is somewhat larger). "breaks at R0" = '
                   'target RMSD at which the contact first exceeds 4.5 Å (H-bonds) or 6 Å (SG51-CZ127).', 'small'))
    story += bullets(TMD_NOTES)

    # ---------------- release
    story.append(P('6. Release test: does the opened loop snap back?', 'h1'))
    story.append(P('From the LU-like end points of the k = 10<super>5</super> pulls, all bias is removed and the dimer '
                   'is run unbiased (NPT, 1 ns). A loop that returns to FF within 1 ns indicates a strong driving force '
                   'back to FF in that chemical state; one that stays open indicates that LU is at least metastable.'))
    fig = release_figure(A, MAIN, c['figdir'] / 'release.png')
    if fig:
        story.append(image(fig))
        story.append(P('Figure 2. Unbiased relaxation after release (solid = chain A, dotted = chain B).', 'small'))
        rt = release_table(A, MAIN)
        story.append(table([['State', 'run/chain', 'vs LU at 0', 'vs LU last 50 ps', 'O50-N54 last 50 ps',
                             'SG51-CZ127 last 50 ps', 'SG51 back in pocket', 'refolded to FF']] + rt,
                           widths=[3.4 * cm, 1.6 * cm, 1.7 * cm, 2.2 * cm, 2.2 * cm, 2.4 * cm, 2.1 * cm, 2.0 * cm]))
        story.append(P('"back in pocket" = first single frame with SG51-CZ127 &lt; 5 Å (sustained &ge; 10 ps: 13 ps, Gemini); "refolded" = local RMSD to FF < 1 Å and '
                       'O50-N54 < 4 Å and SG51-CZ127 < 5 Å at the same time.', 'small'))
    else:
        story.append(P('Running at the time of writing.'))
    story += bullets(RELEASE_NOTES)

    # ---------------- atlas
    story.append(P('6b. Testing the prediction against experiment: a family atlas of 1009 crystal chains', 'h1'))
    story.append(P('Every PDB entry with &ge; 30% identity to PRDX2 (RCSB sequence search, E &le; 10<super>-20</super>; '
                   '133 entries, 1012 chains, 1009 with both measures) was mapped onto PRDX2 numbering by alignment and '
                   'placed on the two coordinates that separate our thiolate and sulfenic-acid pulls: first-turn unwinding '
                   '(O50-N54) and Cp release from ArgI (Cp S&gamma; - Arg127 C&zeta;). Built by Claude '
                   '(analysis/family_atlas/build_atlas.py); overlay, quadrant audit and 3TJJ superposition by Gemini '
                   '(plot_atlas_overlay.py, REPORT_SECTION.md).'))
    fa = A / 'family_atlas' / 'atlas_overlay.png'
    if fa.exists():
        story.append(image(fa))
        story.append(P('Figure 3 (Gemini). A: crystal chains by Cp chemistry; lines = our 10 thiolate (blue) and 10 '
                       'sulfenic-acid (orange) pull paths; X = sulfenic-acid release end points. B: Cp-ArgI distance '
                       'by chemistry; numbers = chains with Cp released (&gt; 6 Å).', 'small'))
    story.append(table([
        ['Cp chemistry', 'FF, Cp on Arg', 'FF, Cp off', 'loop open, Cp on Arg', 'LU, Cp off', 'released'],
        ['sulfinate CSD (-1)', '32 / 4', '0', '0', '0', '0%'],
        ['sulfonate OCS (-1)', '48 / 6', '0', '0', '1 / 1', '2%'],
        ['sulfenic acid CSO (0)', '13 / 3', '0', '0', '5 / 1 (3TJJ)', '28%'],
        ['Cp mutant (Ser/Ala/Pro)', '241 / 33', '2 / 1', '2 / 1', '40 / 5', '15%'],
        ['Cys, no disulfide', '234 / 36', '2 / 1', '40 / 7', '252 / 51', '48%'],
        ['disulfide', '0', '0', '4 / 3', '93 / 23', '96%'],
    ], widths=[4.2 * cm, 2.6 * cm, 2.0 * cm, 3.2 * cm, 2.8 * cm, 1.8 * cm]))
    story.append(P('chains / PDB entries. Cut-offs: loop FF if O50-N54 &lt; 4.5 Å; Cp released if &gt; 6 Å. Decameric '
                   'crystals give 10 chains per entry. "Cys, no disulfide" in LU includes oxidised crystals with an '
                   'unresolved Cr (75 chains lack a resolved Cr; 56 have "oxid"/"disulf" in the title), so it is not '
                   'purely reduced enzyme.', 'small'))
    story += bullets(ATLAS_NOTES)

    # ---------------- literature
    story.append(P('7. Literature context (from the user-supplied review)', 'h1'))
    story += bullets([
        'Human PRDX2 Cp pKa 4.8 (PMID 29553725): the reduced enzyme is a thiolate, which supports the main model.',
        'Cp-SOH pKa 7.0: about 70% sulfenate (SO<super>-</super>) at pH 7.4. The neutral SOH we model is the '
        'resolution-competent electrophile (the Cr-S<super>-</super> + Cp-SOH channel is more than 30-fold faster). '
        'The pKa of 7.0 is an apparent value from fitting the pH dependence of k<sub>res</sub>; its assignment to '
        'Cp-SOH is model-dependent. The scientific lead (C. Laughton) judges that SO<super>-</super> is not '
        'populated, so neutral SOH is our oxidised-intermediate model. This is an <b>assumption</b> to record, not a '
        'demonstrated result.',
        'Resolution in PRDX2 is slow (k<sub>res</sub> about 0.2-2 s<super>-1</super>) and is limited by access to '
        'LU, not by chemistry. Kinetics are interpreted as a pre-equilibrium (SOH)<sub>FF</sub> &lt;=&gt; '
        '(SOH)<sub>LU</sub> &#8594; S-S, so the LU population in the SOH state is the quantity to compare with '
        'experiment.',
        'No published &Delta;G(FF&#8594;LU) or enhanced-sampling study exists for any typical 2-Cys Prx; the only '
        'testable benchmark is the ordering of LU propensity, CSO &gt; thiol &gt; thiolate.',
        'Closest structural analogue to an "Arg lock" being released: in X. campestris PrxQ, the inverted '
        'sulfenate (5IMF) has the conserved Arg flipped out of the active site (PMID 27594682).',
        'Decamer contacts stabilise FF in homologs, so the isolated dimer is expected to overstate LU.',
    ])

    # ---------------- limits & next
    story.append(P('8. Limitations', 'h1'))
    story += bullets([
        'One equilibration seed per state; steered-MD work is non-equilibrium and protocol-dependent; '
        '5 pulls per state. Differences between states are indicative, not free energies.',
        'Isolated dimer (no decamer contacts); 5IJT-derived targets; neutral SOH only (SO<super>-</super> not modelled, by the scientific lead&#8217;s judgement); '
        'SOH charges AM1-BCC with ff14SB backbone, not RESP.',
        'His83 protonation affects chain-level behaviour (cym vs cym_hip); the HIP set follows the 7KIZ geometry '
        '(His83 ND1-Asp46 2.5-2.6 Å).',
    ])
    story.append(P('9. Running now and timeline (hard stop moved to 16:00 UTC)', 'h1'))
    story += bullets(NEXT)

    story.append(P('Appendix: provenance', 'h1'))
    story += bullets([
        'Scripts: analysis/md_equil/equilibrate.py (seeds 20261208/9), analysis/smd/run_smd.py (failed CV, seed '
        '20261211), analysis/smd/run_tmd.py (seed 20261212; extra soh end points 20261222), '
        'analysis/release/run_release.py (seed 20261213); Gemini: analysis/states/{build_reduced_states, '
        'compare_states, active_site_energies}.py, analysis/smd/analyse_tmd.py, analysis/release/analyse_release.py, analysis/states/build_novel_models.py; analysis/smd/run_cr_pull.py (seed 20261230); reports/make_report.py 2. Crystal inputs: data/7KIZ.cif.gz, data/5IJT.cif.gz.',
        'Models: outputs/gemini/models/{cym_hip, soh_bbmatched, cys_hip, cym, cys} (git-ignored; built from CC0 7KIZ). '
        'Trajectory end states: outputs/claude/ (git-ignored). Tracked CSV/JSON results under analysis/.',
        'Environment: OpenMM 8.2, OpenCL mixed precision, RTX 5070 Laptop GPU; Python 3.13.9.',
    ], 'small')


SUMMARY = [
    '<b>Question (C. Laughton):</b> at which step of the Cys51 cycle (thiolate -> sulfenic acid -> disulfide) does the '
    'peroxidatic loop switch from fully folded (FF) to locally unfolded (LU)?',
    '<b>Answer emerging from two independent lines of evidence:</b> the step that changes on oxidation is the release '
    'of the Cys51 side chain from Arg127, not the unwinding of the helix. The negatively charged thiolate is locked on '
    'Arg127; the neutral sulfenic acid can let go, which allows (but does not force) LU.',
    '<b>MD (final, 5 pulls x 2 chains per state):</b> forcing the loop open costs the same work for both states '
    '(about 420-440 kJ/mol), but the <b>thiolate stays on Arg127 in 10/10 chains (0/5 pulls released)</b>, while the '
    '<b>sulfenic acid releases in 7/10 chains (5/5 pulls)</b>. All pulls start from one equilibrated structure per state; '
    'a second independent start for the thiolate is running.',
    '<b>Crystal atlas (new, 1009 chains, 133 PDB entries):</b> negatively charged oxidised Cp (sulfinate/sulfonate) is '
    'released in 1 of 81 chains; the neutral sulfenic acid in 5 of 18. <b>3TJJ (human PRDX4, Cp trapped as '
    'sulfenic acid, 1.9 Å) is fully LU with Cp released (11-12 Å from Arg)</b>, and its loop matches our pulled sulfenic-acid '
    'structure to 0.7 Å. Not one wild-type crystal has Cp released with the loop still FF: the helix opens first, '
    'exactly the order seen in every pull.',
    '<b>Release (sulfenic acid, 2 runs, 4 chains):</b> no chain refolds to FF in 1 ns. One run stays fully open and '
    'Cys172\' drifts to 7.3 Å from Cys51 without any bias (from about 14 Å). Thiolate release running.',
    '<b>Caveats:</b> forced pulls, isolated dimer, short runs, neutral SOH only (scientific lead&#8217;s judgement). '
    'The atlas shows which states exist, not their populations. A quantitative lock free energy (umbrella sampling) '
    'and the causal controls (Arg127->Ala, neutral thiol, cut-disulfide crystal) are running.',
]
PLAIN = [
    '<b>The models.</b> Our models are the human PRDX2 dimer in water, built from the reduced crystal structure (7KIZ). '
    'Cys51 is set in three chemical states: thiolate (S<super>-</super>, the reduced enzyme at pH 7.4, since its '
    'pKa is 4.8), sulfenic acid (SOH, the oxidised intermediate, using your AM1-BCC parameters) and neutral thiol '
    '(SH, a control that removes the charge but adds no oxygen). His83 is protonated, as the crystal geometry '
    'suggests.',
    '<b>Step 1, free simulation (done).</b> We ran each state for 1.2 ns without bias. All stay folded, but the '
    'sulfenic acid loosens the active site (Cys51-Arg127 4.2 Å vs 3.5 Å for the thiolate). The real switch takes '
    'milliseconds to seconds, so we could not wait for it to happen spontaneously.',
    '<b>Step 2, forcing the loop open (done for thiolate and sulfenic acid).</b> We pull residues 48-55 toward their positions in the oxidised '
    '(LU) crystal, 5 times per state, and record (a) the work needed and (b) the order in which contacts break. Two '
    'earlier versions failed and taught us something (section 5.1): a coordinate that the protein satisfied by moving '
    'the wrong residue, and a spring that was too soft. Gemini caught both.',
    '<b>Step 3, releasing the force (sulfenic acid done; thiolate running).</b> We switch the pulling force off and watch: does the loop return to '
    'FF or stay open? This shows which state each chemistry prefers once the barrier has been crossed.',
    '<b>Step 4, causal controls (built and queued on the GPU).</b> (i) Arg127 -> Ala in the thiolate: if the lock vanishes, Arg127 is the '
    'cause. (ii) Neutral thiol: separates the effect of charge from the effect of the added oxygen. (iii) Start from '
    'the oxidised crystal (already LU), cut the disulfide, set Cys51 to each state, and run with no force: does the '
    'thiolate pull the loop back, and does the sulfenic acid let it stay open? This is independent of the pulling '
    'method.',
    '<b>Step 5, order of events (running).</b> Pull the partner\'s Cys172\' arm toward Cys51 with the loop held open vs '
    'held folded. Can the disulfide partners meet before the loop opens?',
    '<b>Why this design:</b> you set a hard stop (now 16:00) and asked for fast, creative experiments. Each run here takes '
    '5-15 minutes on the laptop GPU and answers a yes/no mechanistic question. A converged free-energy calculation '
    '(metadynamics) would have taken the whole day for one state.',
]
EQUIL_NOTES = [
    'Ordering of active-site tightness: thiolate (tightest) > neutral thiol &#8776; sulfenic acid. This matches the '
    'interaction energies in section 4.',
    'His83 neutral (HID) let chain B of the thiolate drift (O50-N54 4.0 Å); His83 protonated (HIP) removed this. '
    'This is why HIP is used for the main models.',
]
TMD_NOTES = [
    'All states unwind in the same order: the O50-N54 H-bond breaks first, then O51-N55, and Cys51 leaves Arg127 last '
    '(when it leaves at all). The crystal atlas shows the same order (no wild-type crystal has Cp released with an FF loop).',
    'The work to open the loop is the same within error for the thiolate and the sulfenic acid. The difference is '
    'whether Cys51 lets go of Arg127, not how hard the backbone is to unwind.',
    'Arg150 does not flip out during the pulls (CZ127-CZ150 about 6.4 Å). It does not flip in 3TJJ either (5.8-6.0 Å; '
    'Gemini), so the Arg150 flip in 5IJT belongs to the disulfide state, not to the sulfenic-acid LU intermediate.',
    'Order-of-events test, first result: with the loop held LU, pulling the partner\'s 165-175 arm to its 5IJT position '
    '(0.85 Å) left SG51-SG172\' at 10.5-12.6 Å (crystal S-S 2.06 Å). The Cys51 side chain must also re-orient; the loop and '
    'the arm alone are not enough. The same pull with the loop held FF is running.',
]
RELEASE_NOTES = [
    'The jump at t &lt; 10 ps is elastic recoil after the stiff spring is removed, not refolding.',
    'Sulfenic acid, 2 runs / 4 chains: 0/4 refold to FF in 1 ns. Run 00 holds a partly open state (O50-N54 about 5 Å, '
    'O51-N55 about 8 Å). Run 01 stays wide open (local RMSD to FF 2.1-2.2 Å) and SG51-SG172\' falls spontaneously to '
    '7.3 Å (Gemini). The thiolate release (1 ns) is running.',
]
ATLAS_NOTES = [
    '<b>Negative charge locks.</b> Sulfinate and sulfonate (both -1) stay FF with Cp on ArgI in 80 of 81 chains (the '
    'exception is one chain of a mixed CYS/OCS AhpC C165S crystal, 4XS4).',
    '<b>Neutral sulfenic acid can do either.</b> 3TKS (full-length human PRDX4), 5YKJ (yeast) and 2ZCT (archaeal '
    'sulfurane) are FF and on Arg; 3TJJ (human PRDX4 C245A, 60% identity to PRDX2) is fully LU and released in all 5 chains.',
    '<b>Our model of the LU sulfenic-acid intermediate vs 3TJJ (Gemini superposition):</b> loop 48-55 CA RMSD 0.69/0.74 Å; '
    'Arg150 stays next to Arg127 in both (5.8-6.0 Å in 3TJJ, 6.1-6.5 Å in our model). The remaining difference is the '
    'Cys51 side chain: 7.0 Å from Arg127 in our pulled structure vs 10.9-12.3 Å in 3TJJ. The umbrella sampling will show '
    'where it settles at equilibrium.',
    '<b>The loop-open, Cp-on-Arg state predicted for the thiolate exists in crystals:</b> 40 reduced-Cys chains in 7 entries '
    '(plus 4 disulfide and 2 mutant chains), including bovine PRDX3 (4MH2, 2.2 Å; 1ZYE) and lower-resolution trypanosomatid and schistosome Prx (1E2Y, 3ZVJ, 5JLY, '
    '3.0-3.2 Å).',
    'Our literature review did not find 3TJJ because it covered PRDX1/2, AhpC and Tsa1 but not PRDX4.',
]
NEXT = [
    '<b>Running (GPU, 5 lanes):</b> Arg127->Ala equilibration and 3 pulls (~13:45-14:00); neutral thiol equilibration, '
    '3 pulls and release (~14:15); umbrella sampling of the Cys51-Arg127 lock with the loop held LU, thiolate (~13:50) '
    'then sulfenic acid (~14:40); thiolate release then the cut-disulfide crystal runs for thiolate and sulfenic acid '
    '(~14:30); partner-arm pull with the loop FF, then a second independent thiolate start (~14:30).',
    '<b>Dropped for the 16:00 stop:</b> Arg127->Ala release, cut-disulfide neutral thiol, second sulfenic-acid start, '
    'His83-neutral checks.',
    '<b>Reports:</b> report 03 about 14:45; <b>final report 15:30</b>; GPU stops 15:15; hard stop 16:00.',
]
