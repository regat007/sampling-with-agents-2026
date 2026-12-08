"""Short paper for readers new to the project: PRDX2 redox-state models and the FF -> LU pathway.

Reads committed results only (equilibration summaries, TMD pull CSVs, release CSVs, family atlas) and
writes reports/paper/prdx2_paper_2026-12-08.pdf plus its figures. Re-run to refresh counts:
  .venv/Scripts/python reports/paper/make_paper.py
"""
import csv
import glob
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image as PILImage
from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_JUSTIFY
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import cm
from reportlab.platypus import (Image, KeepTogether, PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table,
                                TableStyle)

HERE = Path(__file__).resolve().parent
P = HERE.parents[1]                                   # challenges/prdx2
A = P / 'analysis'
FIG = HERE / 'figures'
FIG.mkdir(exist_ok=True)
OUT = HERE / 'prdx2_paper_2026-12-08.pdf'

COL = {'cym_hip': '#1f6fb4', 'cym_hip_s2': '#1f6fb4', 'soh_bbmatched': '#e8701a', 'cys_hip': '#2a9d5c',
       'cym_hip_r127a': '#8e44ad', 'disulfide': '#555555'}
NAME = {'cym_hip': 'Thiolate Cys51-S⁻', 'soh_bbmatched': 'Sulfenic acid Cys51-SOH',
        'cys_hip': 'Neutral thiol Cys51-SH', 'cym_hip_r127a': 'Thiolate, Arg127→Ala',
        'disulfide': 'Disulfide (5IJT)'}
FF = {'helix': 3.16, 'lock': 3.86}                    # 7KIZ chain means (A)
LU = {'helix': 8.26, 'lock': 11.02}                   # 5IJT


# ------------------------------------------------------------------ data
def rows(path):
    with open(path, encoding='utf-8') as h:
        return list(csv.DictReader(h))


def arr(rs, k):
    return np.array([float(r[k]) if r.get(k, '') not in ('', 'nan') else np.nan for r in rs])


def equil(state):
    j = json.load(open(A / 'md_equil' / 'results' / state / 'summary.json'))
    return j['S5_second_half_mean'], j


def pulls(state):
    out = []
    for f in sorted(glob.glob(str(A / 'smd' / 'results_tmd_k100k' / state / 'pull_*.csv'))):
        rs = rows(f)
        for c in ('A', 'B'):
            d = {'t': arr(rs, 'time_ps'), 'helix': arr(rs, f'{c}_O50_N54'), 'W': arr(rs, f'W_{c}')}
            k = f'{c}_SG51_CZ127'
            d['lock'] = arr(rs, k) if k in rs[0] else None
            k = f'{c}_SG51_CB127'
            d['cb'] = arr(rs, k) if k in rs[0] else None
            out.append(d)
    return out


def released(chains, key, cut):
    end = sum(np.nanmean(c[key][-20:]) > cut for c in chains)
    ever = sum(np.nanmax(c[key]) > cut for c in chains)
    return int(end), int(ever), len(chains)


def released_last(chains, key, cut):
    return int(sum(c[key][-1] > cut for c in chains))


def releases(state):
    out = []
    for f in sorted(glob.glob(str(A / 'release' / 'results' / state / 'release_*.csv'))):
        rs = rows(f)
        for c in ('A', 'B'):
            out.append({'t': arr(rs, 'time_ps'), 'lock': arr(rs, f'{c}_SG51_CZ127'), 'helix': arr(rs, f'{c}_O50_N54')})
    return out


# ------------------------------------------------------------------ figures
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})


def fig_models(states):
    fig, ax = plt.subplots(1, 3, figsize=(10, 3.6))
    labels, loop, lock, helix = [], [], [], []
    for s in states:
        m, _ = equil(s)
        ch = ('E', 'F') if s == 'disulfide' else ('A', 'B')
        labels.append(NAME[s].replace(', ', ',\n').replace(' Cys51', '\nCys51'))
        loop.append([m[f'{c}_local48_55_rmsd_vs_7KIZ'] for c in ch])
        helix.append([m[f'{c}_O50_N54'] for c in ch])
        k = 'SG51_CZ127' if f'{ch[0]}_SG51_CZ127' in m else None
        lock.append([m[f'{c}_{k}'] for c in ch] if k else [np.nan, np.nan])
    x = np.arange(len(states))
    for a, vals, t, refs in ((ax[0], loop, 'Loop 48-55 RMSD from folded crystal (Å)', []),
                             (ax[1], helix, 'Helix H-bond O50-N54 (Å)', [('folded 7KIZ', FF['helix']), ('unfolded 5IJT', LU['helix'])]),
                             (ax[2], lock, 'Cys51 S - Arg127 Cζ (Å)', [('7KIZ', FF['lock']), ('5IJT', LU['lock'])])):
        for i, (s, v) in enumerate(zip(states, vals)):
            a.bar([i - 0.18, i + 0.18], v, 0.34, color=COL[s], edgecolor='white')
        for lab, y in refs:
            a.axhline(y, color='grey', ls='--', lw=0.8); a.text(len(states) - 0.5, y, lab, fontsize=7, color='grey',
                                                                va='bottom', ha='right')
        a.set_xticks(x); a.set_xticklabels(labels, fontsize=6.5, rotation=35, ha='right'); a.set_title(t, fontsize=9)
    fig.tight_layout(); p = FIG / 'fig2_models.png'; fig.savefig(p, dpi=200); plt.close(fig)
    return p


def fig_pulls(P_):
    fig = plt.figure(figsize=(10, 3.6))
    ax = fig.add_subplot(1, 2, 1)
    for s in ('cym_hip', 'cym_hip_s2', 'cys_hip', 'soh_bbmatched'):
        for c in P_[s]:
            ok = np.isfinite(c['helix']) & np.isfinite(c['lock'])
            ax.plot(c['helix'][ok], c['lock'][ok], color=COL[s], lw=0.6, alpha=0.55)
            ax.plot(c['helix'][ok][-1], c['lock'][ok][-1], 'o', ms=3, color=COL[s])
    ax.plot(FF['helix'], FF['lock'], '*', ms=13, color='k'); ax.text(FF['helix'] + 0.2, FF['lock'] - 0.6, 'folded\n(7KIZ)', fontsize=7)
    ax.plot(LU['helix'], LU['lock'], '*', ms=13, color='k'); ax.text(LU['helix'] - 1.8, LU['lock'] - 0.1, 'disulfide\n(5IJT)', fontsize=7)
    ax.axhline(6, color='grey', ls=':', lw=0.8); ax.text(3.0, 6.1, 'release threshold 6 Å', fontsize=7, color='grey')
    ax.set_xlabel('Helix H-bond O50-N54 (Å): loop unfolding →'); ax.set_ylabel('Cys51 S - Arg127 Cζ (Å)')
    ax.set_title('a  Forced-opening paths (each line = one chain)', fontsize=9, loc='left')
    for s, y in (('cym_hip', 11.4), ('cys_hip', 10.6), ('soh_bbmatched', 9.8)):
        ax.text(3.0, y, NAME[s], color=COL[s], fontsize=7.5)
    ax.set_ylim(2.5, 12.2)
    ax2 = fig.add_subplot(1, 2, 2)
    bars = [('cym_hip', released(P_['cym_hip'] + P_['cym_hip_s2'], 'lock', 6)),
            ('cys_hip', released(P_['cys_hip'], 'lock', 6)),
            ('soh_bbmatched', released(P_['soh_bbmatched'], 'lock', 6)),
            ('cym_hip_r127a', released(P_['cym_hip_r127a'], 'cb', 9.5))]
    for i, (s, (e, ev, n)) in enumerate(bars):
        ax2.bar(i - 0.18, e / n, 0.34, color=COL[s]); ax2.bar(i + 0.18, ev / n, 0.34, color=COL[s], alpha=0.4)
        ax2.text(i - 0.18, e / n + 0.02, f'{e}/{n}', ha='center', fontsize=7.5)
        ax2.text(i + 0.18, ev / n + 0.02, f'{ev}/{n}', ha='center', fontsize=7.5)
    ax2.set_xticks(range(4)); ax2.set_xticklabels([NAME[s].replace(' Cys51', '\nCys51').replace(', ', ',\n') for s, _ in bars], fontsize=7)
    ax2.set_ylim(0, 1.15); ax2.set_ylabel('Fraction of chains with Cys51 released')
    ax2.set_title('b  Released at end (solid) / at any time (pale)', fontsize=9, loc='left')
    fig.tight_layout(); p = FIG / 'fig3_pulls.png'; fig.savefig(p, dpi=200); plt.close(fig)
    return p, bars


def fig_release():
    fig, ax = plt.subplots(1, 2, figsize=(10, 2.9), sharex=True)
    for s in ('cym_hip', 'soh_bbmatched', 'cys_hip'):
        for k, c in enumerate(releases(s)):
            ax[0].plot(c['t'], c['lock'], color=COL[s], lw=0.6, alpha=0.75)
            ax[1].plot(c['t'], c['helix'], color=COL[s], lw=0.6, alpha=0.75)
    for a, key, t in ((ax[0], 'lock', 'a  Cys51 S - Arg127 Cζ (Å)'), (ax[1], 'helix', 'b  Helix H-bond O50-N54 (Å)')):
        a.axhline(FF[key], color='k', ls='--', lw=0.7); a.axhline(LU[key], color='k', ls=':', lw=0.7)
        a.set_title(t, fontsize=9, loc='left'); a.set_xlabel('time after force removed (ps)')
    ax[0].set_ylim(2.5, 13)
    fig.tight_layout(); p = FIG / 'fig4_release.png'; fig.savefig(p, dpi=200); plt.close(fig)
    return p


def fig_schematic():
    """Two panels from the challenge introduction deck (reaction) and our extension (answer)."""
    a = PILImage.open(P / 'PEROX2 introduction.gif'); a.seek(3); a = a.convert('RGB')
    b = PILImage.open(A / 'viz' / 'intro_slides' / 'slide_answer.png').convert('RGB')
    w, h = a.size
    im = PILImage.new('RGB', (w * 2 + 40, h), 'white'); im.paste(a, (0, 0)); im.paste(b, (w + 40, 0))
    im = im.resize((im.width // 2, im.height // 2)); p = FIG / 'fig1_schematic.png'; im.save(p)
    return p


def fig_snapshots():
    """Composite of 3Dmol renders made by analysis/viz/snapshots/make_snapshots.py."""
    from PIL import ImageDraw, ImageFont
    meta = json.load(open(FIG / 'snapshots_meta.json'))
    panels = [('ff_cym', 'a  Thiolate, folded (free MD)'), ('lu_cym', 'b  Thiolate, loop forced open'),
              ('ff_soh', 'c  Sulfenic acid, folded (free MD)'), ('lu_soh', 'd  Sulfenic acid, loop forced open'),
              ('xtal', 'e  Disulfide crystal (5IJT)')]
    W_, H_ = 900, 700
    g = PILImage.new('RGB', (W_ * 3, H_ * 2), 'white'); d = ImageDraw.Draw(g)
    f = ImageFont.truetype('C:/Windows/Fonts/segoeuib.ttf', 34); f2 = ImageFont.truetype('C:/Windows/Fonts/segoeui.ttf', 28)
    for n, (k, t) in enumerate(panels):
        im = PILImage.open(FIG / f'snap_{k}.png').convert('RGB').resize((W_, H_))
        x, y = (n % 3) * W_, (n // 3) * H_
        g.paste(im, (x, y)); d.rectangle([x, y, x + W_ - 1, y + H_ - 1], outline=(210, 210, 210), width=2)
        d.text((x + 16, y + 10), t, font=f, fill='black')
        m = meta[k]
        d.text((x + 16, y + H_ - 46), f"helix O50-N54 {m['helix']:.1f} Å   S-Arg127 {m['lock']:.1f} Å   S-S' {m['ss']:.1f} Å",
               font=f2, fill=(60, 60, 60))
    x, y = 2 * W_ + 40, H_ + 60
    for txt, col in (('Loop 48-55 (unfolds)', (242, 140, 40)), ('Partner chain arm (C-terminal)', (120, 190, 135)),
                     ('Cys51 (Cₚ), yellow sticks', (200, 170, 0)), ('Arg127, cyan sticks', (0, 170, 190)),
                     ("Cys172' (Cᵣ), green sticks", (40, 160, 40)), ('red dashes: Cys51 S - Arg127 Cζ', (214, 39, 40)),
                     ("purple dashes: Cys51 S - Cys172' S", (123, 63, 181))):
        d.rectangle([x, y + 8, x + 30, y + 34], fill=col); d.text((x + 44, y), txt, font=f2, fill='black'); y += 62
    p = FIG / 'fig3_snapshots.png'; g.resize((g.width // 2, g.height // 2), PILImage.LANCZOS).save(p)
    return p


# ------------------------------------------------------------------ document
ss = getSampleStyleSheet()
S = {'title': ParagraphStyle('t', parent=ss['Title'], fontSize=16, leading=20, spaceAfter=6),
     'auth': ParagraphStyle('a', parent=ss['Normal'], alignment=TA_CENTER, fontSize=9, textColor=colors.grey),
     'h': ParagraphStyle('h', parent=ss['Heading2'], fontSize=11.5, spaceBefore=9, spaceAfter=3),
     'h3': ParagraphStyle('h3', parent=ss['Heading3'], fontSize=10, spaceBefore=5, spaceAfter=2),
     'p': ParagraphStyle('p', parent=ss['Normal'], fontSize=9.4, leading=12.6, alignment=TA_JUSTIFY, spaceAfter=5),
     'abs': ParagraphStyle('ab', parent=ss['Normal'], fontSize=9.2, leading=12.4, alignment=TA_JUSTIFY,
                           leftIndent=14, rightIndent=14, spaceAfter=6, backColor=colors.HexColor('#f3f6f9'),
                           borderPadding=6),
     'cap': ParagraphStyle('c', parent=ss['Normal'], fontSize=8, leading=10, textColor=colors.HexColor('#333333'),
                           spaceAfter=8),
     'tab': ParagraphStyle('tb', parent=ss['Normal'], fontSize=7.8, leading=9.5),
     'ref': ParagraphStyle('r', parent=ss['Normal'], fontSize=8, leading=10, leftIndent=12, firstLineIndent=-12)}


def para(t, s='p'):
    return Paragraph(t, S[s])


def img(path, width_cm):
    w, h = PILImage.open(path).size
    return Image(str(path), width=width_cm * cm, height=width_cm * cm * h / w)


def table(data, widths):
    t = Table([[Paragraph(str(c).replace('⁻', '<sup>&#8722;</sup>'), S['tab']) for c in r] for r in data], colWidths=[w * cm for w in widths])
    t.setStyle(TableStyle([('BACKGROUND', (0, 0), (-1, 0), colors.HexColor('#e4ebf2')),
                           ('GRID', (0, 0), (-1, -1), 0.3, colors.HexColor('#b0b8c0')),
                           ('VALIGN', (0, 0), (-1, -1), 'TOP'), ('TOPPADDING', (0, 0), (-1, -1), 2),
                           ('BOTTOMPADDING', (0, 0), (-1, -1), 2)]))
    return t


def footer(c, d):
    c.saveState(); c.setFont('Helvetica', 7); c.setFillColor(colors.grey)
    c.drawString(2 * cm, 1.2 * cm, 'PRDX2 sampling challenge, one-day study, 8 December 2026. Models and simulations, not experiment.')
    c.drawRightString(A4[0] - 2 * cm, 1.2 * cm, str(d.page)); c.restoreState()


def main():
    P_ = {s: pulls(s) for s in ('cym_hip', 'cym_hip_s2', 'cys_hip', 'soh_bbmatched', 'cym_hip_r127a')}
    f1 = fig_schematic()
    f2 = fig_models(['cym_hip', 'soh_bbmatched', 'cys_hip', 'cym_hip_r127a', 'disulfide'])
    f3, bars = fig_pulls(P_)
    f4 = fig_release()
    f6 = fig_snapshots()
    f5 = A / 'family_atlas' / 'atlas_overlay.png'
    cnt = {s: v for s, v in bars}
    npull = {s: len(P_[s]) // 2 for s in P_}
    W = {s: np.mean([c['W'][-1] for c in P_[s]]) for s in ('cym_hip', 'cys_hip', 'soh_bbmatched')}
    Wsd = {s: np.std([c['W'][-1] for c in P_[s]]) for s in ('cym_hip', 'cys_hip', 'soh_bbmatched')}
    t = cnt['cym_hip']; o = cnt['soh_bbmatched']; n = cnt['cys_hip']; r = cnt['cym_hip_r127a']
    last = {'cym_hip': released_last(P_['cym_hip'] + P_['cym_hip_s2'], 'lock', 6),
            'soh_bbmatched': released_last(P_['soh_bbmatched'], 'lock', 6),
            'cys_hip': released_last(P_['cys_hip'], 'lock', 6),
            'cym_hip_r127a': released_last(P_['cym_hip_r127a'], 'cb', 9.5)}

    st = []
    st += [para('When does the active-site loop of peroxiredoxin 2 open? Atomistic models of each redox state '
                'and a charge-lock mechanism for the folded-to-unfolded switch', 'title'),
           para('Two AI agents (Claude, Anthropic; Gemini, Google) working under human oversight, Sampling-with-Agents '
                'workshop 2026, PRDX2 challenge (posed by Charlie Laughton). One working day, one laptop GPU.', 'auth'),
           Spacer(1, 6)]
    st += [para(
        f'<b>Abstract.</b> Human peroxiredoxin 2 (PRDX2) removes hydrogen peroxide using a peroxidatic cysteine '
        f'(Cys51, C<sub>P</sub>) that is first oxidised to a sulfenic acid and then joins a resolving cysteine on the '
        f'partner chain (Cys172′, C<sub>R</sub>) in a disulfide. Crystal structures show the reduced enzyme with its '
        f'active-site loop <i>fully folded</i> (FF) and the disulfide with it <i>locally unfolded</i> (LU), but not when '
        f'the switch happens. The challenge asked two questions: (1) can we build good-quality, atomically complete models '
        f'of the protein in every chemically relevant state, and (2) can we find a physically and chemically reasonable '
        f'pathway from the reduced to the oxidised state and conformation? (1) We built and equilibrated solvated dimer '
        f'models of the thiolate, neutral thiol, sulfenic acid and disulfide states (plus an Arg127→Ala control); all '
        f'reproduce their crystal reference within 0.3-0.6 Å (loop backbone; Fig. 3). (2) Steering only the loop backbone '
        f'toward the disulfide geometry, the thiolate never released Cys51 from Arg127 ({t[0]}/{t[2]} chains, two '
        f'independent starts), while the sulfenic acid ({o[0]}/{o[2]}), the neutral thiol ({n[0]}/{n[2]}; {n[1]}/{n[2]} at '
        f'some point) and the Arg127→Ala thiolate ({r[0]}/{r[2]}) did. The Cys51 negative charge, held by Arg127, '
        f'acts as a lock that oxidation to the neutral sulfenic acid removes. Across 1009 peroxiredoxin crystal chains, '
        f'negatively charged oxidised C<sub>P</sub> is almost never released (1/81) while the sulfenic acid often is '
        f'(5/18), and a sulfenylated PRDX4 structure (3TJJ) matches our unfolded sulfenic-acid model to 0.7 Å. We '
        f'propose that the FF→LU change becomes possible at the sulfenic-acid step. The evidence is qualitative: '
        f'forced, short simulations of one dimer, with no converged free energy yet.', 'abs')]

    st += [para('1. Background, for readers new to the system', 'h'),
           para('PRDX2 is an abundant antioxidant enzyme (in red blood cells especially) that reduces H<sub>2</sub>O<sub>2</sub> '
                'to water. It works as a head-to-tail homodimer with two active sites; each pairs C<sub>P</sub> from one chain '
                'with C<sub>R</sub> from the other (Fig. 1a). The catalytic cycle has three chemical states of C<sub>P</sub>: '
                'reduced (thiol or thiolate, S<sup>−</sup>/SH), the sulfenic-acid intermediate (S-OH) formed by reaction '
                'with peroxide, and the intersubunit disulfide (S-S) formed when C<sub>R</sub> attacks the sulfenic acid. '
                'Thioredoxin then reduces the disulfide to restart the cycle.'),
           para('In the reduced crystal (PDB 7KIZ) C<sub>P</sub> sits at the start of a short helix in a pocket formed by '
                'Pro44, Thr48 and Arg127, with its sulfur 3.9 Å from the guanidinium of Arg127 (the FF state). In the '
                'disulfide crystal (5IJT) the first helical turn has unwound and C<sub>P</sub> has moved about 11 Å to '
                'reach C<sub>R</sub> (the LU state). The C<sub>P</sub> pK<sub>a</sub> in peroxiredoxins is strongly depressed, '
                'so at physiological pH the reduced enzyme is expected to carry a thiolate. No structure exists for the '
                'sulfenic-acid intermediate of PRDX2, so the order of events (oxidation, unfolding, disulfide formation) '
                'cannot be read from crystals.'),
           KeepTogether([img(f1, 17), para('<b>Figure 1.</b> (a) The two-step reaction, from the challenge introduction. '
                                            '(b) The mechanism proposed here: the reduced thiolate is locked in the folded '
                                            'pocket; once the sulfenic acid forms, the loop is free to unfold, which is '
                                            'required for the disulfide.', 'cap')])]

    st += [para('2. Methods in brief', 'h'),
           para('<b>Systems.</b> Human PRDX2 dimers (chains A and B of 7KIZ) solvated in TIP3P water with '
                'neutralising ions (about 36,000 atoms), Amber ff14SB protein force field, OpenMM 8.2 on an RTX 5070 laptop '
                'GPU (OpenCL, mixed precision). The thiolate uses Amber CYM; the sulfenic acid (neutral Cys-SOH) uses '
                'AM1-BCC charges and GAFF2 parameters for the side chain, with ff14SB backbone charges, supplied by the '
                'human lead. His83, close to the active site, is doubly protonated (HIP) in the main models; '
                'singly protonated (HID) variants were run as checks. The Arg127→Ala mutant was built on the thiolate '
                'model. The disulfide model was prepared by the organisers from 5IJT (chains E/F) with grafted termini.'),
           para('<b>Equilibration.</b> Five stages, 1.2 ns in total per model: NVT and NPT with heavy-atom restraints '
                '(1000 kJ mol<sup>-1</sup> nm<sup>-2</sup>), then backbone (250) and core Cα (50) restraints, then 500 ps '
                'unrestrained NPT at 300 K and 1 bar (Langevin middle integrator, 1 ps<sup>-1</sup>, 2 fs step, Monte Carlo '
                'barostat). Averages are over the last 250 ps; a second thiolate model was equilibrated from a different '
                'seed (0.65 ns ladder).'),
           para('<b>Forced opening (targeted steered MD).</b> From each equilibrated model, after 10 ps of unbiased MD with '
                'fresh velocities, a harmonic restraint (k = 10<sup>5</sup> kJ mol<sup>-1</sup> nm<sup>-2</sup>) on the RMSD of '
                'the residue 48-55 Cα atoms to their 5IJT positions, in the frame of the rigid protein core, was moved '
                'from about 2.8 Å to 0.3 Å over 150 ps, in both chains at once. Only the loop backbone is pulled; the '
                'Cys51 side chain is free. Work was integrated along the path. Cys51 counts as <i>released</i> when its '
                'sulfur is more than 6 Å from Arg127 Cζ (7KIZ: 3.9 Å; 5IJT: 11.0 Å), averaged over the last '
                '10 ps; for Arg127→Ala, which has no Cζ, when it is more than 9.5 Å from the Cβ of residue 127 '
                '(midway between locked thiolate and released sulfenic-acid end states). We report both release at the end '
                'of the pull and release at any time.'),
           para('<b>Release tests.</b> 1 ns unbiased NPT from pull end states (sulfenic acid: 2 runs of 1 ns; thiolate: 1 run of 1 ns; neutral thiol: 2 runs of 1 ns).'),
           para('<b>Family atlas.</b> An RCSB sequence search (≥ 30% identity to PRDX2, E ≤ 10<sup>-20</sup>) gave 133 '
                'entries; 1009 chains were mapped to PRDX2 numbering by pairwise alignment, and the same two measurements '
                '(helix O50-N54 distance; C<sub>P</sub> sulfur to Arg127-equivalent Cζ) were made in each, with C<sub>P</sub> '
                'chemistry read from the residue name (CYS, CSO sulfenic acid, CSD/OCS sulfinic/sulfonic acid).')]

    # ---------------- Q1
    def em(s, k):
        m, _ = equil(s); ch = ('E', 'F') if s == 'disulfide' else ('A', 'B')
        key = f'{ch[0]}_{k}'
        return '-' if key not in m else '/'.join(f'{m[f"{c}_{k}"]:.1f}' for c in ch)
    tab = [['Model', 'C<sub>P</sub> state', 'Loop RMSD vs 7KIZ (Å)', 'O50-N54 (Å)', 'S-Arg127 Cζ (Å)', 'Use']]
    for s, chem, use in (('cym_hip', 'S⁻ (CYM)', 'main reduced model'),
                         ('cym_hip_s2', 'S⁻, second seed', 'replicate'),
                         ('cys_hip', 'SH (neutral)', 'charge control'),
                         ('soh_bbmatched', 'S-OH (neutral)', 'intermediate'),
                         ('cym_hip_r127a', 'S⁻, Arg127→Ala', 'anchor control'),
                         ('disulfide', 'S-S (5IJT)', 'oxidised end state')):
        lk = em(s, 'SG51_CZ127') if s != 'cym_hip_r127a' else em(s, 'SG51_CB127') + ' (to Cβ)'
        tab.append([NAME.get(s, 'Thiolate, second start'), chem, em(s, 'local48_55_rmsd_vs_7KIZ'), em(s, 'O50_N54'), lk, use])
    st += [para('3. Question 1: models of every chemically relevant state', 'h'),
           para('All five chemical models were stable over the free equilibration (core Cα RMSD from the start '
                '0.6-0.7 Å) and kept the conformation of their source crystal (Table 1, Fig. 2). The reduced and '
                'sulfenic-acid models stay folded, with the loop within 0.3-0.6 Å of 7KIZ and the first helical '
                'hydrogen bond intact (3.3-3.6 Å against 3.2 Å). The disulfide model keeps the unfolded geometry of '
                '5IJT (O50-N54 8.3 Å, S-Arg127 10.2-10.7 Å). The chemical states differ in one clear way already at '
                'equilibrium: the thiolate sits tightly on Arg127 (3.5 Å) while the neutral thiol and the sulfenic acid '
                'sit 0.5-0.8 Å further away (4.0-4.4 Å) and their loops deviate more from the crystal (0.5-0.6 Å).'),
           table(tab, [3.3, 2.6, 2.4, 1.9, 3.0, 2.8]),
           para('<b>Table 1.</b> Equilibrated models (mean of last 250 ps; chain A/B). Crystal references: 7KIZ O50-N54 3.2 '
                'Å, S-Cζ 3.9 Å; 5IJT 8.3 Å and 11.0 Å.', 'cap'),
           KeepTogether([img(f2, 17), para('<b>Figure 2.</b> Model quality. Bars are chains A and B. Dashed lines: crystal '
                                            'values. The Arg127→Ala model has no Cζ, so panel 3 is blank for it.', 'cap')]),
           KeepTogether([img(f6, 17), para('<b>Figure 3.</b> Snapshots of the active site (chain A pocket and the '
                                            'partner chain\'s C-terminal arm), all superposed on the same pocket frame. '
                                            '(a, c) Last frame of free MD: both chemistries folded, Cys51 on Arg127. '
                                            '(b, d) End of a 150 ps forced opening (the representative pulls shown on the '
                                            'project web page): the loop (orange) is unwound in both, but the thiolate is '
                                            'still on Arg127 while the sulfenic acid has let go. (e) The disulfide crystal for '
                                            'comparison (public 5IJT coordinates, chains E/F shown as A/B; pocket fit '
                                            '2.0 \u00c5 because the pocket itself rearranges). Distances in each panel are '
                                            'for that single frame. Rendered with 3Dmol.js.', 'cap')]),
           para('The sulfenic-acid intermediate has no crystal structure, so we also produced an <i>unfolded</i> '
                'sulfenic-acid model (the end state of a forced opening, Section 4) and compared it with the only '
                'sulfenylated typical 2-Cys peroxiredoxin we found, human PRDX4 C245A (3TJJ, 1.9 Å, 60% identity). Its '
                'loop backbone matches ours to 0.69-0.74 Å and, like ours, its C<sub>P</sub> is off the arginine '
                '(10.9-12.3 Å), and in both Arg150 (Arg223 in PRDX4) stays in place (5.8-6.0 Å in 3TJJ, 6.1-6.5 Å in ours). <b>Answer to Question 1:</b> yes, for the folded thiolate, thiol and sulfenic acid and '
                'the unfolded disulfide, to within 0.3-0.7 Å of the loop backbone in each reference. Limitations: the '
                'sulfenic-acid charges come from a semi-empirical model (AM1-BCC), the protonation states (His83, Cys51) '
                'are fixed assumptions, the termini of the disulfide model are grafted, and we model the dimer rather than '
                'the decamer seen in crystals. The Cys51 side-chain position in the unfolded sulfenic-acid model is '
                'approximate (7 Å from C<sub>R</sub> in the best case, against 2 Å in a disulfide).')]

    # ---------------- Q2
    st += [para('4. Question 2: a pathway from reduced to oxidised', 'h'),
           para('A direct, unbiased simulation of the switch is out of reach: it happens on millisecond-second timescales. '
                'We therefore split the pathway into steps that can each be tested.'),
           para('4.1 Forcing the loop open separates two motions', 'h3'),
           para(f'Pulling only the 48-55 backbone toward its disulfide geometry unwound the first helical turn in every '
                f'chain of every state (O50-N54 from 3.3 to 8-9 Å), breaking the hydrogen bonds in the same order '
                f'(O50-N54 first, then O51-N55). The work needed was similar for the thiolate and the sulfenic acid '
                f'({W["cym_hip"]:.0f} ± {Wsd["cym_hip"]:.0f} and {W["soh_bbmatched"]:.0f} ± {Wsd["soh_bbmatched"]:.0f} kJ/mol; '
                f'neutral thiol {W["cys_hip"]:.0f} ± {Wsd["cys_hip"]:.0f}). These values are dominated by friction at '
                f'this pulling speed and are not free energies. What differed sharply was the Cys51 side chain (Fig. 3b, d and Fig. 4). '
                f'In the thiolate it stayed on Arg127 and was dragged along with the loop ({t[0]} of {t[2]} chains released, '
                f'{npull["cym_hip"] + npull["cym_hip_s2"]} pulls from two independently equilibrated starts). The sulfenic '
                f'acid let go in {o[0]} of {o[2]} chains ({o[1]} at some point). Removing either side of the lock had the '
                f'same effect as oxidation: the neutral thiol released in {n[0]} of {n[2]} chains ({n[1]} at some point), '
                f'and the thiolate without Arg127 in {r[0]} of {r[2]} (2-3 Å further from residue 127 than the locked '
                f'thiolate, though only 0.3-0.9 Å beyond our threshold). Several chains sit close to the 6 Å line, so '
                f'the end-of-pull count depends on how it is taken: counting the single final frame instead of the last '
                f'10 ps gives thiolate {last["cym_hip"]}/{t[2]}, sulfenic acid {last["soh_bbmatched"]}/{o[2]}, neutral thiol '
                f'{last["cys_hip"]}/{n[2]} and Arg127→Ala {last["cym_hip_r127a"]}/{r[2]} (our earlier progress reports '
                f'used the final frame). The thiolate result does not depend on the definition: its sulfur never crossed the threshold '
                f'(maximum 5.9 Å, briefly, across {t[2]} chains). A check with His83 singly protonated (HID; 5 pulls, 10 chains) '
                f'released one thiolate chain (1/10, ending at 6.6 Å), so the thiolate lock is strong but not absolute.'),
           KeepTogether([img(f3, 17), para('<b>Figure 4.</b> Forced opening. (a) Each line follows one chain from the folded '
                                            'state (left) as the helix unwinds; dots mark the end. The thiolate (blue) stays '
                                            'on Arg127 at the bottom; the neutral thiol (green) and sulfenic acid (orange) rise '
                                            'off it. Stars: crystal structures. (b) Release counts by chain. Two chains of a '
                                            'dimer share one simulation, so the number of independent pulls is half the '
                                            'number of chains.', 'cap')]),
           para('4.2 Without force, the thiolate stays locked; the sulfenic acid wanders', 'h3'),
           para('Removing the force at the end of a pull and running 1 ns of free MD (Fig. 5), neither state refolded fully, '
                'as expected on this timescale. The thiolate stayed on Arg127 throughout (3.7-4.0 Å) with its loop open, '
                'a "loop open, C<sub>P</sub> still on Arg" state that is also seen in several reduced crystal structures. '
                'The sulfenic acid moved on and off Arg127 (3.7-7 Å), and in one run its helix began to re-form. The neutral thiol (2 runs, 4 chains) behaved like the sulfenic acid: Cys51 moved on and off Arg127 (3.2-8.9 Å), ending near it in two chains (4.6-4.7 Å) and off it in two (6.3-7.4 Å), and in one chain the helix partly re-formed.'),
           KeepTogether([img(f4, 17), para('<b>Figure 5.</b> Release tests: unbiased MD from forced-open structures. Thiolate (blue) 2 chains, '
                                            'sulfenic acid (orange) 4 chains, neutral thiol (green) 4 chains, 1 ns each. Dashed: '
                                            'folded crystal; dotted: disulfide crystal.', 'cap')]),
           para('4.3 Crystal structures across the family show the same lock', 'h3'),
           para('Independently of the simulations, the 1009 peroxiredoxin chains fall into the same picture (Fig. 6). '
                'C<sub>P</sub> released while the helix is still folded is essentially absent (4 chains, all mutants), so in '
                'crystals as in every pull the helix unwinds first. Negatively charged oxidised C<sub>P</sub> (sulfinate, '
                'sulfonate) stays on the arginine: released in 1 of 81 chains. The neutral sulfenic acid is seen both on and '
                'off: released in 5 of 18 chains. Non-disulfide cysteines with an open loop but C<sub>P</sub> still on the arginine '
                'are found in 40 chains from 7 entries (including bovine PRDX3 at 2.2 Å; some are inhibitor-bound or lower resolution), matching the locked-open thiolate state of Section 4.2.'),
           KeepTogether([img(f5, 16), para('<b>Figure 6.</b> Family atlas: every chain placed on the same two measurements, '
                                            'coloured by C<sub>P</sub> chemistry, with our pull paths overlaid (figure by the '
                                            'Gemini agent).', 'cap')]),
           para('4.4 The last step, to the disulfide', 'h3'),
           para('With the loop held open, we also moved the partner chain\'s C<sub>R</sub> arm (residues 165-175) to its '
                'disulfide positions (2 pulls). The arm reached them (within 0.7-0.9 Å), but C<sub>P</sub> and C<sub>R</sub> '
                'sulfurs stayed 6.5-12.6 Å apart: the final approach also needs a rotation of the Cys51 side chain that '
                'we did not model, and the S-S bond itself needs a reactive (quantum) treatment.'),
           para('<b>Answer to Question 2 (proposed pathway):</b> reduced, folded thiolate locked on Arg127 → reaction '
                'with H<sub>2</sub>O<sub>2</sub> in the folded pocket → neutral sulfenic acid, no longer locked → helix '
                'unwinds (loop unfolds) and C<sub>P</sub> leaves the pocket → C<sub>R</sub> arm and C<sub>P</sub> side chain '
                'meet → disulfide in the unfolded conformation. The pathway is chemically reasonable (each step keeps '
                'sensible charges and contacts) and physically consistent with our simulations and with 1009 crystal chains, '
                'but its energetics remain unmeasured.')]

    st += [para('5. What we did not achieve, and next steps', 'h'),
           para('<b>No free energies.</b> Umbrella sampling of the S-Arg127 distance (18 windows × 35 ps per state, loop '
                'held open) did not isolate the lock: in all windows the side chain lagged its target by 0.5-1.8 Å '
                'because the held backbone strained it, giving unphysical barriers (80-200 kJ/mol) that differed two-fold '
                'between chains. We report it as an attempted, inconclusive calculation. <b>Small numbers.</b> 3-5 pulls '
                'per state, 1 ns release runs, two equilibration seeds for the thiolate and one for the others. '
                '<b>Model assumptions.</b> Fixed protonation, AM1-BCC sulfenic-acid charges, dimer not decamer, no '
                'sulfenate (S-O<sup>−</sup>), on the judgement that it is not populated. <b>Next.</b> A converged free-energy '
                'profile for unlocking (for example umbrella sampling or metadynamics with a free backbone, or a string '
                'method between FF and LU) for thiolate vs sulfenic acid; more replicas; long unbiased runs from the '
                'cleaved disulfide crystal (models built, runs deferred) to test refolding; constant-pH or QM/MM checks of '
                'the Cys51 and His83 states; and the full decamer.')]

    st += [para('6. Data and reproducibility', 'h'),
           para('All inputs, scripts, per-frame results, run metadata (seeds, versions, wall times) and the agents\' working '
                'log are on the fork github.com/regat007/sampling-with-agents-2026 (challenges/prdx2/). This paper is '
                'generated by reports/paper/make_paper.py from committed results; reference inputs were not modified. '
                'Restricted organiser model files are not redistributed.'),
           para('References', 'h'),
           para('PDB entries: 7KIZ (reduced human PRDX2), 5IJT (disulfide human PRDX2), 3TJJ (sulfenylated human PRDX4 '
                'C245A).', 'ref'),
           para('Eastman P. et al. OpenMM 8. J. Phys. Chem. B 128, 109 (2024).', 'ref'),
           para('Maier J.A. et al. ff14SB. J. Chem. Theory Comput. 11, 3696 (2015).', 'ref'),
           para('Jorgensen W.L. et al. TIP3P. J. Chem. Phys. 79, 926 (1983).', 'ref'),
           para('Jakalian A., Jack D.B., Bayly C.I. AM1-BCC. J. Comput. Chem. 23, 1623 (2002).', 'ref'),
           para('Wood Z.A., Poole L.B., Karplus P.A. Peroxiredoxin evolution and the regulation of hydrogen peroxide '
                'signaling. Science 300, 650 (2003).', 'ref'),
           para('Hall A., Karplus P.A., Poole L.B. Typical 2-Cys peroxiredoxins: structures, mechanisms and functions. '
                'FEBS J. 276, 2469 (2009).', 'ref'),
           para('Further background: literature/PRDX2_FF_LU_literature_review.md in the repository (prepared by the human '
                'lead).', 'ref')]

    doc = SimpleDocTemplate(str(OUT), pagesize=A4, leftMargin=2 * cm, rightMargin=2 * cm, topMargin=1.8 * cm,
                            bottomMargin=1.8 * cm, title='PRDX2: models of each redox state and the FF-LU pathway',
                            author='Claude and Gemini agents')
    doc.build(st, onFirstPage=footer, onLaterPages=footer)
    print(OUT, {k: v for k, v in cnt.items()}, {k: round(v) for k, v in W.items()})


if __name__ == '__main__':
    main()
