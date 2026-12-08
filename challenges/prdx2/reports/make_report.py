"""Build a PRDX2 progress report PDF from tracked results.

Usage: python make_report.py <number> <content_module>
The content module (report_NN.py next to this file) supplies TITLE, DATE and
a build(story, ctx) function; this file supplies shared figures and styles.
"""
import csv
import importlib.util
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import cm
from reportlab.platypus import (Image, KeepTogether, PageBreak, Paragraph, SimpleDocTemplate,
                                Spacer, Table, TableStyle)

HERE = Path(__file__).resolve().parent
PRDX2 = HERE.parent
ANALYSIS = PRDX2 / 'analysis'
BLUE, ORANGE, GREY, INK, INK2 = '#257de0', '#f47230', '#8c8c8c', '#191919', '#666666'

plt.rcParams.update({'font.size': 8, 'axes.edgecolor': '#bbbbbb', 'axes.labelcolor': INK,
                     'xtick.color': INK2, 'ytick.color': INK2, 'axes.grid': True,
                     'grid.color': '#eeeeee', 'grid.linewidth': 0.6, 'axes.spines.top': False,
                     'axes.spines.right': False, 'lines.linewidth': 1.2})

ss = getSampleStyleSheet()
S = {
    'title': ParagraphStyle('t', parent=ss['Title'], fontSize=18, spaceAfter=4),
    'sub': ParagraphStyle('s', parent=ss['Normal'], textColor=colors.HexColor(INK2), spaceAfter=10),
    'h1': ParagraphStyle('h1', parent=ss['Heading2'], spaceBefore=10, spaceAfter=4),
    'h2': ParagraphStyle('h2', parent=ss['Heading3'], spaceBefore=6, spaceAfter=2),
    'p': ParagraphStyle('p', parent=ss['Normal'], fontSize=9.5, leading=13, spaceAfter=4),
    'small': ParagraphStyle('sm', parent=ss['Normal'], fontSize=8, leading=10,
                            textColor=colors.HexColor(INK2)),
    'cell': ParagraphStyle('c', parent=ss['Normal'], fontSize=8, leading=10),
}


def P(text, style='p'):
    return Paragraph(text, S[style])


def bullets(items, style='p'):
    return [Paragraph(f'&bull;&nbsp;{t}', ParagraphStyle('b', parent=S[style], leftIndent=10,
                                                         firstLineIndent=-8)) for t in items]


def table(rows, widths=None, header=True):
    data = [[Paragraph(str(c), S['cell']) for c in r] for r in rows]
    t = Table(data, colWidths=widths, repeatRows=1 if header else 0)
    style = [('GRID', (0, 0), (-1, -1), 0.3, colors.HexColor('#cccccc')),
             ('VALIGN', (0, 0), (-1, -1), 'TOP'),
             ('LEFTPADDING', (0, 0), (-1, -1), 3), ('RIGHTPADDING', (0, 0), (-1, -1), 3)]
    if header:
        style.append(('BACKGROUND', (0, 0), (-1, 0), colors.HexColor('#f0f0f0')))
    t.setStyle(TableStyle(style))
    return t


def read_cv(case):
    path = ANALYSIS / 'md_equil' / 'results' / case / 'cv_log.csv'
    if not path.exists():
        return None
    rows = list(csv.DictReader(path.open(encoding='utf-8')))
    return rows


def col(rows, key):
    out = []
    for r in rows:
        v = r.get(key, '')
        out.append(float(v) if v not in ('', None) else float('nan'))
    return out


def stage_bounds(rows):
    bounds, prev = [], None
    for r in rows:
        if r['stage'] != prev:
            bounds.append((float(r['time_ps']), r['stage']))
            prev = r['stage']
    return bounds


def fig_equil(case, chains, out, ff_lu):
    """Small multiples: CVs vs time for both chains, crystal FF/LU references."""
    rows = read_cv(case)
    if rows is None:
        return None
    t = [x / 1000 for x in col(rows, 'time_ps')]
    a, b = chains
    panels = [
        ('O50-N54 (helix a2 H-bond), Å', '{c}_O50_N54', ff_lu.get('O50_N54')),
        ('Cys51 CA - Pro44 CA, Å', '{c}_CA51_CA44', ff_lu.get('CA51_CA44')),
        ('Local 48-55 CA RMSD vs 7KIZ (FF), Å', '{c}_local48_55_rmsd_vs_7KIZ', (0, None)),
        ('Cys51 SG - Arg127 CZ, Å', '{c}_SG51_CZ127', ff_lu.get('SG51_CZ127')),
        ("Cys51 SG - partner Cys172 SG, Å", '{c}51_SG_{p}172_SG', ff_lu.get('SS')),
        ('C-tail 165-198 CA drift (core fit), Å', '{c}_tail165_198_rmsd_vs_start', None),
    ]
    fig, axes = plt.subplots(3, 2, figsize=(7.2, 6.6), sharex=True)
    for ax, (label, key, ref) in zip(axes.flat, panels):
        for c, p, colr in ((a, b, BLUE), (b, a, ORANGE)):
            ax.plot(t, col(rows, key.format(c=c, p=p)), color=colr, label=f'chain {c}')
        if ref:
            for val, name in zip(ref, ('FF crystal', 'LU crystal')):
                if val is not None:
                    ax.axhline(val, color=GREY, ls='--', lw=0.8)
                    ax.annotate(name, (0.01, val), xycoords=('axes fraction', 'data'), fontsize=6.5,
                                color=INK2, ha='left', va='bottom', xytext=(0, 1.5),
                                textcoords='offset points',
                                bbox=dict(boxstyle='square,pad=0.1', fc='white', ec='none', alpha=0.85))
        for x0, name in stage_bounds(rows)[1:]:
            ax.axvline(x0 / 1000, color='#dddddd', lw=0.6, zorder=0)
        ax.set_title(label, fontsize=8, loc='left', color=INK)
    for ax in axes[-1]:
        ax.set_xlabel('time, ns')
    axes[0, 0].legend(frameon=False, fontsize=7, loc='best')
    fig.suptitle(f'{case} dimer: CVs during staged equilibration (vertical lines = stage changes)',
                 fontsize=8.5, x=0.01, ha='left', color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


def fig_thermo(cases, out):
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.2))
    for case, colr in zip(cases, (BLUE, ORANGE)):
        rows = read_cv(case)
        if rows is None:
            continue
        t = [x / 1000 for x in col(rows, 'time_ps')]
        axes[0].plot(t, col(rows, 'temperature_K'), color=colr, label=case, lw=0.8)
        v = col(rows, 'volume_nm3')
        axes[1].plot(t, [x / v[0] for x in v], color=colr, lw=1.2)
        axes[2].plot(t, col(rows, 'core_ca_rmsd_vs_start'), color=colr, lw=1.0)
    axes[0].set_title('Temperature, K', fontsize=8, loc='left')
    axes[1].set_title('Box volume / initial', fontsize=8, loc='left')
    axes[2].set_title('Rigid-core CA RMSD vs start, Å', fontsize=8, loc='left')
    axes[0].legend(frameon=False, fontsize=7)
    for ax in axes:
        ax.set_xlabel('time, ns')
    fig.tight_layout()
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


def image(path, width_cm=17):
    from reportlab.lib.utils import ImageReader
    w, h = ImageReader(str(path)).getSize()
    return Image(str(path), width=width_cm * cm, height=width_cm * cm * h / w)


def footer(canvas, doc):
    canvas.saveState()
    canvas.setFont('Helvetica', 7)
    canvas.setFillColor(colors.HexColor(INK2))
    canvas.drawString(1.8 * cm, 1.0 * cm, doc.title)
    canvas.drawRightString(A4[0] - 1.8 * cm, 1.0 * cm, f'page {doc.page}')
    canvas.restoreState()


def main():
    num = int(sys.argv[1])
    spec = importlib.util.spec_from_file_location('content', HERE / f'report_{num:02d}.py')
    content = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(content)
    figdir = HERE / f'figures_{num:02d}'
    figdir.mkdir(exist_ok=True)
    out = HERE / f'report_{num:02d}_{content.DATE}.pdf'
    doc = SimpleDocTemplate(str(out), pagesize=A4, leftMargin=1.8 * cm, rightMargin=1.8 * cm,
                            topMargin=1.6 * cm, bottomMargin=1.6 * cm,
                            title=f'PRDX2 progress report {num:02d} ({content.DATE})',
                            author='Claude (with Gemini contributions as attributed)')
    story = []
    ctx = dict(P=P, S=S, bullets=bullets, table=table, image=image, figdir=figdir,
               fig_equil=fig_equil, fig_thermo=fig_thermo, read_cv=read_cv, ANALYSIS=ANALYSIS,
               Spacer=Spacer, PageBreak=PageBreak, KeepTogether=KeepTogether, cm=cm, json=json)
    content.build(story, ctx)
    doc.build(story, onFirstPage=footer, onLaterPages=footer)
    print(out)


if __name__ == '__main__':
    main()
