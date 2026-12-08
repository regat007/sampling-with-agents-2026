"""Build a self-contained web page with PRDX2 active-site trajectories (thiolate vs sulfenic acid).

Sources (all generated today, see provenance on the page):
  free MD   : outputs/claude/md_equil/<state>/protein_frames.npz (last 500 ps = unrestrained stage S5)
  forced    : outputs/claude/smd/tmd_movie/<state>/frames_00.npz + analysis/smd/results_tmd_movie/<state>/pull_00.csv
Frames are superposed on the chain-A rigid-core CA of the first thiolate frame, and cut to an active-site extract.
Output: analysis/viz/prdx2_trajectories.html
"""
import base64
import csv
import gzip
import json
import sys
from pathlib import Path

import numpy as np
from openmm import app

HERE = Path(__file__).resolve().parent
PRDX2 = HERE.parents[1]
sys.path.insert(0, str(PRDX2 / 'analysis' / 'md_equil'))
import equilibrate as eq  # noqa: E402

STATES = {'cym_hip': 'Thiolate (Cys51-S<sup>-</sup>, reduced)', 'soh_bbmatched': 'Sulfenic acid (Cys51-SOH, oxidised intermediate)'}
EXTRACT = {'A': list(range(40, 61)) + list(range(120, 133)) + list(range(145, 156)), 'B': list(range(165, 179))}
PAIRS = {'lock': (('A', 51, 'SG'), ('A', 127, 'CZ')), 'helix': (('A', 50, 'O'), ('A', 54, 'N')),
         'ss': (('A', 51, 'SG'), ('B', 172, 'SG'))}


def topo(state):
    with gzip.open(PRDX2 / 'outputs' / 'gemini' / 'models' / state / 'topology.cif.gz', 'rt', encoding='utf-8') as h:
        return app.PDBxFile(h).topology


def kabsch(p, q):
    pc, qc = p.mean(0), q.mean(0)
    u, s, vt = np.linalg.svd((p - pc).T @ (q - qc))
    d = np.sign(np.linalg.det(u @ vt))
    return u @ np.diag([1, 1, d]) @ vt, pc, qc


def build(state, xyz_nm, atom_idx, ref_core):
    top = topo(state)
    atoms = list(top.atoms())
    pos = {a: k for k, a in enumerate(atom_idx)}
    idx = eq.Index(top)
    core = [pos[i] for i in idx.core_ca if i in pos and atoms[i].residue.chain.id == 'A']
    keep = [k for k, a in enumerate(atom_idx)
            if atoms[a].residue.chain.id in EXTRACT and int(atoms[a].residue.id) in EXTRACT[atoms[a].residue.chain.id]]
    if ref_core is None:
        ref_core = xyz_nm[0][core] * 10
    pairs = {n: (pos[idx(*a)], pos[idx(*b)]) for n, (a, b) in PAIRS.items()}
    models, lines = [], {n: [] for n in PAIRS}
    for f in xyz_nm:
        x = f * 10
        r, pc, qc = kabsch(x[core], ref_core)
        y = (x - pc) @ r + qc
        out = []
        for n, k in enumerate(keep):
            a = atoms[atom_idx[k]]
            rn = a.residue.name if a.residue.name not in ('CYM', 'SOH', 'HIP') else {'CYM': 'CYS', 'SOH': 'CSO', 'HIP': 'HIS'}[a.residue.name]
            nm = a.name if len(a.name) == 4 else ' ' + a.name
            el = a.element.symbol if a.element else a.name[0]
            out.append(f"ATOM  {n + 1:5d} {nm:<4s} {rn:>3s} {a.residue.chain.id}{int(a.residue.id):4d}    "
                       f"{y[k, 0]:8.3f}{y[k, 1]:8.3f}{y[k, 2]:8.3f}  1.00  0.00          {el:>2s}")
        models.append('MODEL\n' + '\n'.join(out) + '\nENDMDL')
        for nme, (i, j) in pairs.items():
            lines[nme].append([np.round(y[i], 2).tolist(), np.round(y[j], 2).tolist(),
                               round(float(np.linalg.norm(y[i] - y[j])), 2)])
    return '\n'.join(models), lines, ref_core


def series(csvf):
    rows = [r for r in csv.DictReader(open(csvf, encoding='utf-8')) if r.get('A_O50_N54')]
    return {'t': [float(r['time_ps']) for r in rows], 'helix': [float(r['A_O50_N54']) for r in rows],
            'lock': [float(r['A_SG51_CZ127']) for r in rows], 'R': [10 * float(r['R_A']) for r in rows],
            'W': [float(r['W_A']) for r in rows]}


def main():
    data = {}
    ref = None
    for kind in ('free', 'pull'):
        for st in STATES:
            if kind == 'free':
                z = np.load(PRDX2 / 'outputs' / 'claude' / 'md_equil' / st / 'protein_frames.npz')
                sel = z['time_ps'] > z['time_ps'].max() - 500
                xyz, atom_idx, t = z['xyz_nm'][sel], z['atom_indices'], z['time_ps'][sel]
                t = (t - t[0]).tolist()
            else:
                z = np.load(PRDX2 / 'outputs' / 'claude' / 'smd' / 'tmd_movie' / st / 'frames_00.npz')
                xyz, atom_idx, t = z['xyz'], z['atoms'], z['t'].tolist()
            pdb, lines, ref = build(st, xyz, atom_idx, ref)
            entry = {'pdb': pdb, 'lines': lines, 't': t}
            if kind == 'pull':
                entry['series'] = series(PRDX2 / 'analysis' / 'smd' / 'results_tmd_movie' / st / 'pull_00.csv')
            data[f'{kind}_{st}'] = entry
            print(kind, st, len(t), 'frames', flush=True)
    atlas = PRDX2 / 'analysis' / 'family_atlas' / 'atlas_overlay.png'
    img = base64.b64encode(atlas.read_bytes()).decode() if atlas.exists() else ''
    html = (HERE / 'traj_template.html').read_text(encoding='utf-8')
    html = html.replace('__DATA__', json.dumps(data)).replace('__ATLAS__', img).replace(
        '__STATES__', json.dumps(STATES))
    out = HERE / 'prdx2_trajectories.html'
    out.write_text(html, encoding='utf-8')
    print(out, round(out.stat().st_size / 1e6, 1), 'MB')


if __name__ == '__main__':
    main()
