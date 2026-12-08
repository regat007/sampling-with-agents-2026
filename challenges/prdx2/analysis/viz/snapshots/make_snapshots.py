"""Render active-site snapshots for the paper with 3Dmol.js in a local browser.

Step 1 (this script): build single-frame PDB extracts, all in one frame of reference, write snapshots.html,
and serve it on http://127.0.0.1:8766/ with a /save endpoint that stores the PNGs the page posts back
(reports/paper/figures/snap_*.png). Open the URL in a browser; the script exits once all images are saved.

Snapshots (chain A active site + partner-chain arm 165-178):
  ff_cym  : thiolate, last frame of free MD (folded)
  ff_soh  : sulfenic acid, last frame of free MD (folded)
  lu_cym  : thiolate, end of the forced-opening movie pull (loop open, Cys51 still on Arg127)
  lu_soh  : sulfenic acid, end of the forced-opening movie pull (loop open, Cys51 released)
  xtal    : 5IJT crystal (disulfide, chains E/F relabelled A/B), public PDB coordinates
"""
import gzip
import http.server
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PRDX2 = HERE.parents[2]
sys.path.insert(0, str(PRDX2 / 'analysis' / 'viz'))
import make_traj_page as mt  # noqa: E402

FIGS = PRDX2 / 'reports' / 'paper' / 'figures'
FIT = [r for r in mt.EXTRACT['A'] if not 44 <= r <= 56]   # superpose on the pocket frame, not the moving loop


def parse(pdb):
    out = []
    for l in pdb.splitlines():
        if l.startswith('ATOM'):
            out.append((l[21], int(l[22:26]), l[12:16].strip(), np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]), l))
    return out


def ca_map(atoms):
    return {r: x for c, r, n, x, _ in atoms if c == 'A' and n == 'CA' and r in FIT}


def frame(state, kind):
    if kind == 'free':
        z = np.load(PRDX2 / 'outputs' / 'claude' / 'md_equil' / state / 'protein_frames.npz')
        xyz, idx = z['xyz_nm'][-1:], z['atom_indices']
    else:
        z = np.load(PRDX2 / 'outputs' / 'claude' / 'smd' / 'tmd_movie' / state / 'frames_00.npz')
        xyz, idx = z['xyz'][-1:], z['atoms']
    pdb, lines, _ = mt.build(state, xyz, idx, None)
    return pdb.replace('MODEL\n', '').replace('\nENDMDL', '')


def crystal():
    from Bio.PDB import MMCIFParser
    with gzip.open(PRDX2 / 'data' / '5IJT.cif.gz', 'rt') as h:
        tmp = HERE / '_5ijt.cif'; tmp.write_text(h.read())
    s = MMCIFParser(QUIET=True).get_structure('x', str(tmp)); tmp.unlink()
    rel = {'E': 'A', 'F': 'B'}
    out, n = [], 0
    for ch in s[0]:
        if ch.id not in rel: continue
        c = rel[ch.id]
        for res in ch:
            r = res.id[1]
            if res.id[0] != ' ' or r not in mt.EXTRACT[c]: continue
            for a in res:
                if a.element == 'H' or (a.is_disordered() and a.get_altloc() not in ('A', ' ')): continue
                n += 1; x = a.coord; nm = a.get_id() if len(a.get_id()) == 4 else ' ' + a.get_id()
                out.append(f"ATOM  {n:5d} {nm:<4s} {res.get_resname():>3s} {c}{r:4d}    "
                           f"{x[0]:8.3f}{x[1]:8.3f}{x[2]:8.3f}  1.00  0.00          {a.element:>2s}")
    return '\n'.join(out)


def superpose(pdb, ref):
    at = parse(pdb); m = ca_map(at); common = sorted(set(m) & set(ref))
    r, pc, qc = mt.kabsch(np.array([m[k] for k in common]), np.array([ref[k] for k in common]))
    lines = []
    for c, res, nm, x, l in at:
        y = (x - pc) @ r + qc
        lines.append(f'{l[:30]}{y[0]:8.3f}{y[1]:8.3f}{y[2]:8.3f}{l[54:]}')
    rmsd = np.sqrt(np.mean([np.sum(((m[k] - pc) @ r + qc - ref[k]) ** 2) for k in common]))
    return '\n'.join(lines), rmsd


def dist(pdb, a, b):
    at = {(c, r, n): x for c, r, n, x, _ in parse(pdb)}
    return float(np.linalg.norm(at[a] - at[b])) if a in at and b in at else None


def main():
    snaps = {'ff_cym': frame('cym_hip', 'free'), 'ff_soh': frame('soh_bbmatched', 'free'),
             'lu_cym': frame('cym_hip', 'pull'), 'lu_soh': frame('soh_bbmatched', 'pull'), 'xtal': crystal()}
    ref = ca_map(parse(snaps['ff_cym']))
    meta = {}
    for k in list(snaps):
        snaps[k], rmsd = superpose(snaps[k], ref)
        meta[k] = {'fit_rmsd': round(rmsd, 2),
                   'lock': dist(snaps[k], ('A', 51, 'SG'), ('A', 127, 'CZ')),
                   'helix': dist(snaps[k], ('A', 50, 'O'), ('A', 54, 'N')),
                   'ss': dist(snaps[k], ('A', 51, 'SG'), ('B', 172, 'SG'))}
        print(k, meta[k])
    html = (HERE / 'snap_template.html').read_text(encoding='utf-8')
    (HERE / 'snapshots.html').write_text(html.replace('__SNAPS__', json.dumps(snaps)).replace('__META__', json.dumps(meta)),
                                         encoding='utf-8')
    (FIGS / 'snapshots_meta.json').write_text(json.dumps(meta, indent=1))
    todo = set(snaps)

    class H(http.server.SimpleHTTPRequestHandler):
        def __init__(self, *a, **kw):
            super().__init__(*a, directory=str(HERE), **kw)

        def do_POST(self):
            import base64
            name = self.path.rsplit('/', 1)[-1]
            data = self.rfile.read(int(self.headers['Content-Length'])).decode()
            if name in snaps:
                (FIGS / f'snap_{name}.png').write_bytes(base64.b64decode(data.split(',', 1)[1]))
                todo.discard(name); print('saved', name, flush=True)
            self.send_response(200); self.end_headers(); self.wfile.write(b'ok')

        def log_message(self, *a):
            pass

    srv = http.server.HTTPServer(('127.0.0.1', 8766), H)
    print('serving http://127.0.0.1:8766/snapshots.html', flush=True)
    while todo:
        srv.handle_request()
    print('all saved', flush=True)


if __name__ == '__main__':
    main()
