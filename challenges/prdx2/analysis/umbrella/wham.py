"""WHAM for 1D umbrella sampling (harmonic bias 0.5*k*(r-r0)^2), per chain and per data half.

Usage: python wham.py <state> [<state> ...]
Reads analysis/umbrella/results/<state>/samples.csv and run.json.
Writes analysis/umbrella/results/<state>/pmf.csv (r_A, F_<chain>_all, F_<chain>_half1, F_<chain>_half2 in kJ/mol)
and prints the lock free energy: F(release, r = 8-10 A) - F(bound minimum, r < 5 A).
The radial Jacobian is not removed (r is a distance between two specific atoms; reported as is).
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
KT = 0.0083144626 * 300.0


def wham(samples, centers, k, edges, tol=1e-7, it=20000):
    """samples: list of arrays (one per window). Returns F on bin centres (kJ/mol, min 0)."""
    mids = 0.5 * (edges[1:] + edges[:-1])
    hist = np.array([np.histogram(s, edges)[0] for s in samples], float)
    n = hist.sum(1)
    tot = hist.sum(0)
    bias = np.array([0.5 * k * (mids - c) ** 2 for c in centers]) / KT
    f = np.zeros(len(centers))
    for _ in range(it):
        den = (n[:, None] * np.exp(f[:, None] - bias)).sum(0)
        p = np.where(tot > 0, tot / den, 0.0)
        fn = -np.log((p[None, :] * np.exp(-bias)).sum(1))
        fn -= fn[0]
        if np.abs(fn - f).max() < tol:
            f = fn
            break
        f = fn
    with np.errstate(divide='ignore'):
        F = -KT * np.log(p / p.max())
    F[tot == 0] = np.nan
    return mids, F


def main(states):
    for state in states:
        d = HERE / 'results' / state
        meta = json.loads((d / 'run.json').read_text())
        rows = list(csv.DictReader(open(d / 'samples.csv', encoding='utf-8')))
        chains = sorted({r['chain'] for r in rows})
        centers = meta['centers_nm']
        edges = np.arange(min(centers) - 0.08, max(centers) + 0.08, 0.01)
        out = {}
        for c in chains:
            per = [np.array([float(r['d_nm']) for r in rows if r['chain'] == c and int(r['window']) == w])
                   for w in range(len(centers))]
            for name, sl in (('all', slice(None)), ('half1', 'h1'), ('half2', 'h2')):
                use = [p if sl == slice(None) else (p[:len(p) // 2] if sl == 'h1' else p[len(p) // 2:]) for p in per]
                mids, F = wham(use, centers, meta['k_umb'], edges)
                out[f'F_{c}_{name}'] = F
        out['r_A'] = mids * 10
        keys = ['r_A'] + [k for k in out if k != 'r_A']
        with open(d / 'pmf.csv', 'w', newline='', encoding='utf-8') as h:
            w = csv.writer(h)
            w.writerow(keys)
            for i in range(len(mids)):
                w.writerow([round(float(out[k][i]), 3) for k in keys])
        r = out['r_A']
        for c in chains:
            for name in ('all', 'half1', 'half2'):
                F = out[f'F_{c}_{name}']
                bound = np.nanmin(F[r < 5.0])
                rel = np.nanmean(F[(r >= 8.0) & (r <= 10.0)])
                rmin = r[np.nanargmin(F)]
                print(f'{state} chain {c} {name:5s}: global min at {rmin:.1f} A; '
                      f'F(8-10 A) - F(bound, <5 A) = {rel - bound:+.1f} kJ/mol')


if __name__ == '__main__':
    main(sys.argv[1:])
