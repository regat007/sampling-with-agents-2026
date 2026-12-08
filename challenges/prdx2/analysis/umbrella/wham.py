"""WHAM for 1D umbrella sampling (harmonic bias 0.5*k*(r-r0)^2), per chain and per data half.

Usage: python wham.py <state> [<state> ...]
Reads analysis/umbrella/results/<state>/samples.csv and run.json.
Writes analysis/umbrella/results/<state>/pmf.csv (r_A, F_<chain>_all, F_<chain>_half1, F_<chain>_half2 in kJ/mol)
and prints the lock free energy: F(release, r = 8-10 A) - F(bound minimum, r < 5 A).
The radial Jacobian is not removed: this is the marginal PMF of r in the restrained ensemble; an isotropic
2kT ln r term would shift both states identically and cancels in the CYM-SOH difference.
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
KT = 0.0083144626 * 300.0


def wham(samples, centers, k, edges, tol=1e-7, it=50000):
    """samples: list of arrays (one per window). Log-space WHAM. Returns (mids, F kJ/mol min 0, converged)."""
    def logsumexp(a, axis):
        m = np.max(a, axis=axis, keepdims=True)
        m = np.where(np.isfinite(m), m, 0.0)
        return np.squeeze(m, axis=axis) + np.log(np.exp(a - m).sum(axis=axis))

    mids = 0.5 * (edges[1:] + edges[:-1])
    hist = np.array([np.histogram(s, edges)[0] for s in samples], float)
    n = hist.sum(1)
    tot = hist.sum(0)
    bias = np.array([0.5 * k * (mids - c) ** 2 for c in centers]) / KT
    f = np.zeros(len(centers))
    ok = False
    with np.errstate(divide='ignore'):
        logtot = np.log(tot)
        logn = np.log(n)
    for _ in range(it):
        logden = logsumexp(logn[:, None] + f[:, None] - bias, axis=0)
        logp = np.where(tot > 0, logtot - logden, -np.inf)
        fn = -logsumexp(logp[None, :] - bias, axis=1)
        fn -= fn[0]
        if np.abs(fn - f).max() < tol:
            f, ok = fn, True
            break
        f = fn
    F = -KT * (logp - logp.max())
    F[tot == 0] = np.nan
    return mids, F, ok


def overlap(samples, edges):
    """Histogram overlap between adjacent windows (sum of min of normalised histograms)."""
    h = [np.histogram(s, edges)[0] / max(len(s), 1) for s in samples]
    return [float(np.minimum(h[i], h[i + 1]).sum()) for i in range(len(h) - 1)]


def basin(F, r, lo, hi):
    m = (r >= lo) & (r <= hi) & np.isfinite(F)
    return -KT * np.log(np.exp(-F[m] / KT).sum())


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
                mids, F, ok = wham(use, centers, meta['k_umb'], edges)
                out[f'F_{c}_{name}'] = F
                if not ok:
                    print(f'WARNING {state} {c} {name}: WHAM not converged')
            ov = overlap(per, edges)
            print(f'{state} chain {c}: min adjacent-window overlap {min(ov):.3f} (between windows {int(np.argmin(ov))}/{int(np.argmin(ov)) + 1})')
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
                rmin = r[np.nanargmin(F)]
                dfb = basin(F, r, 8.0, 10.0) - basin(F, r, 0.0, 5.0)
                dfp = np.nanmean(F[(r >= 8.0) & (r <= 10.0)]) - np.nanmin(F[r < 5.0])
                print(f'{state} chain {c} {name:5s}: global min at {rmin:.1f} A; basin dF(8-10 A vs <5 A) = '
                      f'{dfb:+.1f} kJ/mol (mean-minus-min {dfp:+.1f})')


if __name__ == '__main__':
    main(sys.argv[1:])
