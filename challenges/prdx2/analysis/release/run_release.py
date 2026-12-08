"""Release test: start unbiased MD from the LU-like end points of targeted pulls.

Question: once the Cp loop has been driven to the 5IJT (LU) geometry, does it
snap back towards FF (e.g. the thiolate re-engaging Arg127) or stay open?
No restraints, no bias. NPT 300 K / 1 bar, 2 fs, LangevinMiddle.

Input:  outputs/claude/smd/<tag>/<state>/end_NN.xml.gz (written by run_tmd.py)
Output: analysis/release/results/<state>/release_NN.csv (CVs every 1 ps), run.json
"""
import argparse
import csv
import gzip
import json
import platform
import sys
import time
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'md_equil'))
import equilibrate as eq  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('state')
    ap.add_argument('--tag', default='tmd_k100k')
    ap.add_argument('--ends', type=int, nargs='+', default=[0, 1])
    ap.add_argument('--ns', type=float, default=1.0)
    ap.add_argument('--platform', default='OpenCL')
    ap.add_argument('--seed', type=int, default=20261213)
    args = ap.parse_args()

    model = eq.PRDX2 / 'outputs' / 'gemini' / 'models' / args.state
    src = eq.PRDX2 / 'outputs' / 'claude' / 'smd' / args.tag / args.state
    out = HERE / 'results' / args.state
    out.mkdir(parents=True, exist_ok=True)
    with gzip.open(model / 'topology.cif.gz', 'rt', encoding='utf-8') as h:
        pdbx = app.PDBxFile(h)
    top = pdbx.topology
    model_start = np.array(pdbx.positions.value_in_unit(eq.NM))
    idx = eq.Index(top)
    refs = {'FF': eq.crystal_local_ca('7KIZ', 'A'), 'LU': eq.crystal_local_ca('5IJT', 'E')}
    meta = {'state': args.state, 'source': str(src.relative_to(eq.PRDX2.parents[1])).replace('\\', '/'),
            'ns_each': args.ns, 'seed': args.seed, 'openmm': mm.__version__,
            'python': platform.python_version(), 'platform': args.platform, 'runs': []}
    t0 = time.time()
    for e in args.ends:
        f = src / f'end_{e:02d}.xml.gz'
        if not f.exists():
            print(f'missing {f}', flush=True)
            continue
        system = eq.read_xml(model / 'system.xml.gz')
        baro = mm.MonteCarloBarostat(1 * unit.bar, 300 * unit.kelvin, 25)
        baro.setRandomNumberSeed(args.seed + e + 1)
        system.addForce(baro)
        integ = mm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, 0.002 * unit.picoseconds)
        integ.setRandomNumberSeed(args.seed + e)
        props = {'Precision': 'mixed'} if args.platform in ('CUDA', 'OpenCL') else {}
        ctx = mm.Context(system, integ, mm.Platform.getPlatformByName(args.platform), props)
        st0 = eq.read_xml(f)
        ctx.setPeriodicBoxVectors(*st0.getPeriodicBoxVectors())
        ctx.setPositions(st0.getPositions())
        ctx.setVelocities(st0.getVelocities())
        rows = []
        for b in range(int(round(args.ns * 1000)) + 1):
            if b:
                integ.step(500)
            st = ctx.getState(getPositions=True, enforcePeriodicBox=False)
            x = st.getPositions(asNumpy=True).value_in_unit(eq.NM)
            box = st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(eq.NM)
            row = {'time_ps': float(b)}
            row.update(eq.compute_cvs(x, box, idx, refs, model_start))
            rows.append(row)
        with open(out / f'release_{e:02d}.csv', 'w', newline='', encoding='utf-8') as h:
            w = csv.DictWriter(h, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        a, b2 = idx.chain_ids
        s, l = rows[0], rows[-1]
        msg = (f"{args.state} end {e}: local-vs-LU {s[f'{a}_local48_55_rmsd_vs_5IJT']:.2f}->"
               f"{l[f'{a}_local48_55_rmsd_vs_5IJT']:.2f} / {s[f'{b2}_local48_55_rmsd_vs_5IJT']:.2f}->"
               f"{l[f'{b2}_local48_55_rmsd_vs_5IJT']:.2f} A; SG51-CZ127 {l.get(f'{a}_SG51_CZ127', float('nan')):.1f}/"
               f"{l.get(f'{b2}_SG51_CZ127', float('nan')):.1f} A; wall {time.time() - t0:.0f} s")
        print(msg, flush=True)
        meta['runs'].append({'end': e, 'summary': msg})
    meta['wall_s'] = round(time.time() - t0, 1)
    (out / 'run.json').write_text(json.dumps(meta, indent=1))


if __name__ == '__main__':
    main()
