"""Constant-velocity steered MD: pull the Cp loop open in both chains at once.

Pulled CV per chain: d(Cys51 CA - Pro44 CA) (FF crystal 0.72 nm, LU 1.25 nm).
Each pull: 20 ps unbiased decorrelation (new velocities) from the state's
equilibrated structure, then r0 moves linearly from the current value to
--target over --pull-ps with a harmonic restraint k. Work per chain is
W = -k * integral (r - r0) dr0, accumulated every 0.5 ps.
NPT 300 K / 1 bar, 2 fs, LangevinMiddle. One process runs N pulls in sequence.

Outputs (small; tracked): analysis/smd/results/<state>/pull_NN.csv
  time_ps, r0_A, r_A, W_A, r0_B, r_B, W_B + all equilibrate CVs.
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

KJ = unit.kilojoule_per_mole


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('state')
    ap.add_argument('--model-dir', type=Path)
    ap.add_argument('--pulls', type=int, default=6)
    ap.add_argument('--pull-ps', type=float, default=200.0)
    ap.add_argument('--decor-ps', type=float, default=20.0)
    ap.add_argument('--target', type=float, default=1.35, help='nm')
    ap.add_argument('--k', type=float, default=5000.0, help='kJ/mol/nm^2')
    ap.add_argument('--platform', default='OpenCL')
    ap.add_argument('--seed', type=int, default=20261211)
    args = ap.parse_args()

    model = args.model_dir or eq.PRDX2 / 'outputs' / 'gemini' / 'models' / args.state
    start_xml = eq.PRDX2 / 'outputs' / 'claude' / 'md_equil' / args.state / 'equilibrated_state.xml.gz'
    out = HERE / 'results' / args.state
    out.mkdir(parents=True, exist_ok=True)

    with gzip.open(model / 'topology.cif.gz', 'rt', encoding='utf-8') as h:
        pdbx = app.PDBxFile(h)
    top = pdbx.topology
    model_start = np.array(pdbx.positions.value_in_unit(eq.NM))
    system = eq.read_xml(model / 'system.xml.gz')
    state0 = eq.read_xml(start_xml)
    idx = eq.Index(top)
    refs = {'FF': eq.crystal_local_ca('7KIZ', 'A'), 'LU': eq.crystal_local_ca('5IJT', 'E')}
    chains = idx.chain_ids
    pairs = {c: (idx(c, 51, 'CA'), idx(c, 44, 'CA')) for c in chains}

    for c in chains:
        f = mm.CustomBondForce(f'0.5*ksmd*(r-r0_{c})^2')
        f.addGlobalParameter('ksmd', 0.0)
        f.addGlobalParameter(f'r0_{c}', 0.8)
        f.setUsesPeriodicBoundaryConditions(True)
        f.addBond(*pairs[c], [])
        system.addForce(f)
    baro = mm.MonteCarloBarostat(1 * unit.bar, 300 * unit.kelvin, 25)
    baro.setRandomNumberSeed(args.seed + 1)
    system.addForce(baro)
    integ = mm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, 0.002 * unit.picoseconds)
    integ.setRandomNumberSeed(args.seed)
    plat = mm.Platform.getPlatformByName(args.platform)
    props = {'Precision': 'mixed'} if args.platform in ('CUDA', 'OpenCL') else {}
    ctx = mm.Context(system, integ, plat, props)

    def dist(x, box, c):
        i, j = pairs[c]
        return float(np.linalg.norm(eq.min_image(x[i] - x[j], box)))

    meta = {'state': args.state, 'pulls': args.pulls, 'pull_ps': args.pull_ps, 'decor_ps': args.decor_ps,
            'target_nm': args.target, 'k_kJmol_nm2': args.k, 'seed': args.seed,
            'pulled_cv': 'd(Cys51 CA - Pro44 CA) per chain, both chains simultaneously',
            'start_state': str(start_xml.relative_to(eq.PRDX2.parents[1])).replace('\\', '/'),
            'openmm': mm.__version__, 'python': platform.python_version(), 'platform': args.platform}
    t0 = time.time()
    block = 250  # 0.5 ps
    for p in range(args.pulls):
        ctx.setPeriodicBoxVectors(*state0.getPeriodicBoxVectors())
        ctx.setPositions(state0.getPositions())
        ctx.setVelocitiesToTemperature(300 * unit.kelvin, args.seed + 100 * p)
        ctx.setParameter('ksmd', 0.0)
        integ.step(int(args.decor_ps / 0.002))
        st = ctx.getState(getPositions=True, enforcePeriodicBox=False)
        x = st.getPositions(asNumpy=True).value_in_unit(eq.NM)
        box = st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(eq.NM)
        r_start = {c: dist(x, box, c) for c in chains}
        for c in chains:
            ctx.setParameter(f'r0_{c}', r_start[c])
        ctx.setParameter('ksmd', args.k)
        nblk = int(args.pull_ps / 0.5)
        work = {c: 0.0 for c in chains}
        rows = []
        for b in range(nblk + 1):
            st = ctx.getState(getPositions=True, enforcePeriodicBox=False)
            x = st.getPositions(asNumpy=True).value_in_unit(eq.NM)
            box = st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(eq.NM)
            row = {'time_ps': b * 0.5}
            for c in chains:
                r0 = r_start[c] + (args.target - r_start[c]) * b / nblk
                r = dist(x, box, c)
                if b > 0:
                    dr0 = (args.target - r_start[c]) / nblk
                    work[c] += -args.k * (r - r0) * dr0
                row.update({f'r0_{c}': r0, f'r_{c}': r, f'W_{c}': work[c]})
            if b % 2 == 0:
                row.update(eq.compute_cvs(x, box, idx, refs, model_start))
            rows.append(row)
            if b < nblk:
                for c in chains:
                    ctx.setParameter(f'r0_{c}', r_start[c] + (args.target - r_start[c]) * (b + 1) / nblk)
                integ.step(block)
        keys = list(dict.fromkeys(k for r in rows for k in r))
        with open(out / f'pull_{p:02d}.csv', 'w', newline='', encoding='utf-8') as h:
            w = csv.DictWriter(h, fieldnames=keys)
            w.writeheader()
            w.writerows(rows)
        print(f'{args.state} pull {p}: W_A={work[chains[0]]:.1f} W_B={work[chains[1]]:.1f} kJ/mol, '
              f'wall {time.time() - t0:.0f} s', flush=True)
    meta['wall_s'] = round(time.time() - t0, 1)
    meta['status'] = 'completed'
    (out / 'run.json').write_text(json.dumps(meta, indent=1))


if __name__ == '__main__':
    main()
