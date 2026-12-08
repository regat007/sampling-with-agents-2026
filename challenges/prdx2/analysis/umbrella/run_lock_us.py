"""Umbrella sampling of the 'charge lock': Cys51 SG - Arg127 CZ distance with the Cp loop held LU.

Start: an LU end state of the k=1e5 targeted pulls. Restraints: core CA (500 kJ/mol/nm^2) and Cp loop 48-55 CA
held at their LU-like start positions (2000 kJ/mol/nm^2), both chains. Umbrella: harmonic on d(SG51, CZ127)
in each chain simultaneously (two independent samples per window), windows from --lo to --hi every --step,
run sequentially (each window starts from the end of the previous one). Samples every 0.1 ps after --equil-ps.
PMF by WHAM per chain (analysis/umbrella/wham.py).

Output: analysis/umbrella/results/<state>/samples.csv (window, center_nm, chain, d_nm), run.json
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

LOOP = list(range(48, 56))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('state')
    ap.add_argument('--start', help='LU end state xml.gz (default tmd_k100k/<state>/end_00)')
    ap.add_argument('--lo', type=float, default=0.35)
    ap.add_argument('--hi', type=float, default=1.03)
    ap.add_argument('--step', type=float, default=0.04)
    ap.add_argument('--k-umb', type=float, default=4000.0)
    ap.add_argument('--equil-ps', type=float, default=5.0)
    ap.add_argument('--prod-ps', type=float, default=35.0)
    ap.add_argument('--k-core', type=float, default=500.0)
    ap.add_argument('--k-loop', type=float, default=2000.0)
    ap.add_argument('--platform', default='OpenCL')
    ap.add_argument('--seed', type=int, default=20261240)
    ap.add_argument('--tag', default='results')
    args = ap.parse_args()

    model = eq.PRDX2 / 'outputs' / 'gemini' / 'models' / args.state
    start = Path(args.start) if args.start else eq.PRDX2 / 'outputs' / 'claude' / 'smd' / 'tmd_k100k' / args.state / 'end_00.xml.gz'
    out = HERE / args.tag / args.state
    out.mkdir(parents=True, exist_ok=True)
    with gzip.open(model / 'topology.cif.gz', 'rt', encoding='utf-8') as h:
        top = app.PDBxFile(h).topology
    idx = eq.Index(top)
    chains = idx.chain_ids
    st0 = eq.read_xml(start)
    x0 = st0.getPositions(asNumpy=True).value_in_unit(eq.NM)
    x_eq = eq.read_xml(eq.PRDX2 / 'outputs' / 'claude' / 'md_equil' / args.state /
                       'equilibrated_state.xml.gz').getPositions(asNumpy=True).value_in_unit(eq.NM)

    system = eq.read_xml(model / 'system.xml.gz')
    core = mm.CustomExternalForce('0.5*kcore*periodicdistance(x,y,z,x0,y0,z0)^2')
    core.addGlobalParameter('kcore', args.k_core)
    loop = mm.CustomExternalForce('0.5*kloop*periodicdistance(x,y,z,x0,y0,z0)^2')
    loop.addGlobalParameter('kloop', args.k_loop)
    for f in (core, loop):
        for q in ('x0', 'y0', 'z0'):
            f.addPerParticleParameter(q)
    for i in idx.core_ca:
        core.addParticle(i, list(x_eq[i]))
    for c in chains:
        for n in LOOP:
            i = idx(c, n, 'CA')
            loop.addParticle(i, list(x0[i]))
    system.addForce(core)
    system.addForce(loop)
    umb = mm.CustomBondForce('0.5*kumb*(r-r0)^2')
    umb.addGlobalParameter('kumb', args.k_umb)
    umb.addGlobalParameter('r0', args.lo)
    umb.setUsesPeriodicBoundaryConditions(True)
    pairs = {c: (idx(c, 51, 'SG'), idx(c, 127, 'CZ')) for c in chains}
    for c in chains:
        umb.addBond(*pairs[c], [])
    system.addForce(umb)
    baro = mm.MonteCarloBarostat(1 * unit.bar, 300 * unit.kelvin, 25)
    baro.setRandomNumberSeed(args.seed + 1)
    system.addForce(baro)
    integ = mm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, 0.002 * unit.picoseconds)
    integ.setRandomNumberSeed(args.seed)
    props = {'Precision': 'mixed'} if args.platform in ('CUDA', 'OpenCL') else {}
    ctx = mm.Context(system, integ, mm.Platform.getPlatformByName(args.platform), props)
    ctx.setPeriodicBoxVectors(*st0.getPeriodicBoxVectors())
    ctx.setPositions(st0.getPositions())
    ctx.setVelocities(st0.getVelocities())

    def dists():
        st = ctx.getState(getPositions=True, enforcePeriodicBox=False)
        x = st.getPositions(asNumpy=True).value_in_unit(eq.NM)
        box = st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(eq.NM)
        return {c: float(np.linalg.norm(eq.min_image(x[i] - x[j], box))) for c, (i, j) in pairs.items()}

    centers = np.round(np.arange(args.lo, args.hi + 1e-9, args.step), 4)
    t0 = time.time()
    with open(out / 'samples.csv', 'w', newline='', encoding='utf-8') as h:
        w = csv.writer(h)
        w.writerow(['window', 'center_nm', 'chain', 'time_ps', 'd_nm'])
        for k, r0 in enumerate(centers):
            ctx.setParameter('r0', float(r0))
            integ.step(int(args.equil_ps / 0.002))
            means = {c: [] for c in chains}
            for s in range(int(args.prod_ps / 0.1)):
                integ.step(50)
                d = dists()
                for c in chains:
                    w.writerow([k, r0, c, round((s + 1) * 0.1, 1), round(d[c], 5)])
                    means[c].append(d[c])
            h.flush()
            print(f'{args.state} window {k} r0={r0:.2f} nm: mean d = ' +
                  '/'.join(f'{np.mean(means[c]):.3f}' for c in chains) + f' nm; wall {time.time() - t0:.0f} s',
                  flush=True)
    meta = {'state': args.state, 'start': str(start.resolve().relative_to(eq.PRDX2.parents[1])).replace('\\', '/'),
            'cv': 'd(SG51, CZ127) per chain, periodic', 'centers_nm': centers.tolist(), 'k_umb': args.k_umb,
            'equil_ps': args.equil_ps, 'prod_ps': args.prod_ps, 'k_core': args.k_core, 'k_loop': args.k_loop,
            'seed': args.seed, 'T_K': 300, 'openmm': mm.__version__, 'python': platform.python_version(),
            'platform': args.platform, 'wall_s': round(time.time() - t0, 1)}
    (out / 'run.json').write_text(json.dumps(meta, indent=1))


if __name__ == '__main__':
    main()
