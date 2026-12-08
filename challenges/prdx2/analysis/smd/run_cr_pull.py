"""Order-of-events test: pull the resolving-Cys arm (partner residues 165-175) toward its 5IJT position.

Two starting conditions per chemical state:
  --start ff : equilibrated FF dimer; Cp loop 48-55 CA held at their FF positions
  --start lu : end points of the loop-LU targeted pulls (results_tmd_k100k); Cp loop held at its LU-like positions
Question: can Cys172' reach Cys51 (SG-SG -> ~2-4 A) with the Cp loop FF, or only once the loop is LU?

Targets: 5IJT chain F residues 165-175 CA expressed in the chain-E core frame, mapped onto model chain A's core
(and E-arm in the F-core frame onto chain B). Steered RMSD per Cp site, k on R, R0 ramped to 0.3 A.
Core CA held weakly (500 kJ/mol/nm^2); Cp loop CA held (2000 kJ/mol/nm^2) at its start positions.
Output: analysis/smd/results_cr_<start>/<state>/pull_NN.csv (R0_X, R_X, W_X, SG-SG distances), run.json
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
from openmm import unit, app
from Bio.PDB import MMCIFParser

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'md_equil'))
import equilibrate as eq  # noqa: E402

ARM = list(range(165, 176))
LOOP = list(range(48, 56))


def arm_targets(x, idx):
    """For Cp site in model chain c (5IJT chain src), the partner arm target positions."""
    with gzip.open(eq.PRDX2 / 'data' / '5IJT.cif.gz', 'rt', encoding='utf-8') as h:
        s = MMCIFParser(QUIET=True).get_structure('5IJT', h)[0]
    A, B = idx.chain_ids
    out = {}
    for c, src, psrc in ((A, 'E', 'F'), (B, 'F', 'E')):
        ch = s[src]
        core = [n for n in sorted(eq.CORE) if n in ch and 'CA' in ch[n]]
        p = np.array([ch[n]['CA'].coord / 10.0 for n in core])
        q = np.array([x[idx(c, n, 'CA')] for n in core])
        r, pc, qc = eq.kabsch_fit(p, q)
        arm = np.array([s[psrc][n]['CA'].coord / 10.0 for n in ARM])
        out[c] = (arm - pc) @ r + qc
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('state')
    ap.add_argument('--start', choices=['ff', 'lu'], required=True)
    ap.add_argument('--pulls', type=int, default=3)
    ap.add_argument('--pull-ps', type=float, default=150.0)
    ap.add_argument('--decor-ps', type=float, default=5.0)
    ap.add_argument('--target', type=float, default=0.03)
    ap.add_argument('--k', type=float, default=100000.0)
    ap.add_argument('--k-core', type=float, default=500.0)
    ap.add_argument('--k-loop', type=float, default=2000.0)
    ap.add_argument('--platform', default='OpenCL')
    ap.add_argument('--seed', type=int, default=20261230)
    ap.add_argument('--end-tag', default='tmd_k100k', help='folder of loop-LU end states (soh: tmd_k100k_ends)')
    args = ap.parse_args()

    model = eq.PRDX2 / 'outputs' / 'gemini' / 'models' / args.state
    out = HERE / f'results_cr_{args.start}' / args.state
    out.mkdir(parents=True, exist_ok=True)
    with gzip.open(model / 'topology.cif.gz', 'rt', encoding='utf-8') as h:
        pdbx = app.PDBxFile(h)
    top = pdbx.topology
    model_start = np.array(pdbx.positions.value_in_unit(eq.NM))
    idx = eq.Index(top)
    A, B = idx.chain_ids
    partner = {A: B, B: A}
    refs = {'FF': eq.crystal_local_ca('7KIZ', 'A'), 'LU': eq.crystal_local_ca('5IJT', 'E')}
    eq_xml = eq.PRDX2 / 'outputs' / 'claude' / 'md_equil' / args.state / 'equilibrated_state.xml.gz'
    if args.start == 'ff':
        starts = [eq_xml] * args.pulls
    else:
        d = eq.PRDX2 / 'outputs' / 'claude' / 'smd' / args.end_tag / args.state
        starts = [d / f'end_{p:02d}.xml.gz' for p in range(args.pulls)]
    x_ref = eq.read_xml(eq_xml).getPositions(asNumpy=True).value_in_unit(eq.NM)
    targets = arm_targets(x_ref, idx)  # core frame is fixed by the core restraints
    arm_idx = {c: [idx(partner[c], n, 'CA') for n in ARM] for c in (A, B)}

    meta = {'state': args.state, 'start': args.start, 'method': 'steered targeted MD of partner 165-175 CA toward 5IJT',
            'k': args.k, 'k_core': args.k_core, 'k_loop': args.k_loop, 'pull_ps': args.pull_ps, 'seed': args.seed,
            'starts': [str(s.relative_to(eq.PRDX2.parents[1])).replace('\\', '/') for s in starts],
            'openmm': mm.__version__, 'python': platform.python_version(), 'platform': args.platform, 'pulls_done': []}
    t0 = time.time()
    for p, sfile in enumerate(starts):
        st0 = eq.read_xml(sfile)
        x0 = st0.getPositions(asNumpy=True).value_in_unit(eq.NM)
        system = eq.read_xml(model / 'system.xml.gz')
        core = mm.CustomExternalForce('0.5*kcore*periodicdistance(x,y,z,x0,y0,z0)^2')
        core.addGlobalParameter('kcore', args.k_core)
        loop = mm.CustomExternalForce('0.5*kloop*periodicdistance(x,y,z,x0,y0,z0)^2')
        loop.addGlobalParameter('kloop', args.k_loop)
        for f in (core, loop):
            for q in ('x0', 'y0', 'z0'):
                f.addPerParticleParameter(q)
        for i in idx.core_ca:
            core.addParticle(i, list(x_ref[i]))
        for c in (A, B):
            for n in LOOP:
                i = idx(c, n, 'CA')
                loop.addParticle(i, list(x0[i]))
        system.addForce(core)
        system.addForce(loop)
        for c in (A, B):
            msd = mm.CustomExternalForce('periodicdistance(x,y,z,xt,yt,zt)^2')
            for q in ('xt', 'yt', 'zt'):
                msd.addPerParticleParameter(q)
            for i, t in zip(arm_idx[c], targets[c]):
                msd.addParticle(i, list(t))
            cvf = mm.CustomCVForce(f'0.5*ksmd*(sqrt(msd{c}/{len(ARM)}) - R0_{c})^2')
            cvf.addCollectiveVariable(f'msd{c}', msd)
            cvf.addGlobalParameter('ksmd', 0.0)
            cvf.addGlobalParameter(f'R0_{c}', 0.5)
            system.addForce(cvf)
        baro = mm.MonteCarloBarostat(1 * unit.bar, 300 * unit.kelvin, 25)
        baro.setRandomNumberSeed(args.seed + p + 1)
        system.addForce(baro)
        integ = mm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, 0.002 * unit.picoseconds)
        integ.setRandomNumberSeed(args.seed + p)
        props = {'Precision': 'mixed'} if args.platform in ('CUDA', 'OpenCL') else {}
        ctx = mm.Context(system, integ, mm.Platform.getPlatformByName(args.platform), props)
        ctx.setPeriodicBoxVectors(*st0.getPeriodicBoxVectors())
        ctx.setPositions(st0.getPositions())
        ctx.setVelocitiesToTemperature(300 * unit.kelvin, args.seed + 100 * p)
        integ.step(int(args.decor_ps / 0.002))

        def rms(x, c):
            return float(np.sqrt(((x[arm_idx[c]] - targets[c]) ** 2).sum(1).mean()))

        x = ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(eq.NM)
        r_start = {c: rms(x, c) for c in (A, B)}
        for c in (A, B):
            ctx.setParameter(f'R0_{c}', r_start[c])
        ctx.setParameter('ksmd', args.k)
        nblk = int(args.pull_ps / 0.5)
        work = {c: 0.0 for c in (A, B)}
        rows = []
        for b in range(nblk + 1):
            st = ctx.getState(getPositions=True, enforcePeriodicBox=False)
            x = st.getPositions(asNumpy=True).value_in_unit(eq.NM)
            box = st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(eq.NM)
            row = {'time_ps': b * 0.5}
            for c in (A, B):
                r0 = r_start[c] + (args.target - r_start[c]) * b / nblk
                r = rms(x, c)
                if b:
                    work[c] += -args.k * (r - r0) * (args.target - r_start[c]) / nblk
                row.update({f'R0_{c}': r0, f'R_{c}': r, f'W_{c}': work[c]})
            if b % 2 == 0:
                row.update(eq.compute_cvs(x, box, idx, refs, model_start))
            rows.append(row)
            if b < nblk:
                for c in (A, B):
                    ctx.setParameter(f'R0_{c}', r_start[c] + (args.target - r_start[c]) * (b + 1) / nblk)
                integ.step(250)
        keys = list(dict.fromkeys(k for r in rows for k in r))
        with open(out / f'pull_{p:02d}.csv', 'w', newline='', encoding='utf-8') as h:
            w = csv.DictWriter(h, fieldnames=keys)
            w.writeheader()
            w.writerows(rows)
        last = [r for r in rows if f'{A}_O50_N54' in r][-1]
        ss = [last.get(f'{A}51_SG_{B}172_SG', float('nan')), last.get(f'{B}51_SG_{A}172_SG', float('nan'))]
        msg = (f'{args.state} cr-{args.start} pull {p}: W={work[A]:.0f}/{work[B]:.0f} kJ/mol; R_end='
               f'{10 * rows[-1][f"R_{A}"]:.2f}/{10 * rows[-1][f"R_{B}"]:.2f} A; SG51-SG172p={ss[0]:.1f}/{ss[1]:.1f} A; '
               f'wall {time.time() - t0:.0f} s')
        print(msg, flush=True)
        meta['pulls_done'].append(msg)
    meta['wall_s'] = round(time.time() - t0, 1)
    (out / 'run.json').write_text(json.dumps(meta, indent=1))


if __name__ == '__main__':
    main()
