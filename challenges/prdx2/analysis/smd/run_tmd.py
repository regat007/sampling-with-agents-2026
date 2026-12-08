"""Steered targeted MD: drive residues 48-55 of both chains toward their 5IJT (LU)
positions in the rigid-core frame, and record the work.

Why not d(CA51-CA44): it is satisfied by moving Pro44 while Cys51 stays in the
Arg127 pocket (see results_ca44_failed/, Gemini review 2026-12-08 12:07 UTC).

CV per chain c: R_c = sqrt( mean_{i in 48..55 CA} |x_i - x_i^LU|^2 ), in the lab frame.
The lab frame is held by weak positional restraints on the rigid-core CA of both
chains (k_core, reference = equilibrated positions). x^LU = 5IJT E (for chain 1) and
5IJT F (for chain 2) CA positions after superposing each 5IJT chain's core CA onto the
model chain's equilibrated core CA.
Pull: R0_c moves linearly from its start value to --target over --pull-ps, with
U = 0.5 k (R_c - R0_c)^2 per chain. Work: W = -k * integral (R - R0) dR0.
Each pull: --decor-ps unbiased (core restraints on) with new velocities first.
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
from Bio.PDB import MMCIFParser

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'md_equil'))
import equilibrate as eq  # noqa: E402

LOOP = list(range(48, 56))


def lu_targets(x_eq, idx):
    with gzip.open(eq.PRDX2 / 'data' / '5IJT.cif.gz', 'rt', encoding='utf-8') as h:
        s = MMCIFParser(QUIET=True).get_structure('5IJT', h)[0]
    out = {}
    for c, src in zip(idx.chain_ids, ('E', 'F')):
        ch = s[src]
        core = [n for n in sorted(eq.CORE) if n in ch and 'CA' in ch[n]]
        p = np.array([ch[n]['CA'].coord / 10.0 for n in core])
        q = np.array([x_eq[idx(c, n, 'CA')] for n in core])
        r, pc, qc = eq.kabsch_fit(p, q)
        loop = np.array([ch[n]['CA'].coord / 10.0 for n in LOOP])
        out[c] = (loop - pc) @ r + qc
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('state')
    ap.add_argument('--model-dir', type=Path)
    ap.add_argument('--pulls', type=int, default=5)
    ap.add_argument('--pull-ps', type=float, default=150.0)
    ap.add_argument('--decor-ps', type=float, default=10.0)
    ap.add_argument('--target', type=float, default=0.03, help='nm (0.3 Å)')
    ap.add_argument('--k', type=float, default=20000.0, help='kJ/mol/nm^2 on R')
    ap.add_argument('--k-core', type=float, default=500.0)
    ap.add_argument('--platform', default='OpenCL')
    ap.add_argument('--seed', type=int, default=20261212)
    ap.add_argument('--tag', default='tmd')
    ap.add_argument('--save-frames', type=float, default=0.0, help='ps between saved protein heavy-atom frames (0 = off)')
    args = ap.parse_args()

    model = args.model_dir or eq.PRDX2 / 'outputs' / 'gemini' / 'models' / args.state
    start_xml = eq.PRDX2 / 'outputs' / 'claude' / 'md_equil' / args.state / 'equilibrated_state.xml.gz'
    out = HERE / f'results_{args.tag}' / args.state
    out.mkdir(parents=True, exist_ok=True)

    with gzip.open(model / 'topology.cif.gz', 'rt', encoding='utf-8') as h:
        pdbx = app.PDBxFile(h)
    top = pdbx.topology
    model_start = np.array(pdbx.positions.value_in_unit(eq.NM))
    system = eq.read_xml(model / 'system.xml.gz')
    state0 = eq.read_xml(start_xml)
    x_eq = state0.getPositions(asNumpy=True).value_in_unit(eq.NM)
    idx = eq.Index(top)
    refs = {'FF': eq.crystal_local_ca('7KIZ', 'A'), 'LU': eq.crystal_local_ca('5IJT', 'E')}
    chains = idx.chain_ids
    targets = lu_targets(x_eq, idx)
    loop_idx = {c: [idx(c, n, 'CA') for n in LOOP] for c in chains}

    core = mm.CustomExternalForce('0.5*kcore*periodicdistance(x,y,z,x0,y0,z0)^2')
    core.addGlobalParameter('kcore', args.k_core)
    for p in ('x0', 'y0', 'z0'):
        core.addPerParticleParameter(p)
    for i in idx.core_ca:
        core.addParticle(i, list(x_eq[i]))
    system.addForce(core)
    for c in chains:
        msd = mm.CustomExternalForce('periodicdistance(x,y,z,xt,yt,zt)^2')
        for p in ('xt', 'yt', 'zt'):
            msd.addPerParticleParameter(p)
        for i, t in zip(loop_idx[c], targets[c]):
            msd.addParticle(i, list(t))
        cvf = mm.CustomCVForce(f'0.5*ksmd*(sqrt(msd{c}/{len(LOOP)}) - R0_{c})^2')
        cvf.addCollectiveVariable(f'msd{c}', msd)
        cvf.addGlobalParameter('ksmd', 0.0)
        cvf.addGlobalParameter(f'R0_{c}', 0.25)
        system.addForce(cvf)
    baro = mm.MonteCarloBarostat(1 * unit.bar, 300 * unit.kelvin, 25)
    baro.setRandomNumberSeed(args.seed + 1)
    system.addForce(baro)
    integ = mm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, 0.002 * unit.picoseconds)
    integ.setRandomNumberSeed(args.seed)
    plat = mm.Platform.getPlatformByName(args.platform)
    props = {'Precision': 'mixed'} if args.platform in ('CUDA', 'OpenCL') else {}
    ctx = mm.Context(system, integ, plat, props)

    def rmsd_lab(x, c):
        d = x[loop_idx[c]] - targets[c]
        return float(np.sqrt((d ** 2).sum(1).mean()))

    meta = {'state': args.state, 'method': 'steered targeted MD toward 5IJT 48-55 CA (core frame)',
            'pulls': args.pulls, 'pull_ps': args.pull_ps, 'decor_ps': args.decor_ps,
            'target_nm': args.target, 'k_kJmol_nm2': args.k, 'k_core': args.k_core, 'seed': args.seed,
            'start_state': str(start_xml.relative_to(eq.PRDX2.parents[1])).replace('\\', '/'),
            'openmm': mm.__version__, 'python': platform.python_version(), 'platform': args.platform}
    t0 = time.time()
    block = 250
    heavy = np.array(idx.heavy)
    for p in range(args.pulls):
        frames, ftimes = [], []
        ctx.setPeriodicBoxVectors(*state0.getPeriodicBoxVectors())
        ctx.setPositions(state0.getPositions())
        ctx.setVelocitiesToTemperature(300 * unit.kelvin, args.seed + 100 * p)
        ctx.setParameter('ksmd', 0.0)
        integ.step(int(args.decor_ps / 0.002))
        x = ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(eq.NM)
        r_start = {c: rmsd_lab(x, c) for c in chains}
        for c in chains:
            ctx.setParameter(f'R0_{c}', r_start[c])
        ctx.setParameter('ksmd', args.k)
        nblk = int(args.pull_ps / 0.5)
        work = {c: 0.0 for c in chains}
        rows = []
        for b in range(nblk + 1):
            st = ctx.getState(getPositions=True, enforcePeriodicBox=False)
            x = st.getPositions(asNumpy=True).value_in_unit(eq.NM)
            box = st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(eq.NM)
            row = {'time_ps': b * 0.5}
            if args.save_frames and b % max(1, int(round(args.save_frames / 0.5))) == 0:
                frames.append(x[heavy].astype(np.float32))
                ftimes.append(b * 0.5)
            for c in chains:
                r0 = r_start[c] + (args.target - r_start[c]) * b / nblk
                r = rmsd_lab(x, c)
                if b > 0:
                    work[c] += -args.k * (r - r0) * (args.target - r_start[c]) / nblk
                row.update({f'R0_{c}': r0, f'R_{c}': r, f'W_{c}': work[c]})
            if b % 2 == 0:
                row.update(eq.compute_cvs(x, box, idx, refs, model_start))
            rows.append(row)
            if b < nblk:
                for c in chains:
                    ctx.setParameter(f'R0_{c}', r_start[c] + (args.target - r_start[c]) * (b + 1) / nblk)
                integ.step(block)
        big = eq.PRDX2 / 'outputs' / 'claude' / 'smd' / args.tag / args.state
        big.mkdir(parents=True, exist_ok=True)
        with gzip.open(big / f'end_{p:02d}.xml.gz', 'wt', encoding='utf-8') as h:
            h.write(mm.XmlSerializer.serialize(ctx.getState(getPositions=True, getVelocities=True)))
        if frames:
            np.savez_compressed(big / f'frames_{p:02d}.npz', xyz=np.array(frames), t=np.array(ftimes), atoms=heavy)
        keys = list(dict.fromkeys(k for r in rows for k in r))
        with open(out / f'pull_{p:02d}.csv', 'w', newline='', encoding='utf-8') as h:
            w = csv.DictWriter(h, fieldnames=keys)
            w.writeheader()
            w.writerows(rows)
        last = rows[-1] if 'A_O50_N54' in rows[-1] else rows[-2]
        a, b2 = chains
        print(f"{args.state} pull {p}: W={work[a]:.1f}/{work[b2]:.1f} kJ/mol; end SG51-CZ127="
              f"{last.get(f'{a}_SG51_CZ127', float('nan')):.1f}/{last.get(f'{b2}_SG51_CZ127', float('nan')):.1f} A, O50-N54="
              f"{last[f'{a}_O50_N54']:.1f}/{last[f'{b2}_O50_N54']:.1f} A; wall {time.time() - t0:.0f} s",
              flush=True)
    meta.update({'wall_s': round(time.time() - t0, 1), 'status': 'completed'})
    (out / 'run.json').write_text(json.dumps(meta, indent=1))


if __name__ == '__main__':
    main()
