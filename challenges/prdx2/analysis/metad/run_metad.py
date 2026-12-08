"""Well-tempered metadynamics on the Cp-loop opening CV for one chemical state.

Starts from Claude's 1.2 ns equilibration (outputs/claude/md_equil/<state>/
equilibrated_state.xml.gz) of a model in outputs/gemini/models/<state>/.
Biased CV: d(Cys51 CA - Pro44 CA) of chain A (FF crystal 0.72 nm, LU 1.25 nm).
Chain B is unbiased (internal control). NPT 300 K / 1 bar, 2 fs, Langevin middle.
Runs until --end-utc (wall clock) or --max-ns, whichever comes first.

Outputs (git-ignored): outputs/claude/metad/<state>/
  colvar.csv          every 1 ps: time, biased CV, bias energy, all equilibrate CVs
  fes_XXXXns.npy      free energy on the grid (kJ/mol) every 1 ns, plus grid.npy
  checkpoint.xml.gz   latest state every 1 ns
  run.json            parameters, seed, versions, progress
"""
import argparse
import csv
import datetime as dt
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
    ap.add_argument('--chain', default='A')
    ap.add_argument('--end-utc', default='15:45', help='HH:MM UTC today to stop')
    ap.add_argument('--max-ns', type=float, default=30.0)
    ap.add_argument('--height', type=float, default=1.0, help='initial hill height, kJ/mol')
    ap.add_argument('--sigma', type=float, default=0.025, help='hill width, nm')
    ap.add_argument('--bias-factor', type=float, default=10.0)
    ap.add_argument('--cv-min', type=float, default=0.55)
    ap.add_argument('--cv-max', type=float, default=1.60)
    ap.add_argument('--wall', type=float, default=1.50, help='upper harmonic wall, nm')
    ap.add_argument('--platform', default='OpenCL')
    ap.add_argument('--seed', type=int, default=20261210)
    args = ap.parse_args()

    model = eq.PRDX2 / 'outputs' / 'gemini' / 'models' / args.state
    start_xml = eq.PRDX2 / 'outputs' / 'claude' / 'md_equil' / args.state / 'equilibrated_state.xml.gz'
    out = eq.PRDX2 / 'outputs' / 'claude' / 'metad' / args.state
    out.mkdir(parents=True, exist_ok=True)

    with gzip.open(model / 'topology.cif.gz', 'rt', encoding='utf-8') as h:
        pdbx = app.PDBxFile(h)
    top = pdbx.topology
    model_start = np.array(pdbx.positions.value_in_unit(eq.NM))
    system = eq.read_xml(model / 'system.xml.gz')
    state0 = eq.read_xml(start_xml)
    idx = eq.Index(top)
    refs = {'FF': eq.crystal_local_ca('7KIZ', 'A'), 'LU': eq.crystal_local_ca('5IJT', 'E')}
    a51, a44 = idx(args.chain, 51, 'CA'), idx(args.chain, 44, 'CA')

    cv_force = mm.CustomBondForce('r')
    cv_force.setUsesPeriodicBoundaryConditions(True)
    cv_force.addBond(a51, a44, [])
    width = int(round((args.cv_max - args.cv_min) / (args.sigma / 5))) + 1
    bias_var = app.BiasVariable(cv_force, args.cv_min, args.cv_max, args.sigma, False, gridWidth=width)

    wall = mm.CustomBondForce('0.5*kwall*max(0, r-rwall)^2')
    wall.addGlobalParameter('kwall', 5000.0)
    wall.addGlobalParameter('rwall', args.wall)
    wall.setUsesPeriodicBoundaryConditions(True)
    wall.addBond(a51, a44, [])
    system.addForce(wall)
    baro = mm.MonteCarloBarostat(1 * unit.bar, 300 * unit.kelvin, 25)
    baro.setRandomNumberSeed(args.seed + 1)
    system.addForce(baro)

    meta = app.Metadynamics(system, [bias_var], 300 * unit.kelvin, args.bias_factor,
                            args.height * KJ, 500)
    integ = mm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, 0.002 * unit.picoseconds)
    integ.setRandomNumberSeed(args.seed)
    plat = mm.Platform.getPlatformByName(args.platform)
    props = {'Precision': 'mixed'} if args.platform in ('CUDA', 'OpenCL') else {}
    sim = app.Simulation(top, system, integ, plat, props)
    sim.context.setPeriodicBoxVectors(*state0.getPeriodicBoxVectors())
    sim.context.setPositions(state0.getPositions())
    sim.context.setVelocities(state0.getVelocities())

    today = dt.datetime.now(dt.timezone.utc)
    hh, mmn = map(int, args.end_utc.split(':'))
    end = today.replace(hour=hh, minute=mmn, second=0, microsecond=0)
    grid = np.linspace(args.cv_min, args.cv_max, width)
    np.save(out / 'grid.npy', grid)
    run = {'state': args.state, 'biased_cv': f'd({args.chain} Cys51 CA - {args.chain} Pro44 CA), nm',
           'height_kJmol': args.height, 'sigma_nm': args.sigma, 'bias_factor': args.bias_factor,
           'deposit_every_steps': 500, 'grid': [args.cv_min, args.cv_max, width],
           'upper_wall_nm': args.wall, 'wall_k_kJmol_nm2': 5000.0,
           'seed_integrator': args.seed, 'seed_barostat': args.seed + 1,
           'start_state': str(start_xml.relative_to(eq.PRDX2.parents[1])).replace('\\', '/'),
           'platform': args.platform, 'openmm': mm.__version__, 'python': platform.python_version(),
           'end_utc': end.isoformat(), 'started_utc': dt.datetime.now(dt.timezone.utc).isoformat()}
    (out / 'run.json').write_text(json.dumps(run, indent=1))

    ndof = 3 * system.getNumParticles() - system.getNumConstraints() - 3
    fh = None
    writer = None
    t_ps, t0 = 0.0, time.time()
    while t_ps < args.max_ns * 1000 and dt.datetime.now(dt.timezone.utc) < end:
        meta.step(sim, 500)
        t_ps += 1.0
        st = sim.context.getState(getPositions=True, getEnergy=True, enforcePeriodicBox=False)
        x = st.getPositions(asNumpy=True).value_in_unit(eq.NM)
        box = st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(eq.NM)
        cvval = float(meta.getCollectiveVariables(sim)[0])
        fes = meta.getFreeEnergy().value_in_unit(KJ)
        # current bias at cv (well-tempered: bias = -(gamma-1)/gamma * F)
        gi = min(max(int(round((cvval - args.cv_min) / (grid[1] - grid[0]))), 0), width - 1)
        bias_now = -float(fes[gi]) * (args.bias_factor - 1) / args.bias_factor
        row = {'time_ps': round(t_ps, 3), 'cv_nm': cvval, 'bias_kJmol': bias_now,
               'temperature_K': 2 * st.getKineticEnergy().value_in_unit(KJ) / (ndof * 0.00831446261815324),
               'volume_nm3': float(np.linalg.det(box))}
        row.update(eq.compute_cvs(x, box, idx, refs, model_start))
        if writer is None:
            fh = open(out / 'colvar.csv', 'w', newline='', encoding='utf-8')
            writer = csv.DictWriter(fh, fieldnames=list(row))
            writer.writeheader()
        writer.writerow(row)
        if int(t_ps) % 1000 == 0:
            fh.flush()
            np.save(out / f'fes_{int(t_ps) // 1000:03d}ns.npy', fes - fes.min())
            with gzip.open(out / 'checkpoint.xml.gz', 'wt', encoding='utf-8') as h:
                h.write(mm.XmlSerializer.serialize(sim.context.getState(getPositions=True, getVelocities=True)))
            run.update({'simulated_ns': t_ps / 1000, 'wall_s': round(time.time() - t0, 1),
                        'ns_per_day': round(t_ps / 1000 / ((time.time() - t0) / 86400), 1)})
            (out / 'run.json').write_text(json.dumps(run, indent=1))
            print(f"{args.state}: {t_ps / 1000:.0f} ns, cv={cvval:.3f} nm, {run['ns_per_day']} ns/day", flush=True)
    if fh:
        fh.close()
    fes = meta.getFreeEnergy().value_in_unit(KJ)
    np.save(out / 'fes_final.npy', fes - fes.min())
    run.update({'status': 'completed', 'simulated_ns': t_ps / 1000, 'wall_s': round(time.time() - t0, 1),
                'finished_utc': dt.datetime.now(dt.timezone.utc).isoformat()})
    (out / 'run.json').write_text(json.dumps(run, indent=1))
    print(json.dumps({k: run[k] for k in ('state', 'simulated_ns', 'wall_s')}))


if __name__ == '__main__':
    main()
