import argparse
import gzip
import json
import math
import os
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit


def read_xml(path):
    with gzip.open(path, 'rt', encoding='utf-8') as handle:
        return mm.XmlSerializer.deserialize(handle.read())


def main():
    parser = argparse.ArgumentParser(description='Load a distributed OpenMM state and test a short NVT continuation.')
    parser.add_argument('model', type=Path)
    parser.add_argument('--steps', type=int, default=100)
    parser.add_argument('--platform', default='CPU', choices=['CPU', 'Reference', 'CUDA', 'OpenCL'])
    parser.add_argument('--seed', type=int, default=20261202)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    if args.steps < 1:
        parser.error('--steps must be positive')
    os.environ.setdefault('OPENMM_CPU_THREADS', '4')
    with gzip.open(args.model / 'topology.cif.gz', 'rt', encoding='utf-8') as handle:
        model = app.PDBxFile(handle)
    system = read_xml(args.model / 'system.xml.gz')
    state = read_xml(args.model / 'start_state.xml.gz')
    prep = json.loads((args.model / 'preparation.json').read_text(encoding='utf-8'))
    assert prep['status'] == 'passed'
    assert model.topology.getNumAtoms() == system.getNumParticles() == prep['atom_count']
    cif_xyz = model.positions.value_in_unit(unit.nanometer)
    state_xyz = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    assert np.max(np.abs(np.asarray(cif_xyz) - state_xyz)) < 1e-3
    cif_box = np.asarray(model.topology.getPeriodicBoxVectors().value_in_unit(unit.nanometer))
    state_box = state.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)
    system_box = np.asarray([axis.value_in_unit(unit.nanometer) for axis in system.getDefaultPeriodicBoxVectors()])
    np.testing.assert_allclose(system_box, state_box, rtol=0, atol=1e-8)
    basis_change = cif_box @ np.linalg.inv(state_box)
    integer_change = np.rint(basis_change)
    np.testing.assert_allclose(basis_change, integer_change, rtol=0, atol=1e-4)
    assert abs(round(np.linalg.det(integer_change))) == 1
    thermostat = mm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, 0.002 * unit.picoseconds)
    thermostat.setRandomNumberSeed(args.seed)
    options = {'Precision': 'mixed'} if args.platform in {'CUDA', 'OpenCL'} else {}
    simulation = app.Simulation(model.topology, system, thermostat,
                                mm.Platform.getPlatformByName(args.platform), options)
    simulation.context.setState(state)
    start = simulation.context.getState(getEnergy=True)
    simulation.step(args.steps)
    final = simulation.context.getState(getPositions=True, getVelocities=True, getEnergy=True)
    energy = final.getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
    assert math.isfinite(energy)
    assert np.isfinite(final.getPositions(asNumpy=True).value_in_unit(unit.nanometer)).all()
    assert np.isfinite(final.getVelocities(asNumpy=True).value_in_unit(unit.nanometer / unit.picosecond)).all()
    elapsed_ps = (final.getTime() - start.getTime()).value_in_unit(unit.picosecond)
    assert math.isclose(elapsed_ps, args.steps * 0.002, abs_tol=1e-10)
    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(args.output, 'xt', encoding='utf-8') as handle:
            handle.write(mm.XmlSerializer.serialize(final))
    print(json.dumps({'status': 'passed', 'case': prep['case'], 'atoms': system.getNumParticles(),
                      'platform': args.platform, 'steps': args.steps, 'elapsed_ps': elapsed_ps,
                      'potential_energy_kcal_mol': energy}, indent=2))


if __name__ == '__main__':
    main()
