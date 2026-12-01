import argparse
import gzip
import hashlib
import json
import math
import os
import random
from importlib.metadata import version
from io import StringIO
from pathlib import Path

import numpy as np
import openmm as mm
from Bio.SeqUtils import seq1, seq3
from openmm import app, unit
from pdbfixer import PDBFixer


BASE = Path(__file__).resolve().parent
AA = ('MASGNARIGKPAPDFKATAVVDGAFKEVKLSDYKGKYVVLFFYPLDFTFVCPTEIIAFSNRAEDFRKLGCEVLGVSVDSQF'
      'THLAWINTPRKEGGLGPLNIPLLADVTRRLSEDYGVLKTDEGIAYRGLFIIDGKGVLRQITVNDLPVGRSVDEALRLVQAFQY'
      'TDEHGEVCPAGWKPGSDTIKPNVDDSKEYFSKHN')
MODELS = {'reduced': ('7KIZ', ('A', 'B')), 'disulfide': ('5IJT', ('E', 'F'))}
SEED = 20261201
FORCEFIELD = ('amber14-all.xml', 'amber14/tip3p.xml')


def sg_links(topology):
    return {tuple(sorted((f'{left.residue.chain.id}:{left.residue.id}',
                          f'{right.residue.chain.id}:{right.residue.id}')))
            for left, right in topology.bonds() if left.name == right.name == 'SG'}


def graft_disulfide_tails(fixer, platform):
    source = BASE.parent / 'data' / '7KIZ.cif.gz'
    with gzip.open(source, 'rt', encoding='utf-8') as handle:
        templates = app.PDBxFile(handle)
    template_chains = {chain.id: chain for chain in templates.topology.chains() if chain.id in ('A', 'B')}
    template_xyz = np.asarray(templates.positions.value_in_unit(unit.nanometer))
    observed_xyz = np.asarray(fixer.positions.value_in_unit(unit.nanometer))
    new_topology, coordinates, grafts = app.Topology(), [], {}
    for observed, template_name in zip(fixer.topology.chains(), ('A', 'B')):
        target_chain = new_topology.addChain(observed.id)
        observed_residues = list(observed.residues())
        last = observed_residues[-1]
        template = {residue.id: residue for residue in template_chains[template_name].residues()}
        anchor = {atom.name: template_xyz[atom.index] for atom in template[last.id].atoms()}
        target = {atom.name: observed_xyz[atom.index] for atom in last.atoms()}
        original = np.asarray([anchor[name] for name in ('N', 'CA', 'C')])
        desired = np.asarray([target[name] for name in ('N', 'CA', 'C')])
        origin, centre = original.mean(axis=0), desired.mean(axis=0)
        left, _, right = np.linalg.svd((original - origin).T @ (desired - centre))
        proper = np.eye(3)
        proper[-1, -1] = np.linalg.det(left @ right)
        rotation = left @ proper @ right
        new_ids = list(range(int(last.id) + 1, 199))
        first_n = next(atom for atom in template[str(new_ids[0])].atoms() if atom.name == 'N')
        joined_n = (template_xyz[first_n.index] - origin) @ rotation + centre
        junction_angstrom = float(10 * np.linalg.norm(joined_n - target['C']))
        assert 1.2 < junction_angstrom < 1.5, junction_angstrom
        grafts[observed.id] = {'template': '7KIZ ' + template_name, 'residues': new_ids,
                              'junction_cn_before_minimization_angstrom': junction_angstrom}
        for residue in observed_residues:
            new_residue = new_topology.addResidue(residue.name, target_chain, residue.id)
            for atom in residue.atoms():
                new_topology.addAtom(atom.name, atom.element, new_residue)
                coordinates.append(observed_xyz[atom.index])
        for resid in new_ids:
            residue = template[str(resid)]
            new_residue = new_topology.addResidue(residue.name, target_chain, residue.id)
            for atom in residue.atoms():
                new_topology.addAtom(atom.name, atom.element, new_residue)
                coordinates.append((template_xyz[atom.index] - origin) @ rotation + centre)
    positions = np.asarray(coordinates) * unit.nanometer
    new_topology.createStandardBonds()
    new_topology.createDisulfideBonds(positions)
    assert sg_links(new_topology) == {('E:51', 'F:172'), ('E:172', 'F:51')}
    buffer = StringIO()
    app.PDBxFile.writeFile(new_topology, positions, buffer, keepIds=True)
    buffer.seek(0)
    return PDBFixer(pdbxfile=buffer, platform=platform), grafts


def build_protein(mode, platform):
    entry, chains = MODELS[mode]
    source = BASE.parent / 'data' / f'{entry}.cif.gz'
    with gzip.open(source, 'rt', encoding='utf-8') as handle:
        fixer = PDBFixer(pdbxfile=handle, platform=platform)
    fixer.removeChains(chainIndices=[chain.index for chain in fixer.topology.chains()
                                      if chain.id not in chains])
    fixer.removeHeterogens(keepWater=False)
    fixer.topology.setPeriodicBoxVectors(None)
    assert tuple(chain.id for chain in fixer.topology.chains()) == chains
    grafts = {}
    if mode == 'disulfide':
        fixer, grafts = graft_disulfide_tails(fixer, platform)
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    missing_regions = {}
    for chain in fixer.topology.chains():
        residues = list(chain.residues())
        positions = [int(residue.id) for residue in residues]
        assert positions == list(range(positions[0], positions[-1] + 1))
        assert all(seq1(residue.name) == AA[int(residue.id) - 1] for residue in residues)
        before = list(range(2, positions[0]))
        after = list(range(positions[-1] + 1, 199))
        for insertion_point, missing in [(0, before), (len(residues), after)]:
            if missing:
                fixer.missingResidues[(chain.index, insertion_point)] = [
                    seq3(AA[resid - 1]).upper() for resid in missing]
        missing_regions[chain.id] = before + after + grafts.get(chain.id, {}).get('residues', [])
    fixer.findNonstandardResidues()
    assert not fixer.nonstandardResidues
    fixer.findMissingAtoms()
    missing_heavy_atoms = {
        f'{residue.chain.id}:{residue.id}': [atom.name for atom in atoms]
        for residue, atoms in fixer.missingAtoms.items()}
    missing_terminal_oxygen = [f'{residue.chain.id}:{residue.id}' for residue in fixer.missingTerminals]
    print(f'{entry}: completing heavy atoms and residues {missing_regions}', flush=True)
    fixer.addMissingAtoms(seed=SEED)
    topology = fixer.topology
    topology.setPeriodicBoxVectors(None)
    for chain in topology.chains():
        assert [int(residue.id) for residue in chain.residues()] == list(range(2, 199))
        assert ''.join(seq1(residue.name) for residue in chain.residues()) == AA[1:]
    expected = {('E:51', 'F:172'), ('E:172', 'F:51')} if mode == 'disulfide' else set()
    assert sg_links(topology) == expected, sg_links(topology)
    metadata = {'pdb_id': entry, 'source_sha256': hashlib.sha256(source.read_bytes()).hexdigest(),
                'author_chain_ids': list(chains), 'residues_per_chain': [2, 198],
                'deposited_assembly': 'decamer', 'model_assembly': 'one extracted dimer',
                'modeled_residues': missing_regions, 'missing_heavy_atoms_rebuilt': missing_heavy_atoms,
                'missing_terminal_oxygen_added': missing_terminal_oxygen, 'disulfides': sorted(expected),
                'terminal_tail_grafts': grafts}
    return app.Modeller(topology, fixer.positions), metadata


def write_cif(path, topology, positions):
    with gzip.open(path, 'wt', encoding='utf-8', compresslevel=6) as handle:
        app.PDBxFile.writeFile(topology, positions, handle, keepIds=True)


def write_xml(path, obj):
    with gzip.open(path, 'wt', encoding='utf-8', compresslevel=6) as handle:
        handle.write(mm.XmlSerializer.serialize(obj))


def integrator():
    result = mm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, 0.002 * unit.picoseconds)
    result.setRandomNumberSeed(SEED)
    return result


def prepare(mode, output, backend):
    os.environ.setdefault('OPENMM_CPU_THREADS', '4')
    random.seed(SEED)
    platform = mm.Platform.getPlatformByName(backend)
    options = {'Precision': 'mixed'} if backend in {'CUDA', 'OpenCL'} else {}
    fixer_platform = mm.Platform.getPlatformByName('CPU')
    output.mkdir(parents=True, exist_ok=False)
    modeller, info = build_protein(mode, fixer_platform)
    forcefield = app.ForceField(*FORCEFIELD)
    variants = [None] * modeller.topology.getNumResidues()
    linked = {res for pair in info['disulfides'] for res in pair}
    for residue in modeller.topology.residues():
        if residue.name == 'CYS':
            variants[residue.index] = 'CYX' if f'{residue.chain.id}:{residue.id}' in linked else 'CYS'
    chosen = modeller.addHydrogens(forcefield, pH=7.0, variants=variants, platform=fixer_platform)
    for residue in modeller.topology.residues():
        if residue.name == 'CYS':
            expected_hg = f'{residue.chain.id}:{residue.id}' not in linked
            assert any(atom.name == 'HG' for atom in residue.atoms()) == expected_hg
    print(f'{mode}: adding solvent and ions', flush=True)
    protein_count = modeller.topology.getNumAtoms()
    salt = {'ionicStrength': 0.15 * unit.molar, 'neutralize': True}
    box_shape = 'dodecahedron'
    if mode == 'disulfide':
        xyz = np.asarray(modeller.positions.value_in_unit(unit.nanometer))
        xyz -= xyz.mean(axis=0)
        _, _, axes = np.linalg.svd(xyz, full_matrices=False)
        if np.linalg.det(axes) < 0:
            axes[-1] *= -1
        xyz = xyz @ axes.T
        box_nm = np.ptp(xyz, axis=0) + 2.0
        assert np.prod(box_nm) * 100 < 140000, ('Solvent box too large', box_nm)
        print(f'{mode}: orthorhombic box (nm) {box_nm.tolist()}', flush=True)
        modeller.positions = xyz * unit.nanometer
        modeller.addSolvent(forcefield, model='tip3p', boxSize=mm.Vec3(*box_nm) * unit.nanometer, **salt)
        box_shape = 'orthorhombic'
    else:
        modeller.addSolvent(forcefield, model='tip3p', padding=1.0 * unit.nanometers, boxShape='dodecahedron', **salt)
    if modeller.topology.getNumAtoms() > 140000:
        raise ValueError(f'Solvated model too large for workshop: {modeller.topology.getNumAtoms()} atoms')
    system = forcefield.createSystem(modeller.topology, nonbondedMethod=app.PME,
                                     nonbondedCutoff=1.0 * unit.nanometers,
                                     constraints=app.HBonds, rigidWater=True)
    nonbonded = next(force for force in system.getForces() if isinstance(force, mm.NonbondedForce))
    charge = sum(nonbonded.getParticleParameters(index)[0].value_in_unit(unit.elementary_charge)
                 for index in range(system.getNumParticles()))
    assert abs(charge) < 1e-5
    counts = {name: sum(res.name == name for res in modeller.topology.residues()) for name in ('HOH', 'NA', 'CL')}
    print(f'{mode}: {system.getNumParticles()} atoms, {counts}, backend {backend}', flush=True)
    simulation = app.Simulation(modeller.topology, system, integrator(), platform, options)
    simulation.context.setPositions(modeller.positions)
    energy_before = simulation.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
    simulation.minimizeEnergy(tolerance=20 * unit.kilojoules_per_mole / unit.nanometer, maxIterations=450)
    minimized = simulation.context.getState(getEnergy=True, getPositions=True)
    energy_min = minimized.getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
    assert math.isfinite(energy_min) and energy_min < energy_before
    print(f'{mode}: minimization finished, running 400-step NVT smoke test', flush=True)
    simulation.context.setVelocitiesToTemperature(300 * unit.kelvin, SEED)
    initial_state = simulation.context.getState(getPositions=True, getVelocities=True)
    simulation.step(400)
    state = simulation.context.getState(getPositions=True, getVelocities=True, getEnergy=True, getForces=True)
    temperature = (2 * state.getKineticEnergy()
                   / ((3 * system.getNumParticles() - system.getNumConstraints() - 3) * unit.MOLAR_GAS_CONSTANT_R))
    final_energy = state.getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
    assert math.isfinite(final_energy)
    temp_k = temperature.value_in_unit(unit.kelvin)
    assert 200 < temp_k < 400, temp_k
    positions = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    assert np.isfinite(positions).all() and np.isfinite(state.getForces(asNumpy=True).value_in_unit(
        unit.kilojoules_per_mole / unit.nanometer)).all()
    sulfur = {f'{atom.residue.chain.id}:{atom.residue.id}': atom.index for atom in modeller.topology.atoms()
              if atom.name == 'SG' and atom.index < protein_count}
    disulfide_lengths = {f'{left}-{right}': float(10 * np.linalg.norm(positions[sulfur[left]] - positions[sulfur[right]]))
                         for left, right in info['disulfides']}
    assert all(1.8 < length < 2.4 for length in disulfide_lengths.values()), disulfide_lengths
    write_cif(output / 'topology.cif.gz', modeller.topology, minimized.getPositions())
    write_xml(output / 'system.xml.gz', system)
    write_xml(output / 'start_state.xml.gz', initial_state)
    write_xml(output / 'smoke_state.xml.gz', state)
    original_order = [(atom.residue.chain.id, atom.residue.id, atom.residue.name, atom.name)
                      for atom in modeller.topology.atoms()]
    with gzip.open(output / 'topology.cif.gz', 'rt', encoding='utf-8') as handle:
        loaded = app.PDBxFile(handle)
    assert original_order == [(atom.residue.chain.id, atom.residue.id, atom.residue.name, atom.name)
                              for atom in loaded.topology.atoms()]
    assert sg_links(loaded.topology) == sg_links(modeller.topology)
    info.update({'status': 'passed', 'case': mode, 'forcefield': list(FORCEFIELD), 'atom_count': system.getNumParticles(),
                 'protein_atoms': protein_count, 'water_and_ion_counts': counts, 'system_charge_e': charge,
                 'constraints': system.getNumConstraints(), 'pH_assumption': 7.0, 'salt_target_molar': 0.15,
                 'box_shape': box_shape, 'box_padding_nm': 1.0, 'nonbonded_cutoff_nm': 1.0,
                 'temperature_target_kelvin': 300, 'seed': SEED, 'histidine_variants': {
                     f'{res.chain.id}:{res.id}': chosen[res.index] for res in modeller.topology.residues()
                     if res.index < len(chosen) and res.name == 'HIS'},
                 'minimization_iteration_cap': 450, 'potential_before_minimization_kcal_mol': energy_before,
                 'potential_after_minimization_kcal_mol': energy_min, 'potential_after_smoke_kcal_mol': final_energy,
                 'smoke_steps': 400, 'smoke_time_ps': 0.8, 'smoke_temperature_kelvin': temp_k,
                 'disulfide_lengths_after_smoke_angstrom': disulfide_lengths, 'openmm': mm.version.version,
                 'pdbfixer': version('pdbfixer'), 'platform': backend,
                 'limitations': 'Input generation and brief NVT stability only. No NPT equilibration or production validation. '
                                'No chemical oxidation/reduction trajectory or Cys-SOH. 5IJT terminal reconstruction is provisional.'})
    (output / 'preparation.json').write_text(json.dumps(info, indent=2) + '\n', encoding='utf-8')
    print(json.dumps({key: info[key] for key in ['case', 'status', 'atom_count', 'smoke_steps',
                                                'smoke_temperature_kelvin', 'disulfide_lengths_after_smoke_angstrom']}, indent=2))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('case', choices=MODELS)
    parser.add_argument('output', type=Path)
    parser.add_argument('--platform', default='CPU')
    args = parser.parse_args()
    prepare(args.case, args.output, args.platform)


if __name__ == '__main__':
    main()
