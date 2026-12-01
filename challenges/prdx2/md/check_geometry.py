import gzip
import json
import sys
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser
from openmm import app, unit


CORE = set(range(8, 41)) | set(range(70, 161))


def rmsd(displacement):
    return float(np.sqrt(np.mean(np.sum(displacement ** 2, axis=1))))


def main(model):
    info = json.loads((model / 'preparation.json').read_text(encoding='utf-8'))
    source = Path(__file__).resolve().parents[1] / 'data' / (info['pdb_id'] + '.cif.gz')
    with gzip.open(source, 'rt', encoding='utf-8') as handle:
        deposited = MMCIFParser(QUIET=True).get_structure(info['pdb_id'], handle)[0]
    with gzip.open(model / 'topology.cif.gz', 'rt', encoding='utf-8') as handle:
        prepared = app.PDBxFile(handle)
    xyz = np.asarray(prepared.positions.value_in_unit(unit.angstrom))
    reference_core, prepared_core, peptides = [], [], []
    observed_coverage = {}
    for chain in prepared.topology.chains():
        if chain.id not in info['author_chain_ids']:
            continue
        residues = list(chain.residues())
        assert [int(residue.id) for residue in residues] == list(range(2, 199))
        indexed = {int(residue.id): {atom.name: atom.index for atom in residue.atoms()} for residue in residues}
        original = {residue.id[1]: residue['CA'].coord for residue in deposited[chain.id]
                    if residue.id[0] == ' ' and residue.id[2] == ' ' and 'CA' in residue}
        assert set(original) | set(info['modeled_residues'][chain.id]) == set(range(2, 199))
        observed_coverage[chain.id] = len(original)
        for resid in sorted(CORE & original.keys()):
            reference_core.append(original[resid])
            prepared_core.append(xyz[indexed[resid]['CA']])
        peptides.extend(float(np.linalg.norm(xyz[indexed[resid]['C']] - xyz[indexed[resid + 1]['N']]))
                        for resid in range(2, 198))
    reference = np.asarray(reference_core)
    mobile = np.asarray(prepared_core)
    assert reference.shape == mobile.shape == (248, 3)
    ref_center = reference.mean(axis=0)
    mob_center = mobile.mean(axis=0)
    left, _, right = np.linalg.svd((mobile - mob_center).T @ (reference - ref_center))
    correction = np.eye(3)
    correction[-1, -1] = np.linalg.det(left @ right)
    rotation = left @ correction @ right
    core_rmsd = rmsd((mobile - mob_center) @ rotation + ref_center - reference)
    assert core_rmsd < 1.0, f'Unexpected dimer core movement: {core_rmsd:.3f} Å'
    assert min(peptides) > 1.10 and max(peptides) < 1.65, (min(peptides), max(peptides))
    print(json.dumps({'status': 'passed', 'case': info['case'],
                      'deposited_residues_with_ca': observed_coverage, 'matched_core_ca': len(reference),
                      'dimer_fitted_core_rmsd_angstrom': core_rmsd,
                      'peptide_cn_min_max_angstrom': [min(peptides), max(peptides)],
                      'modeled_terminal_conformations_validated': False}, indent=2))


if __name__ == '__main__':
    main(Path(sys.argv[1]))
