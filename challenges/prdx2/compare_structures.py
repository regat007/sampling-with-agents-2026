import gzip
import json
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser, Superimposer


DATA = Path(__file__).resolve().parent / 'data'
CORE = set(range(8, 41)) | set(range(70, 161))
LOOP = set(range(41, 66))
TAIL = set(range(165, 199))


def read_entry(entry_id):
    with gzip.open(DATA / f'{entry_id}.cif.gz', 'rt', encoding='utf-8') as handle:
        return MMCIFParser(QUIET=True).get_structure(entry_id, handle)[0]


def alpha_carbons(chain):
    return {residue.id[1]: residue['CA'] for residue in chain
            if residue.id[2] == ' ' and 'CA' in residue}


def compare(reference, mobile, chain_id):
    common = reference.keys() & mobile.keys()
    core = sorted(common & CORE)
    loop = sorted(common & LOOP)
    if len(core) < 50 or len(loop) < 5:
        raise ValueError(f'Insufficient jointly resolved positions in chain {chain_id}')
    if any(reference[pos].get_parent().resname != mobile[pos].get_parent().resname for pos in core):
        raise ValueError(f'Unexpected core residue mismatch in chain {chain_id}')
    align = Superimposer()
    align.set_atoms([reference[pos] for pos in core], [mobile[pos] for pos in core])
    rotation, translation = align.rotran
    delta = np.asarray([mobile[pos].coord @ rotation + translation - reference[pos].coord for pos in loop])
    return {'mobile_chain': chain_id, 'core_pairs': len(core), 'core_rmsd_angstrom': float(align.rms),
            'loop_pairs': len(loop), 'loop_rmsd_angstrom': float(np.sqrt(np.mean(np.sum(delta ** 2, axis=1)))),
            'reference_tail_ca': len(reference.keys() & TAIL), 'mobile_tail_ca': len(mobile.keys() & TAIL)}


def main():
    reference = alpha_carbons(read_entry('7KIZ')['A'])
    oxidised = read_entry('5IJT')
    result = [compare(reference, alpha_carbons(oxidised[chain]), chain) for chain in ('E', 'F')]
    print(json.dumps({'reference': '7KIZ A', 'mobile': '5IJT', 'pairs': result}, indent=2))


if __name__ == '__main__':
    main()
