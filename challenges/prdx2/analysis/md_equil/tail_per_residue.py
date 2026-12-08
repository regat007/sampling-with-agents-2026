"""Per-residue C-terminal (165-198) CA deviation after rigid-core fit.

Compares the mean of the last N saved frames of an equilibration run with
the model's start coordinates, and splits observed vs grafted residues.
Usage: python tail_per_residue.py <case> [--model-dir DIR] [--last 10]
Writes results/<case>/tail_per_residue.json.
"""
import argparse
import gzip
import json
import sys
from pathlib import Path

import numpy as np
from openmm import app

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import equilibrate as eq  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('case')
    ap.add_argument('--model-dir', type=Path)
    ap.add_argument('--last', type=int, default=10, help='frames to average (10 ps apart)')
    args = ap.parse_args()
    model = args.model_dir or eq.PRDX2 / 'md' / 'models' / args.case
    with gzip.open(model / 'topology.cif.gz', 'rt', encoding='utf-8') as h:
        pdbx = app.PDBxFile(h)
    start = np.array(pdbx.positions.value_in_unit(eq.NM))
    idx = eq.Index(pdbx.topology)
    prep = json.loads((model / 'preparation.json').read_text())
    grafted = {c: [int(n) for n in v] for c, v in (prep.get('modeled_residues') or {}).items()}
    d = np.load(eq.PRDX2 / 'outputs' / 'claude' / 'md_equil' / args.case / 'protein_frames.npz')
    pos = {a: i for i, a in enumerate(d['atom_indices'])}
    x = d['xyz_nm'][-args.last:].mean(0)
    r, pc, qc = eq.kabsch_fit(x[[pos[i] for i in idx.core_ca]], start[idx.core_ca])
    out = {'case': args.case, 'frames_averaged': args.last, 'time_ps_last': float(d['time_ps'][-1]),
           'chains': {}}
    for c in idx.chain_ids:
        dev = {}
        for n in eq.TAIL:
            i = idx(c, n, 'CA')
            dev[n] = round(10 * float(np.linalg.norm((x[pos[i]] - pc) @ r + qc - start[i])), 2)
        g = set(grafted.get(c, []))
        obs = [v for n, v in dev.items() if n not in g]
        mod = [v for n, v in dev.items() if n in g]
        out['chains'][c] = {'per_residue_A': dev,
                            'observed_mean_A': round(float(np.mean(obs)), 2) if obs else None,
                            'modeled_mean_A': round(float(np.mean(mod)), 2) if mod else None,
                            'modeled_residues_in_tail': sorted(n for n in g if n in eq.TAIL)}
        print(c, out['chains'][c]['observed_mean_A'], out['chains'][c]['modeled_mean_A'])
    (HERE / 'results' / args.case / 'tail_per_residue.json').write_text(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
