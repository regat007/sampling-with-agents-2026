"""Per-chain inspection of 7KIZ (reduced) and 5IJT (disulfide) PRDX2.

Read-only on challenges/prdx2/data. Writes JSON to stdout.
For every chain of both entries: observed residue range and gaps, the
Cys51 SG -> nearest other-chain Cys172 SG distance, core-fitted loop
(41-65) Calpha RMSD against 7KIZ A, per-residue loop deviation, and
backbone phi/psi helicity for residues 45-56 (first turn of helix a2,
which contains Cp Cys51 in the fully folded state).
"""
import gzip
import json
import math
import sys
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser, Superimposer
from Bio.PDB.Polypeptide import PPBuilder

DATA = Path(__file__).resolve().parents[1] / 'data'
CORE = set(range(8, 41)) | set(range(70, 161))
LOOP = range(41, 66)
HELIX_WIN = range(45, 57)


def load(entry):
    with gzip.open(DATA / f'{entry}.cif.gz', 'rt', encoding='utf-8') as h:
        return MMCIFParser(QUIET=True).get_structure(entry, h)[0]


def std(chain):
    return {r.id[1]: r for r in chain if r.id[0] == ' '}


def gaps(nums):
    nums = sorted(nums)
    out, start = [], nums[0]
    for a, b in zip(nums, nums[1:]):
        if b != a + 1:
            out.append([start, a])
            start = b
    out.append([start, nums[-1]])
    return out


def sg(res):
    if res is None or res.resname != 'CYS':
        return None
    for name in ('SG',):
        if name in res:
            atom = res[name]
            return atom.disordered_get_list()[0] if atom.is_disordered() else atom
    return None


def helicity(chain):
    phipsi = {}
    for pp in PPBuilder().build_peptides(chain):
        for res, (phi, psi) in zip(pp, pp.get_phi_psi_list()):
            if phi is not None and psi is not None:
                phipsi[res.id[1]] = (math.degrees(phi), math.degrees(psi))
    helical = [n for n in HELIX_WIN
               if n in phipsi and -100 < phipsi[n][0] < -30 and -80 < phipsi[n][1] < -10]
    return {'observed': sum(n in phipsi for n in HELIX_WIN), 'helical': helical}


def main():
    ref = std(load('7KIZ')['A'])
    ref_ca = {n: r['CA'] for n, r in ref.items() if 'CA' in r}
    result = {}
    for entry in ('7KIZ', '5IJT'):
        model = load(entry)
        chains = {c.id: std(c) for c in model}
        chains = {k: v for k, v in chains.items() if v}
        rows = []
        for cid, res in chains.items():
            row = {'chain': cid, 'observed_ranges': gaps(res.keys()),
                   'altloc_loop_residues': [n for n in LOOP if n in res and
                                            any(a.is_disordered() for a in res[n])]}
            # Cp Cys51 SG to nearest Cys172 SG in another chain
            s51 = sg(res.get(51))
            best = None
            for oid, ores in chains.items():
                if oid == cid:
                    continue
                s172 = sg(ores.get(172))
                if s51 is not None and s172 is not None:
                    d = float(s51 - s172)
                    if best is None or d < best[1]:
                        best = (oid, d)
            row['cys51_sg_to_partner_cys172_sg'] = (
                {'partner': best[0], 'angstrom': round(best[1], 2)} if best else
                ('Cys51 SG unobserved' if s51 is None else 'no partner Cys172 SG observed'))
            # core fit
            ca = {n: r['CA'] for n, r in res.items() if 'CA' in r}
            core = sorted(ca.keys() & ref_ca.keys() & CORE)
            sup = Superimposer()
            sup.set_atoms([ref_ca[n] for n in core], [ca[n] for n in core])
            rot, tran = sup.rotran
            dev = {n: float(np.linalg.norm(ca[n].coord @ rot + tran - ref_ca[n].coord))
                   for n in LOOP if n in ca and n in ref_ca}
            row['core_pairs'] = len(core)
            row['core_rmsd'] = round(float(sup.rms), 3)
            row['loop_pairs'] = len(dev)
            row['loop_rmsd'] = round(float(np.sqrt(np.mean(np.square(list(dev.values()))))), 3) if dev else None
            row['loop_max_dev'] = (max(dev.items(), key=lambda kv: kv[1]) if dev else None)
            row['loop_dev_per_residue'] = {n: round(v, 2) for n, v in dev.items()}
            row['helix_45_56'] = helicity(model[cid])
            bf = [a.get_bfactor() for n in LOOP if n in res for a in res[n]]
            allb = [a.get_bfactor() for r in res.values() for a in r]
            row['loop_mean_B_over_chain_mean_B'] = round(float(np.mean(bf) / np.mean(allb)), 2) if bf else None
            rows.append(row)
        result[entry] = rows
    json.dump(result, sys.stdout, indent=1)


if __name__ == '__main__':
    main()
