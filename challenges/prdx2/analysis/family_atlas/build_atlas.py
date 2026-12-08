"""Family atlas: place every PDB structure homologous to human PRDX2 on the simulation CVs.

For each chain: map PRDX2 numbering by global alignment to 7KIZ chain A, then measure
  Cp chemistry (residue name at PRDX2 51), O50-N54, O51-N55 (helix a2 first turn),
  Cp S/O - ArgI CZ (PRDX2 127), Cp - nearest partner Cr S (PRDX2 172 in another chain),
  local 48-55 CA RMSD vs 7KIZ (FF) and 5IJT (LU).
Input: RCSB sequence search (identity >= 30 %, E <= 1e-20) on the 7KIZ A sequence; mmCIF from files.rcsb.org.
Output: analysis/family_atlas/atlas.csv (one row per chain), entries.json (query provenance).
Cache: outputs/claude/pdb_cache/ (git-ignored).
"""
import csv
import gzip
import json
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from Bio import Align
from Bio.Align import substitution_matrices
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.Polypeptide import three_to_index, index_to_one

HERE = Path(__file__).resolve().parent
PRDX2 = HERE.parents[1]
CACHE = PRDX2 / 'outputs' / 'claude' / 'pdb_cache'
MOD = {'CSO': 'C', 'CSD': 'C', 'OCS': 'C', 'CSX': 'C', 'CME': 'C', 'CSS': 'C', 'SCH': 'C', 'CYX': 'C',
       'MSE': 'M', 'SEP': 'S', 'TPO': 'T'}
LOOP = list(range(48, 56))


def one(rn):
    if rn in MOD:
        return MOD[rn]
    try:
        return index_to_one(three_to_index(rn))
    except (KeyError, ValueError):
        return 'X'


def residues(chain):
    return [r for r in chain if 'CA' in r and (r.id[0] == ' ' or r.id[0].startswith('H_') and r.get_resname() in MOD)]


def ref_chain(entry, chain):
    with gzip.open(PRDX2 / 'data' / f'{entry}.cif.gz', 'rt', encoding='utf-8') as h:
        return MMCIFParser(QUIET=True).get_structure(entry, h)[0][chain]


def kabsch_rmsd(p, q):
    p = p - p.mean(0)
    q = q - q.mean(0)
    u, s, vt = np.linalg.svd(p.T @ q)
    d = np.sign(np.linalg.det(u @ vt))
    r = u @ np.diag([1, 1, d]) @ vt
    return float(np.sqrt(((p @ r - q) ** 2).sum(1).mean()))


def fetch(pid):
    f = CACHE / f'{pid}.cif.gz'
    if not f.exists():
        try:
            data = urllib.request.urlopen(f'https://files.rcsb.org/download/{pid}.cif.gz', timeout=60).read()
        except Exception as e:  # noqa: BLE001
            return pid, None, str(e)
        f.write_bytes(data)
    return pid, f, None


def main():
    CACHE.mkdir(parents=True, exist_ok=True)
    ref = ref_chain('7KIZ', 'A')
    rres = residues(ref)
    rseq = ''.join(one(r.get_resname()) for r in rres)
    rnum = [r.id[1] for r in rres]
    ff_loop = np.array([ref[n]['CA'].coord for n in LOOP])
    lu = ref_chain('5IJT', 'E')
    lu_loop = np.array([lu[n]['CA'].coord for n in LOOP])

    q = {"query": {"type": "terminal", "service": "sequence",
                   "parameters": {"evalue_cutoff": 1e-20, "identity_cutoff": 0.3, "sequence_type": "protein",
                                  "value": rseq}},
         "request_options": {"paginate": {"start": 0, "rows": 2000}, "results_content_type": ["experimental"]},
         "return_type": "polymer_entity"}
    req = urllib.request.Request('https://search.rcsb.org/rcsbsearch/v2/query', data=json.dumps(q).encode(),
                                 headers={'Content-Type': 'application/json'})
    res = json.load(urllib.request.urlopen(req, timeout=120))
    entities = [x['identifier'] for x in res['result_set']]
    entries = sorted({e.split('_')[0] for e in entities})
    (HERE / 'entries.json').write_text(json.dumps({
        'queried_utc': datetime.now(timezone.utc).isoformat(timespec='seconds'),
        'query': {k: v for k, v in q['query']['parameters'].items() if k != 'value'},
        'query_sequence': '7KIZ chain A (as modelled)', 'n_entities': len(entities), 'entities': entities}, indent=1))
    print(f'{len(entities)} entities in {len(entries)} entries', flush=True)

    with ThreadPoolExecutor(8) as ex:
        got = list(ex.map(fetch, entries))
    aligner = Align.PairwiseAligner(mode='global', substitution_matrix=substitution_matrices.load('BLOSUM62'),
                                    open_gap_score=-10, extend_gap_score=-0.5)
    rows = []
    for pid, f, err in got:
        if f is None:
            rows.append({'pdb_id': pid, 'error': err})
            continue
        try:
            with gzip.open(f, 'rt', encoding='utf-8') as h:
                d = MMCIF2Dict(h)
            with gzip.open(f, 'rt', encoding='utf-8') as h:
                model = MMCIFParser(QUIET=True).get_structure(pid, h)[0]
        except Exception as e:  # noqa: BLE001
            rows.append({'pdb_id': pid, 'error': f'parse: {e}'})
            continue
        method = d.get('_exptl.method', [''])[0]
        resol = (d.get('_refine.ls_d_res_high') or d.get('_em_3d_reconstruction.resolution') or ['?'])[0]
        organism = (d.get('_entity_src_gen.pdbx_gene_src_scientific_name')
                    or d.get('_entity_src_nat.pdbx_organism_scientific') or ['?'])[0]
        title = d.get('_struct.title', [''])[0]
        maps = {}
        for ch in model:
            rr = residues(ch)
            if len(rr) < 120:
                continue
            seq = ''.join(one(r.get_resname()) for r in rr)
            aln = aligner.align(rseq, seq)[0]
            m = {}
            for (a0, a1), (b0, b1) in zip(*aln.aligned):
                for k in range(a1 - a0):
                    m[rnum[a0 + k]] = rr[b0 + k]
            if 51 in m and 127 in m:
                ident = sum(rseq[i] == seq[j] for (a0, a1), (b0, b1) in zip(*aln.aligned)
                            for i, j in zip(range(a0, a1), range(b0, b1))) / len(rseq)
                maps[ch.id] = (m, ident)

        def atom(r, names):
            for n in names:
                if r is not None and n in r:
                    return r[n].coord
            return None

        def dist(a, b):
            return None if a is None or b is None else float(np.linalg.norm(a - b))

        for cid, (m, ident) in maps.items():
            cp = m[51]
            cpS = atom(cp, ['SG', 'OG', 'CB'])
            row = {'pdb_id': pid, 'chain': cid, 'organism': organism, 'method': method, 'resolution': resol,
                   'identity_to_prdx2': round(ident, 3), 'cp_resname': cp.get_resname(),
                   'cp_label': f'{cp.get_resname()}{cp.id[1]}', 'argI_label': f'{m[127].get_resname()}{m[127].id[1]}',
                   'O50_N54': dist(atom(m.get(50), ['O']), atom(m.get(54), ['N'])),
                   'O51_N55': dist(atom(m.get(51), ['O']), atom(m.get(55), ['N'])),
                   'cpS_argCZ': dist(cpS, atom(m[127], ['CZ'])) if m[127].get_resname() == 'ARG' else None,
                   'cp_atom_used': next((n for n in ('SG', 'OG', 'CB') if n in cp), None), 'title': title}
            if all(n in m and 'CA' in m[n] for n in LOOP):
                loop = np.array([m[n]['CA'].coord for n in LOOP])
                row['local_vs_FF'] = kabsch_rmsd(loop, ff_loop)
                row['local_vs_LU'] = kabsch_rmsd(loop, lu_loop)
            best = None
            for oid, (om, _) in maps.items():
                if oid == cid or 172 not in om:
                    continue
                dd = dist(cpS, atom(om[172], ['SG', 'OG', 'CB']))
                if dd is not None and (best is None or dd < best[0]):
                    best = (dd, oid, om[172].get_resname())
            if best:
                row.update({'cp_cr_partner_dist': best[0], 'cr_chain': best[1], 'cr_resname': best[2]})
            rows.append(row)
        print(pid, len(maps), flush=True)
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(HERE / 'atlas.csv', 'w', newline='', encoding='utf-8') as h:
        w = csv.DictWriter(h, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()})
    print('rows', len(rows))


if __name__ == '__main__':
    sys.exit(main())
