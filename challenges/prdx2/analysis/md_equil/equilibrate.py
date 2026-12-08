"""Staged equilibration of the supplied PRDX2 dimer models with CV logging.

Reads md/models/<case>/ (unchanged). Writes large files to
challenges/prdx2/outputs/claude/md_equil/<case>/ and a small CSV/JSON
summary to challenges/prdx2/analysis/md_equil/results/<case>/.

Stages (2 fs, LangevinMiddle 300 K, 1/ps; MC barostat 1 bar for NPT):
  S1 NVT   heavy-atom protein restraints, k=1000 kJ/mol/nm^2
  S2 NPT   heavy-atom restraints k=1000
  S3 NPT   backbone (N, CA, C) restraints k=250
  S4 NPT   backbone of rigid core only, k=50
  S5 NPT   unrestrained
Stage lengths (ps) are set by --stage-ps. Restraint reference = start coordinates.
Rigid core = residues 8-40, 70-160 minus 90-96 and 143-153 (see
analysis/structural/REPORT.md section 3).

This is an equilibration test, not production sampling.
"""
import argparse
import csv
import gzip
import json
import platform
import time
from itertools import product
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit
from Bio.PDB import MMCIFParser

PRDX2 = Path(__file__).resolve().parents[2]
CORE = (set(range(8, 41)) | set(range(70, 161))) - set(range(90, 97)) - set(range(143, 154))
LOCAL = list(range(48, 56))
TAIL = list(range(165, 199))
NM = unit.nanometer


def read_xml(path):
    with gzip.open(path, 'rt', encoding='utf-8') as h:
        return mm.XmlSerializer.deserialize(h.read())


def crystal_local_ca(entry, chain):
    with gzip.open(PRDX2 / 'data' / f'{entry}.cif.gz', 'rt', encoding='utf-8') as h:
        ch = MMCIFParser(QUIET=True).get_structure(entry, h)[0][chain]
    return np.array([ch[n]['CA'].coord / 10.0 for n in LOCAL])  # nm


def kabsch_rmsd(p, q):
    """RMSD after optimal superposition of p onto q (same shape)."""
    p0, q0 = p - p.mean(0), q - q.mean(0)
    u, s, vt = np.linalg.svd(p0.T @ q0)
    d = np.sign(np.linalg.det(u @ vt))
    s[-1] *= d
    e = (p0 ** 2).sum() + (q0 ** 2).sum() - 2 * s.sum()
    return float(np.sqrt(max(e, 0.0) / len(p)))


def kabsch_fit(p, q):
    """Return rotation r and translations so that (p - pc) @ r + qc ~ q."""
    pc, qc = p.mean(0), q.mean(0)
    u, _, vt = np.linalg.svd((p - pc).T @ (q - qc))
    d = np.sign(np.linalg.det(u @ vt))
    u[:, -1] *= d
    return u @ vt, pc, qc


IMAGE_SHIFTS = np.array([s for s in product((-1, 0, 1), repeat=3)], dtype=float)


def min_image(d, box):
    """Exact minimum-image vector for OpenMM reduced-form (triclinic) boxes.

    Reduce into the parallelepiped cell, then search the 27 neighbouring images
    (exact for the rhombic dodecahedron as well; review G3 item 1).
    """
    a, b, c = box
    d = d - c * np.round(d[2] / c[2])
    d = d - b * np.round(d[1] / b[1])
    d = d - a * np.round(d[0] / a[0])
    cand = d + IMAGE_SHIFTS @ np.asarray(box)
    return cand[np.argmin((cand ** 2).sum(1))]


class Index:
    def __init__(self, topology):
        chains = [c for c in topology.chains() if any(r.name not in ('HOH', 'NA', 'CL') for r in c.residues())]
        self.chain_ids = [c.id for c in chains]
        self.atom = {}
        self.protein, self.heavy, self.backbone, self.core_bb = [], [], [], []
        for c in chains:
            for r in c.residues():
                n = int(r.id)
                for a in r.atoms():
                    self.atom[(c.id, n, a.name)] = a.index
                    self.protein.append(a.index)
                    if a.element is not None and a.element.symbol != 'H':
                        self.heavy.append(a.index)
                    if a.name in ('N', 'CA', 'C'):
                        self.backbone.append(a.index)
                        if n in CORE:
                            self.core_bb.append(a.index)
        self.core_ca = [self.atom[(c, n, 'CA')] for c in self.chain_ids for n in sorted(CORE)]
        self.all_ca = [self.atom[(c, n, 'CA')] for c in self.chain_ids for n in range(2, 199) if (c, n, 'CA') in self.atom]

    def __call__(self, chain, res, name):
        return self.atom[(chain, res, name)]


def restraint_force(indices, ref, name):
    f = mm.CustomExternalForce(f'0.5*{name}*periodicdistance(x,y,z,x0,y0,z0)^2')
    f.addGlobalParameter(name, 0.0)
    for p in ('x0', 'y0', 'z0'):
        f.addPerParticleParameter(p)
    for i in indices:
        f.addParticle(i, list(ref[i]))
    return f


def compute_cvs(x, box, idx, refs, start):
    """x: (N,3) unwrapped positions in nm. Returns dict of CVs in Angstrom."""
    cv = {}
    A, B = idx.chain_ids

    def dist(i, j):
        return 10.0 * float(np.linalg.norm(min_image(x[i] - x[j], box)))

    for c, partner in ((A, B), (B, A)):
        cv[f'{c}_O50_N54'] = dist(idx(c, 50, 'O'), idx(c, 54, 'N'))
        cv[f'{c}_O51_N55'] = dist(idx(c, 51, 'O'), idx(c, 55, 'N'))
        cv[f'{c}_CA51_CA44'] = dist(idx(c, 51, 'CA'), idx(c, 44, 'CA'))
        if (c, 127, 'CZ') in idx.atom:
            cv[f'{c}_SG51_CZ127'] = dist(idx(c, 51, 'SG'), idx(c, 127, 'CZ'))
        else:  # R127A control
            cv[f'{c}_SG51_CB127'] = dist(idx(c, 51, 'SG'), idx(c, 127, 'CB'))
        cv[f'{c}_SG51_OG1_48'] = dist(idx(c, 51, 'SG'), idx(c, 48, 'OG1'))
        try:
            cv[f'{c}51_SG_{partner}172_SG'] = dist(idx(c, 51, 'SG'), idx(partner, 172, 'SG'))
        except KeyError:  # e.g. C172S variants
            pass
        if (c, 127, 'CZ') in idx.atom:
            cv[f'{c}_CZ127_CZ150'] = dist(idx(c, 127, 'CZ'), idx(c, 150, 'CZ'))
        loc = x[[idx(c, n, 'CA') for n in LOCAL]]
        cv[f'{c}_local48_55_rmsd_vs_7KIZ'] = 10.0 * kabsch_rmsd(loc, refs['FF'])
        cv[f'{c}_local48_55_rmsd_vs_5IJT'] = 10.0 * kabsch_rmsd(loc, refs['LU'])
    # core fit to start, then tail drift
    core_now, core_ref = x[idx.core_ca], start[idx.core_ca]
    cv['core_ca_rmsd_vs_start'] = 10.0 * kabsch_rmsd(core_now, core_ref)
    for c in (A, B):
        mono = [idx(c, n, 'CA') for n in sorted(CORE)]
        cv[f'{c}_monomer_core_rmsd_vs_start'] = 10.0 * kabsch_rmsd(x[mono], start[mono])
    r, pc, qc = kabsch_fit(core_now, core_ref)
    for c in (A, B):
        t = [idx(c, n, 'CA') for n in TAIL if (c, n, 'CA') in idx.atom]
        moved = (x[t] - pc) @ r + qc
        cv[f'{c}_tail165_198_rmsd_vs_start'] = 10.0 * float(np.sqrt(((moved - start[t]) ** 2).sum(1).mean()))
    return cv


def min_self_image_distance(x, box, idx):
    ca = x[idx.all_ca]
    best = np.inf
    for i, j, k in product((-1, 0, 1), repeat=3):
        if (i, j, k) == (0, 0, 0):
            continue
        shift = i * box[0] + j * box[1] + k * box[2]
        d = np.linalg.norm(ca[:, None, :] - (ca[None, :, :] + shift), axis=2).min()
        best = min(best, d)
    return 10.0 * float(best)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('case', help='label for outputs, e.g. reduced, disulfide, cym, cys')
    ap.add_argument('--model-dir', type=Path,
                    help='model folder (default md/models/<case>); same file layout as md/models/*')
    ap.add_argument('--stage-ps', type=float, nargs=5, default=[100, 200, 200, 200, 500])
    ap.add_argument('--log-ps', type=float, default=1.0)
    ap.add_argument('--frame-ps', type=float, default=10.0)
    ap.add_argument('--platform', default='OpenCL')
    ap.add_argument('--seed', type=int, default=20261208)
    args = ap.parse_args()

    model = (args.model_dir.resolve() if args.model_dir else PRDX2 / 'md' / 'models' / args.case)
    big = PRDX2 / 'outputs' / 'claude' / 'md_equil' / args.case
    small = Path(__file__).resolve().parent / 'results' / args.case
    big.mkdir(parents=True, exist_ok=True)
    small.mkdir(parents=True, exist_ok=True)

    with gzip.open(model / 'topology.cif.gz', 'rt', encoding='utf-8') as h:
        top = app.PDBxFile(h).topology
    system = read_xml(model / 'system.xml.gz')
    state0 = read_xml(model / 'start_state.xml.gz')
    start = state0.getPositions(asNumpy=True).value_in_unit(NM)
    idx = Index(top)
    refs = {'FF': crystal_local_ca('7KIZ', 'A'), 'LU': crystal_local_ca('5IJT', 'E')}

    system.addForce(restraint_force(idx.heavy, start, 'k_heavy'))
    system.addForce(restraint_force(idx.backbone, start, 'k_bb'))
    system.addForce(restraint_force(idx.core_bb, start, 'k_core'))
    baro = mm.MonteCarloBarostat(1 * unit.bar, 300 * unit.kelvin, 0)  # frequency 0 = off for NVT
    baro.setRandomNumberSeed(args.seed + 1)
    system.addForce(baro)

    dt = 0.002
    integ = mm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, dt * unit.picoseconds)
    integ.setRandomNumberSeed(args.seed)
    plat = mm.Platform.getPlatformByName(args.platform)
    props = {'Precision': 'mixed'} if args.platform in ('CUDA', 'OpenCL') else {}
    ctx = mm.Context(system, integ, plat, props)
    ctx.setState(state0)

    ndof = 3 * system.getNumParticles() - system.getNumConstraints() - 3
    stages = [('S1_NVT_heavy1000', dict(k_heavy=1000, k_bb=0, k_core=0), False),
              ('S2_NPT_heavy1000', dict(k_heavy=1000, k_bb=0, k_core=0), True),
              ('S3_NPT_bb250', dict(k_heavy=0, k_bb=250, k_core=0), True),
              ('S4_NPT_corebb50', dict(k_heavy=0, k_bb=0, k_core=50), True),
              ('S5_NPT_free', dict(k_heavy=0, k_bb=0, k_core=0), True)]
    log_steps = int(round(args.log_ps / dt))
    frame_every = int(round(args.frame_ps / args.log_ps))
    rows, frames, frame_times, stage_summary = [], [], [], []
    t_wall0 = time.time()
    t_ps = 0.0
    for (name, ks, npt), length in zip(stages, args.stage_ps):
        if npt and baro.getFrequency() == 0:
            baro.setFrequency(25)
            ctx.reinitialize(preserveState=True)
        for k, v in ks.items():
            ctx.setParameter(k, v)
        n_blocks = int(round(length / args.log_ps))
        tw = time.time()
        for b in range(n_blocks):
            integ.step(log_steps)
            t_ps += args.log_ps
            st = ctx.getState(getPositions=True, getEnergy=True, enforcePeriodicBox=False)
            x = st.getPositions(asNumpy=True).value_in_unit(NM)
            box = st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(NM)
            ke = st.getKineticEnergy().value_in_unit(unit.kilojoule_per_mole)
            row = {'time_ps': round(t_ps, 3), 'stage': name,
                   'potential_kJmol': st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole),
                   'temperature_K': 2 * ke / (ndof * 0.00831446261815324),
                   'volume_nm3': float(np.linalg.det(box))}
            row.update(compute_cvs(x, box, idx, refs, start))
            if (b + 1) % frame_every == 0:
                row['min_self_image_CA_A'] = min_self_image_distance(x, box, idx)
                frames.append(x[idx.protein].astype(np.float32))
                frame_times.append(t_ps)
            rows.append(row)
        stage_summary.append({'stage': name, 'ps': length, 'restraints': ks, 'npt': npt,
                              'wall_s': round(time.time() - tw, 1)})
        print(f'{name}: {length} ps done, wall {time.time() - tw:.0f} s, T={row["temperature_K"]:.1f} K, '
              f'V={row["volume_nm3"]:.2f} nm3', flush=True)

    final = ctx.getState(getPositions=True, getVelocities=True, getEnergy=True, enforcePeriodicBox=False)
    with gzip.open(big / 'equilibrated_state.xml.gz', 'wt', encoding='utf-8') as h:
        h.write(mm.XmlSerializer.serialize(final))
    np.savez_compressed(big / 'protein_frames.npz', xyz_nm=np.array(frames), time_ps=np.array(frame_times),
                        atom_indices=np.array(idx.protein))
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(small / 'cv_log.csv', 'w', newline='', encoding='utf-8') as h:
        w = csv.DictWriter(h, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    last = [r for r in rows if r['stage'] == 'S5_NPT_free']
    half = last[len(last) // 2:]
    summary = {
        'case': args.case, 'status': 'completed', 'kind': 'equilibration test, not production',
        'model_inputs': str(model.relative_to(PRDX2.parents[1])).replace('\\', '/'),
        'preparation_record': {k: json.loads((model / 'preparation.json').read_text()).get(k)
                               for k in ('pdb_id', 'case', 'atom_count', 'seed', 'histidine_variants')}
        if (model / 'preparation.json').exists() else None,
        'seed_integrator': args.seed, 'seed_barostat': args.seed + 1,
        'platform': args.platform, 'precision': props.get('Precision', 'default'),
        'openmm': mm.__version__, 'python': platform.python_version(),
        'timestep_ps': dt, 'temperature_K': 300, 'friction_per_ps': 1.0, 'pressure_bar': 1.0,
        'barostat_frequency': 25, 'stages': stage_summary,
        'total_ps': t_ps, 'wall_s_total': round(time.time() - t_wall0, 1),
        'core_definition': 'CA of residues 8-40,70-160 excluding 90-96 and 143-153, both chains',
        'S5_second_half_mean': {k: float(np.mean([r[k] for r in half if k in r]))
                                for k in keys if k not in ('time_ps', 'stage') and any(k in r for r in half)},
        'large_outputs': str(big.relative_to(PRDX2.parents[1])).replace('\\', '/') + ' (git-ignored)',
    }
    (small / 'summary.json').write_text(json.dumps(summary, indent=1), encoding='utf-8')
    print(json.dumps({k: summary[k] for k in ('case', 'total_ps', 'wall_s_total')}))


if __name__ == '__main__':
    main()
