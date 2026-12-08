"""In-vacuo (gas-phase) Coulomb & Lennard-Jones active-site interaction energies over equilibration frames.

Read-only on:
  - Gemini CC0-built models: outputs/gemini/models/<state>/{topology.cif.gz, system.xml.gz}
  - Claude equilibration frames: outputs/claude/md_equil/<state>/protein_frames.npz (10 ps spacing)
Does NOT touch md/models/* (pending external_ai_use).

Computes exact pairwise nonbonded interaction energies (using OpenMM system.xml.gz charges,
sigma, epsilon; dielectric eps_r = 1.0, NO solvent screening) over unrestrained S5 frames
(time_ps >= 700 ps) between Residue 51 sidechain (CB, HB2, HB3, SG, [HG/OD, HD]) and:
  - Arg127 (full residue & guanidinium headgroup NE, CZ, NH1, NH2, HE, HH*)
  - Thr48 (full residue & sidechain OG1, HG1)
  - Arg150 (full residue)
  - Pro44 (full residue)
  - All other protein residues in the same chain (excluding bonded 1-2/1-3/1-4 residue neighbors 50,51,52)

NOTE: Gas-phase (eps_r = 1) interaction energies are a mechanistic indicator only,
NOT solvated binding free energies (solvent and counterion screening are omitted).

Outputs:
  challenges/prdx2/analysis/states/active_site_energies.json
  challenges/prdx2/analysis/states/active_site_energies.csv
"""

from __future__ import annotations

import csv
import gzip
import json
import platform
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit

PRDX2 = Path(__file__).resolve().parents[2]
GEMINI_MODELS = PRDX2 / "outputs" / "gemini" / "models"
CLAUDE_EQUIL = PRDX2 / "outputs" / "claude" / "md_equil"
OUT_DIR = Path(__file__).resolve().parent

ONE_4PI_EPS0 = 138.935456  # kJ mol^-1 nm e^-2 (exact OpenMM/CODATA constant)
RES51_SC_NAMES = {"CB", "HB2", "HB3", "SG", "HG", "OD", "HD"}
ARG_GUAN_NAMES = {"NE", "HE", "CZ", "NH1", "HH11", "HH12", "NH2", "HH21", "HH22"}
THR_OH_NAMES = {"OG1", "HG1"}


def pair_energy(xyz_nm: np.ndarray, idx_a: list[int], idx_b: list[int], q: np.ndarray, sig: np.ndarray, eps: np.ndarray) -> tuple[float, float]:
    """Compute exact unscreened Coulomb and LJ12-6 energy (kJ/mol) between disjoint atom sets idx_a, idx_b."""
    xa = xyz_nm[idx_a]  # (Na, 3)
    xb = xyz_nm[idx_b]  # (Nb, 3)
    diff = xa[:, None, :] - xb[None, :, :]
    r = np.linalg.norm(diff, axis=2)  # (Na, Nb) in nm
    qa, qb = q[idx_a][:, None], q[idx_b][None, :]
    e_coul = float(np.sum(ONE_4PI_EPS0 * qa * qb / r))

    sij = 0.5 * (sig[idx_a][:, None] + sig[idx_b][None, :])
    eij = np.sqrt(eps[idx_a][:, None] * eps[idx_b][None, :])
    mask = eij > 0
    if np.any(mask):
        sr = sij[mask] / r[mask]
        sr6 = sr ** 6
        e_lj = float(np.sum(4.0 * eij[mask] * (sr6 * sr6 - sr6)))
    else:
        e_lj = 0.0
    return e_coul, e_lj


def analyze_state(state: str) -> dict | None:
    mdir = GEMINI_MODELS / state
    edir = CLAUDE_EQUIL / state
    npz_path = edir / "protein_frames.npz"
    if not (mdir.is_dir() and npz_path.is_file()):
        return None

    with gzip.open(mdir / "topology.cif.gz", "rt", encoding="utf-8") as h:
        top = app.PDBxFile(h).topology
    with gzip.open(mdir / "system.xml.gz", "rt", encoding="utf-8") as h:
        system = mm.XmlSerializer.deserialize(h.read())

    nb = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    data = np.load(npz_path)
    frames = data["xyz_nm"]          # (T, N_prot, 3)
    times = data["time_ps"]          # (T,)
    prot_indices = data["atom_indices"]

    # Map global system atom index -> local index inside protein_frames.npz
    sys_to_loc = {int(g): loc for loc, g in enumerate(prot_indices)}
    n_prot = len(prot_indices)
    q = np.zeros(n_prot)
    sig = np.zeros(n_prot)
    eps = np.zeros(n_prot)
    for loc, g in enumerate(prot_indices):
        qi, si, ei = nb.getParticleParameters(int(g))
        q[loc] = qi.value_in_unit(unit.elementary_charge)
        sig[loc] = si.value_in_unit(unit.nanometer)
        eps[loc] = ei.value_in_unit(unit.kilojoule_per_mole)

    # Index residues per chain in local protein coordinates
    chain_res = {}
    for c in top.chains():
        if c.id not in ("A", "B"):
            continue
        rmap = {}
        for r in c.residues():
            if r.name in ("HOH", "NA", "CL"):
                continue
            rmap[int(r.id)] = {a.name: sys_to_loc[a.index] for a in r.atoms() if a.index in sys_to_loc}
        chain_res[c.id] = rmap

    # Use S5 unrestrained frames (time_ps >= 700.0 ps; specifically second half >= 950 ps and full S5 >= 700 ps)
    s5_mask = times >= 700.0
    s5_frames = frames[s5_mask]
    if len(s5_frames) < 5:
        return None

    out_chains = {}
    for c in ("A", "B"):
        rmap = chain_res[c]
        sc51 = [loc for name, loc in rmap[51].items() if name in RES51_SC_NAMES]
        q_sc51 = round(float(q[sc51].sum()), 4)

        targets = {
            "Arg127_all": list(rmap[127].values()),
            "Arg127_guanidinium": [loc for name, loc in rmap[127].items() if name in ARG_GUAN_NAMES],
            "Thr48_all": list(rmap[48].values()),
            "Thr48_OH": [loc for name, loc in rmap[48].items() if name in THR_OH_NAMES],
            "Arg150_all": list(rmap[150].values()),
            "Pro44_all": list(rmap[44].values()),
            "same_chain_excl_50_52": [
                loc for rid, adict in rmap.items() if rid not in (50, 51, 52) for loc in adict.values()
            ],
        }
        t_stats = {}
        for tname, tidx in targets.items():
            coul_list, lj_list = [], []
            for xyz in s5_frames:
                ec, el = pair_energy(xyz, sc51, tidx, q, sig, eps)
                coul_list.append(ec)
                lj_list.append(el)
            ca, la = np.array(coul_list), np.array(lj_list)
            ta = ca + la
            t_stats[tname] = {
                "coul_mean_kJmol": round(float(ca.mean()), 2),
                "coul_std_kJmol": round(float(ca.std(ddof=1)), 2),
                "lj_mean_kJmol": round(float(la.mean()), 2),
                "lj_std_kJmol": round(float(la.std(ddof=1)), 2),
                "total_mean_kJmol": round(float(ta.mean()), 2),
                "total_std_kJmol": round(float(ta.std(ddof=1)), 2),
            }
        out_chains[c] = {
            "res51_sc_atoms": len(sc51),
            "res51_sc_charge_e": q_sc51,
            "n_s5_frames": int(len(s5_frames)),
            "interactions": t_stats,
        }

    return {"state": state, "n_s5_frames": int(len(s5_frames)), "time_range_ps": [float(times[s5_mask][0]), float(times[s5_mask][-1])], "chains": out_chains}


def main():
    t0 = time.perf_counter()
    results = {}
    for state in ("cym", "cym_hip", "cys", "cys_hip", "soh_bbmatched", "soh"):
        res = analyze_state(state)
        if res is not None:
            results[state] = res

    csv_path = OUT_DIR / "active_site_energies.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=[
            "state", "chain", "res51_sc_charge_e", "n_s5_frames",
            "Arg127_coul_kJ", "Arg127_lj_kJ", "Arg127_tot_kJ",
            "Arg127_guan_coul_kJ", "Thr48_OH_coul_kJ", "Thr48_tot_kJ",
            "Arg150_coul_kJ", "same_chain_coul_kJ", "same_chain_tot_kJ",
        ])
        w.writeheader()
        for st, r in results.items():
            for c, cd in r["chains"].items():
                inter = cd["interactions"]
                w.writerow({
                    "state": st, "chain": c, "res51_sc_charge_e": cd["res51_sc_charge_e"],
                    "n_s5_frames": cd["n_s5_frames"],
                    "Arg127_coul_kJ": inter["Arg127_all"]["coul_mean_kJmol"],
                    "Arg127_lj_kJ": inter["Arg127_all"]["lj_mean_kJmol"],
                    "Arg127_tot_kJ": inter["Arg127_all"]["total_mean_kJmol"],
                    "Arg127_guan_coul_kJ": inter["Arg127_guanidinium"]["coul_mean_kJmol"],
                    "Thr48_OH_coul_kJ": inter["Thr48_OH"]["coul_mean_kJmol"],
                    "Thr48_tot_kJ": inter["Thr48_all"]["total_mean_kJmol"],
                    "Arg150_coul_kJ": inter["Arg150_all"]["coul_mean_kJmol"],
                    "same_chain_coul_kJ": inter["same_chain_excl_50_52"]["coul_mean_kJmol"],
                    "same_chain_tot_kJ": inter["same_chain_excl_50_52"]["total_mean_kJmol"],
                })

    out = {
        "provenance": {
            "generated_at_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
            "script": str(Path(__file__).resolve().relative_to(PRDX2.parents[1])).replace("\\", "/"),
            "python": platform.python_version(),
            "runtime_seconds": round(time.perf_counter() - t0, 3),
            "caveat": "In-vacuo (eps_r=1) Coulomb + LJ interaction energies between residue 51 sidechain and protein partners over S5 unrestrained NPT frames (700-1200 ps, 10 ps spacing). Mechanism indicator only; omits water/ion screening and entropic terms.",
        },
        "states": results,
    }
    json_path = OUT_DIR / "active_site_energies.json"
    json_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Computed active-site energies for {sorted(results)} in {out['provenance']['runtime_seconds']}s -> {csv_path}")
    for st, r in results.items():
        for c, cd in r["chains"].items():
            inter = cd["interactions"]
            print(f"  {st:14s} {c} (q_sc={cd['res51_sc_charge_e']:+.3f}): "
                  f"Arg127={inter['Arg127_all']['total_mean_kJmol']:+7.1f} (coul {inter['Arg127_all']['coul_mean_kJmol']:+7.1f}), "
                  f"Thr48_OH={inter['Thr48_OH']['coul_mean_kJmol']:+6.1f}, "
                  f"Arg150={inter['Arg150_all']['coul_mean_kJmol']:+6.1f} kJ/mol")


if __name__ == "__main__":
    main()
