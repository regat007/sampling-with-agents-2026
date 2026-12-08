"""Build matched-protocol reduced-thiol (CYS) and catalytic-thiolate (CYM) PRDX2 dimers from CC0 7KIZ.

Strictly uses approved CC0 input: challenges/prdx2/data/7KIZ.cif.gz (unchanged).
Does NOT read or depend on md/models/* (external_ai_use: pending).
Does NOT require pdbfixer: the only 2 missing distal sidechains in 7KIZ chains A/B
(B:LYS67 [CD,CE,NZ] and B:ARG110 [CG,CD,NE,CZ,NH1,NH2]) are reconstructed by exact
Kabsch (N,CA,C,CB) transfer from 7KIZ chain A's resolved LYS67 and ARG110, followed
by energy minimization and CPU NVT validation.

Outputs:
  Large files (git-ignored): challenges/prdx2/outputs/gemini/models/{cys,cym}/
    - topology.cif.gz, system.xml.gz, start_state.xml.gz, smoke_state.xml.gz, preparation.json
  Small tracked validation record: challenges/prdx2/analysis/states/validation_summary.json
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import os
import platform
import random
import time
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit

PRDX2 = Path(__file__).resolve().parents[2]
SOURCE_7KIZ = PRDX2 / "data" / "7KIZ.cif.gz"
EXPECTED_7KIZ_SHA256 = "aea41b04a25237a9bbcdf07a02134e3b71ed6ef3d5f73e2d95b1722369826ffc"
FORCEFIELD = ("amber14-all.xml", "amber14/tip3p.xml")
SEED = 20261201
REVISED_CORE = (set(range(8, 41)) | set(range(70, 161))) - set(range(90, 97)) - set(range(143, 154))


def kabsch_transform(src: np.ndarray, dst: np.ndarray):
    """Return R, t mapping src -> dst via proper rotation: (x - sc) @ R + dc."""
    sc, dc = src.mean(0), dst.mean(0)
    u, _, vt = np.linalg.svd((src - sc).T @ (dst - dc))
    d = np.linalg.det(u @ vt)
    proper = np.eye(3)
    proper[-1, -1] = 1.0 if d >= 0 else -1.0
    rot = u @ proper @ vt
    return rot, sc, dc


def kabsch_rmsd(p: np.ndarray, q: np.ndarray) -> float:
    p0, q0 = p - p.mean(0), q - q.mean(0)
    u, s, vt = np.linalg.svd(p0.T @ q0)
    if np.linalg.det(u @ vt) < 0:
        s[-1] *= -1
    e = (p0 ** 2).sum() + (q0 ** 2).sum() - 2.0 * s.sum()
    return float(np.sqrt(max(e, 0.0) / len(p)))


def reconstruct_7kiz_ab_heavy():
    """Extract 7KIZ chains A & B (residues 2-198), repair B:LYS67 & B:ARG110 from chain A."""
    actual_sha = hashlib.sha256(SOURCE_7KIZ.read_bytes()).hexdigest()
    assert actual_sha == EXPECTED_7KIZ_SHA256, f"7KIZ SHA-256 mismatch: {actual_sha}"

    with gzip.open(SOURCE_7KIZ, "rt", encoding="utf-8") as h:
        pdbx = app.PDBxFile(h)

    raw_xyz = np.asarray(pdbx.positions.value_in_unit(unit.nanometer))
    ff = app.ForceField(*FORCEFIELD)

    # Index chain A reference heavy atoms for repairing any missing distal atoms in chain B
    chain_a_atoms = {}
    for c in pdbx.topology.chains():
        if c.id == "A":
            for r in c.residues():
                if r.name != "HOH":
                    chain_a_atoms[r.id] = {a.name: (a.element, raw_xyz[a.index]) for a in r.atoms() if a.element.symbol != "H"}

    new_top = app.Topology()
    new_xyz = []
    repaired = {}

    for c in pdbx.topology.chains():
        if c.id not in ("A", "B"):
            continue
        new_c = new_top.addChain(c.id)
        protein_res = [r for r in c.residues() if r.name != "HOH"]
        assert len(protein_res) == 197, f"Expected 197 residues in chain {c.id}, got {len(protein_res)}"
        for idx_r, r in enumerate(protein_res):
            new_r = new_top.addResidue(r.name, new_c, r.id)
            present = {}
            for a in r.atoms():
                if a.element.symbol == "H":
                    continue
                new_top.addAtom(a.name, a.element, new_r)
                new_xyz.append(raw_xyz[a.index])
                present[a.name] = raw_xyz[a.index]

            base_name = "HIE" if r.name == "HIS" else r.name
            tpl_name = ("N" + base_name if idx_r == 0 else ("C" + base_name if idx_r == len(protein_res) - 1 else base_name))
            if tpl_name not in ff._templates:
                tpl_name = base_name
            expected_heavy = [a.name for a in ff._templates[tpl_name].atoms if not a.name.startswith("H")]
            missing = [name for name in expected_heavy if name not in present]
            if missing:
                ref_res = chain_a_atoms[r.id]
                anchors = ("N", "CA", "C", "CB")
                src_pts = np.asarray([ref_res[a][1] for a in anchors])
                dst_pts = np.asarray([present[a] for a in anchors])
                rot, sc, dc = kabsch_transform(src_pts, dst_pts)
                for mname in missing:
                    elem, pt = ref_res[mname]
                    placed = (pt - sc) @ rot + dc
                    new_top.addAtom(mname, elem, new_r)
                    new_xyz.append(placed)
                repaired[f"{c.id}:{r.name}{r.id}"] = {"transferred_from": f"A:{r.name}{r.id}", "atoms": missing}

    positions = np.asarray(new_xyz) * unit.nanometer
    new_top.createStandardBonds()
    # Confirm zero disulfide bonds in reduced starting structure
    sg_bonds = [(a.residue.id, b.residue.id) for a, b in new_top.bonds() if a.name == b.name == "SG"]
    assert not sg_bonds, f"Unexpected SG-SG bonds: {sg_bonds}"
    return new_top, positions, repaired, actual_sha


def write_cif(path: Path, topology, positions):
    with gzip.open(path, "wt", encoding="utf-8", compresslevel=6) as h:
        app.PDBxFile.writeFile(topology, positions, h, keepIds=True)


def write_xml(path: Path, obj):
    with gzip.open(path, "wt", encoding="utf-8", compresslevel=6) as h:
        h.write(mm.XmlSerializer.serialize(obj))


def measure_active_site(topology, xyz_nm: np.ndarray, ref_core_nm: np.ndarray) -> dict:
    atom_idx = {}
    for c in topology.chains():
        if c.id not in ("A", "B"):
            continue
        for r in c.residues():
            if r.name in ("HOH", "NA", "CL"):
                continue
            for a in r.atoms():
                atom_idx[(c.id, int(r.id), a.name)] = a.index

    def d_ang(k1, k2):
        return round(float(10.0 * np.linalg.norm(xyz_nm[atom_idx[k1]] - xyz_nm[atom_idx[k2]])), 3)

    core_idx = [atom_idx[(c, n, "CA")] for c in ("A", "B") for n in sorted(REVISED_CORE)]
    metrics = {"revised_core_ca_rmsd_angstrom": round(10.0 * kabsch_rmsd(xyz_nm[core_idx], ref_core_nm), 3)}
    for c, p in (("A", "B"), ("B", "A")):
        metrics[f"{c}_O50_N54_A"] = d_ang((c, 50, "O"), (c, 54, "N"))
        metrics[f"{c}_O51_N55_A"] = d_ang((c, 51, "O"), (c, 55, "N"))
        metrics[f"{c}_SG51_CZ127_A"] = d_ang((c, 51, "SG"), (c, 127, "CZ"))
        metrics[f"{c}_SG51_OG1_48_A"] = d_ang((c, 51, "SG"), (c, 48, "OG1"))
        metrics[f"{c}51_SG_{p}172_SG_A"] = d_ang((c, 51, "SG"), (p, 172, "SG"))
    return metrics


def build_state(state_name: str, cys51_variant: str, out_dir: Path, platform_name: str = "CPU") -> dict:
    """Build either 'cys' (neutral Cys51) or 'cym' (thiolate Cys51-) on CPU."""
    t0 = time.perf_counter()
    os.environ.setdefault("OPENMM_CPU_THREADS", "8")
    random.seed(SEED)

    top, pos, repaired, sha_7kiz = reconstruct_7kiz_ab_heavy()
    raw_xyz = np.asarray(pos.value_in_unit(unit.nanometer))
    core_ref_idx = []
    for c in top.chains():
        for r in c.residues():
            if int(r.id) in REVISED_CORE:
                for a in r.atoms():
                    if a.name == "CA":
                        core_ref_idx.append(a.index)
    ref_core_nm = raw_xyz[core_ref_idx].copy()

    ff = app.ForceField(*FORCEFIELD)
    modeller = app.Modeller(top, pos)

    # Add hydrogens using standard CYS first (so HIS protonation matches cys baseline identically),
    # then deprotonate Cys51 (remove HG) for CYM; amber14-all.xml automatically assigns the CYM (-1e) template.
    variants = [None] * modeller.topology.getNumResidues()
    cys_map = {}
    for r in modeller.topology.residues():
        if r.name == "CYS":
            variants[r.index] = "CYS"
            cys_map[f"{r.chain.id}:{r.id}"] = cys51_variant if int(r.id) == 51 else "CYS"

    cpu_plat = mm.Platform.getPlatformByName("CPU")
    chosen = modeller.addHydrogens(ff, pH=7.0, variants=variants, platform=cpu_plat)

    if cys51_variant == "CYM":
        hg_to_delete = [
            a
            for r in modeller.topology.residues()
            if r.name == "CYS" and int(r.id) == 51
            for a in r.atoms()
            if a.name == "HG"
        ]
        assert len(hg_to_delete) == 2, f"Expected 2 HG atoms on Cys51 (A & B), found {len(hg_to_delete)}"
        modeller.delete(hg_to_delete)

    # Verify HG presence/absence on every CYS
    for r in modeller.topology.residues():
        if r.name == "CYS":
            has_hg = any(a.name == "HG" for a in r.atoms())
            expected_hg = (cys_map[f"{r.chain.id}:{r.id}"] == "CYS")
            assert has_hg == expected_hg, f"HG mismatch on {r.chain.id}:{r.id}: got {has_hg}, expected {expected_hg}"

    his_variants = {
        f"{r.chain.id}:{r.id}": chosen[r.index]
        for r in modeller.topology.residues()
        if r.index < len(chosen) and r.name == "HIS"
    }
    protein_atoms = modeller.topology.getNumAtoms()

    # Solvate identically to md/prepare.py reduced setup
    modeller.addSolvent(
        ff,
        model="tip3p",
        padding=1.0 * unit.nanometers,
        boxShape="dodecahedron",
        ionicStrength=0.15 * unit.molar,
        neutralize=True,
    )
    system = ff.createSystem(
        modeller.topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.0 * unit.nanometers,
        constraints=app.HBonds,
        rigidWater=True,
    )

    nonbonded = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    total_charge = sum(
        nonbonded.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
        for i in range(system.getNumParticles())
    )
    protein_charge = sum(
        nonbonded.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
        for i in range(protein_atoms)
    )
    # Explicitly verify per-residue Cys51 charge matches 0.0 (CYS) or -1.0 (CYM)
    cys51_charges = {}
    for r in modeller.topology.residues():
        if r.name == "CYS" and int(r.id) == 51:
            q_res = sum(
                nonbonded.getParticleParameters(a.index)[0].value_in_unit(unit.elementary_charge)
                for a in r.atoms()
            )
            cys51_charges[f"{r.chain.id}:{r.id}"] = round(q_res, 4)
            expected_q = -1.0 if cys51_variant == "CYM" else 0.0
            assert abs(q_res - expected_q) < 1e-4, f"Cys51 charge mismatch on {r.chain.id}:51: {q_res} vs {expected_q}"
    assert abs(total_charge) < 1e-5, f"Non-neutral system charge: {total_charge}"
    counts = {name: sum(r.name == name for r in modeller.topology.residues()) for name in ("HOH", "NA", "CL")}

    # Minimize and 400-step (0.8 ps) NVT smoke test on CPU
    integ = mm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, 0.002 * unit.picoseconds)
    integ.setRandomNumberSeed(SEED)
    plat = mm.Platform.getPlatformByName(platform_name)
    sim = app.Simulation(modeller.topology, system, integ, plat)
    sim.context.setPositions(modeller.positions)
    e_before = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
    sim.minimizeEnergy(tolerance=20 * unit.kilojoules_per_mole / unit.nanometer, maxIterations=450)
    st_min = sim.context.getState(getPositions=True, getEnergy=True)
    e_min = st_min.getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
    assert math.isfinite(e_min) and e_min < e_before

    sim.context.setVelocitiesToTemperature(300 * unit.kelvin, SEED)
    st_start = sim.context.getState(getPositions=True, getVelocities=True)
    sim.step(400)
    st_smoke = sim.context.getState(getPositions=True, getVelocities=True, getEnergy=True, getForces=True)
    e_smoke = st_smoke.getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
    ndof = 3 * system.getNumParticles() - system.getNumConstraints() - 3
    temp_k = (2 * st_smoke.getKineticEnergy() / (ndof * unit.MOLAR_GAS_CONSTANT_R)).value_in_unit(unit.kelvin)
    xyz_smoke = st_smoke.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    assert math.isfinite(e_smoke) and 200 < temp_k < 400
    assert np.isfinite(xyz_smoke).all()

    geom_min = measure_active_site(modeller.topology, st_min.getPositions(asNumpy=True).value_in_unit(unit.nanometer), ref_core_nm)
    geom_smoke = measure_active_site(modeller.topology, xyz_smoke, ref_core_nm)

    # Save matched set
    out_dir.mkdir(parents=True, exist_ok=True)
    write_cif(out_dir / "topology.cif.gz", modeller.topology, st_min.getPositions())
    write_xml(out_dir / "system.xml.gz", system)
    write_xml(out_dir / "start_state.xml.gz", st_start)
    write_xml(out_dir / "smoke_state.xml.gz", st_smoke)

    # Separate 100-step reload verification (atom order + box + dynamics)
    with gzip.open(out_dir / "topology.cif.gz", "rt", encoding="utf-8") as h:
        reloaded_top = app.PDBxFile(h)
    with gzip.open(out_dir / "system.xml.gz", "rt", encoding="utf-8") as h:
        reloaded_sys = mm.XmlSerializer.deserialize(h.read())
    with gzip.open(out_dir / "start_state.xml.gz", "rt", encoding="utf-8") as h:
        reloaded_st = mm.XmlSerializer.deserialize(h.read())
    assert reloaded_top.topology.getNumAtoms() == reloaded_sys.getNumParticles() == system.getNumParticles()

    integ2 = mm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, 0.002 * unit.picoseconds)
    integ2.setRandomNumberSeed(20261202)
    sim2 = app.Simulation(reloaded_top.topology, reloaded_sys, integ2, plat)
    sim2.context.setState(reloaded_st)
    sim2.step(100)
    st_rel = sim2.context.getState(getEnergy=True)
    e_reload = st_rel.getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
    assert math.isfinite(e_reload)

    box_vec = st_start.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)
    prep = {
        "status": "passed",
        "case": state_name,
        "cys51_variant": cys51_variant,
        "pdb_id": "7KIZ",
        "source_path": "challenges/prdx2/data/7KIZ.cif.gz",
        "source_sha256": sha_7kiz,
        "author_chain_ids": ["A", "B"],
        "residues_per_chain": [2, 198],
        "missing_heavy_atoms_repaired_from_chainA": repaired,
        "cys_variants": cys_map,
        "cys51_residue_charges_e": cys51_charges,
        "histidine_variants": his_variants,
        "forcefield": list(FORCEFIELD),
        "atom_count": system.getNumParticles(),
        "protein_atoms": protein_atoms,
        "protein_charge_e": round(protein_charge, 4),
        "system_charge_e": round(total_charge, 6),
        "water_and_ion_counts": counts,
        "initial_box_volume_nm3": round(float(np.linalg.det(box_vec)), 3),
        "box_shape": "dodecahedron",
        "box_padding_nm": 1.0,
        "salt_target_molar": 0.15,
        "pH_assumption": 7.0,
        "temperature_target_kelvin": 300,
        "seed": SEED,
        "potential_before_min_kcal_mol": round(e_before, 2),
        "potential_after_min_kcal_mol": round(e_min, 2),
        "potential_after_smoke_400steps_kcal_mol": round(e_smoke, 2),
        "smoke_temperature_kelvin": round(temp_k, 2),
        "reload_100steps_potential_kcal_mol": round(e_reload, 2),
        "geometry_after_min": geom_min,
        "geometry_after_smoke": geom_smoke,
        "openmm": mm.__version__,
        "python": platform.python_version(),
        "platform": platform_name,
        "runtime_seconds": round(time.perf_counter() - t0, 2),
        "limitations": "Minimized + 0.8 ps NVT smoke check + 0.2 ps reload check only. Not equilibrated for production; run staged NPT equilibration before analysis.",
    }
    (out_dir / "preparation.json").write_text(json.dumps(prep, indent=2) + "\n", encoding="utf-8")
    print(f"[{state_name}] passed in {prep['runtime_seconds']}s | atoms={prep['atom_count']} | "
          f"q_prot={prep['protein_charge_e']} | {counts} | core_rmsd_min={geom_min['revised_core_ca_rmsd_angstrom']} A | "
          f"T_smoke={prep['smoke_temperature_kelvin']} K", flush=True)
    return prep


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--states", nargs="+", default=["cys", "cym"], choices=["cys", "cym"])
    ap.add_argument("--platform", default="CPU", choices=["CPU", "Reference", "OpenCL", "CUDA"])
    args = ap.parse_args()

    out_root = PRDX2 / "outputs" / "gemini" / "models"
    results = {}
    for st in args.states:
        variant = "CYM" if st == "cym" else "CYS"
        results[st] = build_state(st, variant, out_root / st, platform_name=args.platform)

    # Check histidine consistency if both built
    his_match = None
    if "cys" in results and "cym" in results:
        his_match = (results["cys"]["histidine_variants"] == results["cym"]["histidine_variants"])

    summary_path = Path(__file__).resolve().parent / "validation_summary.json"
    summary = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
        "script": str(Path(__file__).resolve().relative_to(PRDX2.parents[1])).replace("\\", "/"),
        "histidine_variants_identical_between_cys_and_cym": his_match,
        "cso_status": {
            "built": False,
            "reason": "amber14-all.xml includes CYS/CYM/CYX but no CSO (sulfenic acid) template. Forcefield_PTM (Khoury et al. 2013) targets ff03; ff14SB-consistent CSO requires HF/6-31G* RESP charges + GAFF2/QM bonded/torsion validation (or verified literature parameters from table lead). Not invented.",
        },
        "models": results,
    }
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {summary_path} (his_match={his_match})", flush=True)


if __name__ == "__main__":
    main()
