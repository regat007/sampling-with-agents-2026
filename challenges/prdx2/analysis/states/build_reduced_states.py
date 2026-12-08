"""Build matched CYS (neutral thiol), CYM (catalytic thiolate), and SOH (sulfenic acid) PRDX2 dimers from CC0 7KIZ.

Strictly uses approved CC0 input: challenges/prdx2/data/7KIZ.cif.gz (unchanged),
plus Charlie Laughton's SOH parameters (AM1-BCC charges confirmed by user 2026-12-08;
GAFF2 bonded terms per SOH.frcmod) converted in analysis/states/params/SOH_ff14SB.xml
(verbatim AM1-BCC, sensitivity variant) and SOH_ff14SB_bbmatched.xml (ff14SB-matched
backbone charges, primary model); originals preserved at analysis/states/params/{SOH.prepi,SOH.frcmod}.
Does NOT read or depend on md/models/* (external_ai_use: pending).

Key design choices (aligned with Claude's G1 review and 7KIZ structural audit):
  - Only 2 missing distal sidechains in 7KIZ chains A/B (B:LYS67 [CD,CE,NZ] and
    B:ARG110 [CG,CD,NE,CZ,NH1,NH2]) are reconstructed via exact Kabsch (N,CA,C,CB)
    transfer from resolved chain A.
  - Histidine protonation states are explicitly matched across all 3 states AND
    to the workshop's reduced reference: His83=HIP (unambiguously doubly protonated:
    ND1->Asp46.OD2 = 2.54-2.60 A, NE2->Leu104.O = 2.80-2.86 A), His168=HID, His197=HIE.
  - For SOH, OD (r_SG-OD = 0.1691 nm, angle CB-SG-OD = 100.15 deg) and HD
    (r_OD-HD = 0.0960 nm, angle SG-OD-HD = 107.13 deg) are placed at the torsion angle
    maximizing minimum clearance to surrounding protein heavy atoms before minimization.

Outputs:
  Large files (git-ignored): challenges/prdx2/outputs/gemini/models/{cys,cym,soh}/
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
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit

PRDX2 = Path(__file__).resolve().parents[2]
STATES_DIR = Path(__file__).resolve().parent
PARAMS_DIR = STATES_DIR / "params"
SOURCE_7KIZ = PRDX2 / "data" / "7KIZ.cif.gz"
EXPECTED_7KIZ_SHA256 = "aea41b04a25237a9bbcdf07a02134e3b71ed6ef3d5f73e2d95b1722369826ffc"
FORCEFIELD_BASE = ("amber14-all.xml", "amber14/tip3p.xml")
SOH_XML = PARAMS_DIR / "SOH_ff14SB.xml"
SOH_BBMATCHED_XML = PARAMS_DIR / "SOH_ff14SB_bbmatched.xml"
SEED = 20261201
REVISED_CORE = (set(range(8, 41)) | set(range(70, 161))) - set(range(90, 97)) - set(range(143, 154))
HIS_EXPLICIT = {83: "HIP", 168: "HID", 197: "HIE"}
STATE_SPECS = {
    "cys_hip": ("CYS", None),
    "cym_hip": ("CYM", None),
    "soh": ("SOH", SOH_XML),
    "soh_bbmatched": ("SOH", SOH_BBMATCHED_XML),
}


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def kabsch_transform(src: np.ndarray, dst: np.ndarray):
    sc, dc = src.mean(0), dst.mean(0)
    u, _, vt = np.linalg.svd((src - sc).T @ (dst - dc))
    proper = np.eye(3)
    proper[-1, -1] = 1.0 if np.linalg.det(u @ vt) >= 0 else -1.0
    return u @ proper @ vt, sc, dc


def kabsch_rmsd(p: np.ndarray, q: np.ndarray) -> float:
    p0, q0 = p - p.mean(0), q - q.mean(0)
    u, s, vt = np.linalg.svd(p0.T @ q0)
    if np.linalg.det(u @ vt) < 0:
        s[-1] *= -1
    e = (p0 ** 2).sum() + (q0 ** 2).sum() - 2.0 * s.sum()
    return float(np.sqrt(max(e, 0.0) / len(p)))


def place_from_internal(p1: np.ndarray, p2: np.ndarray, p3: np.ndarray, bond_len: float, angle_deg: float, dihedral_deg: float) -> np.ndarray:
    """Place atom p4 given p1-p2-p3, bond length |p3-p4|, angle (p2-p3-p4), dihedral (p1-p2-p3-p4)."""
    b1 = p2 - p1
    b2 = p3 - p2
    u2 = b2 / np.linalg.norm(b2)
    n1 = np.cross(b1, u2)
    n1 /= np.linalg.norm(n1)
    n2 = np.cross(u2, n1)
    theta = math.radians(180.0 - angle_deg)
    phi = math.radians(dihedral_deg)
    # Local frame at p3: along +u2 is continuation of p2->p3, along -n2 is cis to b1
    direction = (
        math.cos(theta) * u2
        + math.sin(theta) * (-math.cos(phi) * n2 + math.sin(phi) * n1)
    )
    return p3 + bond_len * direction


def reconstruct_7kiz_ab_heavy():
    actual_sha = sha256_file(SOURCE_7KIZ)
    assert actual_sha == EXPECTED_7KIZ_SHA256, f"7KIZ SHA-256 mismatch: {actual_sha}"

    with gzip.open(SOURCE_7KIZ, "rt", encoding="utf-8") as h:
        pdbx = app.PDBxFile(h)

    raw_xyz = np.asarray(pdbx.positions.value_in_unit(unit.nanometer))
    ff = app.ForceField(*FORCEFIELD_BASE)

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
                rot, sc, dc = kabsch_transform(
                    np.asarray([ref_res[a][1] for a in anchors]),
                    np.asarray([present[a] for a in anchors]),
                )
                for mname in missing:
                    elem, pt = ref_res[mname]
                    new_top.addAtom(mname, elem, new_r)
                    new_xyz.append((pt - sc) @ rot + dc)
                repaired[f"{c.id}:{r.name}{r.id}"] = {"transferred_from": f"A:{r.name}{r.id}", "atoms": missing}

    positions = np.asarray(new_xyz) * unit.nanometer
    new_top.createStandardBonds()
    sg_bonds = [(a.residue.id, b.residue.id) for a, b in new_top.bonds() if a.name == b.name == "SG"]
    assert not sg_bonds, f"Unexpected SG-SG bonds: {sg_bonds}"
    return new_top, positions, repaired, actual_sha


def convert_cys51_to_soh(modeller: app.Modeller) -> tuple[app.Modeller, dict]:
    """Replace HG on A:51 & B:51 with OD-HD and rename residue 51 to SOH, preserving all other atoms/bonds."""
    old_top = modeller.topology
    old_xyz = np.asarray(modeller.positions.value_in_unit(unit.nanometer))
    heavy_mask = np.array([a.element is not None and a.element.symbol != "H" for a in old_top.atoms()])

    new_top = app.Topology()
    new_xyz = []
    old_to_new = {}
    placement_info = {}

    for c in old_top.chains():
        nc = new_top.addChain(c.id)
        for r in c.residues():
            is_cys51 = (r.name == "CYS" and int(r.id) == 51)
            nr = new_top.addResidue("SOH" if is_cys51 else r.name, nc, r.id)
            res_atoms = {}
            for a in r.atoms():
                if is_cys51 and a.name == "HG":
                    continue
                na = new_top.addAtom(a.name, a.element, nr)
                old_to_new[a.index] = na
                new_xyz.append(old_xyz[a.index])
                res_atoms[a.name] = (na, old_xyz[a.index])

            if is_cys51:
                p_ca = res_atoms["CA"][1]
                p_cb = res_atoms["CB"][1]
                p_sg = res_atoms["SG"][1]
                # Exclude own residue heavy atoms when searching clash-free OD placement
                own_idx = {a.index for a in r.atoms()}
                other_heavy = np.asarray([old_xyz[i] for i in range(len(old_xyz)) if heavy_mask[i] and i not in own_idx])

                best_od, best_dih_od, best_clear_od = None, 0.0, -1.0
                for dih in range(-180, 180, 10):
                    cand = place_from_internal(p_ca, p_cb, p_sg, 0.1691, 100.15, float(dih))
                    clear = float(np.linalg.norm(other_heavy - cand, axis=1).min())
                    if clear > best_clear_od:
                        best_clear_od, best_od, best_dih_od = clear, cand, float(dih)

                best_hd, best_dih_hd, best_clear_hd = None, 180.0, -1.0
                for dih in range(-180, 180, 15):
                    cand = place_from_internal(p_cb, p_sg, best_od, 0.0960, 107.13, float(dih))
                    clear = float(np.linalg.norm(other_heavy - cand, axis=1).min())
                    if clear > best_clear_hd:
                        best_clear_hd, best_hd, best_dih_hd = clear, cand, float(dih)

                na_od = new_top.addAtom("OD", app.element.oxygen, nr)
                new_xyz.append(best_od)
                na_hd = new_top.addAtom("HD", app.element.hydrogen, nr)
                new_xyz.append(best_hd)
                new_top.addBond(res_atoms["SG"][0], na_od)
                new_top.addBond(na_od, na_hd)
                placement_info[f"{c.id}:51"] = {
                    "ca_cb_sg_od_dihedral_deg": best_dih_od,
                    "od_min_heavy_clearance_angstrom": round(10.0 * best_clear_od, 3),
                    "cb_sg_od_hd_dihedral_deg": best_dih_hd,
                    "hd_min_heavy_clearance_angstrom": round(10.0 * best_clear_hd, 3),
                }

    # Copy all original bonds between retained atoms
    for a1, a2 in old_top.bonds():
        if a1.index in old_to_new and a2.index in old_to_new:
            new_top.addBond(old_to_new[a1.index], old_to_new[a2.index])

    return app.Modeller(new_top, np.asarray(new_xyz) * unit.nanometer), placement_info


def write_cif(path: Path, topology, positions):
    with gzip.open(path, "wt", encoding="utf-8", compresslevel=6) as h:
        app.PDBxFile.writeFile(topology, positions, h, keepIds=True)


def write_xml(path: Path, obj):
    with gzip.open(path, "wt", encoding="utf-8", compresslevel=6) as h:
        h.write(mm.XmlSerializer.serialize(obj))


def measure_active_site(topology, xyz_nm: np.ndarray, ref_core_nm: np.ndarray, state_name: str) -> dict:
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
        metrics[f"{c}_CZ127_CZ150_A"] = d_ang((c, 127, "CZ"), (c, 150, "CZ"))
        if state_name.startswith("soh"):
            metrics[f"{c}_SG51_OD51_A"] = d_ang((c, 51, "SG"), (c, 51, "OD"))
            metrics[f"{c}_OD51_CZ127_A"] = d_ang((c, 51, "OD"), (c, 127, "CZ"))
            v1 = xyz_nm[atom_idx[(c, 51, "CB")]] - xyz_nm[atom_idx[(c, 51, "SG")]]
            v2 = xyz_nm[atom_idx[(c, 51, "OD")]] - xyz_nm[atom_idx[(c, 51, "SG")]]
            cos_a = float(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2)))
            metrics[f"{c}_CB_SG_OD_deg"] = round(math.degrees(math.acos(max(-1.0, min(1.0, cos_a)))), 2)
    return metrics


def build_state(state_name: str, out_dir: Path, platform_name: str = "CPU") -> dict:
    t0 = time.perf_counter()
    os.environ.setdefault("OPENMM_CPU_THREADS", "8")
    random.seed(SEED)
    chem_variant, extra_xml = STATE_SPECS[state_name]

    top, pos, repaired, sha_7kiz = reconstruct_7kiz_ab_heavy()
    raw_xyz = np.asarray(pos.value_in_unit(unit.nanometer))
    core_ref_idx = [
        a.index
        for c in top.chains()
        for r in c.residues()
        if int(r.id) in REVISED_CORE
        for a in r.atoms()
        if a.name == "CA"
    ]
    ref_core_nm = raw_xyz[core_ref_idx].copy()

    ff_files = list(FORCEFIELD_BASE) + ([str(extra_xml)] if extra_xml is not None else [])
    ff = app.ForceField(*ff_files)
    modeller = app.Modeller(top, pos)

    # Explicit HIS variants (matched to md/models/reduced & 7KIZ dual-acceptor His83 geometry)
    # and standard CYS for initial H placement before CYM/SOH conversion.
    variants = [None] * modeller.topology.getNumResidues()
    cys_map = {}
    for r in modeller.topology.residues():
        if r.name == "CYS":
            variants[r.index] = "CYS"
            cys_map[f"{r.chain.id}:{r.id}"] = chem_variant if int(r.id) == 51 else "CYS"
        elif r.name == "HIS":
            variants[r.index] = HIS_EXPLICIT[int(r.id)]

    cpu_plat = mm.Platform.getPlatformByName("CPU")
    chosen = modeller.addHydrogens(ff, pH=7.0, variants=variants, platform=cpu_plat)
    his_variants = {
        f"{r.chain.id}:{r.id}": chosen[r.index]
        for r in modeller.topology.residues()
        if r.index < len(chosen) and r.name == "HIS"
    }
    assert all(his_variants[f"{c}:{rid}"] == v for c in ("A", "B") for rid, v in HIS_EXPLICIT.items()), his_variants

    soh_placement = {}
    if chem_variant == "CYM":
        hg_del = [a for r in modeller.topology.residues() if r.name == "CYS" and int(r.id) == 51 for a in r.atoms() if a.name == "HG"]
        assert len(hg_del) == 2
        modeller.delete(hg_del)
    elif chem_variant == "SOH":
        modeller, soh_placement = convert_cys51_to_soh(modeller)

    protein_atoms = modeller.topology.getNumAtoms()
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
    cys51_charges = {}
    for r in modeller.topology.residues():
        if int(r.id) == 51 and r.chain.id in ("A", "B"):
            q_res = sum(
                nonbonded.getParticleParameters(a.index)[0].value_in_unit(unit.elementary_charge)
                for a in r.atoms()
            )
            cys51_charges[f"{r.chain.id}:{r.id}"] = round(q_res, 6)
            expected_q = -1.0 if chem_variant == "CYM" else 0.0
            assert abs(q_res - expected_q) < 1e-4, f"Res51 charge mismatch on {r.chain.id}:51: {q_res}"
    assert abs(total_charge) < 1e-5, f"Non-neutral system charge: {total_charge}"
    counts = {name: sum(r.name == name for r in modeller.topology.residues()) for name in ("HOH", "NA", "CL")}

    # Minimize and 400-step (0.8 ps) NVT smoke check on CPU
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

    geom_min = measure_active_site(modeller.topology, st_min.getPositions(asNumpy=True).value_in_unit(unit.nanometer), ref_core_nm, state_name)
    geom_smoke = measure_active_site(modeller.topology, xyz_smoke, ref_core_nm, state_name)

    if chem_variant == "SOH":
        for c in ("A", "B"):
            d_so = geom_smoke[f"{c}_SG51_OD51_A"]
            assert 1.55 < d_so < 1.85, f"Unexpected SG-OD bond length after smoke: {d_so} A"

    out_dir.mkdir(parents=True, exist_ok=True)
    write_cif(out_dir / "topology.cif.gz", modeller.topology, st_min.getPositions())
    write_xml(out_dir / "system.xml.gz", system)
    write_xml(out_dir / "start_state.xml.gz", st_start)
    write_xml(out_dir / "smoke_state.xml.gz", st_smoke)

    # Separate 100-step reload check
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
    e_reload = sim2.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
    assert math.isfinite(e_reload)

    box_vec = st_start.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)
    prep = {
        "status": "passed",
        "case": state_name,
        "cys51_variant": chem_variant,
        "pdb_id": "7KIZ",
        "source_path": "challenges/prdx2/data/7KIZ.cif.gz",
        "source_sha256": sha_7kiz,
        "author_chain_ids": ["A", "B"],
        "residues_per_chain": [2, 198],
        "missing_heavy_atoms_repaired_from_chainA": repaired,
        "cys_variants": cys_map,
        "cys51_residue_charges_e": cys51_charges,
        "histidine_variants": his_variants,
        "his83_rationale": "Explicitly set to HIP on A & B to match md/models/reduced and 7KIZ crystal dual-acceptor geometry (ND1->Asp46.OD2 2.54-2.60 A, NE2->Leu104.O 2.80-2.86 A).",
        "soh_initial_placement": soh_placement if chem_variant == "SOH" else None,
        "forcefield": list(FORCEFIELD_BASE) + ([str(extra_xml.relative_to(PRDX2.parents[1])).replace("\\", "/")] if extra_xml is not None else []),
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
    ap.add_argument("--states", nargs="+", default=["cys_hip", "cym_hip", "soh", "soh_bbmatched"], choices=list(STATE_SPECS))
    ap.add_argument("--platform", default="CPU", choices=["CPU", "Reference", "OpenCL", "CUDA"])
    args = ap.parse_args()

    out_root = PRDX2 / "outputs" / "gemini" / "models"
    summary_path = STATES_DIR / "validation_summary.json"
    results = {}
    if summary_path.is_file():
        prev = json.loads(summary_path.read_text(encoding="utf-8"))
        results.update(prev.get("models", {}))

    for st in args.states:
        results[st] = build_state(st, out_root / st, platform_name=args.platform)

    his_sets = {json.dumps(r["histidine_variants"], sort_keys=True) for r in results.values()}
    summary = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
        "script": str(Path(__file__).resolve().relative_to(PRDX2.parents[1])).replace("\\", "/"),
        "histidine_variants_identical_across_all_states": (len(his_sets) == 1),
        "soh_parameter_provenance": {
            "source_owner": "Charles Laughton (supplied in params/)",
            "charge_method": "AM1-BCC (confirmed by user 2026-12-08)",
            "bonded_source": "GAFF2 (per SOH.frcmod comments)",
            "files": {
                "SOH.prepi": sha256_file(PARAMS_DIR / "SOH.prepi"),
                "SOH.frcmod": sha256_file(PARAMS_DIR / "SOH.frcmod"),
                "SOH_ff14SB.xml": sha256_file(SOH_XML),
                "SOH_ff14SB_bbmatched.xml": sha256_file(SOH_BBMATCHED_XML),
            },
            "notes": "SOH_ff14SB.xml preserves AM1-BCC charges verbatim (sum=0.000000 e); SOH_ff14SB_bbmatched.xml fixes N,H,CA,HA,C,O to ff14SB CYS values and absorbs -0.042853 e on CB (-0.120369 e), keeping HB2/HB3/SG/OD/HD verbatim from AM1-BCC. Both map CA->protein-CX and CB->protein-2C.",
        },
        "models": results,
    }
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {summary_path} (states={sorted(results)}, his_identical={len(his_sets)==1})", flush=True)


if __name__ == "__main__":
    main()
