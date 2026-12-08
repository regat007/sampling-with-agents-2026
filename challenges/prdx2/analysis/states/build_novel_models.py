"""Build novel creative-experiment PRDX2 dimer models from CC0 crystal structures.

Models built (all CPU-validated with minimization + 0.8 ps NVT smoke + 0.2 ps reload):
  Proposal B (causal lock-ablation control from CC0 7KIZ A/B, residues 2-198):
    - cym_hip_r127a: identical to cym_hip (Cys51=CYM -1e, His83=HIP, His168=HID, His197=HIE)
      except Arg127 -> Ala on BOTH chains A and B (CG, CD, NE, CZ, NH1, NH2 removed; net
      protein charge changes by -2e relative to cym_hip).

  Proposal A (in-silico disulfide cleavage LU->FF relaxation from CC0 5IJT E/F, residues 4-180):
    - 5ijt_cym_hip:       Cys51=CYM (-1e), Cys172=CYS (0), His83=HIP, His168=HID
    - 5ijt_soh_bbmatched: Cys51=SOH (0, ff14SB-bbmatched AM1-BCC), Cys172=CYS (0), His83=HIP, His168=HID
    - 5ijt_cys_hip:       Cys51=CYS (0), Cys172=CYS (0), His83=HIP, His168=HID
    Caveats recorded: 5IJT crystallized at pH 4.1 with 4 Zn2+ ions (all Zn2+ and waters dropped);
    truncated symmetrically to residues 4-180 (zero grafted C-terminal tail, zero missing sidechain
    atoms; only C-terminal OXT on E:SER180 and F:SER180 placed geometrically).

Strictly uses CC0 inputs data/7KIZ.cif.gz and data/5IJT.cif.gz (unchanged). Does NOT read md/models/*.

Outputs:
  Large files (git-ignored): challenges/prdx2/outputs/gemini/models/<model_name>/
  Small tracked validation record: challenges/prdx2/analysis/states/novel_models_validation.json
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import os
import platform
import random
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit

STATES_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(STATES_DIR))
import build_reduced_states as brs  # noqa: E402

PRDX2 = brs.PRDX2
SOURCE_5IJT = PRDX2 / "data" / "5IJT.cif.gz"
EXPECTED_5IJT_SHA256 = "49b387b09ab4394880a0373f37f33424333d7f48f685ee9ee6dfb8bf55a93f14"
ARG_REMOVED_ATOMS = ("CG", "CD", "NE", "CZ", "NH1", "NH2")
HIS_5IJT = {83: "HIP", 168: "HID"}


def reconstruct_7kiz_r127a_heavy():
    """Start from exact 7KIZ A/B heavy-atom model and mutate A:ARG127 & B:ARG127 -> ALA."""
    base_top, base_pos, repaired, sha_7kiz = brs.reconstruct_7kiz_ab_heavy()
    base_xyz = np.asarray(base_pos.value_in_unit(unit.nanometer))

    new_top = app.Topology()
    new_xyz = []
    removed_log = {}

    for c in base_top.chains():
        nc = new_top.addChain(c.id)
        for r in c.residues():
            is_r127 = (int(r.id) == 127)
            if is_r127:
                assert r.name == "ARG", f"Expected ARG at {c.id}:127, got {r.name}"
                nr = new_top.addResidue("ALA", nc, r.id)
                dropped = []
                for a in r.atoms():
                    if a.name in ARG_REMOVED_ATOMS:
                        dropped.append(a.name)
                        continue
                    new_top.addAtom(a.name, a.element, nr)
                    new_xyz.append(base_xyz[a.index])
                assert set(dropped) == set(ARG_REMOVED_ATOMS), f"Unexpected dropped atoms: {dropped}"
                removed_log[f"{c.id}:127"] = {
                    "mutation": "ARG->ALA",
                    "removed_heavy_atoms": dropped,
                    "retained_heavy_atoms": [a.name for a in nr.atoms()],
                    "formal_charge_change_e": -1,
                }
            else:
                nr = new_top.addResidue(r.name, nc, r.id)
                for a in r.atoms():
                    new_top.addAtom(a.name, a.element, nr)
                    new_xyz.append(base_xyz[a.index])

    new_top.createStandardBonds()
    sg_bonds = [(a.residue.id, b.residue.id) for a, b in new_top.bonds() if a.name == b.name == "SG"]
    assert not sg_bonds, f"Unexpected SG-SG bonds: {sg_bonds}"
    return new_top, np.asarray(new_xyz) * unit.nanometer, repaired, removed_log, sha_7kiz


def reconstruct_5ijt_ef_cleaved_heavy():
    """Extract CC0 5IJT chains E/F residues 4-180, drop Zn/waters/tail, place OXT, cleave Cys51-Cys172'."""
    actual_sha = brs.sha256_file(SOURCE_5IJT)
    assert actual_sha == EXPECTED_5IJT_SHA256, f"5IJT SHA-256 mismatch: {actual_sha}"

    with gzip.open(SOURCE_5IJT, "rt", encoding="utf-8") as h:
        pdbx = app.PDBxFile(h)

    raw_xyz = np.asarray(pdbx.positions.value_in_unit(unit.nanometer))
    ff = app.ForceField(*brs.FORCEFIELD_BASE)

    # Check if E:ASP181 N exists to guide E:SER180 OXT
    e181_n = None
    for c in pdbx.topology.chains():
        if c.id == "E":
            for r in c.residues():
                if r.id == "181":
                    for a in r.atoms():
                        if a.name == "N":
                            e181_n = raw_xyz[a.index]

    new_top = app.Topology()
    new_xyz = []
    modeled_atoms = {}
    dropped_nonprotein = []

    for c in pdbx.topology.chains():
        for r in c.residues():
            if r.name in ("ZN",):
                dropped_nonprotein.append(f"{c.id}:{r.name}{r.id}")
        if c.id not in ("E", "F"):
            continue

        nc = new_top.addChain(c.id)
        prot_res = [r for r in c.residues() if r.name not in ("HOH", "ZN") and 4 <= int(r.id) <= 180]
        assert len(prot_res) == 177, f"Expected 177 residues (4-180) in 5IJT chain {c.id}, got {len(prot_res)}"

        for idx_r, r in enumerate(prot_res):
            nr = new_top.addResidue(r.name, nc, r.id)
            present = {}
            for a in r.atoms():
                if a.element is not None and a.element.symbol == "H":
                    continue
                new_top.addAtom(a.name, a.element, nr)
                new_xyz.append(raw_xyz[a.index])
                present[a.name] = raw_xyz[a.index]

            base_name = "HIE" if r.name == "HIS" else r.name
            tpl_name = ("N" + base_name if idx_r == 0 else ("C" + base_name if idx_r == len(prot_res) - 1 else base_name))
            if tpl_name not in ff._templates:
                tpl_name = base_name
            expected_heavy = [a.name for a in ff._templates[tpl_name].atoms if not a.name.startswith("H")]
            missing = [name for name in expected_heavy if name not in present]
            if missing:
                assert missing == ["OXT"] and int(r.id) == 180, f"Unexpected missing heavy atoms on {c.id}:{r.name}{r.id}: {missing}"
                p_ca, p_c, p_o = present["CA"], present["C"], present["O"]
                if c.id == "E" and e181_n is not None:
                    v = e181_n - p_c
                    p_oxt = p_c + 0.125 * (v / np.linalg.norm(v))
                    method = "along crystal E:SER180.C -> E:ASP181.N vector (r=1.25 A)"
                else:
                    # Place OXT planar with CA-C-O, opposite O across CA->C
                    p_oxt = brs.place_from_internal(p_o, p_ca, p_c, 0.125, 117.0, 180.0)
                    method = "planar carboxylate geometry in CA-C-O plane (r=1.25 A, angle=117 deg, dih=180 deg)"
                new_top.addAtom("OXT", app.element.oxygen, nr)
                new_xyz.append(p_oxt)
                modeled_atoms[f"{c.id}:{r.name}{r.id}"] = {"atoms": ["OXT"], "method": method}

    # Standard bonds only (do NOT call createDisulfideBonds -> E:51-F:172 & F:51-E:172 disulfides cleaved!)
    new_top.createStandardBonds()
    sg_bonds_left = [(a.residue.id, b.residue.id) for a, b in new_top.bonds() if a.name == b.name == "SG"]
    assert not sg_bonds_left, f"Disulfide bonds still present: {sg_bonds_left}"

    # Verify crystal SG51-SG172' distances that were cleaved
    xyz_arr = np.asarray(new_xyz)
    sg_pos = {(a.residue.chain.id, int(a.residue.id)): xyz_arr[a.index] for a in new_top.atoms() if a.name == "SG"}
    cleaved_bonds = [
        f"E:51.SG--F:172.SG (crystal_dist={10.0 * np.linalg.norm(sg_pos[('E', 51)] - sg_pos[('F', 172)]):.2f} A)",
        f"F:51.SG--E:172.SG (crystal_dist={10.0 * np.linalg.norm(sg_pos[('F', 51)] - sg_pos[('E', 172)]):.2f} A)",
    ]
    return new_top, xyz_arr * unit.nanometer, modeled_atoms, cleaved_bonds, dropped_nonprotein, actual_sha


def measure_geom(topology, xyz_nm: np.ndarray, ref_core_nm: np.ndarray, chain_ids: tuple[str, str], is_r127a: bool, is_soh: bool) -> dict:
    atom_idx = {}
    for c in topology.chains():
        if c.id not in chain_ids:
            continue
        for r in c.residues():
            if r.name in ("HOH", "NA", "CL"):
                continue
            for a in r.atoms():
                atom_idx[(c.id, int(r.id), a.name)] = a.index

    def d_ang(k1, k2):
        return round(float(10.0 * np.linalg.norm(xyz_nm[atom_idx[k1]] - xyz_nm[atom_idx[k2]])), 3)

    core_idx = [atom_idx[(c, n, "CA")] for c in chain_ids for n in sorted(brs.REVISED_CORE)]
    metrics = {"revised_core_ca_rmsd_angstrom": round(10.0 * brs.kabsch_rmsd(xyz_nm[core_idx], ref_core_nm), 3)}
    a127 = "CB" if is_r127a else "CZ"
    for c, p in ((chain_ids[0], chain_ids[1]), (chain_ids[1], chain_ids[0])):
        metrics[f"{c}_O50_N54_A"] = d_ang((c, 50, "O"), (c, 54, "N"))
        metrics[f"{c}_O51_N55_A"] = d_ang((c, 51, "O"), (c, 55, "N"))
        metrics[f"{c}_SG51_{a127}127_A"] = d_ang((c, 51, "SG"), (c, 127, a127))
        metrics[f"{c}_SG51_OG1_48_A"] = d_ang((c, 51, "SG"), (c, 48, "OG1"))
        metrics[f"{c}51_SG_{p}172_SG_A"] = d_ang((c, 51, "SG"), (p, 172, "SG"))
        metrics[f"{c}_{a127}127_CZ150_A"] = d_ang((c, 127, a127), (c, 150, "CZ"))
        if is_soh:
            metrics[f"{c}_SG51_OD51_A"] = d_ang((c, 51, "SG"), (c, 51, "OD"))
            v1 = xyz_nm[atom_idx[(c, 51, "CB")]] - xyz_nm[atom_idx[(c, 51, "SG")]]
            v2 = xyz_nm[atom_idx[(c, 51, "OD")]] - xyz_nm[atom_idx[(c, 51, "SG")]]
            cos_a = float(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2)))
            metrics[f"{c}_CB_SG_OD_deg"] = round(math.degrees(math.acos(max(-1.0, min(1.0, cos_a)))), 2)
    return metrics


def build_and_validate(
    model_name: str,
    top: app.Topology,
    pos,
    chem_variant: str,
    extra_xml: Path | None,
    his_map: dict[int, str],
    chain_ids: tuple[str, str],
    meta_extra: dict,
    out_dir: Path,
    platform_name: str = "CPU",
    is_r127a: bool = False,
) -> dict:
    t0 = time.perf_counter()
    os.environ.setdefault("OPENMM_CPU_THREADS", "8")
    random.seed(brs.SEED)

    raw_xyz = np.asarray(pos.value_in_unit(unit.nanometer))
    core_ref_idx = [
        a.index
        for c in top.chains()
        for r in c.residues()
        if int(r.id) in brs.REVISED_CORE
        for a in r.atoms()
        if a.name == "CA"
    ]
    ref_core_nm = raw_xyz[core_ref_idx].copy()

    ff_files = list(brs.FORCEFIELD_BASE) + ([str(extra_xml)] if extra_xml is not None else [])
    ff = app.ForceField(*ff_files)
    modeller = app.Modeller(top, pos)

    variants = [None] * modeller.topology.getNumResidues()
    cys_map = {}
    for r in modeller.topology.residues():
        if r.name == "CYS":
            variants[r.index] = "CYS"
            cys_map[f"{r.chain.id}:{r.id}"] = chem_variant if int(r.id) == 51 else "CYS"
        elif r.name == "HIS":
            variants[r.index] = his_map[int(r.id)]

    cpu_plat = mm.Platform.getPlatformByName("CPU")
    chosen = modeller.addHydrogens(ff, pH=7.0, variants=variants, platform=cpu_plat)
    his_variants = {
        f"{r.chain.id}:{r.id}": chosen[r.index]
        for r in modeller.topology.residues()
        if r.index < len(chosen) and r.name == "HIS"
    }
    assert all(his_variants[f"{c}:{rid}"] == v for c in chain_ids for rid, v in his_map.items()), his_variants

    soh_placement = {}
    if chem_variant == "CYM":
        hg_del = [a for r in modeller.topology.residues() if r.name == "CYS" and int(r.id) == 51 for a in r.atoms() if a.name == "HG"]
        assert len(hg_del) == 2
        modeller.delete(hg_del)
    elif chem_variant == "SOH":
        modeller, soh_placement = brs.convert_cys51_to_soh(modeller)

    # Verify zero SG-SG disulfide bonds remain after hydrogen addition / SOH conversion
    sg_after = [(a.residue.id, b.residue.id) for a, b in modeller.topology.bonds() if a.name == b.name == "SG"]
    assert not sg_after, f"Unexpected SG-SG bonds after H addition: {sg_after}"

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
        if int(r.id) == 51 and r.chain.id in chain_ids:
            q_res = sum(
                nonbonded.getParticleParameters(a.index)[0].value_in_unit(unit.elementary_charge)
                for a in r.atoms()
            )
            cys51_charges[f"{r.chain.id}:{r.id}"] = round(q_res, 6)
            expected_q = -1.0 if chem_variant == "CYM" else 0.0
            assert abs(q_res - expected_q) < 1e-4, f"Res51 charge mismatch on {r.chain.id}:51: {q_res}"
    assert abs(total_charge) < 1e-5, f"Non-neutral system charge: {total_charge}"
    counts = {name: sum(r.name == name for r in modeller.topology.residues()) for name in ("HOH", "NA", "CL")}

    # Minimize (allow slightly more iterations for cleaved 5IJT S...S relief) + 400-step (0.8 ps) NVT smoke check
    integ = mm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, 0.002 * unit.picoseconds)
    integ.setRandomNumberSeed(brs.SEED)
    plat = mm.Platform.getPlatformByName(platform_name)
    sim = app.Simulation(modeller.topology, system, integ, plat)
    sim.context.setPositions(modeller.positions)
    e_before = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
    sim.minimizeEnergy(tolerance=20 * unit.kilojoules_per_mole / unit.nanometer, maxIterations=600)
    st_min = sim.context.getState(getPositions=True, getEnergy=True)
    e_min = st_min.getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
    assert math.isfinite(e_min) and e_min < e_before, f"Minimization failed: before={e_before}, after={e_min}"

    sim.context.setVelocitiesToTemperature(300 * unit.kelvin, brs.SEED)
    st_start = sim.context.getState(getPositions=True, getVelocities=True)
    sim.step(400)
    st_smoke = sim.context.getState(getPositions=True, getVelocities=True, getEnergy=True, getForces=True)
    e_smoke = st_smoke.getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
    ndof = 3 * system.getNumParticles() - system.getNumConstraints() - 3
    temp_k = (2 * st_smoke.getKineticEnergy() / (ndof * unit.MOLAR_GAS_CONSTANT_R)).value_in_unit(unit.kelvin)
    xyz_smoke = st_smoke.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    assert math.isfinite(e_smoke) and 200 < temp_k < 400, f"Smoke failed: E={e_smoke}, T={temp_k}"
    assert np.isfinite(xyz_smoke).all()

    geom_min = measure_geom(modeller.topology, st_min.getPositions(asNumpy=True).value_in_unit(unit.nanometer), ref_core_nm, chain_ids, is_r127a, chem_variant == "SOH")
    geom_smoke = measure_geom(modeller.topology, xyz_smoke, ref_core_nm, chain_ids, is_r127a, chem_variant == "SOH")

    if chem_variant == "SOH":
        for c in chain_ids:
            d_so = geom_smoke[f"{c}_SG51_OD51_A"]
            assert 1.55 < d_so < 1.85, f"Unexpected SG-OD bond length after smoke: {d_so} A"

    out_dir.mkdir(parents=True, exist_ok=True)
    brs.write_cif(out_dir / "topology.cif.gz", modeller.topology, st_min.getPositions())
    brs.write_xml(out_dir / "system.xml.gz", system)
    brs.write_xml(out_dir / "start_state.xml.gz", st_start)
    brs.write_xml(out_dir / "smoke_state.xml.gz", st_smoke)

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
        "case": model_name,
        "cys51_variant": chem_variant,
        "author_chain_ids": list(chain_ids),
        "cys_variants": cys_map,
        "cys51_residue_charges_e": cys51_charges,
        "histidine_variants": his_variants,
        "soh_initial_placement": soh_placement if chem_variant == "SOH" else None,
        "forcefield": list(brs.FORCEFIELD_BASE) + ([str(extra_xml.relative_to(PRDX2.parents[1])).replace("\\", "/")] if extra_xml is not None else []),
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
        "seed": brs.SEED,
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
    prep.update(meta_extra)
    (out_dir / "preparation.json").write_text(json.dumps(prep, indent=2) + "\n", encoding="utf-8")
    print(
        f"[{model_name}] PASSED in {prep['runtime_seconds']}s | atoms={prep['atom_count']} | "
        f"q_prot={prep['protein_charge_e']} | {counts} | core_rmsd_min={geom_min['revised_core_ca_rmsd_angstrom']} A | "
        f"T_smoke={prep['smoke_temperature_kelvin']} K",
        flush=True,
    )
    return prep


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--models",
        nargs="+",
        default=["cym_hip_r127a", "5ijt_cym_hip", "5ijt_soh_bbmatched", "5ijt_cys_hip"],
        choices=["cym_hip_r127a", "5ijt_cym_hip", "5ijt_soh_bbmatched", "5ijt_cys_hip"],
    )
    ap.add_argument("--platform", default="CPU", choices=["CPU", "Reference", "OpenCL", "CUDA"])
    args = ap.parse_args()

    out_root = PRDX2 / "outputs" / "gemini" / "models"
    summary_path = STATES_DIR / "novel_models_validation.json"
    results = {}
    if summary_path.is_file():
        prev = json.loads(summary_path.read_text(encoding="utf-8"))
        results.update(prev.get("models", {}))
    for existing in ("cym_hip_r127a", "5ijt_cym_hip", "5ijt_soh_bbmatched", "5ijt_cys_hip"):
        pjson = out_root / existing / "preparation.json"
        if existing not in results and pjson.is_file():
            results[existing] = json.loads(pjson.read_text(encoding="utf-8"))

    for m in args.models:
        if m == "cym_hip_r127a":
            top, pos, repaired, removed_log, sha_7kiz = reconstruct_7kiz_r127a_heavy()
            meta = {
                "experiment": "Proposal B: R127A causal lock-ablation control in CYM",
                "pdb_id": "7KIZ",
                "source_path": "challenges/prdx2/data/7KIZ.cif.gz",
                "source_sha256": sha_7kiz,
                "residues_per_chain": [2, 198],
                "missing_heavy_atoms_repaired_from_chainA": repaired,
                "r127a_mutation": removed_log,
                "net_protein_charge_change_vs_cym_hip_e": -2.0,
            }
            results[m] = build_and_validate(
                m, top, pos, "CYM", None, brs.HIS_EXPLICIT, ("A", "B"), meta, out_root / m, args.platform, is_r127a=True
            )
        else:
            chem, xxml = {
                "5ijt_cym_hip": ("CYM", None),
                "5ijt_soh_bbmatched": ("SOH", brs.SOH_BBMATCHED_XML),
                "5ijt_cys_hip": ("CYS", None),
            }[m]
            top, pos, modeled, cleaved, dropped_zn, sha_5ijt = reconstruct_5ijt_ef_cleaved_heavy()
            meta = {
                "experiment": "Proposal A: in-silico disulfide cleavage LU->FF unbiased relaxation",
                "pdb_id": "5IJT",
                "source_path": "challenges/prdx2/data/5IJT.cif.gz",
                "source_sha256": sha_5ijt,
                "residues_per_chain": [4, 180],
                "missing_heavy_atoms_modeled": modeled,
                "cleaved_disulfide_bonds": cleaved,
                "dropped_crystal_ions": dropped_zn,
                "crystal_caveats": "5IJT crystallized at pH 4.1 with Zn2+ (all 4 Zn2+ ions and waters dropped); truncated symmetrically to residues 4-180 (zero missing sidechain atoms; no grafted C-terminal tail).",
                "his83_rationale": "His83=HIP preserved in 5IJT (E: ND1->Asp46.OD2 2.51 A, NE2->Leu104.O 2.76 A; F: 2.59 A, 2.89 A). His168=HID matched to 7KIZ models.",
            }
            results[m] = build_and_validate(
                m, top, pos, chem, xxml, HIS_5IJT, ("E", "F"), meta, out_root / m, args.platform, is_r127a=False
            )

    summary = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
        "script": str(Path(__file__).resolve().relative_to(PRDX2.parents[1])).replace("\\", "/"),
        "models": results,
    }
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {summary_path} (models={sorted(results)})", flush=True)


if __name__ == "__main__":
    main()
