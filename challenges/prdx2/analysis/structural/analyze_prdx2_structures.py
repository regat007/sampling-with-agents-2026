"""Comprehensive structural, interface, redox, and CV analysis of PRDX2 (7KIZ vs 5IJT).

Read-only on approved CC0 inputs:
  challenges/prdx2/data/7KIZ.cif.gz
  challenges/prdx2/data/5IJT.cif.gz

Outputs structured JSON to challenges/prdx2/analysis/structural/analysis_results.json.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import platform
import sys
import time
from collections import defaultdict
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser, NeighborSearch, Superimposer
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.Polypeptide import PPBuilder

PRDX2_DIR = Path(__file__).resolve().parents[2]
DATA_DIR = PRDX2_DIR / "data"
OUT_DIR = Path(__file__).resolve().parent

CORE = set(range(8, 41)) | set(range(70, 161))
LOOP = set(range(41, 66))
CP_TURN = set(range(47, 56))
TAIL = set(range(165, 199))


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_structure(entry_id: str):
    path = DATA_DIR / f"{entry_id}.cif.gz"
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        structure = MMCIFParser(QUIET=True).get_structure(entry_id, handle)
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        mmcif = MMCIF2Dict(handle)
    return structure[0], mmcif, path


def get_atom(res, name: str):
    if res is None or name not in res:
        return None
    atom = res[name]
    return atom.disordered_get_list()[0] if atom.is_disordered() else atom


def std_residues(chain) -> dict[int, object]:
    return {r.id[1]: r for r in chain if r.id[0] == " " and r.id[2] == " "}


def all_polymer_residues(chain) -> dict[int, object]:
    """Include standard residues and any modified amino acids (e.g. CSO/CSD/CME)."""
    out = {}
    for r in chain:
        if r.id[0] == "W":
            continue
        if r.id[0] == " " or "CA" in r:
            out[r.id[1]] = r
    return out


def extract_metadata(entry_id: str, mmcif: dict, model) -> dict:
    def first(key, default=None):
        val = mmcif.get(key, default)
        if isinstance(val, list):
            return val[0] if val else default
        return val

    # Heteroatoms (non-water) per chain
    het_summary = defaultdict(list)
    modified_polymer = []
    for chain in model:
        for res in chain:
            if res.id[0] == "W":
                continue
            if res.id[0] != " ":
                entry = f"{chain.id}:{res.resname}{res.id[1]}"
                if "CA" in res:
                    modified_polymer.append(entry)
                else:
                    het_summary[res.resname].append(entry)

    # Disulfide and covalent links from _struct_conn
    conn_types = mmcif.get("_struct_conn.conn_type_id", [])
    disulfides = []
    other_covale = []
    if isinstance(conn_types, list):
        p1_chain = mmcif.get("_struct_conn.ptnr1_auth_asym_id", [])
        p1_seq = mmcif.get("_struct_conn.ptnr1_auth_seq_id", [])
        p1_comp = mmcif.get("_struct_conn.ptnr1_auth_comp_id", [])
        p1_atom = mmcif.get("_struct_conn.ptnr1_label_atom_id", [])
        p2_chain = mmcif.get("_struct_conn.ptnr2_auth_asym_id", [])
        p2_seq = mmcif.get("_struct_conn.ptnr2_auth_seq_id", [])
        p2_comp = mmcif.get("_struct_conn.ptnr2_auth_comp_id", [])
        p2_atom = mmcif.get("_struct_conn.ptnr2_label_atom_id", [])
        dists = mmcif.get("_struct_conn.pdbx_dist_value", ["?"] * len(conn_types))
        for i, ctype in enumerate(conn_types):
            rec = {
                "type": ctype,
                "p1": f"{p1_chain[i]}:{p1_comp[i]}{p1_seq[i]}.{p1_atom[i]}",
                "p2": f"{p2_chain[i]}:{p2_comp[i]}{p2_seq[i]}.{p2_atom[i]}",
                "dist_angstrom": dists[i] if i < len(dists) else None,
            }
            if ctype == "disulf":
                disulfides.append(rec)
            elif ctype == "covale":
                other_covale.append(rec)

    # Sequence / mutation check via _entity_poly
    entity_desc = mmcif.get("_entity.pdbx_description", [])
    mutation = mmcif.get("_entity.pdbx_mutation", [])
    assembly_desc = mmcif.get("_pdbx_struct_assembly.oligomeric_details", [])
    assembly_count = mmcif.get("_pdbx_struct_assembly.oligomeric_count", [])
    assembly_chains = mmcif.get("_pdbx_struct_assembly_gen.asym_id_list", [])

    return {
        "entry_id": entry_id,
        "title": first("_struct.title"),
        "method": first("_exptl.method"),
        "resolution_angstrom": first("_refine.ls_d_res_high"),
        "r_work": first("_refine.ls_R_factor_R_work"),
        "r_free": first("_refine.ls_R_factor_R_free"),
        "ph": first("_exptl_crystal_grow.pH"),
        "crystal_growth": first("_exptl_crystal_grow.pdbx_details"),
        "deposition_date": first("_pdbx_database_status.recvd_initial_deposition_date"),
        "entity_description": entity_desc,
        "entity_mutation": mutation,
        "assemblies": [
            {"details": d, "count": c, "asym_ids": a}
            for d, c, a in zip(
                assembly_desc if isinstance(assembly_desc, list) else [assembly_desc],
                assembly_count if isinstance(assembly_count, list) else [assembly_count],
                assembly_chains if isinstance(assembly_chains, list) else [assembly_chains],
            )
        ],
        "modified_polymer_residues": modified_polymer,
        "heterogens_counts": {k: len(v) for k, v in het_summary.items()},
        "heterogens_sample": {k: v[:10] for k, v in het_summary.items()},
        "struct_conn_disulfides": disulfides,
        "struct_conn_other_covalent": other_covale,
    }


def chain_contact_matrix(model, cutoff: float = 4.5) -> dict:
    """Heavy-atom contact counts between all protein chain pairs to map obligate dimers & decamer neighbors."""
    protein_chains = [c for c in model if any(r.id[0] == " " for r in c)]
    atoms = []
    atom_chain = {}
    for c in protein_chains:
        for r in c:
            if r.id[0] == " " or "CA" in r:
                for a in r:
                    a0 = a.disordered_get_list()[0] if a.is_disordered() else a
                    if a0.element != "H":
                        atoms.append(a0)
                        atom_chain[a0] = c.id
    ns = NeighborSearch(atoms)
    pairs = ns.search_all(cutoff, level="A")
    counts = defaultdict(int)
    res_pairs = defaultdict(set)
    for a1, a2 in pairs:
        c1, c2 = atom_chain[a1], atom_chain[a2]
        if c1 == c2:
            continue
        key = tuple(sorted((c1, c2)))
        counts[key] += 1
        r1 = a1.get_parent().id[1]
        r2 = a2.get_parent().id[1]
        res_pairs[key].add((c1, r1, c2, r2) if c1 < c2 else (c2, r2, c1, r1))

    matrix = {}
    for (c1, c2), cnt in sorted(counts.items()):
        matrix[f"{c1}-{c2}"] = {
            "heavy_atom_contacts_4p5A": cnt,
            "residue_pair_contacts": len(res_pairs[(c1, c2)]),
        }
    return matrix


def dimer_decamer_interface_analysis(model, dimer_chains: tuple[str, str], cutoff: float = 4.5) -> dict:
    """Quantify contacts lost when extracting `dimer_chains` from the decamer."""
    dimer_set = set(dimer_chains)
    atoms = []
    for c in model:
        for r in c:
            if r.id[0] == " " or "CA" in r:
                for a in r:
                    a0 = a.disordered_get_list()[0] if a.is_disordered() else a
                    if a0.element != "H":
                        atoms.append(a0)
    ns = NeighborSearch(atoms)
    pairs = ns.search_all(cutoff, level="A")

    intra_dimer = defaultdict(set)      # within dimer_chains (between the two subunits)
    decamer_ext = defaultdict(set)      # between dimer_chains and OTHER chains in the decamer
    ext_by_neighbor = defaultdict(int)
    ext_res_detail = defaultdict(set)

    def region(resid: int) -> str:
        if resid in CP_TURN:
            return "cp_turn_47_55"
        if resid in LOOP:
            return "loop_other_41_65"
        if resid in TAIL:
            return "c_tail_165_198"
        if resid in CORE:
            return "core_8_40_70_160"
        return "other"

    for a1, a2 in pairs:
        r1, r2 = a1.get_parent(), a2.get_parent()
        c1, c2 = r1.get_parent().id, r2.get_parent().id
        if c1 == c2:
            continue
        in1, in2 = c1 in dimer_set, c2 in dimer_set
        if in1 and in2:
            intra_dimer[region(r1.id[1])].add((c1, r1.id[1]))
            intra_dimer[region(r2.id[1])].add((c2, r2.id[1]))
        elif in1 != in2:
            dc, dr = (c1, r1) if in1 else (c2, r2)
            oc, or_ = (c2, r2) if in1 else (c1, r1)
            reg = region(dr.id[1])
            decamer_ext[reg].add((dc, dr.id[1], dr.resname))
            ext_by_neighbor[f"{dc}<-{oc}"] += 1
            if reg in {"cp_turn_47_55", "loop_other_41_65", "c_tail_165_198"}:
                ext_res_detail[f"{dc}:{dr.resname}{dr.id[1]}"].add(f"{oc}:{or_.resname}{or_.id[1]}")

    return {
        "dimer": list(dimer_chains),
        "cutoff_angstrom": cutoff,
        "external_heavy_atom_contacts_by_chain_pair": dict(sorted(ext_by_neighbor.items())),
        "dimer_residues_contacting_decamer_neighbors_by_region": {
            reg: sorted([f"{c}:{rn}{n}" for c, n, rn in vals], key=lambda s: (s.split(":")[0], int("".join(ch for ch in s.split(":")[1] if ch.isdigit()))))
            for reg, vals in sorted(decamer_ext.items())
        },
        "external_contacts_on_loop_and_tail": {
            k: sorted(v) for k, v in sorted(ext_res_detail.items())
        },
        "intra_dimer_interface_residue_counts_by_region": {
            reg: len(vals) for reg, vals in sorted(intra_dimer.items())
        },
    }


def diagnose_5ijt_core_split(m_red, m_ox) -> dict:
    """Diagnose why 5IJT chains E, F, J have ~1.2 A core RMSD vs ~0.75 A for A-D, G-I."""
    ref_res = all_polymer_residues(m_red["A"])
    ref_ca = {n: get_atom(r, "CA") for n, r in ref_res.items() if get_atom(r, "CA") is not None}

    group_high = ("E", "F", "J")
    group_low = ("A", "B", "C", "D", "G", "H", "I")

    per_chain_core_dev = {}
    summary = {}
    for cid in sorted(c.id for c in m_ox if any(r.id[0] == " " for r in c)):
        res = all_polymer_residues(m_ox[cid])
        ca = {n: get_atom(r, "CA") for n, r in res.items() if get_atom(r, "CA") is not None}
        core = sorted(ca.keys() & ref_ca.keys() & CORE)
        sup = Superimposer()
        sup.set_atoms([ref_ca[n] for n in core], [ca[n] for n in core])
        rot, tran = sup.rotran
        devs = {n: float(np.linalg.norm(ca[n].coord @ rot + tran - ref_ca[n].coord)) for n in core}
        per_chain_core_dev[cid] = devs
        top10 = sorted(devs.items(), key=lambda kv: kv[1], reverse=True)[:10]
        # Also test RMSD excluding residues 120-160 or 140-160 to pinpoint moving segment
        sub_no_140_160 = [n for n in core if n < 140]
        sup2 = Superimposer()
        sup2.set_atoms([ref_ca[n] for n in sub_no_140_160], [ca[n] for n in sub_no_140_160])
        sub_no_115_160 = [n for n in core if n < 115]
        sup3 = Superimposer()
        sup3.set_atoms([ref_ca[n] for n in sub_no_115_160], [ca[n] for n in sub_no_115_160])
        summary[cid] = {
            "core_rmsd_all": round(float(sup.rms), 3),
            "core_rmsd_excl_140_160": round(float(sup2.rms), 3),
            "core_rmsd_excl_115_160": round(float(sup3.rms), 3),
            "top_core_deviations": [(n, round(d, 2)) for n, d in top10],
        }

    # Mean deviation difference between (E, F, J) and (A, B, C, D, G, H, I) per core residue
    common_all = sorted(set.intersection(*(set(per_chain_core_dev[c].keys()) for c in per_chain_core_dev)))
    diff_high_vs_low = []
    for n in common_all:
        mean_h = float(np.mean([per_chain_core_dev[c][n] for c in group_high]))
        mean_l = float(np.mean([per_chain_core_dev[c][n] for c in group_low]))
        diff_high_vs_low.append((n, round(mean_h, 2), round(mean_l, 2), round(mean_h - mean_l, 2)))
    diff_high_vs_low.sort(key=lambda x: x[3], reverse=True)

    # Also compare dimer-level rigid body geometry: 7KIZ A/B vs 5IJT dimers (A/B, C/D, E/F, G/H, I/J)
    dimer_checks = {}
    ref_ab_ca = []
    ref_b_res = all_polymer_residues(m_red["B"])
    ref_b_ca = {n: get_atom(r, "CA") for n, r in ref_b_res.items() if get_atom(r, "CA") is not None}
    for d1, d2 in (("A", "B"), ("C", "D"), ("E", "F"), ("G", "H"), ("I", "J")):
        r1 = all_polymer_residues(m_ox[d1])
        r2 = all_polymer_residues(m_ox[d2])
        c1 = {n: get_atom(r, "CA") for n, r in r1.items() if get_atom(r, "CA") is not None}
        c2 = {n: get_atom(r, "CA") for n, r in r2.items() if get_atom(r, "CA") is not None}
        k1 = sorted(c1.keys() & ref_ca.keys() & CORE)
        k2 = sorted(c2.keys() & ref_b_ca.keys() & CORE)
        # Joint dimer core fit
        sup_j = Superimposer()
        sup_j.set_atoms([ref_ca[n] for n in k1] + [ref_b_ca[n] for n in k2],
                        [c1[n] for n in k1] + [c2[n] for n in k2])
        # Fit on chain 1 only, measure chain 2 core RMSD (captures inter-subunit hinge!)
        sup_1 = Superimposer()
        sup_1.set_atoms([ref_ca[n] for n in k1], [c1[n] for n in k1])
        rot1, tran1 = sup_1.rotran
        c2_shift = np.asarray([c2[n].coord @ rot1 + tran1 - ref_b_ca[n].coord for n in k2])
        c2_rmsd_after_c1_fit = float(np.sqrt(np.mean(np.sum(c2_shift ** 2, axis=1))))
        dimer_checks[f"{d1}/{d2}"] = {
            "joint_dimer_core_rmsd": round(float(sup_j.rms), 3),
            "chain2_core_rmsd_after_chain1_fit": round(c2_rmsd_after_c1_fit, 3),
        }

    return {
        "per_chain_core_diagnostics": summary,
        "largest_core_differences_EFJ_minus_others": [
            {"resid": n, "mean_EFJ_angstrom": mh, "mean_others_angstrom": ml, "diff_angstrom": df}
            for n, mh, ml, df in diff_high_vs_low[:20]
        ],
        "dimer_subunit_alignment_vs_7KIZ_AB": dimer_checks,
    }


def active_site_and_cv_features(m_red, m_ox) -> dict:
    """Compute active-site H-bond/catalytic triad geometry and candidate CVs across all 10 chains of 7KIZ & 5IJT."""
    dimer_partners = {"A": "B", "B": "A", "C": "D", "D": "C", "E": "F", "F": "E",
                      "G": "H", "H": "G", "I": "J", "J": "I"}

    def dist(a, b):
        if a is None or b is None:
            return None
        return round(float(a - b), 3)

    def helix_hbonds(res_map):
        """i -> i+4 backbone O(i)-N(i+4) H-bond distances across the N-terminal turns of helix alpha2."""
        out = {}
        for i in range(47, 56):
            o_atom = get_atom(res_map.get(i), "O")
            n_atom = get_atom(res_map.get(i + 4), "N")
            out[f"O{i}-N{i+4}"] = dist(o_atom, n_atom)
        return out

    def phipsi_map(chain):
        out = {}
        for pp in PPBuilder().build_peptides(chain):
            for res, (phi, psi) in zip(pp, pp.get_phi_psi_list()):
                if phi is not None and psi is not None:
                    out[res.id[1]] = (round(math.degrees(phi), 1), round(math.degrees(psi), 1))
        return out

    # Reference 7KIZ A alpha2 (48-55) backbone CA coordinates for local RMSD CV
    ref_a = all_polymer_residues(m_red["A"])
    ref_core_ca = {n: get_atom(ref_a[n], "CA") for n in sorted(CORE) if n in ref_a and get_atom(ref_a[n], "CA") is not None}

    per_entry = {}
    cv_table = defaultdict(lambda: {"7KIZ": [], "5IJT": []})

    for label, model in (("7KIZ", m_red), ("5IJT", m_ox)):
        rows = []
        chains = {c.id: all_polymer_residues(c) for c in model if any(r.id[0] == " " for r in c)}
        for cid, rmap in sorted(chains.items()):
            pid = dimer_partners.get(cid)
            pmap = chains.get(pid, {})

            # Key active-site atoms (PRDX2 numbering: Pro44, Thr48, Val50, Cys51, Pro52, Thr53, Glu54, Arg127, Arg150; partner Cys172, Pro173, Trp176)
            c51_sg = get_atom(rmap.get(51), "SG")
            c51_ca = get_atom(rmap.get(51), "CA")
            t48_og1 = get_atom(rmap.get(48), "OG1")
            t48_ca = get_atom(rmap.get(48), "CA")
            p44_ca = get_atom(rmap.get(44), "CA")
            r127_cz = get_atom(rmap.get(127), "CZ")
            r127_nh1 = get_atom(rmap.get(127), "NH1")
            r127_nh2 = get_atom(rmap.get(127), "NH2")
            r127_ne = get_atom(rmap.get(127), "NE")
            r150_cz = get_atom(rmap.get(150), "CZ")
            e54_cd = get_atom(rmap.get(54), "CD")
            p_c172_sg = get_atom(pmap.get(172), "SG")
            p_c172_ca = get_atom(pmap.get(172), "CA")
            p_w176_ca = get_atom(pmap.get(176), "CA")

            r127_min_sg = min([d for d in (dist(c51_sg, r127_nh1), dist(c51_sg, r127_nh2), dist(c51_sg, r127_ne)) if d is not None], default=None)

            # Backbone H-bonds of alpha2 first turns
            hb = helix_hbonds(rmap)
            hb_48_52 = hb.get("O48-N52")
            hb_49_53 = hb.get("O49-N53")
            hb_50_54 = hb.get("O50-N54")
            hb_51_55 = hb.get("O51-N55")
            hb_52_56 = hb.get("O52-N56")
            n_intact_hb_48_52 = sum(1 for k in ("O48-N52", "O49-N53", "O50-N54", "O51-N55") if hb.get(k) is not None and hb[k] < 3.5)

            # Local Cp-turn RMSD (48-54) after core fit to 7KIZ A
            ca_map = {n: get_atom(r, "CA") for n, r in rmap.items() if get_atom(r, "CA") is not None}
            core_common = sorted(ca_map.keys() & ref_core_ca.keys() & CORE)
            sup = Superimposer()
            sup.set_atoms([ref_core_ca[n] for n in core_common], [ca_map[n] for n in core_common])
            rot, tran = sup.rotran
            cp_48_54 = [n for n in range(48, 55) if n in ca_map and n in ref_a and get_atom(ref_a[n], "CA") is not None]
            cp_delta = np.asarray([ca_map[n].coord @ rot + tran - get_atom(ref_a[n], "CA").coord for n in cp_48_54])
            cp_48_54_rmsd = round(float(np.sqrt(np.mean(np.sum(cp_delta ** 2, axis=1)))), 3)

            # Internal (alignment-free) RMSD of residues 48-55 CA to 7KIZ A 48-55 CA (like local alpha-RMSD!)
            cp_48_55 = [n for n in range(48, 56) if n in ca_map and n in ref_a and get_atom(ref_a[n], "CA") is not None]
            sup_loc = Superimposer()
            sup_loc.set_atoms([get_atom(ref_a[n], "CA") for n in cp_48_55], [ca_map[n] for n in cp_48_55])
            local_48_55_rmsd = round(float(sup_loc.rms), 3)

            # Dihedrals in 48-55
            pp = phipsi_map(model[cid])
            phi_psi_48_54 = {n: pp.get(n) for n in range(48, 55)}

            # C-tail burial check: distance from partner Cys172 CA to Thr48 CA / Pro44 CA (active site pocket)
            row = {
                "chain": cid,
                "partner": pid,
                "d_Cys51SG_Arg127CZ": dist(c51_sg, r127_cz),
                "d_Cys51SG_Arg127_minN": r127_min_sg,
                "d_Cys51SG_Thr48OG1": dist(c51_sg, t48_og1),
                "d_Cys51CA_Arg127CZ": dist(c51_ca, r127_cz),
                "d_Cys51CA_Pro44CA": dist(c51_ca, p44_ca),
                "d_Cys51CA_Thr48CA": dist(c51_ca, t48_ca),
                "d_Cys51SG_partnerCys172SG": dist(c51_sg, p_c172_sg),
                "d_Cys51CA_partnerCys172CA": dist(c51_ca, p_c172_ca),
                "d_Thr48CA_partnerCys172CA": dist(t48_ca, p_c172_ca),
                "d_Cys51CA_partnerTrp176CA": dist(c51_ca, p_w176_ca),
                "d_Arg127CZ_Arg150CZ": dist(r127_cz, r150_cz),
                "d_Glu54CD_Arg127CZ": dist(e54_cd, r127_cz),
                "alpha2_hbonds_angstrom": hb,
                "n_intact_hb_48_51_to_52_55": n_intact_hb_48_52,
                "core_fitted_cp_48_54_rmsd": cp_48_54_rmsd,
                "local_internal_48_55_ca_rmsd": local_48_55_rmsd,
                "phi_psi_48_54": phi_psi_48_54,
            }
            rows.append(row)

            # Collect candidate CVs
            for cv_name in (
                "d_Cys51SG_Arg127CZ",
                "d_Cys51SG_Arg127_minN",
                "d_Cys51SG_Thr48OG1",
                "d_Cys51CA_Arg127CZ",
                "d_Cys51CA_Pro44CA",
                "d_Cys51SG_partnerCys172SG",
                "d_Cys51CA_partnerCys172CA",
                "core_fitted_cp_48_54_rmsd",
                "local_internal_48_55_ca_rmsd",
                "n_intact_hb_48_51_to_52_55",
            ):
                if row[cv_name] is not None:
                    cv_table[cv_name][label].append(row[cv_name])
            for hbk in ("O48-N52", "O49-N53", "O50-N54", "O51-N55"):
                if hb.get(hbk) is not None:
                    cv_table[f"hbond_{hbk}"][label].append(hb[hbk])

        per_entry[label] = rows

    # Summarize CV discrimination across all 10 chains of 7KIZ vs 5IJT
    cv_summary = {}
    for cv_name, vals in cv_table.items():
        v_red = vals["7KIZ"]
        v_ox = vals["5IJT"]
        cv_summary[cv_name] = {
            "7KIZ_n": len(v_red),
            "7KIZ_mean": round(float(np.mean(v_red)), 3) if v_red else None,
            "7KIZ_range": [round(float(min(v_red)), 3), round(float(max(v_red)), 3)] if v_red else None,
            "5IJT_n": len(v_ox),
            "5IJT_mean": round(float(np.mean(v_ox)), 3) if v_ox else None,
            "5IJT_range": [round(float(min(v_ox)), 3), round(float(max(v_ox)), 3)] if v_ox else None,
            "delta_5IJT_minus_7KIZ": round(float(np.mean(v_ox) - np.mean(v_red)), 3) if (v_red and v_ox) else None,
        }

    return {"per_chain": per_entry, "cv_separation_summary": cv_summary}


def main():
    t0 = time.perf_counter()
    m_red, cif_red, p_red = load_structure("7KIZ")
    m_ox, cif_ox, p_ox = load_structure("5IJT")

    report = {
        "provenance": {
            "generated_at_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
            "script": str(Path(__file__).resolve().relative_to(PRDX2_DIR.parents[1])).replace("\\", "/"),
            "python": platform.python_version(),
            "numpy": version("numpy"),
            "biopython": version("biopython"),
            "inputs": {
                "7KIZ": {"path": "challenges/prdx2/data/7KIZ.cif.gz", "sha256": sha256_file(p_red)},
                "5IJT": {"path": "challenges/prdx2/data/5IJT.cif.gz", "sha256": sha256_file(p_ox)},
            },
        },
        "metadata": {
            "7KIZ": extract_metadata("7KIZ", cif_red, m_red),
            "5IJT": extract_metadata("5IJT", cif_ox, m_ox),
        },
        "chain_contacts_4p5A": {
            "7KIZ": chain_contact_matrix(m_red, 4.5),
            "5IJT": chain_contact_matrix(m_ox, 4.5),
        },
        "decamer_interface_removed_by_dimer_extraction": {
            "7KIZ_AB": dimer_decamer_interface_analysis(m_red, ("A", "B"), 4.5),
            "5IJT_EF": dimer_decamer_interface_analysis(m_ox, ("E", "F"), 4.5),
        },
        "core_rmsd_split_diagnosis": diagnose_5ijt_core_split(m_red, m_ox),
        "active_site_and_cv_analysis": active_site_and_cv_features(m_red, m_ox),
    }
    report["provenance"]["runtime_seconds"] = round(time.perf_counter() - t0, 3)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_path = OUT_DIR / "analysis_results.json"
    out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": "passed",
        "output": str(out_path),
        "runtime_seconds": report["provenance"]["runtime_seconds"],
        "cv_summary_keys": len(report["active_site_and_cv_analysis"]["cv_separation_summary"]),
    }, indent=2))


if __name__ == "__main__":
    main()
