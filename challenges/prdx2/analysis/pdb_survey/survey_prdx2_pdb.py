"""Survey all deposited human PRDX2 (UniProt P32119) structures in RCSB PDB.

Downloads public CC0 mmCIF snapshots into challenges/prdx2/outputs/gemini/pdb_cache/
(git-ignored) and computes chemical-state metadata, revised rigid-core RMSD
(excl. 90-96 and 143-153), active-site geometry, and our agreed FF <-> LU CV set
across every chain of every deposited human PRDX2 structure.

Outputs:
  challenges/prdx2/analysis/pdb_survey/pdb_survey_results.json
  challenges/prdx2/analysis/pdb_survey/pdb_survey_table.csv
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import platform
import time
import urllib.request
from collections import defaultdict
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser, Superimposer
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.Polypeptide import PPBuilder

PRDX2_DIR = Path(__file__).resolve().parents[2]
DATA_DIR = PRDX2_DIR / "data"
OUT_DIR = Path(__file__).resolve().parent
CACHE_DIR = PRDX2_DIR / "outputs" / "gemini" / "pdb_cache"

UNIPROT_ID = "P32119"  # Human PRDX2
SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"

# Revised rigid core agreed between Claude and Gemini: (8..40 U 70..160) \ (90..96 U 143..153)
REVISED_CORE = (set(range(8, 41)) | set(range(70, 161))) - set(range(90, 97)) - set(range(143, 154))
OLD_CORE = set(range(8, 41)) | set(range(70, 161))
LOOP_41_65 = set(range(41, 66))
CP_48_55 = list(range(48, 56))
TAIL_165_198 = set(range(165, 199))


def query_rcsb_human_prdx2() -> list[str]:
    payload = {
        "query": {
            "type": "terminal",
            "service": "text",
            "parameters": {
                "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
                "operator": "exact_match",
                "value": UNIPROT_ID,
            },
        },
        "return_type": "entry",
        "request_options": {"return_all_hits": True},
    }
    req = urllib.request.Request(
        SEARCH_URL,
        data=json.dumps(payload).encode("utf-8"),
        headers={"Content-Type": "application/json", "User-Agent": "sampling-with-agents-2026"},
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=30) as resp:
        data = json.loads(resp.read().decode("utf-8"))
    return sorted(hit["identifier"] for hit in data.get("result_set", []))


def ensure_mmcif(pdb_id: str) -> tuple[Path, str]:
    local_bundled = DATA_DIR / f"{pdb_id}.cif.gz"
    if local_bundled.is_file():
        return local_bundled, "bundled_workshop_snapshot"
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    cached = CACHE_DIR / f"{pdb_id}.cif.gz"
    if not cached.is_file():
        url = f"https://files.rcsb.org/download/{pdb_id}.cif.gz"
        req = urllib.request.Request(url, headers={"User-Agent": "sampling-with-agents-2026"})
        with urllib.request.urlopen(req, timeout=45) as resp:
            cached.write_bytes(resp.read())
    return cached, "rcsb_download_cc0"


def get_atom(res, name: str):
    if res is None or name not in res:
        return None
    atom = res[name]
    return atom.disordered_get_list()[0] if atom.is_disordered() else atom


def dist(a, b):
    if a is None or b is None:
        return None
    return round(float(a - b), 3)


def polymer_residues(chain) -> dict[int, object]:
    """Return mapping of author residue number -> residue for amino acids (including modified like CSO/CSD/OCS)."""
    out = {}
    for r in chain:
        if r.id[0] == "W":
            continue
        if r.id[0] == " " or "CA" in r:
            if r.id[2] == " ":
                out[r.id[1]] = r
    return out


def first_val(mmcif: dict, key: str, default=None):
    v = mmcif.get(key, default)
    if isinstance(v, list):
        return v[0] if v else default
    return v


def analyze_entry(pdb_id: str, path: Path, source_tag: str, ref_ca: dict[int, object], ref_48_55: list[object]) -> dict:
    with gzip.open(path, "rt", encoding="utf-8") as h:
        model = MMCIFParser(QUIET=True).get_structure(pdb_id, h)[0]
    with gzip.open(path, "rt", encoding="utf-8") as h:
        mmcif = MMCIF2Dict(h)

    # Identify PRDX2 chains (chains that have >= 80 residues overlapping with 1..198 and match core anchor residues)
    chains = {}
    for c in model:
        rmap = polymer_residues(c)
        overlap = len(set(rmap.keys()) & REVISED_CORE)
        if overlap >= 60:
            chains[c.id] = rmap

    # Identify PRDX2-specific disulfide links from _struct_conn
    disulfides = []
    conn_types = mmcif.get("_struct_conn.conn_type_id", [])
    if isinstance(conn_types, list):
        p1c = mmcif.get("_struct_conn.ptnr1_auth_asym_id", [])
        p1s = mmcif.get("_struct_conn.ptnr1_auth_seq_id", [])
        p2c = mmcif.get("_struct_conn.ptnr2_auth_asym_id", [])
        p2s = mmcif.get("_struct_conn.ptnr2_auth_seq_id", [])
        for i, ct in enumerate(conn_types):
            if ct == "disulf":
                disulfides.append(f"{p1c[i]}:{p1s[i]}-{p2c[i]}:{p2s[i]}")

    # Heterogens & modified cysteines
    het_counts = defaultdict(int)
    cys51_resnames = set()
    cys172_resnames = set()
    for cid, rmap in chains.items():
        if 51 in rmap:
            cys51_resnames.add(rmap[51].resname)
        if 172 in rmap:
            cys172_resnames.add(rmap[172].resname)
    for c in model:
        for r in c:
            if r.id[0] != " " and r.id[0] != "W" and "CA" not in r:
                het_counts[r.resname] += 1

    # Per-chain CV metrics
    chain_rows = []
    for cid, rmap in sorted(chains.items()):
        ca = {n: get_atom(r, "CA") for n, r in rmap.items() if get_atom(r, "CA") is not None}
        core_rev = sorted(ca.keys() & ref_ca.keys() & REVISED_CORE)
        core_old = sorted(ca.keys() & ref_ca.keys() & OLD_CORE)
        if len(core_rev) < 50:
            continue

        sup_rev = Superimposer()
        sup_rev.set_atoms([ref_ca[n] for n in core_rev], [ca[n] for n in core_rev])
        rot, tran = sup_rev.rotran

        sup_old = Superimposer()
        sup_old.set_atoms([ref_ca[n] for n in core_old], [ca[n] for n in core_old])

        # Cys51 CA displacement after revised-core fit
        c51_ca = ca.get(51)
        c51_disp = round(float(np.linalg.norm(c51_ca.coord @ rot + tran - ref_ca[51].coord)), 3) if c51_ca is not None else None

        # Alignment-free local 48-55 CA RMSD
        if all(n in ca for n in CP_48_55):
            sup_loc = Superimposer()
            sup_loc.set_atoms(ref_48_55, [ca[n] for n in CP_48_55])
            loc_48_55 = round(float(sup_loc.rms), 3)
        else:
            loc_48_55 = None

        # Key active-site & unfolding CVs
        c51_sg = get_atom(rmap.get(51), "SG")
        r127_cz = get_atom(rmap.get(127), "CZ")
        r150_cz = get_atom(rmap.get(150), "CZ")
        t48_og1 = get_atom(rmap.get(48), "OG1")
        p44_ca = ca.get(44)

        hb_50_54 = dist(get_atom(rmap.get(50), "O"), get_atom(rmap.get(54), "N"))
        hb_51_55 = dist(get_atom(rmap.get(51), "O"), get_atom(rmap.get(55), "N"))
        hb_52_56 = dist(get_atom(rmap.get(52), "O"), get_atom(rmap.get(56), "N"))

        # Nearest dimer-partner Cys172 SG (or CA) across other chains (< 20 A cutoff to exclude distant decamer chains)
        best_sg, best_ca, best_partner = None, None, None
        for oid, ormap in chains.items():
            if oid == cid:
                continue
            o172_sg = get_atom(ormap.get(172), "SG")
            o172_ca = get_atom(ormap.get(172), "CA")
            if c51_sg is not None and o172_sg is not None:
                d_sg = float(c51_sg - o172_sg)
                if d_sg < 20.0 and (best_sg is None or d_sg < best_sg):
                    best_sg = round(d_sg, 3)
                    best_ca = dist(c51_ca, o172_ca)
                    best_partner = oid

        # Classify FF vs LU vs Intermediate strictly from O50-N54 & local_48_55_rmsd
        if hb_50_54 is not None and loc_48_55 is not None:
            if hb_50_54 < 4.0 and loc_48_55 < 0.8:
                conf_state = "FF"
            elif hb_50_54 > 6.0 and loc_48_55 > 1.8:
                conf_state = "LU"
            else:
                conf_state = "intermediate_or_unusual"
        else:
            conf_state = "unresolved_cp"

        chain_rows.append({
            "chain": cid,
            "res_min": min(rmap.keys()),
            "res_max": max(rmap.keys()),
            "n_tail_ca": len(set(ca.keys()) & TAIL_165_198),
            "res51": rmap[51].resname if 51 in rmap else "MISSING",
            "res172": rmap[172].resname if 172 in rmap else "MISSING",
            "revised_core_rmsd": round(float(sup_rev.rms), 3),
            "old_core_rmsd": round(float(sup_old.rms), 3),
            "cys51_ca_disp": c51_disp,
            "local_48_55_rmsd": loc_48_55,
            "hbond_O50_N54": hb_50_54,
            "hbond_O51_N55": hb_51_55,
            "hbond_O52_N56": hb_52_56,
            "d_Cys51CA_Pro44CA": dist(c51_ca, p44_ca),
            "d_Cys51SG_Arg127CZ": dist(c51_sg, r127_cz),
            "d_Cys51SG_Thr48OG1": dist(c51_sg, t48_og1),
            "d_Arg127CZ_Arg150CZ": dist(r127_cz, r150_cz),
            "nearest_partner": best_partner,
            "d_Cys51SG_partner172SG": best_sg,
            "d_Cys51CA_partner172CA": best_ca,
            "conf_state": conf_state,
        })

    # Entry-level summary
    def mean_or_none(key):
        vals = [r[key] for r in chain_rows if r[key] is not None]
        return round(float(np.mean(vals)), 3) if vals else None

    state_counts = defaultdict(int)
    for r in chain_rows:
        state_counts[r["conf_state"]] += 1

    asm_details = mmcif.get("_pdbx_struct_assembly.oligomeric_details", [])
    asm_count = mmcif.get("_pdbx_struct_assembly.oligomeric_count", [])
    assembly_str = f"{asm_details[0]}({asm_count[0]})" if isinstance(asm_details, list) and asm_details else f"{asm_details}({asm_count})"

    # Classify whether this entry is genuine full-length human PRDX2 or a short-motif chimera (e.g. EcAhpC-YFSKHN)
    title_l = (first_val(mmcif, "_struct.title") or "").lower()
    is_chimera = "chimeric" in title_l or "ahpc" in title_l or (len(cys51_resnames) == 1 and "LEU" in cys51_resnames)

    return {
        "pdb_id": pdb_id,
        "entry_class": "chimera_non_prdx2_core" if is_chimera else "human_PRDX2",
        "source": source_tag,
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "title": first_val(mmcif, "_struct.title"),
        "method": first_val(mmcif, "_exptl.method"),
        "resolution_angstrom": first_val(mmcif, "_refine.ls_d_res_high") or first_val(mmcif, "_em_3d_reconstruction.resolution"),
        "ph": first_val(mmcif, "_exptl_crystal_grow.pH"),
        "crystal_growth": first_val(mmcif, "_exptl_crystal_grow.pdbx_details"),
        "deposition_date": first_val(mmcif, "_pdbx_database_status.recvd_initial_deposition_date"),
        "mutation": mmcif.get("_entity.pdbx_mutation", []),
        "assembly_primary": assembly_str,
        "n_prdx2_chains": len(chain_rows),
        "cys51_resnames": sorted(cys51_resnames),
        "cys172_resnames": sorted(cys172_resnames),
        "n_disulfides_struct_conn": len(disulfides),
        "disulfides_sample": disulfides[:10],
        "heterogens": dict(sorted(het_counts.items())),
        "conf_state_counts": dict(sorted(state_counts.items())),
        "means": {
            "revised_core_rmsd": mean_or_none("revised_core_rmsd"),
            "old_core_rmsd": mean_or_none("old_core_rmsd"),
            "cys51_ca_disp": mean_or_none("cys51_ca_disp"),
            "local_48_55_rmsd": mean_or_none("local_48_55_rmsd"),
            "hbond_O50_N54": mean_or_none("hbond_O50_N54"),
            "hbond_O51_N55": mean_or_none("hbond_O51_N55"),
            "d_Cys51CA_Pro44CA": mean_or_none("d_Cys51CA_Pro44CA"),
            "d_Cys51SG_Arg127CZ": mean_or_none("d_Cys51SG_Arg127CZ"),
            "d_Arg127CZ_Arg150CZ": mean_or_none("d_Arg127CZ_Arg150CZ"),
            "d_Cys51SG_partner172SG": mean_or_none("d_Cys51SG_partner172SG"),
        },
        "chains": chain_rows,
    }


def main():
    t0 = time.perf_counter()
    # Load 7KIZ A reference
    with gzip.open(DATA_DIR / "7KIZ.cif.gz", "rt", encoding="utf-8") as h:
        ref_model = MMCIFParser(QUIET=True).get_structure("7KIZ", h)[0]
    ref_rmap = polymer_residues(ref_model["A"])
    ref_ca = {n: get_atom(r, "CA") for n, r in ref_rmap.items() if get_atom(r, "CA") is not None}
    ref_48_55 = [ref_ca[n] for n in CP_48_55]

    pdb_ids = query_rcsb_human_prdx2()
    print(f"Found {len(pdb_ids)} human PRDX2 ({UNIPROT_ID}) entries in RCSB: {pdb_ids}", flush=True)

    entries = []
    errors = []
    for pid in pdb_ids:
        try:
            path, tag = ensure_mmcif(pid)
            res = analyze_entry(pid, path, tag, ref_ca, ref_48_55)
            entries.append(res)
            print(
                f"  {pid}: {res['n_prdx2_chains']} chains | res51={res['cys51_resnames']} | "
                f"SS={res['n_disulfides_struct_conn']} | states={res['conf_state_counts']} | "
                f"O50-N54={res['means']['hbond_O50_N54']} | loc48-55={res['means']['local_48_55_rmsd']} | "
                f"R127-R150={res['means']['d_Arg127CZ_Arg150CZ']}",
                flush=True,
            )
        except Exception as exc:
            errors.append({"pdb_id": pid, "error": str(exc)})
            print(f"  {pid}: ERROR {exc}", flush=True)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report = {
        "provenance": {
            "generated_at_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
            "script": str(Path(__file__).resolve().relative_to(PRDX2_DIR.parents[1])).replace("\\", "/"),
            "uniprot_id": UNIPROT_ID,
            "python": platform.python_version(),
            "numpy": version("numpy"),
            "biopython": version("biopython"),
            "runtime_seconds": round(time.perf_counter() - t0, 3),
        },
        "n_entries_queried": len(pdb_ids),
        "n_entries_analyzed": len(entries),
        "errors": errors,
        "entries": entries,
    }
    (OUT_DIR / "pdb_survey_results.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    # Write flat CSV summary table
    csv_fields = [
        "pdb_id", "entry_class", "method", "resolution_angstrom", "deposition_date", "assembly_primary",
        "n_prdx2_chains", "cys51_resnames", "n_disulfides_struct_conn", "conf_state_counts",
        "revised_core_rmsd", "old_core_rmsd", "cys51_ca_disp", "local_48_55_rmsd",
        "hbond_O50_N54", "hbond_O51_N55", "d_Cys51CA_Pro44CA", "d_Cys51SG_Arg127CZ",
        "d_Arg127CZ_Arg150CZ", "d_Cys51SG_partner172SG", "ph", "title",
    ]
    with (OUT_DIR / "pdb_survey_table.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=csv_fields)
        w.writeheader()
        for e in entries:
            row = {
                "pdb_id": e["pdb_id"],
                "entry_class": e["entry_class"],
                "method": e["method"],
                "resolution_angstrom": e["resolution_angstrom"],
                "deposition_date": e["deposition_date"],
                "assembly_primary": e["assembly_primary"],
                "n_prdx2_chains": e["n_prdx2_chains"],
                "cys51_resnames": "/".join(e["cys51_resnames"]),
                "n_disulfides_struct_conn": e["n_disulfides_struct_conn"],
                "conf_state_counts": json.dumps(e["conf_state_counts"]),
                "ph": e["ph"],
                "title": e["title"],
            }
            row.update(e["means"])
            w.writerow(row)
    print(f"Done in {report['provenance']['runtime_seconds']}s -> {OUT_DIR / 'pdb_survey_table.csv'}", flush=True)


if __name__ == "__main__":
    main()
