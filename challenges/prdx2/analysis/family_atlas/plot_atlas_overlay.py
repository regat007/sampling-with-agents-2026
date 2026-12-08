"""2D Prx family atlas overlay: PDB homologs by Cp chemistry + PRDX2 TMD trajectories.

Reads:
  - challenges/prdx2/analysis/family_atlas/atlas.csv (built by Claude's build_atlas.py)
  - challenges/prdx2/analysis/smd/results_tmd_k100k/<state>/pull_*.csv

Produces (tracked under challenges/prdx2/analysis/family_atlas/):
  - atlas_overlay.png           (2-panel figure: 2D CV overlay + Cp-ArgI by Cp chemistry)
  - atlas_quadrant_audit.json   (per-chain and per-PDB-entry quadrant tables + flagged Q2/Q3 crystals)
  - flagged_quadrants.csv       (all crystals in Q2 "FF, Cp released" and Q3 "loop open, Cp on Arg")
"""

from __future__ import annotations

import argparse
import csv
import json
import platform
import time
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
PRDX2 = HERE.parents[1]
ATLAS_CSV = HERE / "atlas.csv"
TMD_DIR = PRDX2 / "analysis" / "smd" / "results_tmd_k100k"

O50_THR = 4.5   # A: helix a2 first-turn H-bond open threshold
ARG_THR = 6.0   # A: Cp sidechain released from ArgI threshold
SS_THR = 2.6    # A: covalent Cp-Cr' disulfide distance threshold


def safe_float(val) -> float | None:
    if val in (None, "", "None", "nan", "?"):
        return None
    try:
        x = float(val)
        return x if np.isfinite(x) else None
    except ValueError:
        return None


def classify_cp_chemistry(row: dict) -> str:
    res = (row.get("cp_resname") or "").strip().upper()
    d_cr = safe_float(row.get("cp_cr_partner_dist"))
    cr_res = (row.get("cr_resname") or "").strip().upper()
    if res in ("CYS", "CYX") and d_cr is not None and d_cr <= SS_THR and cr_res in ("CYS", "CYX", ""):
        return "disulfide"
    if res == "CYS":
        return "CYS_non_SS"
    if res == "CSO":
        return "CSO_sulfenic"
    if res == "CSD":
        return "CSD_sulfinic"
    if res == "OCS":
        return "OCS_sulfonic"
    if res in ("SER", "ALA", "THR", "VAL", "ASP", "GLU", "GLY", "PRO"):
        return "Cp_mutant_Ser_etc"
    if res in ("CME", "CSX", "CSS", "SCH", "SMC", "SNC", "SCY"):
        return "other_mod_Cys"
    return f"other_{res or 'unknown'}"


def classify_quadrant(o50: float, arg_d: float) -> str:
    open_loop = o50 > O50_THR
    released = arg_d > ARG_THR
    if not open_loop and not released:
        return "Q1_FF_locked"
    if not open_loop and released:
        return "Q2_FF_Cp_released"
    if open_loop and not released:
        return "Q3_LU_Cp_on_Arg"
    return "Q4_LU_released"


def load_tmd_paths(tmd_dir: Path) -> dict[str, list[tuple[np.ndarray, np.ndarray]]]:
    paths: dict[str, list[tuple[np.ndarray, np.ndarray]]] = {}
    for st in ("cym_hip", "soh_bbmatched", "cys_hip"):
        sdir = tmd_dir / st
        if not sdir.is_dir():
            continue
        curves = []
        for pf in sorted(sdir.glob("pull_*.csv")):
            with pf.open("r", encoding="utf-8", newline="") as h:
                rows = list(csv.DictReader(h))
            if not rows:
                continue
            chains = [c for c in ("A", "B", "E", "F") if f"{c}_O50_N54" in rows[0]]
            for c in chains:
                xs, ys = [], []
                for r in rows:
                    x = safe_float(r.get(f"{c}_O50_N54"))
                    y = safe_float(r.get(f"{c}_SG51_CZ127"))
                    if x is not None and y is not None:
                        xs.append(x)
                        ys.append(y)
                if len(xs) >= 10:
                    curves.append((np.asarray(xs), np.asarray(ys)))
        if curves:
            paths[st] = curves
    return paths


def analyze_atlas(atlas_csv: Path, tmd_dir: Path, out_dir: Path) -> dict:
    t0 = time.perf_counter()
    with atlas_csv.open("r", encoding="utf-8", newline="") as h:
        raw_rows = list(csv.DictReader(h))

    valid = []
    skipped_missing_cv = 0
    for r in raw_rows:
        if r.get("error"):
            skipped_missing_cv += 1
            continue
        o50 = safe_float(r.get("O50_N54"))
        arg_d = safe_float(r.get("cpS_argCZ"))
        if o50 is None or arg_d is None:
            skipped_missing_cv += 1
            continue
        chem = classify_cp_chemistry(r)
        quad = classify_quadrant(o50, arg_d)
        rec = {
            "pdb_id": r["pdb_id"],
            "chain": r.get("chain", ""),
            "organism": r.get("organism", "?"),
            "method": r.get("method", ""),
            "resolution": r.get("resolution", "?"),
            "identity_to_prdx2": safe_float(r.get("identity_to_prdx2")),
            "cp_resname": r.get("cp_resname", ""),
            "cp_label": r.get("cp_label", ""),
            "argI_label": r.get("argI_label", ""),
            "cp_atom_used": r.get("cp_atom_used", ""),
            "chem_category": chem,
            "quadrant": quad,
            "O50_N54": round(o50, 3),
            "O51_N55": safe_float(r.get("O51_N55")),
            "cpS_argCZ": round(arg_d, 3),
            "cp_cr_partner_dist": safe_float(r.get("cp_cr_partner_dist")),
            "local_vs_FF": safe_float(r.get("local_vs_FF")),
            "local_vs_LU": safe_float(r.get("local_vs_LU")),
            "title": (r.get("title") or "")[:140],
        }
        valid.append(rec)

    # Counts per chain and deduplicated per (pdb_id, chem_category, quadrant)
    chem_quad_chains: dict[str, dict[str, int]] = defaultdict(lambda: Counter())
    chem_quad_entries: dict[str, dict[str, set]] = defaultdict(lambda: defaultdict(set))
    quad_totals_chains = Counter()
    quad_totals_entries = defaultdict(set)

    for rec in valid:
        chem_quad_chains[rec["chem_category"]][rec["quadrant"]] += 1
        chem_quad_entries[rec["chem_category"]][rec["quadrant"]].add(rec["pdb_id"])
        quad_totals_chains[rec["quadrant"]] += 1
        quad_totals_entries[rec["quadrant"]].add(rec["pdb_id"])

    flagged_q2 = sorted([r for r in valid if r["quadrant"] == "Q2_FF_Cp_released"], key=lambda x: (-x["cpS_argCZ"], x["pdb_id"]))
    flagged_q3 = sorted([r for r in valid if r["quadrant"] == "Q3_LU_Cp_on_Arg"], key=lambda x: (-x["O50_N54"], x["pdb_id"]))

    # Deduplicated summary of flagged entries by PDB ID
    def summarize_flagged_by_pdb(items: list[dict]) -> list[dict]:
        grouped: dict[tuple[str, str], list[dict]] = defaultdict(list)
        for it in items:
            grouped[(it["pdb_id"], it["chem_category"])].append(it)
        out = []
        for (pid, chem), grp in sorted(grouped.items()):
            out.append({
                "pdb_id": pid,
                "chem_category": chem,
                "cp_resname": grp[0]["cp_resname"],
                "n_chains": len(grp),
                "chains": [g["chain"] for g in grp],
                "organism": grp[0]["organism"],
                "resolution": grp[0]["resolution"],
                "identity_to_prdx2": grp[0]["identity_to_prdx2"],
                "O50_N54_range_A": [round(min(g["O50_N54"] for g in grp), 2), round(max(g["O50_N54"] for g in grp), 2)],
                "cpS_argCZ_range_A": [round(min(g["cpS_argCZ"] for g in grp), 2), round(max(g["cpS_argCZ"] for g in grp), 2)],
                "cp_cr_dist_min_A": round(min(g["cp_cr_partner_dist"] for g in grp if g["cp_cr_partner_dist"] is not None), 2)
                if any(g["cp_cr_partner_dist"] is not None for g in grp) else None,
                "title": grp[0]["title"],
            })
        return out

    # Write flagged CSV
    out_dir.mkdir(parents=True, exist_ok=True)
    flagged_csv = out_dir / "flagged_quadrants.csv"
    f_cols = [
        "quadrant", "pdb_id", "chain", "chem_category", "cp_resname", "cp_label", "argI_label",
        "O50_N54", "cpS_argCZ", "cp_cr_partner_dist", "local_vs_FF", "local_vs_LU",
        "organism", "resolution", "identity_to_prdx2", "title",
    ]
    with flagged_csv.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=f_cols)
        w.writeheader()
        for r in flagged_q3 + flagged_q2:
            w.writerow({k: r.get(k) for k in f_cols})

    # Build publication 2-panel figure
    tmd_paths = load_tmd_paths(tmd_dir) if tmd_dir.is_dir() else {}
    fig_path = out_dir / "atlas_overlay.png"
    make_overlay_figure(valid, tmd_paths, fig_path)

    audit = {
        "provenance": {
            "generated_at_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
            "script": str(Path(__file__).resolve().relative_to(PRDX2.parents[1])).replace("\\", "/"),
            "python": platform.python_version(),
            "runtime_seconds": round(time.perf_counter() - t0, 3),
            "atlas_csv": str(atlas_csv.relative_to(PRDX2.parents[1])).replace("\\", "/"),
            "thresholds": {"O50_N54_open_A": O50_THR, "cpS_argCZ_released_A": ARG_THR, "disulfide_SS_A": SS_THR},
            "figure": str(fig_path.relative_to(PRDX2.parents[1])).replace("\\", "/"),
            "caveats": (
                "Crystal structures include mixed pH, alternate occupancies, engineered Cp->Ser/Pro mutants, "
                "and covalent adducts; chain-level counts over-represent decamers (10 chains/entry), "
                "so per-PDB-entry counts are reported alongside chain counts. "
                "Many CYS_non_SS chains in Q4 lack a resolved partner Cr (disordered C-terminal tail in oxidized/LU crystals) "
                "or have oxidized/disulfide titles with cleaved/long S...S, so CYS_non_SS in Q4 is NOT purely reduced thiolate."
            ),
        },
        "totals": {
            "raw_rows": len(raw_rows),
            "valid_chains_with_both_CVs": len(valid),
            "skipped_rows": skipped_missing_cv,
            "unique_pdb_entries": len({r["pdb_id"] for r in valid}),
            "quadrant_chains": dict(quad_totals_chains),
            "quadrant_pdb_entries": {k: len(v) for k, v in quad_totals_entries.items()},
        },
        "by_chemistry_chains": {k: dict(v) for k, v in sorted(chem_quad_chains.items())},
        "by_chemistry_pdb_entries": {
            k: {q: len(s) for q, s in sorted(qd.items())} for k, qd in sorted(chem_quad_entries.items())
        },
        "flagged_Q3_LU_Cp_on_Arg_by_pdb": summarize_flagged_by_pdb(flagged_q3),
        "flagged_Q2_FF_Cp_released_by_pdb": summarize_flagged_by_pdb(flagged_q2),
        "tmd_paths_overlaid": {k: len(v) for k, v in tmd_paths.items()},
    }
    audit_path = out_dir / "atlas_quadrant_audit.json"
    audit_path.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    return audit


def make_overlay_figure(valid: list[dict], tmd_paths: dict, out_path: Path):
    styles = {
        "CYS_non_SS":       ("#3b82f6", "o", 26, 0.55, "CYS (non-SS)"),
        "disulfide":        ("#6b7280", "s", 24, 0.50, "Disulfide (S–S ≤2.6 Å)"),
        "CSO_sulfenic":     ("#f97316", "D", 44, 0.90, "CSO (sulfenic)"),
        "CSD_sulfinic":     ("#dc2626", "^", 46, 0.90, "CSD (sulfinic, −1)"),
        "OCS_sulfonic":     ("#991b1b", "v", 46, 0.90, "OCS (sulfonic, −1)"),
        "Cp_mutant_Ser_etc": ("#10b981", "x", 26, 0.55, "Cp mutant (Ser/Ala/etc)"),
        "other_mod_Cys":    ("#a855f7", "P", 34, 0.70, "Other mod. Cys"),
    }

    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.4), dpi=180, gridspec_kw={"width_ratios": [1.55, 1.0]})

    # Quadrant shading on Panel A
    ax.axvspan(O50_THR, 14.0, ymin=0.0, ymax=1.0, color="#f8fafc", zorder=0)
    ax.axvline(O50_THR, color="#475569", ls="--", lw=1.0, zorder=1)
    ax.axhline(ARG_THR, color="#475569", ls="--", lw=1.0, zorder=1)

    # Plot crystal chains by chemistry
    for cat, (col, mk, sz, alp, lbl) in styles.items():
        pts = [r for r in valid if r["chem_category"] == cat]
        if not pts:
            continue
        xs = [r["O50_N54"] for r in pts]
        ys = [r["cpS_argCZ"] for r in pts]
        n_pdb = len({r["pdb_id"] for r in pts})
        ax.scatter(xs, ys, c=col, marker=mk, s=sz, alpha=alp, edgecolors="#111" if mk not in ("x",) else None,
                   linewidths=0.4, label=f"{lbl} ({len(pts)} ch / {n_pdb} PDB)", zorder=3)

    # Highlight human PRDX2 reference crystals 7KIZ & 5IJT + human PRDX4 CSO LU crystal 3TJJ
    for pid, star_col, lbl in (
        ("7KIZ", "#111111", "7KIZ (PRDX2 FF)"),
        ("5IJT", "#0f766e", "5IJT (PRDX2 LU S–S)"),
        ("3TJJ", "#d97706", "3TJJ (hPRDX4 CSO LU)"),
    ):
        pts = [r for r in valid if r["pdb_id"].upper() == pid]
        if pts:
            mx = float(np.mean([r["O50_N54"] for r in pts]))
            my = float(np.mean([r["cpS_argCZ"] for r in pts]))
            ax.scatter([mx], [my], marker="*", s=180, c=star_col, edgecolors="white", lw=0.8, zorder=7, label=lbl)

    # Overlay TMD pull paths (thin lines + end dots)
    tmd_cols = {"cym_hip": ("#1d4ed8", "TMD CYM (thiolate)"), "soh_bbmatched": ("#ea580c", "TMD SOH (sulfenic)"),
                "cys_hip": ("#059669", "TMD CYS (thiol)")}
    for st, curves in tmd_paths.items():
        col, lbl = tmd_cols.get(st, ("#333", st))
        for i, (xs, ys) in enumerate(curves):
            ax.plot(xs, ys, color=col, lw=1.1, alpha=0.65, label=f"{lbl} (n={len(curves)})" if i == 0 else None, zorder=5)
            ax.scatter([xs[-1]], [ys[-1]], color=col, s=28, edgecolors="white", lw=0.6, zorder=6)

    xmax = max(11.5, max((r["O50_N54"] for r in valid), default=10.5) + 0.6)
    ymax = max(14.5, max((r["cpS_argCZ"] for r in valid), default=13.5) + 0.8)
    ax.set_xlim(2.4, min(xmax, 13.5))
    ax.set_ylim(2.4, min(ymax, 16.5))
    ax.text(2.6, 2.7, "Q1: FF locked", fontsize=8, color="#334155", fontweight="bold")
    ax.text(2.6, min(ymax, 16.5) - 0.6, "Q2: FF, Cp released", fontsize=8, color="#b45309", fontweight="bold", va="top")
    ax.text(O50_THR + 0.25, 2.7, "Q3: Loop open, Cp on Arg\n(CYM TMD zone)", fontsize=8, color="#1d4ed8", fontweight="bold")
    ax.text(O50_THR + 0.25, min(ymax, 16.5) - 0.6, "Q4: Full LU, Cp released\n(SOH TMD + S–S zone)", fontsize=8, color="#c2410c", fontweight="bold", va="top")
    ax.set_xlabel("Helix α2 first-turn H-bond O50–N54, Å  (FF → LU)")
    ax.set_ylabel("Active-site Cp Sγ/Oγ – ArgI Cζ distance, Å")
    ax.set_title("A. Prx Family Crystal Atlas vs PRDX2 TMD Pull Trajectories")
    ax.legend(fontsize=6.8, loc="center right", framealpha=0.92)
    ax.grid(alpha=0.22)

    # Panel B: Cp-ArgI distance distribution by Cp chemistry (strip + median)
    cats_order = [c for c in ("CSD_sulfinic", "OCS_sulfonic", "CYS_non_SS", "Cp_mutant_Ser_etc", "CSO_sulfenic", "disulfide", "other_mod_Cys")
                  if any(r["chem_category"] == c for r in valid)]
    rng = np.random.default_rng(7)
    for i, cat in enumerate(cats_order):
        vals = np.array([r["cpS_argCZ"] for r in valid if r["chem_category"] == cat], dtype=float)
        col = styles[cat][0]
        jit = rng.uniform(-0.18, 0.18, size=len(vals))
        ax2.scatter(np.full(len(vals), i) + jit, vals, color=col, s=18, alpha=0.65, edgecolors="none")
        ax2.hlines(np.median(vals), i - 0.28, i + 0.28, color="#111", lw=2.0)
        frac_rel = np.mean(vals > ARG_THR)
        ax2.text(i, min(ymax, 16.5) - 0.35, f"{int(np.sum(vals > ARG_THR))}/{len(vals)}\n({100*frac_rel:.0f}%)",
                 ha="center", va="top", fontsize=7.0, color=col, fontweight="bold")
    ax2.axhline(ARG_THR, color="#475569", ls="--", lw=1.0)
    ax2.set_xticks(range(len(cats_order)))
    ax2.set_xticklabels([styles[c][4].split(" (")[0] for c in cats_order], rotation=28, ha="right", fontsize=8)
    ax2.set_ylim(2.4, min(ymax, 16.5))
    ax2.set_ylabel("Cp Sγ/Oγ – ArgI Cζ, Å")
    ax2.set_title("B. Cp–ArgI Release by Chemistry (chains > 6 Å)")
    ax2.grid(axis="y", alpha=0.22)

    fig.suptitle("Experimental Prx Family Atlas (PDB Homologs ≥30% ID) vs PRDX2 Steered MD", fontsize=10.5)
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def run_self_test():
    tmp_dir = HERE / "_selftest_tmp"
    tmp_dir.mkdir(exist_ok=True)
    tmp_csv = tmp_dir / "atlas.csv"
    rows = [
        {"pdb_id": "7KIZ", "chain": "A", "organism": "Homo sapiens", "method": "X-RAY", "resolution": "2.0",
         "identity_to_prdx2": "1.0", "cp_resname": "CYS", "cp_label": "CYS51", "argI_label": "ARG127",
         "O50_N54": "3.16", "O51_N55": "2.95", "cpS_argCZ": "3.86", "cp_atom_used": "SG", "cp_cr_partner_dist": "13.8", "cr_resname": "CYS", "title": "Reduced PRDX2"},
        {"pdb_id": "5IJT", "chain": "E", "organism": "Homo sapiens", "method": "X-RAY", "resolution": "2.2",
         "identity_to_prdx2": "1.0", "cp_resname": "CYS", "cp_label": "CYS51", "argI_label": "ARG127",
         "O50_N54": "8.26", "O51_N55": "6.71", "cpS_argCZ": "11.27", "cp_atom_used": "SG", "cp_cr_partner_dist": "2.09", "cr_resname": "CYS", "title": "Disulfide PRDX2"},
        {"pdb_id": "TESTQ2", "chain": "A", "organism": "Test org", "method": "X-RAY", "resolution": "1.8",
         "identity_to_prdx2": "0.5", "cp_resname": "CSO", "cp_label": "CSO51", "argI_label": "ARG127",
         "O50_N54": "3.4", "O51_N55": "3.1", "cpS_argCZ": "8.5", "cp_atom_used": "SG", "cp_cr_partner_dist": "12.0", "cr_resname": "CYS", "title": "Test Q2"},
        {"pdb_id": "TESTQ3", "chain": "A", "organism": "Test org", "method": "X-RAY", "resolution": "1.9",
         "identity_to_prdx2": "0.5", "cp_resname": "CSD", "cp_label": "CSD51", "argI_label": "ARG127",
         "O50_N54": "6.2", "O51_N55": "5.5", "cpS_argCZ": "4.1", "cp_atom_used": "SG", "cp_cr_partner_dist": "11.0", "cr_resname": "CYS", "title": "Test Q3"},
    ]
    with tmp_csv.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    audit = analyze_atlas(tmp_csv, TMD_DIR, tmp_dir)
    assert audit["totals"]["quadrant_chains"]["Q2_FF_Cp_released"] == 1
    assert audit["totals"]["quadrant_chains"]["Q3_LU_Cp_on_Arg"] == 1
    assert audit["by_chemistry_chains"]["disulfide"]["Q4_LU_released"] == 1
    assert (tmp_dir / "atlas_overlay.png").is_file()
    for p in tmp_dir.iterdir():
        p.unlink()
    tmp_dir.rmdir()
    print(json.dumps({"self_test": "passed"}))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--atlas-csv", type=Path, default=ATLAS_CSV)
    ap.add_argument("--tmd-dir", type=Path, default=TMD_DIR)
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()
    if args.self_test:
        run_self_test()
        return
    if not args.atlas_csv.is_file():
        print(f"Waiting for {args.atlas_csv} (not present yet).")
        return
    audit = analyze_atlas(args.atlas_csv, args.tmd_dir, HERE)
    tot = audit["totals"]
    print(f"Analyzed {tot['valid_chains_with_both_CVs']} chains across {tot['unique_pdb_entries']} PDB entries "
          f"in {audit['provenance']['runtime_seconds']}s -> {HERE / 'atlas_quadrant_audit.json'}")
    print("  Quadrants (chains):", tot["quadrant_chains"])
    print("  Quadrants (PDBs):  ", tot["quadrant_pdb_entries"])
    print(f"  Flagged Q3 (loop open, Cp on Arg): {len(audit['flagged_Q3_LU_Cp_on_Arg_by_pdb'])} PDB entries")
    print(f"  Flagged Q2 (FF, Cp released):      {len(audit['flagged_Q2_FF_Cp_released_by_pdb'])} PDB entries")


if __name__ == "__main__":
    main()
