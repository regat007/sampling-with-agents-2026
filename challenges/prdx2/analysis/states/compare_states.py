"""Cross-state equilibration convergence, plateau, and His83 sensitivity analysis.

Read-only on challenges/prdx2/analysis/md_equil/results/<state>/{summary.json,cv_log.csv}.
Does NOT modify any files in analysis/md_equil/.

Computes for every completed equilibration state:
  - S5 (unrestrained NPT) first-half vs second-half drift and linear slope
    for volume, potential energy, temperature, rigid-core CA RMSD, and key CVs.
  - Minimum periodic self-image CA distance across S5 (safety threshold > 22 A).
  - Side-by-side comparison table across chemical states and His83 protonation (HIP vs HID).

Outputs:
  challenges/prdx2/analysis/states/comparison_summary.json
  challenges/prdx2/analysis/states/comparison_table.csv
"""

from __future__ import annotations

import csv
import json
import platform
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

PRDX2 = Path(__file__).resolve().parents[2]
EQUIL_RESULTS = PRDX2 / "analysis" / "md_equil" / "results"
OUT_DIR = Path(__file__).resolve().parent

TRACKED_METRICS = (
    "potential_kJmol",
    "temperature_K",
    "volume_nm3",
    "core_ca_rmsd_vs_start",
)


def parse_float(val):
    if val is None or val == "":
        return None
    try:
        return float(val)
    except ValueError:
        return None


def analyze_state(state_dir: Path) -> dict | None:
    sum_path = state_dir / "summary.json"
    csv_path = state_dir / "cv_log.csv"
    if not (sum_path.is_file() and csv_path.is_file()):
        return None

    summary = json.loads(sum_path.read_text(encoding="utf-8"))
    with csv_path.open("r", encoding="utf-8", newline="") as h:
        rows = list(csv.DictReader(h))

    s5 = [r for r in rows if r.get("stage") == "S5_NPT_free"]
    if len(s5) < 10:
        return None

    mid = len(s5) // 2
    s5_h1, s5_h2 = s5[:mid], s5[mid:]
    t_ns = np.array([float(r["time_ps"]) / 1000.0 for r in s5])

    # Identify chains (e.g. A/B or E/F)
    chains = []
    for c in ("A", "B", "E", "F"):
        if f"{c}_O50_N54" in s5[0]:
            chains.append(c)

    def series(subset, col):
        vals = [parse_float(r.get(col)) for r in subset]
        return np.array([v for v in vals if v is not None], dtype=float)

    def drift_stats(col):
        v_all = series(s5, col)
        v1 = series(s5_h1, col)
        v2 = series(s5_h2, col)
        if len(v_all) < 5 or len(v1) == 0 or len(v2) == 0:
            return None
        # Linear slope across S5 (units per ns)
        if len(v_all) == len(t_ns):
            slope = float(np.polyfit(t_ns - t_ns[0], v_all, 1)[0])
        else:
            slope = None
        return {
            "s5_h1_mean": round(float(v1.mean()), 3),
            "s5_h2_mean": round(float(v2.mean()), 3),
            "s5_h2_std": round(float(v2.std(ddof=1)), 3) if len(v2) > 1 else 0.0,
            "delta_h2_minus_h1": round(float(v2.mean() - v1.mean()), 3),
            "slope_per_ns": round(slope, 3) if slope is not None else None,
        }

    # Thermodynamic & core plateau checks
    thermo = {m: drift_stats(m) for m in TRACKED_METRICS}

    # Self-image safety across all stages and across S5
    self_img_all = series(rows, "min_self_image_CA_A")
    self_img_s5 = series(s5, "min_self_image_CA_A")
    self_image_check = {
        "min_all_stages_A": round(float(self_img_all.min()), 2) if len(self_img_all) else None,
        "min_s5_A": round(float(self_img_s5.min()), 2) if len(self_img_s5) else None,
        "mean_s5_A": round(float(self_img_s5.mean()), 2) if len(self_img_s5) else None,
        "passes_22A_threshold": bool(len(self_img_s5) and self_img_s5.min() > 22.0),
    }

    # Initial vs S5-H2 volume contraction
    v0_rows = series(rows[:5], "volume_nm3")
    v_s5h2 = series(s5_h2, "volume_nm3")
    vol_change_pct = round(100.0 * (float(v_s5h2.mean()) - float(v0_rows.mean())) / float(v0_rows.mean()), 2) if (len(v0_rows) and len(v_s5h2)) else None

    # Per-chain CV summary in S5 second half
    chain_cvs = {}
    for c in chains:
        partner = [o for o in chains if o != c][0]
        cv_cols = {
            "O50_N54": f"{c}_O50_N54",
            "O51_N55": f"{c}_O51_N55",
            "CA51_CA44": f"{c}_CA51_CA44",
            "SG51_CZ127": f"{c}_SG51_CZ127",
            "SG51_OG1_48": f"{c}_SG51_OG1_48",
            "SG51_SG172p": f"{c}51_SG_{partner}172_SG",
            "CZ127_CZ150": f"{c}_CZ127_CZ150",
            "local48_55_vs_FF": f"{c}_local48_55_rmsd_vs_7KIZ",
            "local48_55_vs_LU": f"{c}_local48_55_rmsd_vs_5IJT",
            "monomer_core_rmsd": f"{c}_monomer_core_rmsd_vs_start",
            "tail165_198_rmsd": f"{c}_tail165_198_rmsd_vs_start",
        }
        chain_cvs[c] = {label: drift_stats(col) for label, col in cv_cols.items() if col in s5[0]}

    # Plateau verdict (conservative quantitative criteria for 500 ps S5)
    vol_drift = abs(thermo["volume_nm3"]["delta_h2_minus_h1"]) / thermo["volume_nm3"]["s5_h2_mean"]
    core_drift = abs(thermo["core_ca_rmsd_vs_start"]["delta_h2_minus_h1"])
    plateau_flags = {
        "volume_h2_vs_h1_rel_lt_0p5pct": bool(vol_drift < 0.005),
        "core_rmsd_h2_vs_h1_lt_0p15A": bool(core_drift < 0.15),
        "temp_within_2K_of_300K": bool(abs(thermo["temperature_K"]["s5_h2_mean"] - 300.0) < 2.0),
        "self_image_gt_22A": self_image_check["passes_22A_threshold"],
    }

    prep_rec = summary.get("preparation_record", {})
    his_vars = prep_rec.get("histidine_variants", {})
    his83 = his_vars.get("A:83") or ("HIP" if state_dir.name == "reduced" else ("unknown" if state_dir.name == "disulfide" else "unknown"))

    return {
        "state": state_dir.name,
        "model_inputs": summary.get("model_inputs"),
        "his83_state": his83,
        "total_ps": summary.get("total_ps"),
        "wall_s_total": summary.get("wall_s_total"),
        "seed_integrator": summary.get("seed_integrator"),
        "volume_change_initial_to_s5h2_pct": vol_change_pct,
        "thermo_s5": thermo,
        "self_image_check": self_image_check,
        "plateau_flags": plateau_flags,
        "all_equil_checks_passed": all(plateau_flags.values()),
        "chains": chain_cvs,
    }


def main():
    t0 = time.perf_counter()
    states = {}
    for sub in sorted(EQUIL_RESULTS.iterdir()):
        if not sub.is_dir():
            continue
        res = analyze_state(sub)
        if res is not None:
            states[sub.name] = res

    # Flat CSV (one row per state x chain)
    csv_path = OUT_DIR / "comparison_table.csv"
    fields = [
        "state", "his83_state", "chain", "all_equil_checks_passed",
        "vol_s5h2_nm3", "vol_change_pct", "core_rmsd_s5h2_A", "min_self_image_s5_A",
        "O50_N54_A", "O51_N55_A", "CA51_CA44_A", "SG51_CZ127_A", "SG51_OG1_48_A",
        "SG51_SG172p_A", "CZ127_CZ150_A", "local48_55_vs_FF_A", "local48_55_vs_LU_A",
        "monomer_core_rmsd_A", "tail165_198_rmsd_A",
    ]
    with csv_path.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=fields)
        w.writeheader()
        for st_name, st in states.items():
            for cid, cdict in st["chains"].items():
                def val(k):
                    d = cdict.get(k)
                    return d["s5_h2_mean"] if d else None
                w.writerow({
                    "state": st_name,
                    "his83_state": st["his83_state"],
                    "chain": cid,
                    "all_equil_checks_passed": st["all_equil_checks_passed"],
                    "vol_s5h2_nm3": st["thermo_s5"]["volume_nm3"]["s5_h2_mean"],
                    "vol_change_pct": st["volume_change_initial_to_s5h2_pct"],
                    "core_rmsd_s5h2_A": st["thermo_s5"]["core_ca_rmsd_vs_start"]["s5_h2_mean"],
                    "min_self_image_s5_A": st["self_image_check"]["min_s5_A"],
                    "O50_N54_A": val("O50_N54"),
                    "O51_N55_A": val("O51_N55"),
                    "CA51_CA44_A": val("CA51_CA44"),
                    "SG51_CZ127_A": val("SG51_CZ127"),
                    "SG51_OG1_48_A": val("SG51_OG1_48"),
                    "SG51_SG172p_A": val("SG51_SG172p"),
                    "CZ127_CZ150_A": val("CZ127_CZ150"),
                    "local48_55_vs_FF_A": val("local48_55_vs_FF"),
                    "local48_55_vs_LU_A": val("local48_55_vs_LU"),
                    "monomer_core_rmsd_A": val("monomer_core_rmsd"),
                    "tail165_198_rmsd_A": val("tail165_198_rmsd"),
                })

    out = {
        "provenance": {
            "generated_at_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
            "script": str(Path(__file__).resolve().relative_to(PRDX2.parents[1])).replace("\\", "/"),
            "python": platform.python_version(),
            "runtime_seconds": round(time.perf_counter() - t0, 3),
            "states_analyzed": sorted(states.keys()),
        },
        "states": states,
    }
    json_path = OUT_DIR / "comparison_summary.json"
    json_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Analyzed {len(states)} states ({sorted(states)}) in {out['provenance']['runtime_seconds']}s -> {csv_path}")
    for st_name, st in states.items():
        print(f"  {st_name:14s} | His83={st['his83_state']:3s} | checks={st['all_equil_checks_passed']} | "
              f"V={st['thermo_s5']['volume_nm3']['s5_h2_mean']:.1f} ({st['volume_change_initial_to_s5h2_pct']:+.1f}%) | "
              f"core={st['thermo_s5']['core_ca_rmsd_vs_start']['s5_h2_mean']:.2f} A "
              f"(dH2-H1={st['thermo_s5']['core_ca_rmsd_vs_start']['delta_h2_minus_h1']:+.2f}) | "
              f"selfImgMin={st['self_image_check']['min_s5_A']} A")


if __name__ == "__main__":
    main()
