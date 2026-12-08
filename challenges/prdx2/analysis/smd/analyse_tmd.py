"""Analysis of steered Targeted MD (TMD) driving residues 48-55 CA toward 5IJT LU positions.

Read-only on challenges/prdx2/analysis/smd/results_tmd/<state>/pull_NN.csv and run.json.
Note: R0 decreases linearly from ~0.25 nm (FF) down to 0.03 nm (LU target) over 150 ps
(speed ~1.5 nm/ns, k = 20000 kJ/mol/nm^2, core CA restrained at 500 kJ/mol/nm^2).

Computes per state (10 curves = 5 pulls x 2 chains):
  1. Work W(R0) vs R0 (mean +/- bootstrap SE over 10 curves AND dimer-clustered SE over 5 pulls):
       - Both Claude's logged W_X AND exact discrete Jarzynski step work W_exact
         reconstructed from (R0_X, R_X) via DeltaW = 0.5*k*[(R_b - R0_{b+1})^2 - (R_b - R0_b)^2].
       - Aligned work DeltaW(R0 = 0.22 -> R0) so slight R_start variations do not confound states.
       - Summary at R0 = 0.10 nm (1.0 A), R0 = 0.05 nm (0.5 A), and final R0 = 0.03 nm (0.3 A).
  2. Non-equilibrium free-energy estimators (EXPLICITLY LABELLED BIASED at ~1.5 nm/ns):
       - Jarzynski equality + effective sample size N_eff
       - 2nd-order cumulant + dissipated work W_diss
  3. Order of active-site contact breaking (higher R0 = breaks EARLIER along FF -> LU pull):
       - O50-N54 > 4.5 A, O51-N55 > 4.5 A, SG51-CZ127 > 6.0 A, SG51-OG1_48 > 5.0 A, CZ127-CZ150 > 8.0 A
       - Final LU-likeness at R0 = 0.03 nm (local 48-55 vs 5IJT, O50-N54, O51-N55, SG51-CZ127,
         SG51-OG1_48, SG51-SG172', CZ127-CZ150).
  4. Publication-ready figure for Report 02: challenges/prdx2/analysis/smd/figures/tmd_summary.png.

Outputs (tracked under challenges/prdx2/analysis/smd/):
  tmd_summary.json
  tmd_curves_table.csv
  figures/tmd_summary.png
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import platform
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    HAS_MPL = True
except ImportError:
    HAS_MPL = False

PRDX2 = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results_tmd_k100k"
FIG_DIR = HERE / "figures"

KB_T = 0.00831446261815324 * 300.0  # 2.4943388 kJ/mol at 300 K
R0_ALIGN = 0.22                     # nm (2.2 A) common FF-side start for aligned work
# Descending R0 grid from 0.22 nm down to 0.03 nm
R0_GRID_DESC = np.linspace(0.22, 0.03, 96)

THRESHOLDS = {
    "O50_N54_gt_4p5A": ("{c}_O50_N54", 4.5),
    "O51_N55_gt_4p5A": ("{c}_O51_N55", 4.5),
    "SG51_CZ127_gt_6A": ("{c}_SG51_CZ127", 6.0),
    "SG51_CB127_gt_9p5A": ("{c}_SG51_CB127", 9.5),
    "SG51_OG1_48_gt_5A": ("{c}_SG51_OG1_48", 5.0),
    "CZ127_CZ150_gt_8A": ("{c}_CZ127_CZ150", 8.0),
}


def exact_step_work(r0: np.ndarray, r: np.ndarray, k: float) -> np.ndarray:
    """Exact Jarzynski step work for R0[b] -> R0[b+1] at fixed R[b] (valid for any direction of dR0)."""
    w = np.zeros_like(r0, dtype=float)
    dw = 0.5 * k * ((r[:-1] - r0[1:]) ** 2 - (r[:-1] - r0[:-1]) ** 2)
    w[1:] = np.cumsum(dw)
    return w


def interp_descending(x_query: np.ndarray, x_desc: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Interpolate y(x_desc) onto x_query where x_desc is monotonically decreasing."""
    return np.interp(x_query, x_desc[::-1], y[::-1], left=np.nan, right=np.nan)


def jarzynski_and_cumulant(work_vals: list[float]) -> dict:
    w = np.asarray(work_vals, dtype=float)
    n = len(w)
    if n == 0:
        return {}
    mean_w = float(w.mean())
    var_w = float(w.var(ddof=1)) if n > 1 else 0.0
    se_w = float(math.sqrt(var_w / n)) if n > 1 else 0.0

    x = -w / KB_T
    xmax = float(np.max(x))
    weights = np.exp(x - xmax)
    df_jarz = -KB_T * (xmax + math.log(float(np.mean(weights))))
    n_eff = float((weights.sum() ** 2) / np.sum(weights ** 2))
    w_diss_cum2 = 0.5 * var_w / KB_T
    df_cum2 = mean_w - w_diss_cum2

    return {
        "n_curves": n,
        "mean_W_kJmol": round(mean_w, 2),
        "se_W_kJmol": round(se_w, 2),
        "std_W_kJmol": round(math.sqrt(var_w), 2),
        "min_W_kJmol": round(float(w.min()), 2),
        "max_W_kJmol": round(float(w.max()), 2),
        "deltaF_jarzynski_biased_kJmol": round(df_jarz, 2),
        "deltaF_cumulant2_biased_kJmol": round(df_cum2, 2),
        "dissipated_work_cum2_kJmol": round(w_diss_cum2, 2),
        "jarzynski_N_eff": round(n_eff, 2),
        "bias_warning": "Non-equilibrium upper-bound estimate at ~1.5 nm/ns; biased when W_diss >> kBT or N_eff ~ 1.",
    }


def bootstrap_curve_band(curves: np.ndarray, pull_ids: np.ndarray, n_boot: int = 2000, seed: int = 20261208):
    rng = np.random.default_rng(seed)
    n = len(curves)
    valid_cols = np.sum(~np.isnan(curves), axis=0) > 0
    mean = np.full(curves.shape[1], np.nan)
    se_curve = np.full(curves.shape[1], np.nan)
    se_cluster = np.full(curves.shape[1], np.nan)
    if not np.any(valid_cols):
        return mean, se_curve, se_cluster
    sub = curves[:, valid_cols]
    mean[valid_cols] = np.nanmean(sub, axis=0)
    if n < 2:
        se_curve[valid_cols] = 0.0
        se_cluster[valid_cols] = 0.0
        return mean, se_curve, se_cluster

    idx = rng.integers(0, n, size=(n_boot, n))
    se_curve[valid_cols] = np.nanstd(np.nanmean(sub[idx], axis=1), axis=0, ddof=1)

    unique_pulls = np.unique(pull_ids)
    npulls = len(unique_pulls)
    if npulls >= 2:
        groups = [sub[pull_ids == pid] for pid in unique_pulls]
        cl_means = np.empty((n_boot, sub.shape[1]))
        for b in range(n_boot):
            pick = rng.integers(0, npulls, size=npulls)
            cl_means[b] = np.nanmean(np.vstack([groups[i] for i in pick]), axis=0)
        se_cluster[valid_cols] = np.nanstd(cl_means, axis=0, ddof=1)
    else:
        se_cluster[valid_cols] = se_curve[valid_cols]
    return mean, se_curve, se_cluster


def analyze_state(state_dir: Path) -> dict | None:
    pull_files = sorted(state_dir.glob("pull_*.csv"))
    if not pull_files:
        return None
    run_meta = json.loads((state_dir / "run.json").read_text(encoding="utf-8")) if (state_dir / "run.json").is_file() else {}
    if "k_kJmol_nm2" in run_meta:
        k_tmd = float(run_meta["k_kJmol_nm2"])
    else:
        # Infer k directly from pull_00.csv logged dW = -k * (R - R0) * dR0 (robust while run.json is pending)
        with pull_files[0].open("r", encoding="utf-8", newline="") as h:
            r0_rows = list(csv.DictReader(h))
        c0 = next(c for c in ("A", "B", "E", "F") if f"R0_{c}" in r0_rows[0])
        r0_arr = np.array([float(r[f"R0_{c0}"]) for r in r0_rows])
        r_arr = np.array([float(r[f"R_{c0}"]) for r in r0_rows])
        w_arr = np.array([float(r[f"W_{c0}"]) for r in r0_rows])
        denom = -np.sum((r_arr[1:] - r0_arr[1:]) * np.diff(r0_arr))
        k_tmd = round(float(w_arr[-1] / denom), 1) if abs(denom) > 1e-12 else 100000.0

    curves_record = []
    w_ex_grid, w_al_grid = [], []
    pull_ids = []

    for pf in pull_files:
        pull_num = int(pf.stem.split("_")[1])
        with pf.open("r", encoding="utf-8", newline="") as h:
            rows = list(csv.DictReader(h))
        if len(rows) < 20:
            continue

        chains = [c for c in ("A", "B", "E", "F") if f"R0_{c}" in rows[0]]
        for c in chains:
            r0 = np.array([float(r[f"R0_{c}"]) for r in rows])
            r_val = np.array([float(r[f"R_{c}"]) for r in rows])
            w_log = np.array([float(r[f"W_{c}"]) for r in rows])
            w_ex = exact_step_work(r0, r_val, k_tmd)

            we_g = interp_descending(R0_GRID_DESC, r0, w_ex)
            w_align = float(interp_descending(np.array([R0_ALIGN]), r0, w_ex)[0])
            if math.isnan(w_align):
                w_align = float(w_ex[0])
            wa_g = we_g - w_align

            w_ex_grid.append(we_g)
            w_al_grid.append(wa_g)
            pull_ids.append(pull_num)

            # Contact breaking (note: rows are ordered in time, so R0 decreases monotonically!)
            cv_rows = [row for row in rows if row.get(f"{c}_O50_N54") not in (None, "")]
            r0_cv = np.array([float(row[f"R0_{c}"]) for row in cv_rows])
            breaks = {}
            for bname, (tmpl, thr) in THRESHOLDS.items():
                col = tmpl.format(c=c)
                if cv_rows and col in cv_rows[0]:
                    vals = np.array([float(row[col]) for row in cv_rows])
                    hits = np.where(vals > thr)[0]
                    breaks[bname] = round(float(r0_cv[hits[0]]), 4) if len(hits) else None
                else:
                    breaks[bname] = None

            # Final state metrics (last logged CV row, R0 ~ 0.03 nm)
            end_state = {}
            if cv_rows:
                last = cv_rows[-1]
                partner = [o for o in chains if o != c][0]
                for key_in, key_out in (
                    (f"{c}_local48_55_rmsd_vs_5IJT", "local48_55_vs_LU_A"),
                    (f"{c}_local48_55_rmsd_vs_7KIZ", "local48_55_vs_FF_A"),
                    (f"{c}_O50_N54", "O50_N54_A"),
                    (f"{c}_O51_N55", "O51_N55_A"),
                    (f"{c}_CA51_CA44", "CA51_CA44_A"),
                    (f"{c}_SG51_CZ127", "SG51_CZ127_A"),
                    (f"{c}_SG51_CB127", "SG51_CB127_A"),
                    (f"{c}_SG51_OG1_48", "SG51_OG1_48_A"),
                    (f"{c}51_SG_{partner}172_SG", "SG51_SG172p_A"),
                    (f"{c}_CZ127_CZ150", "CZ127_CZ150_A"),
                ):
                    if key_in in last and last[key_in] not in (None, ""):
                        end_state[key_out] = round(float(last[key_in]), 3)

            def val_at(arr, r0_target):
                v = float(interp_descending(np.array([r0_target]), r0, arr)[0])
                return round(float(arr[-1]) if math.isnan(v) else v, 2)

            spring_end = 0.5 * k_tmd * ((float(r_val[-1]) - float(r0[-1])) ** 2)
            curves_record.append({
                "state": state_dir.name,
                "pull": pull_num,
                "chain": c,
                "R_start_nm": round(float(r0[0]), 4),
                "R_end_nm": round(float(r0[-1]), 4),
                "R_actual_end_nm": round(float(r_val[-1]), 4),
                "spring_lag_end_A": round(10.0 * (float(r_val[-1]) - float(r0[-1])), 2),
                "spring_energy_end_kJ": round(spring_end, 2),
                "W_logged_final_kJ": round(float(w_log[-1]), 2),
                "W_exact_final_kJ": round(float(w_ex[-1]), 2),
                "W_minus_spring_end_kJ": round(float(w_ex[-1]) - spring_end, 2),
                "W_exact_at_0p05nm_kJ": val_at(w_ex, 0.05),
                "W_aligned_0p22_to_0p05nm_kJ": round(val_at(w_ex, 0.05) - w_align, 2),
                "W_aligned_0p22_to_final_kJ": round(float(w_ex[-1]) - w_align, 2),
                "breaks_R0_nm": breaks,
                "end_state_LU_check": end_state,
            })

    if not curves_record:
        return None

    w_ex_arr = np.vstack(w_ex_grid)
    w_al_arr = np.vstack(w_al_grid)
    pid_arr = np.array(pull_ids)

    mean_ex, se_ex_curve, se_ex_cluster = bootstrap_curve_band(w_ex_arr, pid_arr)
    mean_al, se_al_curve, se_al_cluster = bootstrap_curve_band(w_al_arr, pid_arr)

    work_stats = {
        "final_R0_0p03nm": {
            "W_logged": jarzynski_and_cumulant([c["W_logged_final_kJ"] for c in curves_record]),
            "W_exact_step": jarzynski_and_cumulant([c["W_exact_final_kJ"] for c in curves_record]),
            "W_aligned_from_0p22nm": jarzynski_and_cumulant([c["W_aligned_0p22_to_final_kJ"] for c in curves_record]),
        },
        "at_R0_0p05nm": {
            "W_exact_step": jarzynski_and_cumulant([c["W_exact_at_0p05nm_kJ"] for c in curves_record]),
            "W_aligned_from_0p22nm": jarzynski_and_cumulant([c["W_aligned_0p22_to_0p05nm_kJ"] for c in curves_record]),
        },
    }

    # Contact-breaking order summary (remember: HIGHER R0 breaks EARLIER!)
    break_summary = {}
    for bname in THRESHOLDS:
        vals = [c["breaks_R0_nm"][bname] for c in curves_record if c["breaks_R0_nm"][bname] is not None]
        break_summary[bname] = {
            "n_broken": len(vals),
            "n_total": len(curves_record),
            "mean_R0_A": round(10.0 * float(np.mean(vals)), 2) if vals else None,
            "sd_R0_A": round(10.0 * float(np.std(vals, ddof=1)), 2) if len(vals) > 1 else None,
            "median_R0_A": round(10.0 * float(np.median(vals)), 2) if vals else None,
        }

    # Pairwise ordering: k1 breaks BEFORE k2 means R0(k1) > R0(k2)
    def earlier_rate(k1, k2):
        both = [(c["breaks_R0_nm"][k1], c["breaks_R0_nm"][k2]) for c in curves_record
                if c["breaks_R0_nm"][k1] is not None and c["breaks_R0_nm"][k2] is not None]
        return {"n_k1_before_k2": sum(a > b for a, b in both), "n_both_broken": len(both)}

    ordering = {
        "O50_N54_before_SG51_CZ127": earlier_rate("O50_N54_gt_4p5A", "SG51_CZ127_gt_6A"),
        "SG51_OG1_48_before_SG51_CZ127": earlier_rate("SG51_OG1_48_gt_5A", "SG51_CZ127_gt_6A"),
        "O50_N54_before_O51_N55": earlier_rate("O50_N54_gt_4p5A", "O51_N55_gt_4p5A"),
        "SG51_CZ127_before_O51_N55": earlier_rate("SG51_CZ127_gt_6A", "O51_N55_gt_4p5A"),
    }

    end_summary = {}
    for k in ("local48_55_vs_LU_A", "local48_55_vs_FF_A", "O50_N54_A", "O51_N55_A", "CA51_CA44_A",
              "SG51_CZ127_A", "SG51_CB127_A", "SG51_OG1_48_A", "SG51_SG172p_A", "CZ127_CZ150_A"):
        vals = [c["end_state_LU_check"][k] for c in curves_record if k in c["end_state_LU_check"]]
        if vals:
            end_summary[k] = {
                "mean": round(float(np.mean(vals)), 2),
                "sd": round(float(np.std(vals, ddof=1)), 2) if len(vals) > 1 else 0.0,
                "median": round(float(np.median(vals)), 2),
                "min": round(float(np.min(vals)), 2),
                "max": round(float(np.max(vals)), 2),
            }

    # Headline metric (per Claude 12:36, 12:50, 13:39 UTC): sidechain release decoupling from backbone unwinding.
    # Uses SG51_CZ127 > 6.0 A for Arg127-containing states, and SG51_CB127 > 9.5 A for R127A
    # (calibrated against 7KIZ FF = 7.28 A, locked cym_hip end_00 = 8.33-8.65 A, released soh end_00 = 10.60-11.52 A, 5IJT LU = 14.15 A).
    has_cz = any("SG51_CZ127_A" in c["end_state_LU_check"] for c in curves_record)
    has_cb = (not has_cz) and any("SG51_CB127_A" in c["end_state_LU_check"] for c in curves_record)
    rel_key = "SG51_CZ127_A" if has_cz else ("SG51_CB127_A" if has_cb else None)
    rel_brk = "SG51_CZ127_gt_6A" if has_cz else ("SG51_CB127_gt_9p5A" if has_cb else None)
    rel_thr = 6.0 if has_cz else (9.5 if has_cb else None)
    rel_label = (
        "SG51_CZ127 > 6.0 A" if has_cz else
        ("SG51_CB127 > 9.5 A (R127A; FF 7.3 A, locked cym_hip 8.3-8.7 A, released soh 10.6-11.5 A, 5IJT 14.1 A)" if has_cb else None)
    )

    rel_vals = [c["end_state_LU_check"][rel_key] for c in curves_record if rel_key and rel_key in c["end_state_LU_check"]]
    rel_ever = [c["breaks_R0_nm"][rel_brk] is not None for c in curves_record if rel_key and rel_key in c["end_state_LU_check"]]
    n_rel = sum(v > rel_thr for v in rel_vals) if rel_thr is not None else 0
    n_ever = sum(rel_ever)
    by_pull: dict[int, list[float]] = {}
    by_pull_ever: dict[int, list[bool]] = {}
    for c in curves_record:
        if rel_key and rel_key in c["end_state_LU_check"]:
            by_pull.setdefault(c["pull"], []).append(c["end_state_LU_check"][rel_key])
            by_pull_ever.setdefault(c["pull"], []).append(c["breaks_R0_nm"][rel_brk] is not None)
    n_pulls_r127 = len(by_pull)
    n_pulls_any_end = sum(any(v > rel_thr for v in vs) for vs in by_pull.values()) if rel_thr is not None else 0
    n_pulls_both_end = sum(all(v > rel_thr for v in vs) and len(vs) >= 2 for vs in by_pull.values()) if rel_thr is not None else 0
    n_pulls_any_ever = sum(any(vs) for vs in by_pull_ever.values())

    sidechain_release = {
        "criterion": rel_label,
        "metric_key": rel_key,
        "threshold_A": rel_thr,
        "n_end_released": n_rel,
        "n_ever_released": n_ever,
        "n_end_SG51_CZ127_gt_6A": n_rel if has_cz else None,
        "n_ever_SG51_CZ127_gt_6A": n_ever if has_cz else None,
        "n_total_chains": len(rel_vals),
        "n_total": len(rel_vals),
        "frac_end_released": round(n_rel / len(rel_vals), 3) if rel_vals else None,
        "frac_end_SG51_CZ127_gt_6A": round(n_rel / len(rel_vals), 3) if (has_cz and rel_vals) else None,
        "n_pulls_total": n_pulls_r127,
        "n_pulls_any_chain_end_released": n_pulls_any_end,
        "n_pulls_any_chain_end_gt_6A": n_pulls_any_end if has_cz else None,
        "n_pulls_both_chains_end_gt_6A": n_pulls_both_end if has_cz else None,
        "n_pulls_any_chain_ever_gt_6A": n_pulls_any_ever if has_cz else None,
        "n_pulls_any_chain_ever_released": n_pulls_any_ever,
        "independence_caveat": (
            "Per-chain counts assume independence across the 2 chains of each dimer pull; "
            "all pulls per state also share one equilibrated starting structure. "
            "Report per-pull counts alongside per-chain counts."
        ),
        "end_values_A": [round(v, 2) for v in rel_vals],
        "end_SG51_CZ127_values_A": [round(v, 2) for v in rel_vals] if has_cz else [],
        "end_mean_A": round(float(np.mean(rel_vals)), 2) if rel_vals else None,
        "end_sd_A": round(float(np.std(rel_vals, ddof=1)), 2) if len(rel_vals) > 1 else (0.0 if rel_vals else None),
        "end_median_A": round(float(np.median(rel_vals)), 2) if rel_vals else None,
        "end_SG51_CZ127_mean_A": round(float(np.mean(rel_vals)), 2) if (has_cz and rel_vals) else None,
        "end_SG51_CZ127_sd_A": round(float(np.std(rel_vals, ddof=1)), 2) if (has_cz and len(rel_vals) > 1) else (0.0 if (has_cz and rel_vals) else None),
        "end_SG51_CZ127_median_A": round(float(np.median(rel_vals)), 2) if (has_cz and rel_vals) else None,
    }

    return {
        "state": state_dir.name,
        "n_pulls": len(pull_files),
        "n_curves": len(curves_record),
        "k_kJmol_nm2": k_tmd,
        "pull_ps": run_meta.get("pull_ps", 150.0),
        "R_start_mean_A": round(10.0 * float(np.mean([c["R_start_nm"] for c in curves_record])), 2),
        "sidechain_release_headline": sidechain_release,
        "work_stats": work_stats,
        "contact_breaking_R0_A": break_summary,
        "breaking_order_counts": ordering,
        "end_state_LU_summary": end_summary,
        "curves": curves_record,
        "_plot": {
            "mean_al": mean_al,
            "se_al_curve": se_al_curve,
            "se_al_cluster": se_al_cluster,
            "mean_ex": mean_ex,
        },
    }


def make_figure(states: dict[str, dict]) -> str | None:
    if not HAS_MPL or not states:
        return None
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    order = [s for s in ("cym_hip", "cym_hip_r127a", "cym", "soh_bbmatched", "cys_hip", "cys") if s in states] + \
            [s for s in sorted(states) if s not in ("cym_hip", "cym_hip_r127a", "cym", "soh_bbmatched", "cys_hip", "cys")]
    palette = {
        "cym_hip": "#1b9e77",
        "cym_hip_r127a": "#e7298a",
        "cym": "#66c2a5",
        "soh_bbmatched": "#d95f02",
        "cys_hip": "#7570b3",
        "cys": "#9e9ac8",
    }

    fig, axes_2d = plt.subplots(2, 2, figsize=(11.5, 8.0), dpi=170)
    axes = axes_2d.ravel()

    # Panel A: Aligned work W(2.2 -> R0 A) vs R0 (inverted x-axis: FF on left -> LU on right!)
    ax = axes[0]
    for name in order:
        res = states[name]
        p = res["_plot"]
        col = palette.get(name, None)
        x_a = R0_GRID_DESC * 10.0
        ax.plot(x_a, p["mean_al"], lw=2.0, color=col, label=f"{name} (n={res['n_curves']})")
        ax.fill_between(x_a, p["mean_al"] - p["se_al_curve"], p["mean_al"] + p["se_al_curve"], color=col, alpha=0.22)
    ax.invert_xaxis()
    ax.set_xlabel("Targeted RMSD center R₀ to 5IJT LU, Å  (FF → LU)")
    ax.set_ylabel("Aligned work ΔW(2.2 → R₀), kJ/mol")
    ax.set_title("A. TMD Pulling Work (mean ± bootstrap SE)")
    ax.legend(fontsize=7.5, frameon=True)
    ax.grid(alpha=0.25)

    # Panel B: Final work & biased Jarzynski at R0 = 0.3 A
    ax = axes[1]
    x = np.arange(len(order))
    w_means = [states[n]["work_stats"]["final_R0_0p03nm"]["W_aligned_from_0p22nm"]["mean_W_kJmol"] for n in order]
    w_ses = [states[n]["work_stats"]["final_R0_0p03nm"]["W_aligned_from_0p22nm"]["se_W_kJmol"] for n in order]
    jarz = [states[n]["work_stats"]["final_R0_0p03nm"]["W_aligned_from_0p22nm"]["deltaF_jarzynski_biased_kJmol"] for n in order]
    cols = [palette.get(n, "#444") for n in order]
    ax.bar(x - 0.18, w_means, width=0.35, yerr=w_ses, capsize=3, color=cols, alpha=0.85, label="Mean ΔW")
    ax.bar(x + 0.18, jarz, width=0.35, color=cols, alpha=0.4, hatch="//", edgecolor="#222", label="Jarzynski (biased)")
    ax.set_xticks(x)
    ax.set_xticklabels(order, rotation=20, ha="right", fontsize=8)
    ax.set_ylabel("kJ/mol (R₀: 2.2 → 0.3 Å)")
    ax.set_title("B. Final Work & Biased ΔF (FF → LU)")
    ax.legend(fontsize=7.5)
    ax.grid(axis="y", alpha=0.25)

    # Panel C: Headline metric — End SG51–Res127 distribution & fraction released
    ax = axes[2]
    rng_jit = np.random.default_rng(42)
    r127_states = [n for n in order if states[n]["sidechain_release_headline"]["n_total"] > 0]
    xr = np.arange(len(r127_states))
    all_y_vals = []
    for i, name in enumerate(r127_states):
        sr = states[name]["sidechain_release_headline"]
        vals = np.asarray(sr["end_values_A"], dtype=float)
        all_y_vals.extend(vals.tolist())
        col = palette.get(name, "#444")
        jitter = rng_jit.uniform(-0.14, 0.14, size=len(vals))
        is_cb = sr["metric_key"] == "SG51_CB127_A"
        ax.scatter(np.full(len(vals), i) + jitter, vals, color=col, marker="^" if is_cb else "o",
                   s=36, alpha=0.88, edgecolor="#222", lw=0.5, zorder=3)
        ax.hlines(np.mean(vals), i - 0.25, i + 0.25, color="#111", lw=2.0, zorder=4)
        thr_lbl = f">{sr['threshold_A']:.1f} Å" + (" (CB)" if is_cb else "")
        if is_cb:
            ax.hlines(sr["threshold_A"], i - 0.35, i + 0.35, color="#c0392b", ls=":", lw=1.4, zorder=2)
        ax.text(i, max(vals) + 0.45, f"{sr['n_end_released']}/{sr['n_total']} {thr_lbl}",
                ha="center", va="bottom", fontsize=7.4, fontweight="bold", color=col)
    ax.axhline(6.0, color="#c0392b", ls="--", lw=1.2, label="CZ127 release (6.0 Å)")
    ax.axhline(3.5, color="#7f8c8d", ls=":", lw=1.0, label="FF crystal CZ127 (3.5 Å)")
    ax.set_xticks(xr)
    ax.set_xticklabels([f"{n} (CB)" if states[n]["sidechain_release_headline"]["metric_key"] == "SG51_CB127_A" else n for n in r127_states],
                       rotation=20, ha="right", fontsize=8)
    ax.set_ylabel("End SG51–Res127 (CZ or CB) distance, Å")
    ax.set_ylim(2.5, max(12.5, (max(all_y_vals) if all_y_vals else 11.0) + 1.6))
    ax.set_title("C. Side-Chain Release at LU Backbone (SG51–Res127)")
    ax.legend(fontsize=7.0, loc="lower right")
    ax.grid(axis="y", alpha=0.25)

    # Panel D: Contact breaking order (inverted x-axis: earlier breaks on LEFT)
    ax = axes[3]
    bkeys = ["O50_N54_gt_4p5A", "SG51_OG1_48_gt_5A", "SG51_CZ127_gt_6A", "O51_N55_gt_4p5A", "CZ127_CZ150_gt_8A"]
    blabels = ["O50–N54\n>4.5 Å", "SG51–Thr48\n>5.0 Å", "SG51–Arg127\n>6.0 Å", "O51–N55\n>4.5 Å", "Arg127–150\n>8.0 Å"]
    y = np.arange(len(bkeys))
    offsets = np.linspace(-0.25, 0.25, max(len(order), 1))
    for i, name in enumerate(order):
        col = palette.get(name, None)
        means = [states[name]["contact_breaking_R0_A"][bk]["mean_R0_A"]
                 if states[name]["contact_breaking_R0_A"][bk]["mean_R0_A"] is not None else np.nan for bk in bkeys]
        sds = [states[name]["contact_breaking_R0_A"][bk]["sd_R0_A"] or 0.0 for bk in bkeys]
        ax.errorbar(means, y + offsets[i], xerr=sds, fmt="o", ms=5, lw=1.4, color=col, label=name)
    ax.invert_xaxis()
    ax.set_yticks(y)
    ax.set_yticklabels(blabels, fontsize=7.5)
    ax.set_xlabel("First-breaking R₀, Å  (earlier → later)")
    ax.set_title("D. Order of Contact Breaking (mean ± SD)")
    ax.legend(fontsize=7)
    ax.grid(axis="x", alpha=0.25)

    fig.suptitle("PRDX2 Steered Targeted MD (48–55 CA → 5IJT LU in core frame; 150 ps, non-equilibrium)", fontsize=10)
    fig.tight_layout()
    out_p = FIG_DIR / "tmd_summary.png"
    fig.savefig(out_p)
    plt.close(fig)
    return str(out_p.relative_to(PRDX2.parents[1])).replace("\\", "/")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results-dir", type=Path, default=RESULTS_DIR)
    args = ap.parse_args()

    t0 = time.perf_counter()
    if not args.results_dir.is_dir():
        print(f"No TMD results directory yet at {args.results_dir}")
        return

    states = {}
    for sub in sorted(p for p in args.results_dir.iterdir() if p.is_dir()):
        res = analyze_state(sub)
        if res is not None:
            states[sub.name] = res

    if not states:
        print("No completed TMD pull_*.csv files yet.")
        return

    fig_path = make_figure(states)

    csv_path = HERE / "tmd_curves_table.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=[
            "state", "pull", "chain", "R_start_nm", "R_actual_end_nm", "spring_lag_end_A", "spring_energy_end_kJ",
            "W_logged_final_kJ", "W_exact_final_kJ", "W_minus_spring_end_kJ", "W_aligned_0p22_to_final_kJ",
            "brk_O50_N54_nm", "brk_O51_N55_nm", "brk_SG51_CZ127_nm", "brk_SG51_OG1_48_nm", "brk_CZ127_CZ150_nm",
            "end_local48_55_vs_LU_A", "end_O50_N54_A", "end_O51_N55_A", "end_SG51_CZ127_A", "end_CZ127_CZ150_A",
        ])
        w.writeheader()
        for st_name, st in states.items():
            for c in st["curves"]:
                es = c["end_state_LU_check"]
                w.writerow({
                    "state": st_name, "pull": c["pull"], "chain": c["chain"],
                    "R_start_nm": c["R_start_nm"], "R_actual_end_nm": c["R_actual_end_nm"],
                    "spring_lag_end_A": c["spring_lag_end_A"], "spring_energy_end_kJ": c["spring_energy_end_kJ"],
                    "W_logged_final_kJ": c["W_logged_final_kJ"], "W_exact_final_kJ": c["W_exact_final_kJ"],
                    "W_minus_spring_end_kJ": c["W_minus_spring_end_kJ"],
                    "W_aligned_0p22_to_final_kJ": c["W_aligned_0p22_to_final_kJ"],
                    "brk_O50_N54_nm": c["breaks_R0_nm"]["O50_N54_gt_4p5A"],
                    "brk_O51_N55_nm": c["breaks_R0_nm"]["O51_N55_gt_4p5A"],
                    "brk_SG51_CZ127_nm": c["breaks_R0_nm"]["SG51_CZ127_gt_6A"],
                    "brk_SG51_OG1_48_nm": c["breaks_R0_nm"]["SG51_OG1_48_gt_5A"],
                    "brk_CZ127_CZ150_nm": c["breaks_R0_nm"]["CZ127_CZ150_gt_8A"],
                    "end_local48_55_vs_LU_A": es.get("local48_55_vs_LU_A"),
                    "end_O50_N54_A": es.get("O50_N54_A"),
                    "end_O51_N55_A": es.get("O51_N55_A"),
                    "end_SG51_CZ127_A": es.get("SG51_CZ127_A"),
                    "end_CZ127_CZ150_A": es.get("CZ127_CZ150_A"),
                })

    clean = {k: {kk: vv for kk, vv in v.items() if kk != "_plot"} for k, v in states.items()}
    summary = {
        "provenance": {
            "generated_at_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
            "script": str(Path(__file__).resolve().relative_to(PRDX2.parents[1])).replace("\\", "/"),
            "python": platform.python_version(),
            "runtime_seconds": round(time.perf_counter() - t0, 3),
            "figure": fig_path,
            "work_note": "Both Claude's logged W_X and exact discrete Jarzynski step work W_exact are reported, plus aligned work from R0=0.22 nm to final R0=0.03 nm.",
        },
        "states": clean,
    }
    sum_path = HERE / "tmd_summary.json"
    sum_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Analyzed TMD states {sorted(states)} in {summary['provenance']['runtime_seconds']}s -> {sum_path}")
    for name, res in clean.items():
        sf = res["work_stats"]["final_R0_0p03nm"]["W_aligned_from_0p22nm"]
        es = res["end_state_LU_summary"]
        sr = res["sidechain_release_headline"]
        lag_mean = float(np.mean([c["spring_lag_end_A"] for c in res["curves"]]))
        w_nospr = float(np.mean([c["W_minus_spring_end_kJ"] for c in res["curves"]]))
        rel_str = (
            f"chains {sr['n_end_released']}/{sr['n_total']} end "
            f"({sr['n_ever_released']}/{sr['n_total']} ever), "
            f"pulls {sr['n_pulls_any_chain_end_released']}/{sr['n_pulls_total']} any-end [{sr['metric_key']}>{sr['threshold_A']}A]"
            if sr["n_total"] else "n/a"
        )
        end_d = sr["end_mean_A"]
        print(f"  {name:14s} (n={res['n_curves']:2d}) | dW(2.2->0.3A)={sf['mean_W_kJmol']:6.1f} +/- {sf['se_W_kJmol']:4.1f} kJ/mol "
              f"| W-spr={w_nospr:6.1f} | lag={lag_mean:4.2f} A | end LU={es.get('local48_55_vs_LU_A',{}).get('mean')} A, "
              f"SG51-127={end_d} A ({rel_str})")


if __name__ == "__main__":
    main()
