"""Analysis of constant-velocity Steered MD (SMD) pulls of PRDX2 Cp-loop opening.

Read-only on challenges/prdx2/analysis/smd/results/<state>/pull_NN.csv and run.json.

Computes per state (12 work curves = 6 pulls x 2 chains):
  1. Work W(r0) vs r0 (mean +/- bootstrap SE over 12 curves AND dimer-clustered bootstrap SE over 6 pulls):
       - Both Claude's logged W_X AND exact discrete Jarzynski step-protocol work W_exact
         reconstructed from (r0_X, r_X) via DeltaW = 0.5*k*[(r_b - r0_{b+1})^2 - (r_b - r0_b)^2].
       - Aligned work DeltaW(0.82 nm -> r0) so slight r_start variations do not confound comparisons.
       - Work at r0 = 1.00 nm and r0 = 1.25 nm (LU crystal mean = 1.253 nm).
  2. Non-equilibrium free-energy estimators at r0 = 1.00 and 1.25 nm (EXPLICITLY LABELLED BIASED
     at pulling speed ~2.85 nm/ns):
       - Jarzynski equality: DeltaF_Jarz = -kBT * ln <exp(-beta W)> + effective sample size N_eff
       - 2nd-order cumulant: DeltaF_cum2 = <W> - (beta/2) * Var(W) + dissipated work W_diss
  3. Order of active-site contact breaking per curve:
       - First r0 (nm) where O50-N54 > 4.5 A, O51-N55 > 4.5 A, SG51-CZ127 > 6.0 A, SG51-OG1_48 > 5.0 A
       - LU-likeness at r0 = 1.25 nm: local 48-55 RMSD vs 5IJT (LU) and vs 7KIZ (FF), plus CZ127-CZ150.
  4. Publication-ready figure for Report 02: challenges/prdx2/analysis/smd/figures/smd_summary.png.

Outputs (tracked under challenges/prdx2/analysis/smd/):
  smd_summary.json
  smd_curves_table.csv
  figures/smd_summary.png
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
RESULTS_DIR = HERE / "results"
FIG_DIR = HERE / "figures"

KB_T = 0.00831446261815324 * 300.0  # 2.4943388 kJ/mol at 300 K
R0_ALIGN = 0.82                     # nm common start reference for aligned work
R0_GRID = np.linspace(0.82, 1.35, 107)
R0_EVAL = (1.00, 1.25)

THRESHOLDS = {
    "O50_N54_gt_4p5A": ("{c}_O50_N54", 4.5),
    "O51_N55_gt_4p5A": ("{c}_O51_N55", 4.5),
    "SG51_CZ127_gt_6A": ("{c}_SG51_CZ127", 6.0),
    "SG51_OG1_48_gt_5A": ("{c}_SG51_OG1_48", 5.0),
}


def exact_step_work(r0: np.ndarray, r: np.ndarray, k: float) -> np.ndarray:
    """Exact Jarzynski work for instantaneous r0 jumps r0[b] -> r0[b+1] at fixed r[b]."""
    w = np.zeros_like(r0, dtype=float)
    dw = 0.5 * k * ((r[:-1] - r0[1:]) ** 2 - (r[:-1] - r0[:-1]) ** 2)
    w[1:] = np.cumsum(dw)
    return w


def jarzynski_and_cumulant(work_vals: np.ndarray) -> dict:
    """Compute Jarzynski, 2nd cumulant, dissipated work, and Jarzynski N_eff."""
    w = np.asarray(work_vals, dtype=float)
    n = len(w)
    if n == 0:
        return {}
    mean_w = float(w.mean())
    var_w = float(w.var(ddof=1)) if n > 1 else 0.0
    se_w = float(math.sqrt(var_w / n)) if n > 1 else 0.0

    # Stabilized Jarzynski: -kBT * ln(mean(exp(-beta * w)))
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
        "bias_warning": "Non-equilibrium upper-bound estimate at ~2.85 nm/ns; biased when W_diss >> kBT or N_eff ~ 1.",
    }


def bootstrap_curve_band(curves: np.ndarray, pull_ids: np.ndarray, n_boot: int = 2000, seed: int = 20261208) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return mean, per-curve bootstrap SE, and dimer-clustered bootstrap SE along R0_GRID."""
    rng = np.random.default_rng(seed)
    n = len(curves)
    mean = np.nanmean(curves, axis=0)
    if n < 2:
        zeros = np.zeros_like(mean)
        return mean, zeros, zeros

    # Per-curve bootstrap (12 curves)
    idx = rng.integers(0, n, size=(n_boot, n))
    boot_means = np.nanmean(curves[idx], axis=1)
    se_curve = np.nanstd(boot_means, axis=0, ddof=1)

    # Dimer-clustered bootstrap (6 pulls, resampling both chains together)
    unique_pulls = np.unique(pull_ids)
    npulls = len(unique_pulls)
    if npulls >= 2:
        pull_groups = [curves[pull_ids == pid] for pid in unique_pulls]
        cl_means = np.empty((n_boot, curves.shape[1]))
        for b in range(n_boot):
            pick = rng.integers(0, npulls, size=npulls)
            sample = np.vstack([pull_groups[i] for i in pick])
            cl_means[b] = np.nanmean(sample, axis=0)
        se_cluster = np.nanstd(cl_means, axis=0, ddof=1)
    else:
        se_cluster = se_curve.copy()
    return mean, se_curve, se_cluster


def analyze_state(state_dir: Path) -> dict | None:
    pull_files = sorted(state_dir.glob("pull_*.csv"))
    if not pull_files:
        return None
    run_meta = json.loads((state_dir / "run.json").read_text(encoding="utf-8")) if (state_dir / "run.json").is_file() else {}
    k_smd = float(run_meta.get("k_kJmol_nm2", 5000.0))

    curves_record = []
    w_log_grid, w_ex_grid, w_al_grid = [], [], []
    pull_ids = []

    for pf in pull_files:
        pull_num = int(pf.stem.split("_")[1])
        with pf.open("r", encoding="utf-8", newline="") as h:
            rows = list(csv.DictReader(h))
        if len(rows) < 20:
            continue

        # Detect chain labels (A/B or E/F)
        chains = [c for c in ("A", "B", "E", "F") if f"r0_{c}" in rows[0]]
        for c in chains:
            r0 = np.array([float(r[f"r0_{c}"]) for r in rows])
            r_val = np.array([float(r[f"r_{c}"]) for r in rows])
            w_log = np.array([float(r[f"W_{c}"]) for r in rows])
            w_ex = exact_step_work(r0, r_val, k_smd)

            # Interpolate onto common R0_GRID (NaN outside curve's [r0[0], r0[-1]])
            wl_g = np.interp(R0_GRID, r0, w_log, left=np.nan, right=np.nan)
            we_g = np.interp(R0_GRID, r0, w_ex, left=np.nan, right=np.nan)
            w_at_align = float(np.interp(R0_ALIGN, r0, w_ex)) if r0[0] <= R0_ALIGN <= r0[-1] else float(w_ex[0])
            wa_g = we_g - w_at_align

            w_log_grid.append(wl_g)
            w_ex_grid.append(we_g)
            w_al_grid.append(wa_g)
            pull_ids.append(pull_num)

            # Contact-breaking r0 values (using rows where equilibrate CVs were logged every 1 ps)
            cv_rows = [row for row in rows if row.get(f"{c}_O50_N54") not in (None, "")]
            r0_cv = np.array([float(row[f"r0_{c}"]) for row in cv_rows])
            breaks = {}
            for bname, (tmpl, thr) in THRESHOLDS.items():
                col = tmpl.format(c=c)
                if cv_rows and col in cv_rows[0]:
                    vals = np.array([float(row[col]) for row in cv_rows])
                    hits = np.where(vals > thr)[0]
                    breaks[bname] = round(float(r0_cv[hits[0]]), 4) if len(hits) else None
                else:
                    breaks[bname] = None

            # LU-likeness at r0 closest to 1.25 nm
            lu_at_125 = {}
            if len(r0_cv):
                j = int(np.argmin(np.abs(r0_cv - 1.25)))
                for key_in, key_out in (
                    (f"{c}_local48_55_rmsd_vs_5IJT", "local48_55_vs_LU_A"),
                    (f"{c}_local48_55_rmsd_vs_7KIZ", "local48_55_vs_FF_A"),
                    (f"{c}_O50_N54", "O50_N54_A"),
                    (f"{c}_O51_N55", "O51_N55_A"),
                    (f"{c}_SG51_CZ127", "SG51_CZ127_A"),
                    (f"{c}_CZ127_CZ150", "CZ127_CZ150_A"),
                ):
                    if key_in in cv_rows[j] and cv_rows[j][key_in] not in (None, ""):
                        lu_at_125[key_out] = round(float(cv_rows[j][key_in]), 3)

            curves_record.append({
                "state": state_dir.name,
                "pull": pull_num,
                "chain": c,
                "r_start_nm": round(float(r0[0]), 4),
                "r_end_nm": round(float(r0[-1]), 4),
                "W_logged_1p00_kJ": round(float(np.interp(1.00, r0, w_log)), 2),
                "W_logged_1p25_kJ": round(float(np.interp(1.25, r0, w_log)), 2),
                "W_exact_1p00_kJ": round(float(np.interp(1.00, r0, w_ex)), 2),
                "W_exact_1p25_kJ": round(float(np.interp(1.25, r0, w_ex)), 2),
                "W_aligned_0p82_to_1p00_kJ": round(float(np.interp(1.00, r0, w_ex) - w_at_align), 2),
                "W_aligned_0p82_to_1p25_kJ": round(float(np.interp(1.25, r0, w_ex) - w_at_align), 2),
                "breaks_r0_nm": breaks,
                "state_at_r0_1p25nm": lu_at_125,
            })

    if not curves_record:
        return None

    w_log_arr = np.vstack(w_log_grid)
    w_ex_arr = np.vstack(w_ex_grid)
    w_al_arr = np.vstack(w_al_grid)
    pid_arr = np.array(pull_ids)

    mean_ex, se_ex_curve, se_ex_cluster = bootstrap_curve_band(w_ex_arr, pid_arr)
    mean_al, se_al_curve, se_al_cluster = bootstrap_curve_band(w_al_arr, pid_arr)
    mean_log, _, _ = bootstrap_curve_band(w_log_arr, pid_arr)

    # Stats at r0 = 1.00 and 1.25 nm
    eval_stats = {}
    for target_r0, tag in ((1.00, "1p00"), (1.25, "1p25")):
        eval_stats[f"r0_{tag}_nm"] = {
            "W_logged": jarzynski_and_cumulant([c[f"W_logged_{tag}_kJ"] for c in curves_record]),
            "W_exact_step": jarzynski_and_cumulant([c[f"W_exact_{tag}_kJ"] for c in curves_record]),
            "W_aligned_from_0p82nm": jarzynski_and_cumulant([c[f"W_aligned_0p82_to_{tag}_kJ"] for c in curves_record]),
        }

    # Contact-breaking order summary
    break_summary = {}
    for bname in THRESHOLDS:
        vals = [c["breaks_r0_nm"][bname] for c in curves_record if c["breaks_r0_nm"][bname] is not None]
        break_summary[bname] = {
            "n_broken": len(vals),
            "n_total": len(curves_record),
            "mean_r0_nm": round(float(np.mean(vals)), 4) if vals else None,
            "sd_r0_nm": round(float(np.std(vals, ddof=1)), 4) if len(vals) > 1 else None,
            "median_r0_nm": round(float(np.median(vals)), 4) if vals else None,
        }

    # Pairwise ordering counts (which breaks first?)
    def first_rate(k1, k2):
        both = [(c["breaks_r0_nm"][k1], c["breaks_r0_nm"][k2]) for c in curves_record
                if c["breaks_r0_nm"][k1] is not None and c["breaks_r0_nm"][k2] is not None]
        return {"n_k1_before_k2": sum(a < b for a, b in both), "n_both_broken": len(both)}

    ordering = {
        "O50_N54_before_SG51_CZ127": first_rate("O50_N54_gt_4p5A", "SG51_CZ127_gt_6A"),
        "SG51_OG1_48_before_SG51_CZ127": first_rate("SG51_OG1_48_gt_5A", "SG51_CZ127_gt_6A"),
        "O50_N54_before_O51_N55": first_rate("O50_N54_gt_4p5A", "O51_N55_gt_4p5A"),
    }

    # LU-likeness mean at r0=1.25 nm
    lu_summary = {}
    for k in ("local48_55_vs_LU_A", "local48_55_vs_FF_A", "O50_N54_A", "O51_N55_A", "SG51_CZ127_A", "CZ127_CZ150_A"):
        vals = [c["state_at_r0_1p25nm"][k] for c in curves_record if k in c["state_at_r0_1p25nm"]]
        if vals:
            lu_summary[k] = {"mean": round(float(np.mean(vals)), 3), "sd": round(float(np.std(vals, ddof=1)), 3) if len(vals) > 1 else 0.0}

    return {
        "state": state_dir.name,
        "n_pulls": len(pull_files),
        "n_curves": len(curves_record),
        "k_kJmol_nm2": k_smd,
        "pull_ps": run_meta.get("pull_ps", 200.0),
        "r_start_mean_nm": round(float(np.mean([c["r_start_nm"] for c in curves_record])), 4),
        "work_stats": eval_stats,
        "contact_breaking_r0_nm": break_summary,
        "breaking_order_counts": ordering,
        "lu_likeness_at_1p25nm": lu_summary,
        "curves": curves_record,
        "_plot": {
            "mean_ex": mean_ex,
            "se_ex_curve": se_ex_curve,
            "se_ex_cluster": se_ex_cluster,
            "mean_al": mean_al,
            "se_al_curve": se_al_curve,
            "mean_log": mean_log,
        },
    }


def make_figure(states: dict[str, dict]) -> str | None:
    if not HAS_MPL or not states:
        return None
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    palette = {"cym_hip": "#1b9e77", "cym": "#66c2a5", "soh_bbmatched": "#d95f02", "cys": "#7570b3", "cys_hip": "#9e9ac8"}

    fig, axes = plt.subplots(1, 3, figsize=(12.2, 4.0), dpi=170)

    # Panel A: Aligned work W(0.82 -> r0) mean +/- bootstrap SE
    ax = axes[0]
    for name, res in states.items():
        p = res["_plot"]
        col = palette.get(name, None)
        ax.plot(R0_GRID * 10.0, p["mean_al"], lw=2.0, color=col, label=f"{name} (n={res['n_curves']})")
        ax.fill_between(R0_GRID * 10.0, p["mean_al"] - p["se_al_curve"], p["mean_al"] + p["se_al_curve"],
                        color=col, alpha=0.22)
    ax.axvline(10.0, ls=":", lw=1.0, color="#666")
    ax.axvline(12.5, ls="--", lw=1.0, color="#444", label="5IJT LU (12.5 Å)")
    ax.set_xlabel("Steered restraint center r₀, Å")
    ax.set_ylabel("Aligned work ΔW(8.2 → r₀), kJ/mol")
    ax.set_title("A. Pulling Work (mean ± bootstrap SE)")
    ax.legend(fontsize=7.5, frameon=True)
    ax.grid(alpha=0.25)

    # Panel B: Bar summary at r0 = 1.25 nm (Mean W vs Biased Jarzynski)
    ax = axes[1]
    names = list(states.keys())
    x = np.arange(len(names))
    w_means = [states[n]["work_stats"]["r0_1p25_nm"]["W_aligned_from_0p82nm"]["mean_W_kJmol"] for n in names]
    w_ses = [states[n]["work_stats"]["r0_1p25_nm"]["W_aligned_from_0p82nm"]["se_W_kJmol"] for n in names]
    jarz = [states[n]["work_stats"]["r0_1p25_nm"]["W_aligned_from_0p82nm"]["deltaF_jarzynski_biased_kJmol"] for n in names]
    cols = [palette.get(n, "#444") for n in names]
    ax.bar(x - 0.18, w_means, width=0.35, yerr=w_ses, capsize=3, color=cols, alpha=0.85, label="Mean ΔW")
    ax.bar(x + 0.18, jarz, width=0.35, color=cols, alpha=0.4, hatch="//", edgecolor="#222", label="Jarzynski (biased)")
    ax.set_xticks(x)
    ax.set_xticklabels(names, rotation=20, ha="right", fontsize=8)
    ax.set_ylabel("kJ/mol (8.2 → 12.5 Å)")
    ax.set_title("B. Work & Biased ΔF at r₀ = 12.5 Å")
    ax.legend(fontsize=7.5)
    ax.grid(axis="y", alpha=0.25)

    # Panel C: Contact-breaking order (r0 in Å)
    ax = axes[2]
    bkeys = ["O50_N54_gt_4p5A", "SG51_OG1_48_gt_5A", "SG51_CZ127_gt_6A", "O51_N55_gt_4p5A"]
    blabels = ["O50–N54\n>4.5 Å", "SG51–Thr48\n>5.0 Å", "SG51–Arg127\n>6.0 Å", "O51–N55\n>4.5 Å"]
    y = np.arange(len(bkeys))
    offsets = np.linspace(-0.22, 0.22, max(len(names), 1))
    for i, name in enumerate(names):
        col = palette.get(name, None)
        means = [10.0 * states[name]["contact_breaking_r0_nm"][bk]["mean_r0_nm"]
                 if states[name]["contact_breaking_r0_nm"][bk]["mean_r0_nm"] is not None else np.nan for bk in bkeys]
        sds = [10.0 * (states[name]["contact_breaking_r0_nm"][bk]["sd_r0_nm"] or 0.0) for bk in bkeys]
        ax.errorbar(means, y + offsets[i], xerr=sds, fmt="o", ms=5, lw=1.4, color=col, label=name)
    ax.set_yticks(y)
    ax.set_yticklabels(blabels, fontsize=8)
    ax.set_xlabel("First-breaking r₀, Å (mean ± SD)")
    ax.set_title("C. Order of Active-Site Contact Breaking")
    ax.legend(fontsize=7.5)
    ax.grid(axis="x", alpha=0.25)

    fig.suptitle("PRDX2 Constant-Velocity Steered MD (v ≈ 2.85 nm/ns; non-equilibrium comparison)", fontsize=10)
    fig.tight_layout()
    out_p = FIG_DIR / "smd_summary.png"
    fig.savefig(out_p)
    plt.close(fig)
    return str(out_p.relative_to(PRDX2.parents[1])).replace("\\", "/")


def run_self_test():
    """Verify exact step work, Jarzynski/cumulant, bootstrap, and breaking-order logic on synthetic pull."""
    r0 = np.linspace(0.78, 1.35, 401)
    rng = np.random.default_rng(7)
    r = r0 - 0.03 + rng.normal(0, 0.005, size=len(r0))
    w = exact_step_work(r0, r, 5000.0)
    # Analytical check: constant lag (r - r0) = -0.03 => W ≈ k * 0.03 * (1.35 - 0.78) = 85.5 kJ/mol
    assert 80.0 < w[-1] < 92.0, w[-1]
    jc = jarzynski_and_cumulant(np.array([80.0, 85.0, 90.0, 84.0, 88.0, 82.0]))
    assert jc["deltaF_jarzynski_biased_kJmol"] < jc["mean_W_kJmol"], jc
    print(json.dumps({"self_test": "passed", "synthetic_W_end_kJmol": round(float(w[-1]), 2), "jc": jc}, indent=2))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results-dir", type=Path, default=RESULTS_DIR)
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()

    if args.self_test:
        run_self_test()
        return

    t0 = time.perf_counter()
    if not args.results_dir.is_dir():
        print(f"No SMD results directory yet at {args.results_dir}")
        return

    states = {}
    for sub in sorted(p for p in args.results_dir.iterdir() if p.is_dir()):
        res = analyze_state(sub)
        if res is not None:
            states[sub.name] = res

    if not states:
        print("No completed SMD pull_*.csv files yet.")
        return

    fig_path = make_figure(states)

    # Write flat per-curve CSV
    csv_path = HERE / "smd_curves_table.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=[
            "state", "pull", "chain", "r_start_nm",
            "W_logged_1p00_kJ", "W_exact_1p00_kJ", "W_aligned_0p82_to_1p00_kJ",
            "W_logged_1p25_kJ", "W_exact_1p25_kJ", "W_aligned_0p82_to_1p25_kJ",
            "brk_O50_N54_nm", "brk_O51_N55_nm", "brk_SG51_CZ127_nm", "brk_SG51_OG1_48_nm",
            "local48_55_vs_LU_at_1p25_A", "O50_N54_at_1p25_A", "SG51_CZ127_at_1p25_A",
        ])
        w.writeheader()
        for st_name, st in states.items():
            for c in st["curves"]:
                w.writerow({
                    "state": st_name, "pull": c["pull"], "chain": c["chain"], "r_start_nm": c["r_start_nm"],
                    "W_logged_1p00_kJ": c["W_logged_1p00_kJ"], "W_exact_1p00_kJ": c["W_exact_1p00_kJ"],
                    "W_aligned_0p82_to_1p00_kJ": c["W_aligned_0p82_to_1p00_kJ"],
                    "W_logged_1p25_kJ": c["W_logged_1p25_kJ"], "W_exact_1p25_kJ": c["W_exact_1p25_kJ"],
                    "W_aligned_0p82_to_1p25_kJ": c["W_aligned_0p82_to_1p25_kJ"],
                    "brk_O50_N54_nm": c["breaks_r0_nm"]["O50_N54_gt_4p5A"],
                    "brk_O51_N55_nm": c["breaks_r0_nm"]["O51_N55_gt_4p5A"],
                    "brk_SG51_CZ127_nm": c["breaks_r0_nm"]["SG51_CZ127_gt_6A"],
                    "brk_SG51_OG1_48_nm": c["breaks_r0_nm"]["SG51_OG1_48_gt_5A"],
                    "local48_55_vs_LU_at_1p25_A": c["state_at_r0_1p25nm"].get("local48_55_vs_LU_A"),
                    "O50_N54_at_1p25_A": c["state_at_r0_1p25nm"].get("O50_N54_A"),
                    "SG51_CZ127_at_1p25_A": c["state_at_r0_1p25nm"].get("SG51_CZ127_A"),
                })

    clean = {k: {kk: vv for kk, vv in v.items() if kk != "_plot"} for k, v in states.items()}
    summary = {
        "provenance": {
            "generated_at_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
            "script": str(Path(__file__).resolve().relative_to(PRDX2.parents[1])).replace("\\", "/"),
            "python": platform.python_version(),
            "runtime_seconds": round(time.perf_counter() - t0, 3),
            "figure": fig_path,
            "work_note": "Both Claude's logged right-endpoint W_X and exact discrete Jarzynski step work W_exact = sum 0.5*k*[(r_b - r0_{b+1})^2 - (r_b - r0_b)^2] are reported, plus aligned work from r0=0.82 nm to eliminate r_start differences.",
        },
        "states": clean,
    }
    sum_path = HERE / "smd_summary.json"
    sum_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Analyzed SMD states {sorted(states)} in {summary['provenance']['runtime_seconds']}s -> {sum_path}")
    for name, res in clean.items():
        s125 = res["work_stats"]["r0_1p25_nm"]["W_aligned_from_0p82nm"]
        print(f"  {name:14s} (n={res['n_curves']:2d}) | dW(0.82->1.25)={s125['mean_W_kJmol']:6.1f} +/- {s125['se_W_kJmol']:4.1f} kJ/mol "
              f"| Jarz={s125['deltaF_jarzynski_biased_kJmol']:6.1f} (Neff={s125['jarzynski_N_eff']:.2f}) | cum2={s125['deltaF_cumulant2_biased_kJmol']:6.1f}")


if __name__ == "__main__":
    main()
