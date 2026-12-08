"""Independent validation and PMF analysis for PRDX2 charge-lock umbrella sampling.

Read-only on challenges/prdx2/analysis/umbrella/results*/<state>/{samples.csv, run.json}.
Implements:
  - Numerically stable log-sum-exp WHAM with explicit convergence status & iteration count
  - Adjacent-window histogram overlap (Bhattacharyya coefficient & min overlap) + max gap diagnostic
  - Per-chain all / half1 / half2 convergence check (checks relaxation within each 50 ps window)
  - Both Boltzmann basin-integral free energy dF(bound <5 A -> released 8-10 A) AND
    Claude's peak-to-plateau metric mean(F[8-10 A]) - min(F[<5 A])
  - Publication 2-panel figure: PMF comparison (with half1/half2 shading) + window histogram overlap

Outputs (tracked under challenges/prdx2/analysis/umbrella/):
  umbrella_validation.json
  figures/umbrella_pmf.png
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

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
PRDX2 = HERE.parents[1]
FIG_DIR = HERE / "figures"
KT = 0.00831446261815324 * 300.0  # 2.4943388 kJ/mol at 300 K


def logsumexp(a: np.ndarray, axis: int) -> np.ndarray:
    amax = np.max(a, axis=axis, keepdims=True)
    res = amax + np.log(np.sum(np.exp(a - amax), axis=axis, keepdims=True))
    return np.squeeze(res, axis=axis)


def wham_lse(samples: list[np.ndarray], centers: np.ndarray, k: float, edges: np.ndarray,
             tol: float = 1e-7, max_iter: int = 50000) -> dict:
    """Numerically stable log-sum-exp 1D WHAM for 0.5*k*(r-r0)^2."""
    mids = 0.5 * (edges[1:] + edges[:-1])
    hist = np.array([np.histogram(s, edges)[0] for s in samples], dtype=float)
    n_win = hist.sum(1)
    tot = hist.sum(0)
    valid_bins = tot > 0
    valid_wins = n_win > 0
    if not np.any(valid_bins) or not np.any(valid_wins):
        return {"mids_nm": mids, "F_kJ": np.full_like(mids, np.nan), "converged": False, "iters": 0, "max_df": np.nan}

    bias = np.array([0.5 * k * (mids[valid_bins] - c) ** 2 for c in centers[valid_wins]]) / KT  # (W, B)
    log_n = np.log(n_win[valid_wins])[:, None]
    log_tot = np.log(tot[valid_bins])
    f = np.zeros(int(valid_wins.sum()), dtype=float)

    converged = False
    max_df = float("inf")
    it_used = 0
    for it in range(1, max_iter + 1):
        it_used = it
        log_den = logsumexp(log_n + f[:, None] - bias, axis=0)
        log_p = log_tot - log_den
        fn = -logsumexp(log_p[None, :] - bias, axis=1)
        fn -= fn[0]
        max_df = float(np.max(np.abs(fn - f)))
        f = fn
        if max_df < tol:
            converged = True
            break

    log_den = logsumexp(log_n + f[:, None] - bias, axis=0)
    log_p = log_tot - log_den
    F_valid = -KT * (log_p - np.max(log_p))
    F = np.full_like(mids, np.nan, dtype=float)
    F[valid_bins] = F_valid
    return {"mids_nm": mids, "F_kJ": F, "converged": converged, "iters": it_used, "max_df": max_df}


def window_overlap_metrics(samples: list[np.ndarray], edges: np.ndarray) -> dict:
    """Compute adjacent-window Bhattacharyya overlap coefficients and largest sampling gap."""
    hists = []
    for s in samples:
        h, _ = np.histogram(s, edges)
        p = h / h.sum() if h.sum() > 0 else np.zeros_like(h, dtype=float)
        hists.append(p)
    bhatt = [float(np.sum(np.sqrt(hists[i] * hists[i + 1]))) for i in range(len(hists) - 1)]
    means = [float(np.mean(s)) if len(s) else np.nan for s in samples]
    stds = [float(np.std(s, ddof=1)) if len(s) > 1 else 0.0 for s in samples]
    return {
        "min_adjacent_bhattacharyya": round(min(bhatt), 3) if bhatt else None,
        "mean_adjacent_bhattacharyya": round(float(np.mean(bhatt)), 3) if bhatt else None,
        "n_low_overlap_pairs_lt_0p2": sum(b < 0.2 for b in bhatt),
        "adjacent_bhattacharyya": [round(b, 3) for b in bhatt],
        "window_mean_A": [round(10.0 * m, 2) if np.isfinite(m) else None for m in means],
        "window_sd_A": [round(10.0 * s, 2) for s in stds],
    }


def basin_free_energies(r_A: np.ndarray, F: np.ndarray) -> dict:
    """Compute both Boltzmann basin-integral dF and peak-to-plateau dF (bound <5 A -> released 8-10 A)."""
    b_mask = (r_A < 5.0) & np.isfinite(F)
    r_mask = (r_A >= 8.0) & (r_A <= 10.0) & np.isfinite(F)
    if not np.any(b_mask) or not np.any(r_mask):
        return {"dF_boltzmann_kJ": None, "dF_mean_minus_min_kJ": None, "r_global_min_A": None}

    fb, fr = F[b_mask], F[r_mask]
    # Exact 1D discrete Boltzmann integral (equal bin spacing cancels dr)
    f0 = min(float(np.min(fb)), float(np.min(fr)))
    zb = float(np.sum(np.exp(-(fb - f0) / KT)))
    zr = float(np.sum(np.exp(-(fr - f0) / KT)))
    df_boltz = -KT * math.log(zr / zb)
    df_mm = float(np.mean(fr) - np.min(fb))
    rmin = float(r_A[np.nanargmin(F)])
    return {
        "dF_boltzmann_kJ": round(df_boltz, 2),
        "dF_mean_minus_min_kJ": round(df_mm, 2),
        "r_global_min_A": round(rmin, 2),
        "F_min_bound_kJ": round(float(np.min(fb)), 2),
        "F_mean_8_10A_kJ": round(float(np.mean(fr)), 2),
    }


def analyze_dir(run_dir: Path, label: str) -> dict | None:
    sfile = run_dir / "samples.csv"
    mfile = run_dir / "run.json"
    if not sfile.is_file():
        return None
    with sfile.open("r", encoding="utf-8", newline="") as h:
        rows = list(csv.DictReader(h))
    if len(rows) < 100:
        return None

    meta = json.loads(mfile.read_text(encoding="utf-8")) if mfile.is_file() else {}
    chains = sorted({r["chain"] for r in rows})
    win_ids = sorted({int(r["window"]) for r in rows})
    win_centers = []
    for w in win_ids:
        cvals = [float(r["center_nm"]) for r in rows if int(r["window"]) == w]
        win_centers.append(cvals[0])
    centers = np.asarray(win_centers, dtype=float)
    k_umb = float(meta.get("k_umb", 4000.0 if "k4000" in str(run_dir) else 1500.0))
    edges = np.arange(min(centers) - 0.08, max(centers) + 0.08 + 1e-9, 0.01)

    chain_res = {}
    plot_data = {}
    for c in chains:
        per = [np.array([float(r["d_nm"]) for r in rows if r["chain"] == c and int(r["window"]) == w]) for w in win_ids]
        ov = window_overlap_metrics(per, edges)
        halves = {}
        for hname in ("all", "half1", "half2"):
            use = [p if hname == "all" else (p[:len(p) // 2] if hname == "half1" else p[len(p) // 2:]) for p in per]
            res = wham_lse(use, centers, k_umb, edges)
            r_A = res["mids_nm"] * 10.0
            fe = basin_free_energies(r_A, res["F_kJ"])
            halves[hname] = {
                "converged": res["converged"],
                "iters": res["iters"],
                **fe,
            }
            if hname == "all":
                plot_data[c] = {"r_A": r_A, "F_all": res["F_kJ"], "samples": per}
            elif hname == "half1":
                plot_data[c]["F_h1"] = res["F_kJ"]
            else:
                plot_data[c]["F_h2"] = res["F_kJ"]

        h1_df = halves["half1"]["dF_boltzmann_kJ"]
        h2_df = halves["half2"]["dF_boltzmann_kJ"]
        chain_res[c] = {
            "n_windows_sampled": len(win_ids),
            "overlap": ov,
            "pmf": halves,
            "half_split_diff_kJ": round(abs(h2_df - h1_df), 2) if (h1_df is not None and h2_df is not None) else None,
        }

    return {
        "label": label,
        "dir": str(run_dir.relative_to(PRDX2.parents[1])).replace("\\", "/"),
        "complete": mfile.is_file(),
        "k_umb_kJmol_nm2": k_umb,
        "n_windows_sampled": len(win_ids),
        "r0_range_A": [round(10.0 * float(centers[0]), 2), round(10.0 * float(centers[-1]), 2)],
        "chains": chain_res,
        "_plot": plot_data,
    }


def make_figure(runs: dict[str, dict]) -> str | None:
    if not runs:
        return None
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.4), dpi=170)
    palette = {
        "cym_hip": "#1d4ed8",
        "cym_hip_k4000": "#1e3a8a",
        "soh_bbmatched": "#ea580c",
    }
    for lbl, res in runs.items():
        col = next((v for k, v in palette.items() if k in lbl), "#444")
        for c, pd in res["_plot"].items():
            ls = "-" if c == "A" else "--"
            df_b = res["chains"][c]["pmf"]["all"]["dF_boltzmann_kJ"]
            tag = f"{lbl} ({c}, ΔF={df_b:+.1f})" if df_b is not None else f"{lbl} ({c})"
            ax1.plot(pd["r_A"], pd["F_all"], color=col, ls=ls, lw=1.8, label=tag)
            if "F_h1" in pd and "F_h2" in pd:
                lo = np.nanmin(np.vstack([pd["F_h1"], pd["F_h2"]]), axis=0)
                hi = np.nanmax(np.vstack([pd["F_h1"], pd["F_h2"]]), axis=0)
                ax1.fill_between(pd["r_A"], lo, hi, color=col, alpha=0.12)
        # Plot overlap profile on Panel B for chain A
        c0 = sorted(res["chains"])[0]
        ov = res["chains"][c0]["overlap"]["adjacent_bhattacharyya"]
        ax2.plot(np.arange(len(ov)), ov, marker="o", ms=4, lw=1.4, color=col, label=f"{lbl} (ch {c0})")

    ax1.axvspan(3.0, 5.0, color="#dbeafe", alpha=0.25, label="Bound basin (<5 Å)")
    ax1.axvspan(8.0, 10.0, color="#ffedd5", alpha=0.35, label="Released basin (8–10 Å)")
    ax1.set_xlabel("Cys51 Sγ – Arg127 Cζ distance r, Å")
    ax1.set_ylabel("Conditional 1D PMF F(r | LU backbone), kJ/mol")
    ax1.set_title("A. Charge-Lock Umbrella PMF (shaded = half1/half2 spread)")
    ax1.legend(fontsize=7.0, frameon=True)
    ax1.grid(alpha=0.25)

    ax2.axhline(0.2, color="#dc2626", ls="--", lw=1.1, label="Low-overlap warning (0.20)")
    ax2.set_xlabel("Adjacent window pair index (w → w+1)")
    ax2.set_ylabel("Bhattacharyya histogram overlap")
    ax2.set_ylim(-0.02, 1.05)
    ax2.set_title("B. Adjacent-Window Histogram Overlap")
    ax2.legend(fontsize=7.5)
    ax2.grid(alpha=0.25)

    fig.suptitle("PRDX2 Charge-Lock Umbrella Sampling Validation (no isotropic 2kT ln r removed; cancels in ΔΔF)", fontsize=9.8)
    fig.tight_layout()
    out_p = FIG_DIR / "umbrella_pmf.png"
    fig.savefig(out_p)
    plt.close(fig)
    return str(out_p.relative_to(PRDX2.parents[1])).replace("\\", "/")


def run_self_test():
    rng = np.random.default_rng(123)
    k_true = 1500.0
    centers = np.round(np.arange(0.35, 1.05, 0.05), 4)
    edges = np.arange(0.27, 1.13, 0.01)
    # Linear slope F_true(r) = slope * (r - 0.35) -> shifted Gaussian mean = r0 - slope/k
    slope = 40.0  # kJ/mol/nm -> +20 kJ/mol over 0.5 nm
    sigma = math.sqrt(KT / k_true)
    samples = [rng.normal(c - slope / k_true, sigma, size=2000) for c in centers]
    res = wham_lse(samples, centers, k_true, edges)
    assert res["converged"]
    mids, F = res["mids_nm"], res["F_kJ"]
    mask = (mids >= 0.40) & (mids <= 0.90) & np.isfinite(F)
    fit_slope = float(np.polyfit(mids[mask], F[mask], 1)[0])
    assert abs(fit_slope - slope) < 3.0, f"Recovered slope {fit_slope} != {slope}"
    print(json.dumps({"self_test": "passed", "true_slope": slope, "recovered_slope": round(fit_slope, 2)}))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()
    if args.self_test:
        run_self_test()
        return

    t0 = time.perf_counter()
    runs = {}
    for res_root in sorted(HERE.glob("results*")):
        if not res_root.is_dir():
            continue
        tag = res_root.name.replace("results_", "").replace("results", "")
        for sdir in sorted(p for p in res_root.iterdir() if p.is_dir()):
            lbl = f"{sdir.name}_{tag}" if tag else sdir.name
            r = analyze_dir(sdir, lbl)
            if r is not None:
                runs[lbl] = r

    if not runs:
        print("No umbrella sampling results yet.")
        return

    fig_p = make_figure(runs)
    clean = {k: {kk: vv for kk, vv in v.items() if kk != "_plot"} for k, v in runs.items()}
    out = {
        "provenance": {
            "generated_at_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
            "script": str(Path(__file__).resolve().relative_to(PRDX2.parents[1])).replace("\\", "/"),
            "python": platform.python_version(),
            "runtime_seconds": round(time.perf_counter() - t0, 3),
            "figure": fig_p,
            "jacobian_note": (
                "Raw 1D marginal PMF F(r) = -kT ln P(r) given restrained LU backbone (no isotropic 2kT ln r removed; "
                "atoms are sterically tethered in active site, and any radial Jacobian cancels identically in ddF)."
            ),
        },
        "runs": clean,
    }
    out_p = HERE / "umbrella_validation.json"
    out_p.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Validated umbrella runs {sorted(runs)} in {out['provenance']['runtime_seconds']}s -> {out_p}")
    for lbl, r in clean.items():
        for c, cr in r["chains"].items():
            pmf = cr["pmf"]["all"]
            ov = cr["overlap"]
            print(
                f"  {lbl:20s} ch {c} ({'DONE' if r['complete'] else 'LIVE'} {r['n_windows_sampled']:2d}w, k={r['k_umb_kJmol_nm2']:.0f}) | "
                f"dF_boltz={pmf['dF_boltzmann_kJ']} kJ/mol | dF_mm={pmf['dF_mean_minus_min_kJ']} | "
                f"half_diff={cr['half_split_diff_kJ']} | min_ov={ov['min_adjacent_bhattacharyya']} (low={ov['n_low_overlap_pairs_lt_0p2']})"
            )


if __name__ == "__main__":
    main()
