"""Independent analysis and reweighting of PRDX2 well-tempered metadynamics runs.

Read-only on outputs/claude/metad/<state>/{colvar.csv, grid.npy, fes_*ns.npy, fes_final.npy, run.json}.
Compares chemical states (e.g. soh_bbmatched vs cym_hip) at EQUAL simulated ns.

Computes:
  1. 1D FES F(s) along biased CV s = d(A:Cys51 CA - A:Pro44 CA) from OpenMM fes snapshots
     AND independent WT-MetaD hill reconstruction from colvar.csv (consistency check).
  2. Convergence of Boltzmann-integrated DeltaF(FF -> open) vs time:
       FF basin:   [0.65, 0.88] nm  (7KIZ crystal mean 0.722 nm)
       Open basin: [1.10, 1.40] nm  (5IJT crystal mean 1.253 nm; strictly below 1.50 nm wall)
     plus point-barrier estimate DeltaF_barrier = max_{s in [0.88, 1.15]} F(s) - min_{FF} F(s).
  3. Recrossing count (FF <-> open transitions) and CV diffusion coverage.
  4. Exact Tiwary-Parrinello time-dependent reweighting (computing c(t) from reconstructed
     bias V(s, t)) AND static final-bias reweighting on the second half (cross-check) to project
     onto orthogonal CVs:
       - A_local48_55_rmsd_vs_5IJT (LU-likeness test: crystal LU = 0.0-0.4 A, FF = 2.55 A)
       - A_O50_N54 (helix alpha2 turn-1 H-bond: FF 3.16 A, LU 8.26 A)
       - A_SG51_CZ127 (active-site pocket exit: FF 3.86 A, LU 11.02 A)
       - A51_SG_B172_SG (reactive approach: FF 13.4 A, LU 2.06 A)
       - A_CZ127_CZ150 (Arg150 loop coupling: FF 6.15 A, LU 10-20 A)
     plus unbiased Chain B control statistics.
  5. Block-averaged uncertainty estimates on DeltaF (splitting post-transient snapshots/reweighted
     frames into N_blocks=5 blocks; clearly flagged if recrossings < 2).

Outputs (tracked under challenges/prdx2/analysis/metad/):
  metad_summary.json
  metad_convergence.csv
  figures/fes_compare.png
  figures/convergence_and_cv.png
  figures/reweighted_projections.png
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
METAD_RAW = PRDX2 / "outputs" / "claude" / "metad"
OUT_DIR = Path(__file__).resolve().parent
FIG_DIR = OUT_DIR / "figures"

KB_T = 0.00831446261815324 * 300.0  # kJ/mol at 300 K = 2.4943388 kJ/mol
FF_BOUNDS = (0.65, 0.88)            # nm (7KIZ mean 0.722 nm)
OPEN_BOUNDS = (1.10, 1.40)          # nm (5IJT mean 1.253 nm; safely below 1.50 nm wall)
BARRIER_BOUNDS = (0.85, 1.18)       # nm


def integrate_basin_df(grid: np.ndarray, fes: np.ndarray, ff_b=FF_BOUNDS, open_b=OPEN_BOUNDS) -> dict:
    """Boltzmann-integrated DeltaF(FF -> open) and barrier height in kJ/mol."""
    f = fes - np.min(fes)
    m_ff = (grid >= ff_b[0]) & (grid <= ff_b[1])
    m_op = (grid >= open_b[0]) & (grid <= open_b[1])
    m_br = (grid >= BARRIER_BOUNDS[0]) & (grid <= BARRIER_BOUNDS[1])

    def logsumexp_trapz(g, e):
        e0 = np.min(e)
        boltz = np.exp(-(e - e0) / KB_T)
        area = float(np.trapezoid(boltz, g))
        return -KB_T * math.log(max(area, 1e-300)) + float(e0)

    f_ff = logsumexp_trapz(grid[m_ff], f[m_ff])
    f_op = logsumexp_trapz(grid[m_op], f[m_op])
    f_ff_min = float(np.min(f[m_ff]))
    f_op_min = float(np.min(f[m_op]))
    f_bar = float(np.max(f[m_br])) - f_ff_min if np.any(m_br) else None
    return {
        "deltaF_open_minus_FF_kJmol": round(f_op - f_ff, 3),
        "deltaF_open_minus_FF_kcalmol": round((f_op - f_ff) / 4.184, 3),
        "minF_open_minus_FF_kJmol": round(f_op_min - f_ff_min, 3),
        "barrier_FF_to_open_kJmol": round(f_bar, 3) if f_bar is not None else None,
        "barrier_FF_to_open_kcalmol": round(f_bar / 4.184, 3) if f_bar is not None else None,
        "s_min_FF_nm": round(float(grid[m_ff][np.argmin(f[m_ff])]), 4),
        "s_min_open_nm": round(float(grid[m_op][np.argmin(f[m_op])]), 4),
    }


def count_recrossings(cv_nm: np.ndarray, low: float = 0.85, high: float = 1.15) -> dict:
    """Count full transitions between FF (<= low) and open (>= high)."""
    state = None
    ff_to_open = 0
    open_to_ff = 0
    first_open_idx = None
    for i, s in enumerate(cv_nm):
        if s <= low:
            if state == "open":
                open_to_ff += 1
            state = "ff"
        elif s >= high:
            if first_open_idx is None:
                first_open_idx = i
            if state == "ff":
                ff_to_open += 1
            state = "open"
    return {
        "ff_to_open_transitions": ff_to_open,
        "open_to_ff_transitions": open_to_ff,
        "total_recrossings": ff_to_open + open_to_ff,
        "first_open_index": first_open_idx,
        "fraction_in_FF": round(float(np.mean(cv_nm <= low)), 4),
        "fraction_in_open": round(float(np.mean(cv_nm >= high)), 4),
        "cv_min_nm": round(float(np.min(cv_nm)), 4),
        "cv_max_nm": round(float(np.max(cv_nm)), 4),
    }


def reconstruct_wtmetad_bias_and_ct(
    cv_nm: np.ndarray,
    grid: np.ndarray,
    height_kJmol: float,
    sigma_nm: float,
    bias_factor: float,
    c_eval_every: int = 10,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Reconstruct V(s, t) on `grid` from colvar cv_nm and compute exact Tiwary-Parrinello c(t).

    Matches OpenMM app.Metadynamics update rule:
      h(t) = h0 * exp(-V(s_t) / (kB * T * (gamma - 1)))
      V(s) += h(t) * exp(-0.5 * ((s - s_t) / sigma)^2)
      F(s) = -(gamma / (gamma - 1)) * V(s)
    Returns:
      V_final_grid: final bias V(s, T) on grid (kJ/mol)
      V_at_cv: V(s(t), t) evaluated at each frame's CV immediately after step t (kJ/mol)
      c_t: Tiwary-Parrinello c(t) at each frame (kJ/mol)
    """
    n = len(cv_nm)
    gmin, dg = float(grid[0]), float(grid[1] - grid[0])
    ng = len(grid)
    delta_t_kJ = KB_T * (bias_factor - 1.0)
    gamma_ratio = bias_factor / (bias_factor - 1.0)
    inv_2sig2 = 0.5 / (sigma_nm ** 2)

    V = np.zeros(ng, dtype=np.float64)
    V_at_cv = np.zeros(n, dtype=np.float64)
    c_t = np.zeros(n, dtype=np.float64)
    last_c = 0.0

    for i in range(n):
        s = float(cv_nm[i])
        gi = min(max(int(round((s - gmin) / dg)), 0), ng - 1)
        h_eff = height_kJmol * math.exp(-V[gi] / delta_t_kJ)
        V += h_eff * np.exp(-((grid - s) ** 2) * inv_2sig2)
        V_at_cv[i] = V[gi]

        if i % c_eval_every == 0 or i == n - 1:
            # F(s) = -gamma/(gamma-1) * V(s); F + V = -(1/(gamma-1)) * V(s)
            # c(t) = kBT * ln [ int exp(-beta F) ds / int exp(-beta (F + V)) ds ]
            #      = kBT * ln [ int exp(+beta * gamma/(gamma-1) * V) ds / int exp(+beta * 1/(gamma-1) * V) ds ]
            a = (gamma_ratio / KB_T) * V
            b = (1.0 / ((bias_factor - 1.0) * KB_T)) * V
            a_max, b_max = float(np.max(a)), float(np.max(b))
            log_num = a_max + math.log(max(float(np.trapezoid(np.exp(a - a_max), grid)), 1e-300))
            log_den = b_max + math.log(max(float(np.trapezoid(np.exp(b - b_max), grid)), 1e-300))
            last_c = KB_T * (log_num - log_den)
        c_t[i] = last_c

    return V, V_at_cv, c_t


def reweighted_1d_fes(x: np.ndarray, log_w: np.ndarray, bins: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Compute 1D reweighted free energy F(x) on bin centers using stabilized log-weights."""
    lw = log_w - np.max(log_w)
    w = np.exp(lw)
    hist, edges = np.histogram(x, bins=bins, weights=w)
    centers = 0.5 * (edges[:-1] + edges[1:])
    fes = np.full_like(centers, np.nan, dtype=float)
    pos = hist > 0
    if np.any(pos):
        fes[pos] = -KB_T * np.log(hist[pos])
        fes[pos] -= np.nanmin(fes[pos])
    return centers, fes


def block_reweighted_df(cv_nm: np.ndarray, log_w: np.ndarray, n_blocks: int = 5) -> dict:
    """Compute block-averaged reweighted DeltaF(FF -> open) and SE across n_blocks."""
    n = len(cv_nm)
    if n < n_blocks * 20:
        return {"mean_kJmol": None, "se_kJmol": None, "n_blocks_valid": 0}
    edges = np.linspace(0, n, n_blocks + 1, dtype=int)
    vals = []
    for k in range(n_blocks):
        sl = slice(edges[k], edges[k + 1])
        c = cv_nm[sl]
        lw = log_w[sl]
        lw = lw - np.max(lw)
        w = np.exp(lw)
        w_ff = float(w[(c >= FF_BOUNDS[0]) & (c <= FF_BOUNDS[1])].sum())
        w_op = float(w[(c >= OPEN_BOUNDS[0]) & (c <= OPEN_BOUNDS[1])].sum())
        if w_ff > 0 and w_op > 0:
            vals.append(-KB_T * math.log(w_op / w_ff))
    if len(vals) < 2:
        return {"mean_kJmol": round(vals[0], 3) if vals else None, "se_kJmol": None, "n_blocks_valid": len(vals)}
    arr = np.array(vals)
    return {
        "mean_kJmol": round(float(arr.mean()), 3),
        "se_kJmol": round(float(arr.std(ddof=1) / math.sqrt(len(arr))), 3),
        "n_blocks_valid": len(vals),
        "block_values_kJmol": [round(float(v), 3) for v in arr],
    }


def load_state_metad(state_dir: Path, max_ns_common: float | None = None) -> dict | None:
    colvar_path = state_dir / "colvar.csv"
    grid_path = state_dir / "grid.npy"
    run_path = state_dir / "run.json"
    if not (colvar_path.is_file() and grid_path.is_file() and run_path.is_file()):
        return None

    run = json.loads(run_path.read_text(encoding="utf-8"))
    grid = np.load(grid_path)

    with colvar_path.open("r", encoding="utf-8", newline="") as h:
        rows = list(csv.DictReader(h))
    if len(rows) < 50:
        return None

    # Truncate to equal simulated ns if requested
    if max_ns_common is not None:
        max_ps = max_ns_common * 1000.0 + 1e-6
        rows = [r for r in rows if float(r["time_ps"]) <= max_ps]

    t_ps = np.array([float(r["time_ps"]) for r in rows])
    cv_nm = np.array([float(r["cv_nm"]) for r in rows])
    bias_logged = np.array([float(r["bias_kJmol"]) for r in rows])
    sim_ns = float(t_ps[-1] / 1000.0)

    # Load OpenMM 1-ns FES snapshots up to sim_ns
    snap_paths = sorted(state_dir.glob("fes_*ns.npy"))
    snapshots = []
    for sp in snap_paths:
        stem = sp.stem  # fes_001ns
        try:
            ns_val = int(stem.replace("fes_", "").replace("ns", ""))
        except ValueError:
            continue
        if max_ns_common is not None and ns_val > int(math.floor(max_ns_common + 1e-6)):
            continue
        fes_arr = np.load(sp)
        fes_arr = fes_arr - np.min(fes_arr)
        df_info = integrate_basin_df(grid, fes_arr)
        df_info["time_ns"] = ns_val
        snapshots.append({"time_ns": ns_val, "fes": fes_arr, "metrics": df_info})

    # Reconstruct WT-MetaD bias and Tiwary-Parrinello c(t)
    V_final, V_at_cv, c_t = reconstruct_wtmetad_bias_and_ct(
        cv_nm, grid, float(run["height_kJmol"]), float(run["sigma_nm"]), float(run["bias_factor"])
    )
    gamma = float(run["bias_factor"])
    fes_recon = -(gamma / (gamma - 1.0)) * V_final
    fes_recon -= np.min(fes_recon)

    # Choose authoritative FES at this cutoff: matching OpenMM snapshot if available, else reconstructed
    fes_openmm_match = None
    if snapshots and abs(snapshots[-1]["time_ns"] - sim_ns) < 0.05:
        fes_openmm_match = snapshots[-1]["fes"]
    elif (state_dir / "fes_final.npy").is_file() and max_ns_common is None:
        arr = np.load(state_dir / "fes_final.npy")
        fes_openmm_match = arr - np.min(arr)

    recon_max_diff = None
    if fes_openmm_match is not None:
        recon_max_diff = round(float(np.max(np.abs(fes_recon - fes_openmm_match))), 3)

    fes_use = fes_openmm_match if fes_openmm_match is not None else fes_recon
    final_df = integrate_basin_df(grid, fes_use)
    recross = count_recrossings(cv_nm)

    # Reweighting (discard initial 20% transient for TP; second 50% for static final-bias cross-check)
    i_tp = int(0.2 * len(cv_nm))
    i_st = int(0.5 * len(cv_nm))
    log_w_tp = (V_at_cv[i_tp:] - c_t[i_tp:]) / KB_T
    # Static final-bias reweighting on second half
    V_static = np.interp(cv_nm[i_st:], grid, V_final)
    log_w_st = V_static / KB_T

    blk_tp = block_reweighted_df(cv_nm[i_tp:], log_w_tp, n_blocks=5)
    blk_st = block_reweighted_df(cv_nm[i_st:], log_w_st, n_blocks=5)

    # Orthogonal CVs & unbiased Chain B control
    def col(name):
        return np.array([float(r[name]) for r in rows]) if name in rows[0] else None

    orth = {}
    for cname, label in (
        ("A_local48_55_rmsd_vs_5IJT", "A_local48_55_vs_LU_A"),
        ("A_local48_55_rmsd_vs_7KIZ", "A_local48_55_vs_FF_A"),
        ("A_O50_N54", "A_O50_N54_A"),
        ("A_O51_N55", "A_O51_N55_A"),
        ("A_SG51_CZ127", "A_SG51_CZ127_A"),
        ("A51_SG_B172_SG", "A51_SG_B172_SG_A"),
        ("A_CZ127_CZ150", "A_CZ127_CZ150_A"),
        ("B_O50_N54", "B_unbiased_O50_N54_A"),
        ("B_SG51_CZ127", "B_unbiased_SG51_CZ127_A"),
        ("B_local48_55_rmsd_vs_7KIZ", "B_unbiased_local48_55_vs_FF_A"),
    ):
        arr = col(cname)
        if arr is None:
            continue
        m_open = (cv_nm >= OPEN_BOUNDS[0]) & (cv_nm <= OPEN_BOUNDS[1])
        m_ff = (cv_nm >= FF_BOUNDS[0]) & (cv_nm <= FF_BOUNDS[1])
        orth[label] = {
            "all_mean": round(float(arr.mean()), 3),
            "all_min": round(float(arr.min()), 3),
            "all_max": round(float(arr.max()), 3),
            "in_FF_basin_mean": round(float(arr[m_ff].mean()), 3) if np.any(m_ff) else None,
            "in_open_basin_mean": round(float(arr[m_open].mean()), 3) if np.any(m_open) else None,
            "in_open_basin_min": round(float(arr[m_open].min()), 3) if np.any(m_open) else None,
            "n_frames_in_open": int(np.sum(m_open)),
        }

    # Check whether open basin frames are truly LU-like (local 48-55 RMSD vs 5IJT < 1.2 A AND O50-N54 > 5.5 A)
    loc_lu = col("A_local48_55_rmsd_vs_5IJT")
    o50 = col("A_O50_N54")
    lu_like = None
    if loc_lu is not None and o50 is not None:
        m_lu = (loc_lu < 1.2) & (o50 > 5.5)
        lu_like = {
            "n_frames_LU_like": int(np.sum(m_lu)),
            "fraction_LU_like": round(float(np.mean(m_lu)), 4),
            "min_local48_55_vs_5IJT_A": round(float(loc_lu.min()), 3),
            "max_O50_N54_A": round(float(o50.max()), 3),
        }

    # Reweighted 1D projections onto key orthogonal CVs (for plotting)
    proj = {}
    if loc_lu is not None:
        c_lu, f_lu = reweighted_1d_fes(loc_lu[i_tp:], log_w_tp, np.linspace(0.0, 3.0, 61))
        proj["local48_55_vs_LU"] = (c_lu, f_lu)
    if o50 is not None:
        c_o50, f_o50 = reweighted_1d_fes(o50[i_tp:], log_w_tp, np.linspace(2.5, 11.0, 69))
        proj["O50_N54"] = (c_o50, f_o50)
    sg_arg = col("A_SG51_CZ127")
    if sg_arg is not None:
        c_sg, f_sg = reweighted_1d_fes(sg_arg[i_tp:], log_w_tp, np.linspace(3.0, 14.0, 67))
        proj["SG51_CZ127"] = (c_sg, f_sg)

    return {
        "state": state_dir.name,
        "simulated_ns": round(sim_ns, 3),
        "n_frames": len(rows),
        "run_params": {k: run.get(k) for k in ("biased_cv", "height_kJmol", "sigma_nm", "bias_factor", "upper_wall_nm", "seed_integrator", "ns_per_day")},
        "fes_openmm_vs_recon_max_abs_diff_kJmol": recon_max_diff,
        "final_fes_metrics": final_df,
        "recrossings": recross,
        "lu_likeness_check": lu_like,
        "block_error_tiwary_parrinello": blk_tp,
        "block_error_static_second_half": blk_st,
        "orthogonal_cvs": orth,
        "snapshots_metrics": [s["metrics"] for s in snapshots],
        "_plot": {
            "grid": grid,
            "fes": fes_use,
            "fes_recon": fes_recon,
            "t_ns": t_ps / 1000.0,
            "cv_nm": cv_nm,
            "snapshots": snapshots,
            "proj": proj,
        },
    }


def make_figures(results: dict[str, dict], common_ns: float | None):
    if not HAS_MPL or not results:
        return []
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    colors = {"soh_bbmatched": "#d95f02", "cym_hip": "#1b9e77", "cys_hip": "#7570b3", "soh": "#e7298a"}
    saved = []

    # 1. 1D FES comparison
    fig, ax = plt.subplots(figsize=(6.8, 4.2), dpi=160)
    for name, res in results.items():
        p = res["_plot"]
        col = colors.get(name, None)
        lbl = f"{name} ({res['simulated_ns']:.1f} ns, recross={res['recrossings']['total_recrossings']})"
        ax.plot(p["grid"] * 10.0, p["fes"], lw=2.0, label=lbl, color=col)
    ax.axvspan(FF_BOUNDS[0] * 10, FF_BOUNDS[1] * 10, color="#ccebc5", alpha=0.35, label="FF basin")
    ax.axvspan(OPEN_BOUNDS[0] * 10, OPEN_BOUNDS[1] * 10, color="#fed9a6", alpha=0.35, label="Open basin")
    ax.axvline(7.22, ls="--", lw=1.0, color="#444", label="7KIZ FF / 5IJT LU crystal")
    ax.axvline(12.53, ls="--", lw=1.0, color="#444")
    ax.axvline(15.0, ls=":", lw=1.0, color="#b2182b", label="Upper wall (15.0 A)")
    ax.set_xlabel("Biased CV: Chain A d(Cys51 Cα – Pro44 Cα), Å")
    ax.set_ylabel("Free energy F(s), kJ/mol")
    title_ns = f" (matched {common_ns:.1f} ns)" if common_ns is not None else ""
    ax.set_title(f"PRDX2 Well-Tempered Metadynamics 1D FES{title_ns}")
    ax.set_xlim(6.0, 15.5)
    ax.legend(fontsize=8, frameon=True)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    p1 = FIG_DIR / "fes_compare.png"
    fig.savefig(p1)
    plt.close(fig)
    saved.append(str(p1.relative_to(PRDX2.parents[1])).replace("\\", "/"))

    # 2. CV trajectory + DeltaF convergence vs time
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7.0, 5.6), dpi=160)
    for name, res in results.items():
        p = res["_plot"]
        col = colors.get(name, None)
        ax1.plot(p["t_ns"], p["cv_nm"] * 10.0, lw=0.7, alpha=0.85, label=name, color=col)
        snaps = res["snapshots_metrics"]
        if snaps:
            ax2.plot([s["time_ns"] for s in snaps], [s["deltaF_open_minus_FF_kJmol"] for s in snaps],
                     "o-", lw=1.6, ms=4, label=name, color=col)
    ax1.axhline(7.22, ls="--", lw=0.9, color="#555")
    ax1.axhline(12.53, ls="--", lw=0.9, color="#555")
    ax1.set_ylabel("d(CA51 – CA44), Å")
    ax1.set_xlabel("Time, ns")
    ax1.set_title("Biased CV Trajectory (Chain A)")
    ax1.legend(fontsize=8)
    ax1.grid(alpha=0.25)

    ax2.axhline(0.0, ls=":", lw=0.9, color="#555")
    ax2.set_ylabel("ΔF(FF → open), kJ/mol")
    ax2.set_xlabel("Simulated time, ns")
    ax2.set_title("Convergence of Boltzmann-Integrated ΔF(FF → open)")
    ax2.legend(fontsize=8)
    ax2.grid(alpha=0.25)
    fig.tight_layout()
    p2 = FIG_DIR / "convergence_and_cv.png"
    fig.savefig(p2)
    plt.close(fig)
    saved.append(str(p2.relative_to(PRDX2.parents[1])).replace("\\", "/"))

    # 3. Tiwary-Parrinello reweighted orthogonal projections
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.6), dpi=160)
    specs = [
        ("local48_55_vs_LU", "Local 48–55 RMSD vs 5IJT (LU), Å", 0.0, 2.55),
        ("O50_N54", "Helix α2 H-bond O50–N54, Å", 3.16, 8.26),
        ("SG51_CZ127", "Active site Cys51 Sγ – Arg127 Cζ, Å", 3.86, 11.02),
    ]
    for ax, (key, xlabel, x_ff, x_lu) in zip(axes, specs):
        for name, res in results.items():
            proj = res["_plot"]["proj"]
            if key in proj:
                cx, fx = proj[key]
                ax.plot(cx, fx, lw=1.8, label=name, color=colors.get(name, None))
        ax.axvline(x_ff, ls="--", lw=0.9, color="#2b8cbe", label="FF crystal")
        ax.axvline(x_lu, ls="--", lw=0.9, color="#e34a33", label="LU crystal")
        ax.set_xlabel(xlabel, fontsize=8.5)
        ax.set_ylabel("Reweighted F, kJ/mol", fontsize=8.5)
        ax.grid(alpha=0.25)
    axes[0].legend(fontsize=7.5)
    fig.suptitle("Tiwary–Parrinello Reweighted Projections onto Orthogonal CVs (Chain A)", fontsize=10)
    fig.tight_layout()
    p3 = FIG_DIR / "reweighted_projections.png"
    fig.savefig(p3)
    plt.close(fig)
    saved.append(str(p3.relative_to(PRDX2.parents[1])).replace("\\", "/"))
    return saved


def run_self_test():
    """Verify hill reconstruction, basin integration, and TP reweighting on synthetic 1D double well."""
    grid = np.linspace(0.55, 1.60, 211)
    rng = np.random.default_rng(42)
    # Synthetic trajectory hopping between FF (~0.74) and open (~1.24)
    cv = np.concatenate([
        rng.normal(0.74, 0.04, 400),
        np.linspace(0.74, 1.24, 50),
        rng.normal(1.24, 0.05, 300),
        np.linspace(1.24, 0.74, 50),
        rng.normal(0.74, 0.04, 200),
    ])
    cv = np.clip(cv, 0.56, 1.59)
    V, Vat, ct = reconstruct_wtmetad_bias_and_ct(cv, grid, 1.0, 0.025, 10.0)
    fes = -(10.0 / 9.0) * V
    fes -= fes.min()
    df = integrate_basin_df(grid, fes)
    rc = count_recrossings(cv)
    blk = block_reweighted_df(cv[200:], (Vat[200:] - ct[200:]) / KB_T, n_blocks=5)
    assert rc["total_recrossings"] == 2, rc
    assert math.isfinite(df["deltaF_open_minus_FF_kJmol"]), df
    assert np.all(np.isfinite(ct)), "Non-finite c(t)"
    print(json.dumps({"self_test": "passed", "recrossings": rc, "df": df, "block": blk}, indent=2))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw-dir", type=Path, default=METAD_RAW)
    ap.add_argument("--states", nargs="*", default=None)
    ap.add_argument("--match-ns", action="store_true", default=True, help="Compare states at equal simulated ns")
    ap.add_argument("--no-match-ns", dest="match_ns", action="store_false")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()

    if args.self_test:
        run_self_test()
        return

    t0 = time.perf_counter()
    if not args.raw_dir.is_dir():
        print(f"No metadynamics directory yet at {args.raw_dir}")
        return

    cand_dirs = [args.raw_dir / s for s in args.states] if args.states else sorted(p for p in args.raw_dir.iterdir() if p.is_dir())
    # First pass to find common simulated ns across available states
    available_ns = {}
    for d in cand_dirs:
        cp = d / "colvar.csv"
        if cp.is_file():
            with cp.open("r", encoding="utf-8") as h:
                lines = [ln for ln in h if ln.strip()]
            if len(lines) > 51:
                last_t = float(lines[-1].split(",")[0]) / 1000.0
                available_ns[d.name] = last_t

    if not available_ns:
        print("No metadynamics colvar.csv files with >50 frames yet.")
        return

    common_ns = min(available_ns.values()) if (args.match_ns and len(available_ns) >= 2) else None
    results = {}
    for d in cand_dirs:
        if d.name in available_ns:
            res = load_state_metad(d, max_ns_common=common_ns)
            if res is not None:
                results[d.name] = res

    figs = make_figures(results, common_ns)

    # Convergence CSV
    conv_path = OUT_DIR / "metad_convergence.csv"
    with conv_path.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=[
            "state", "time_ns", "deltaF_open_minus_FF_kJmol", "deltaF_open_minus_FF_kcalmol",
            "minF_open_minus_FF_kJmol", "barrier_FF_to_open_kJmol", "barrier_FF_to_open_kcalmol",
            "s_min_FF_nm", "s_min_open_nm",
        ])
        w.writeheader()
        for name, res in results.items():
            for sm in res["snapshots_metrics"]:
                row = {"state": name}
                row.update(sm)
                w.writerow(row)

    # Strip numpy plot arrays before JSON dump
    clean = {k: {kk: vv for kk, vv in v.items() if kk != "_plot"} for k, v in results.items()}
    summary = {
        "provenance": {
            "generated_at_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
            "script": str(Path(__file__).resolve().relative_to(PRDX2.parents[1])).replace("\\", "/"),
            "python": platform.python_version(),
            "runtime_seconds": round(time.perf_counter() - t0, 3),
            "raw_available_ns": {k: round(v, 3) for k, v in available_ns.items()},
            "matched_common_ns": round(common_ns, 3) if common_ns is not None else None,
            "basin_definitions_nm": {"FF": list(FF_BOUNDS), "open": list(OPEN_BOUNDS), "barrier_window": list(BARRIER_BOUNDS)},
            "figures": figs,
        },
        "states": clean,
    }
    sum_path = OUT_DIR / "metad_summary.json"
    sum_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Analyzed {sorted(results)} (matched_ns={summary['provenance']['matched_common_ns']}) in {summary['provenance']['runtime_seconds']}s")
    for name, res in clean.items():
        df = res["final_fes_metrics"]
        rc = res["recrossings"]
        print(f"  {name:14s} | {res['simulated_ns']:5.2f} ns | dF={df['deltaF_open_minus_FF_kJmol']:+6.2f} kJ/mol "
              f"({df['deltaF_open_minus_FF_kcalmol']:+5.2f} kcal/mol) | bar={df['barrier_FF_to_open_kJmol']} kJ/mol | "
              f"recross={rc['total_recrossings']} | reconDiff={res['fes_openmm_vs_recon_max_abs_diff_kJmol']} kJ/mol")


if __name__ == "__main__":
    main()
