"""Analysis of unbiased 1 ns release (snap-back) trajectories from TMD LU endpoints.

Read-only on challenges/prdx2/analysis/release/results/<state>/release_NN.csv.

For every release trajectory x chain:
  - First refolding time (ps) for each individual FF criterion (sustained >= 10 ps to avoid
    1-frame noise) AND joint simultaneous refolding:
      * local48_55_rmsd_vs_7KIZ < 1.0 A
      * O50_N54 < 4.0 A
      * SG51_CZ127 < 5.0 A
    or "stayed_open_at_1ns" if not jointly refolded.
  - Final 100 ps (900-1000 ps) mean CVs: local_vs_FF, local_vs_LU, O50-N54, O51-N55,
    SG51-CZ127, SG51-OG1_48, SG51-SG172' (checks productive Cr approach!), and CZ127-CZ150.
  - Publication-ready multi-panel trace figure for Report 02:
    challenges/prdx2/analysis/release/figures/release_traces.png

Outputs (tracked under challenges/prdx2/analysis/release/):
  release_summary.json
  release_table.csv
  figures/release_traces.png
"""

from __future__ import annotations

import argparse
import csv
import json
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

SUSTAIN_FRAMES = 10  # >= 10 consecutive 1-ps frames (10 ps)


def first_sustained_time(t_ps: np.ndarray, cond: np.ndarray, sustain: int = SUSTAIN_FRAMES) -> float | None:
    """Return first time t_ps[i] where `cond` stays True for `sustain` consecutive frames."""
    if len(cond) < sustain:
        return None
    run = 0
    for i, ok in enumerate(cond):
        run = run + 1 if ok else 0
        if run >= sustain:
            return round(float(t_ps[i - sustain + 1]), 1)
    return None


def analyze_state(state_dir: Path) -> dict | None:
    files = sorted(state_dir.glob("release_*.csv"))
    if not files:
        return None

    traces = []
    for rf in files:
        end_id = int(rf.stem.split("_")[1])
        with rf.open("r", encoding="utf-8", newline="") as h:
            rows = list(csv.DictReader(h))
        if len(rows) < 20:
            continue

        t_ps = np.array([float(r["time_ps"]) for r in rows])
        chains = [c for c in ("A", "B", "E", "F") if f"{c}_O50_N54" in rows[0]]
        for c in chains:
            partner = [o for o in chains if o != c][0]
            loc_ff = np.array([float(r[f"{c}_local48_55_rmsd_vs_7KIZ"]) for r in rows])
            loc_lu = np.array([float(r[f"{c}_local48_55_rmsd_vs_5IJT"]) for r in rows])
            o50 = np.array([float(r[f"{c}_O50_N54"]) for r in rows])
            o51 = np.array([float(r[f"{c}_O51_N55"]) for r in rows])
            sg_arg_col = next((col for col in (f"{c}_SG51_CZ127", f"{c}_SG51_CB127") if col in rows[0]), None)
            sg_arg = np.array([float(r[sg_arg_col]) for r in rows]) if sg_arg_col else None
            sg_thr = np.array([float(r[f"{c}_SG51_OG1_48"]) for r in rows])
            sg_cr = np.array([float(r[f"{c}51_SG_{partner}172_SG"]) for r in rows])
            r127_150 = np.array([float(r[f"{c}_CZ127_CZ150"]) for r in rows]) if f"{c}_CZ127_CZ150" in rows[0] else None

            c_loc = loc_ff < 1.0
            c_o50 = o50 < 4.0
            c_arg = (sg_arg < 5.0) if (sg_arg is not None and sg_arg_col.endswith("CZ127")) else None
            c_joint = (c_loc & c_o50 & c_arg) if c_arg is not None else (c_loc & c_o50)

            t_loc = first_sustained_time(t_ps, c_loc)
            t_o50 = first_sustained_time(t_ps, c_o50)
            t_arg = first_sustained_time(t_ps, c_arg) if c_arg is not None else None
            t_joint = first_sustained_time(t_ps, c_joint)

            # Final 100 ps averages
            tail_mask = t_ps >= max(t_ps[-1] - 100.0, t_ps[0])
            end_ff = float(loc_ff[tail_mask].mean())
            end_lu = float(loc_lu[tail_mask].mean())
            end_o50 = float(o50[tail_mask].mean())
            end_arg = float(sg_arg[tail_mask].mean()) if sg_arg is not None else None

            arg_ok = (end_arg < 5.0) if (end_arg is not None and sg_arg_col.endswith("CZ127")) else True
            if t_joint is not None and end_ff < 1.0 and end_o50 < 4.0 and arg_ok:
                outcome = "refolded_to_FF"
            elif end_lu < 1.2 and end_o50 > 5.0:
                outcome = "stayed_LU_open"
            else:
                outcome = "partial_or_intermediate"

            traces.append({
                "state": state_dir.name,
                "end_id": end_id,
                "chain": c,
                "duration_ps": round(float(t_ps[-1]), 1),
                "outcome": outcome,
                "t_refold_joint_ps": t_joint,
                "t_local_vs_FF_lt_1A_ps": t_loc,
                "t_O50_N54_lt_4A_ps": t_o50,
                "t_SG51_CZ127_lt_5A_ps": t_arg,
                "start_local_vs_LU_A": round(float(loc_lu[0]), 2),
                "start_O50_N54_A": round(float(o50[0]), 2),
                "start_SG51_CZ127_A": round(float(sg_arg[0]), 2) if sg_arg is not None else None,
                "end100ps_local_vs_FF_A": round(end_ff, 2),
                "end100ps_local_vs_LU_A": round(end_lu, 2),
                "end100ps_O50_N54_A": round(end_o50, 2),
                "end100ps_O51_N55_A": round(float(o51[tail_mask].mean()), 2),
                "end100ps_SG51_CZ127_A": round(end_arg, 2) if end_arg is not None else None,
                "end100ps_SG51_OG1_48_A": round(float(sg_thr[tail_mask].mean()), 2),
                "end100ps_SG51_SG172p_A": round(float(sg_cr[tail_mask].mean()), 2),
                "min_SG51_SG172p_A": round(float(sg_cr.min()), 2),
                "max_CZ127_CZ150_A": round(float(r127_150.max()), 2) if r127_150 is not None else None,
                "_series": {"t_ps": t_ps, "loc_ff": loc_ff, "loc_lu": loc_lu, "o50": o50, "sg_arg": sg_arg},
            })

    if not traces:
        return None

    outcomes = {}
    for tr in traces:
        outcomes[tr["outcome"]] = outcomes.get(tr["outcome"], 0) + 1

    joint_times = [tr["t_refold_joint_ps"] for tr in traces if tr["t_refold_joint_ps"] is not None]
    arg_ends = [tr["end100ps_SG51_CZ127_A"] for tr in traces if tr["end100ps_SG51_CZ127_A"] is not None]
    return {
        "state": state_dir.name,
        "n_trajectories": len(traces),
        "outcome_counts": outcomes,
        "n_joint_refolded": len(joint_times),
        "median_refold_time_ps": round(float(np.median(joint_times)), 1) if joint_times else None,
        "mean_end100ps_local_vs_FF_A": round(float(np.mean([tr["end100ps_local_vs_FF_A"] for tr in traces])), 2),
        "mean_end100ps_O50_N54_A": round(float(np.mean([tr["end100ps_O50_N54_A"] for tr in traces])), 2),
        "mean_end100ps_SG51_CZ127_A": round(float(np.mean(arg_ends)), 2) if arg_ends else None,
        "traces": traces,
    }


def make_figure(states: dict[str, dict]) -> str | None:
    if not HAS_MPL or not states:
        return None
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    order = [s for s in ("cym_hip", "soh_bbmatched", "cys_hip", "cym", "cys") if s in states] + \
            [s for s in sorted(states) if s not in ("cym_hip", "soh_bbmatched", "cys_hip", "cym", "cys")]
    palette = {"cym_hip": "#1b9e77", "cym": "#66c2a5", "soh_bbmatched": "#d95f02", "cys_hip": "#7570b3", "cys": "#9e9ac8"}

    fig, axes = plt.subplots(1, 3, figsize=(12.4, 3.9), dpi=170)
    panels = [
        ("loc_ff", "Local 48–55 RMSD vs 7KIZ (FF), Å", 1.0, "FF refold (<1.0 Å)"),
        ("o50", "Helix α2 H-bond O50–N54, Å", 4.0, "FF refold (<4.0 Å)"),
        ("sg_arg", "Active site Cys51 Sγ – Arg127 Cζ, Å", 5.0, "Pocket re-entry (<5.0 Å)"),
    ]
    for ax, (key, ylabel, thr, thr_lbl) in zip(axes, panels):
        for name in order:
            col = palette.get(name, None)
            for idx_t, tr in enumerate(states[name]["traces"]):
                s = tr["_series"]
                if s[key] is None:
                    continue
                lbl = f"{name} (n={states[name]['n_trajectories']})" if idx_t == 0 else None
                ax.plot(s["t_ps"] / 1000.0, s[key], lw=1.1, alpha=0.82, color=col, label=lbl)
        ax.axhline(thr, ls="--", lw=1.0, color="#333", label=thr_lbl)
        ax.set_xlabel("Unbiased release time, ns")
        ax.set_ylabel(ylabel, fontsize=8.5)
        ax.grid(alpha=0.25)
    axes[0].legend(fontsize=7.5, frameon=True)
    fig.suptitle("Unbiased 1 ns Release from TMD LU Endpoints (snap-back vs LU persistence)", fontsize=10)
    fig.tight_layout()
    out_p = FIG_DIR / "release_traces.png"
    fig.savefig(out_p)
    plt.close(fig)
    return str(out_p.relative_to(PRDX2.parents[1])).replace("\\", "/")


def run_self_test():
    t = np.arange(0.0, 1001.0, 1.0)
    cond = t >= 120.0
    assert first_sustained_time(t, cond, 10) == 120.0
    spike = np.zeros_like(t, dtype=bool)
    spike[50:55] = True  # only 5 ps transient -> ignored
    spike[300:320] = True
    assert first_sustained_time(t, spike, 10) == 300.0
    print(json.dumps({"self_test": "passed"}))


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
        print(f"No release results directory yet at {args.results_dir}")
        return

    states = {}
    for sub in sorted(p for p in args.results_dir.iterdir() if p.is_dir()):
        res = analyze_state(sub)
        if res is not None:
            states[sub.name] = res

    if not states:
        print("No completed release_*.csv files yet.")
        return

    fig_path = make_figure(states)

    csv_path = HERE / "release_table.csv"
    fields = [
        "state", "end_id", "chain", "duration_ps", "outcome",
        "t_refold_joint_ps", "t_local_vs_FF_lt_1A_ps", "t_O50_N54_lt_4A_ps", "t_SG51_CZ127_lt_5A_ps",
        "start_local_vs_LU_A", "end100ps_local_vs_FF_A", "end100ps_local_vs_LU_A",
        "end100ps_O50_N54_A", "end100ps_SG51_CZ127_A", "end100ps_SG51_SG172p_A", "min_SG51_SG172p_A", "max_CZ127_CZ150_A",
    ]
    with csv_path.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=fields)
        w.writeheader()
        for st_name, st in states.items():
            for tr in st["traces"]:
                w.writerow({k: tr[k] for k in fields})

    clean = {}
    for st_name, st in states.items():
        st_copy = dict(st)
        st_copy["traces"] = [{k: v for k, v in tr.items() if k != "_series"} for tr in st["traces"]]
        clean[st_name] = st_copy

    summary = {
        "provenance": {
            "generated_at_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
            "script": str(Path(__file__).resolve().relative_to(PRDX2.parents[1])).replace("\\", "/"),
            "python": platform.python_version(),
            "runtime_seconds": round(time.perf_counter() - t0, 3),
            "refold_criteria": "Sustained >=10 ps: local48_55_vs_7KIZ < 1.0 A AND O50_N54 < 4.0 A AND SG51_CZ127 < 5.0 A",
            "figure": fig_path,
        },
        "states": clean,
    }
    sum_path = HERE / "release_summary.json"
    sum_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Analyzed release states {sorted(states)} in {summary['provenance']['runtime_seconds']}s -> {sum_path}")
    for name, st in clean.items():
        print(f"  {name:14s} (n={st['n_trajectories']}) | outcomes={st['outcome_counts']} | "
              f"med_t_refold={st['median_refold_time_ps']} ps | end100ps: locFF={st['mean_end100ps_local_vs_FF_A']} A, "
              f"O50-N54={st['mean_end100ps_O50_N54_A']} A, SG51-CZ127={st['mean_end100ps_SG51_CZ127_A']} A")


if __name__ == "__main__":
    main()
