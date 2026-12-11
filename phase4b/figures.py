"""Render the persisted independent outcomes without refitting spectra."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np

from .analysis import read_rows
from .integrity import LEVELS, METHODS, SCENARIOS


LABELS = {"clean_matched": "Clean matched", "elevated_white": "Elevated white noise", "correlated": "Correlated noise",
          "drift": "Frequency/phase drift", "sparse": "Sparse corruption", "periodic_lipid": "Periodic lipid",
          "mm_mismatch": "MM mismatch", "combined_adverse": "Combined adverse"}
STYLE = {"B3-new": ("#616776", "o"), "A1": ("#14637f", "s"), "A3": ("#b84b29", "D"),
         "A4": ("#644d83", "^"), "PCARA": ("#43806e", "x")}


def main(stats, benchmark, out):
    out.mkdir(parents=True, exist_ok=False)
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 300})
    method_rows = read_rows(stats / "scenario_level_results.csv")
    paired_rows = read_rows(stats / "paired_comparison.csv")
    bootstrap_rows = read_rows(stats / "bootstrap_summaries.csv")
    failure_rows = read_rows(stats / "failure_fallback_summary.csv")
    detail = read_rows(benchmark / "independent_benchmark.csv")

    def save(fig, name):
        fig.savefig(out / (name + ".png"), bbox_inches="tight")
        plt.close(fig)

    index = {(r["scenario"], int(r["na"]), r["method"]): r for r in method_rows}
    fig, axes = plt.subplots(2, 4, figsize=(12, 6.3), layout="constrained", sharex=True)
    for s, ax in zip(SCENARIOS, axes.flat):
        for m, (color, marker) in STYLE.items():
            trace = [float(index[s, na, m]["projection_nrmse_rms_truth"] or np.nan) for na in LEVELS]
            ax.plot(range(4), trace, "-", lw=1.25, ms=4, color=color, marker=marker, label=m, mfc="white")
        ax.set_title(LABELS[s])
        ax.set_xticks(range(4), LEVELS)
        ax.grid(alpha=.20)
    for ax in axes[:, 0]:
        ax.set_ylabel("Waveform projection NRMSE")
    for ax in axes[-1, :]:
        ax.set_xlabel("NA (transients)")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncol=5, frameon=False)
    fig.suptitle("Independent fit accuracy by scenario and averaging method")
    save(fig, "01_projection_nrmse")

    index = {(r["scenario"], int(r["na"]), r["method"], r["comparator"]): r for r in paired_rows}
    pairs = tuple(dict.fromkeys((r["method"], r["comparator"]) for r in paired_rows))
    vmax = max(.001, max(abs(float(r["delta_nrmse"])) for r in paired_rows if r["delta_nrmse"]))
    fig, axarr = plt.subplots(1, 4, figsize=(13, 4.6), layout="constrained", sharey=True)
    norm = TwoSlopeNorm(vcenter=0., vmin=-vmax, vmax=vmax)
    for ax, (m,c) in zip(axarr, pairs):
        values = np.array([[float(index[s, na, m, c]["delta_nrmse"] or np.nan) for na in LEVELS] for s in SCENARIOS])
        im = ax.imshow(values, cmap="PuOr_r", norm=norm, aspect="auto")
        for (j, i), val in np.ndenumerate(values):
            label = "–" if not np.isfinite(val) else ("0" if abs(val)<.00005 else f"{val:+.3f}")
            ax.text(i, j, label, ha="center", va="center", color="white" if abs(val) > .63*vmax else "black", fontsize=8)
        ax.set(title=f"{m} vs {c}", xlabel="NA (transients)")
        ax.set_xticks(range(4), LEVELS)
    axarr[0].set_yticks(range(8), [LABELS[s] for s in SCENARIOS])
    fig.colorbar(im, ax=axarr, label="Paired NRMSE difference (method − comparator)", shrink=.8)
    save(fig, "02_paired_differences")

    bounds = {(r["scenario"], int(r["na"]), r["method"], r["comparator"]): r for r in bootstrap_rows}
    fig, axes = plt.subplots(2, 2, figsize=(10, 6.3), layout="constrained", sharex=True)
    emphasis = (("clean_matched", "A3", "B3-new"), ("sparse", "A3", "A1"),
                ("periodic_lipid", "A4", "A3"), ("combined_adverse", "PCARA", "A4"))
    for ax, (s,m,c) in zip(axes.flat, emphasis):
        for i, na in enumerate(LEVELS):
            key = (s, na, m, c)
            bounds_row = bounds[key]
            delta = float(index[key]["delta_nrmse"] or np.nan)
            lo, hi = (float(bounds_row["delta_nrmse_"+side] or np.nan) for side in ("low", "high"))
            ax.vlines(i, lo, hi, color="#14637f", lw=1.4)
            ax.scatter(i, delta, color="#b84b29", s=22, zorder=3)
        ax.axhline(0, color="0.28", lw=.8)
        ax.set_title(f"{LABELS[s]} · {m} vs {c}")
        ax.set_xticks(range(4), LEVELS)
        ax.grid(alpha=.20)
    for ax in axes[:, 0]:
        ax.set_ylabel("Paired NRMSE difference")
    for ax in axes[-1, :]:
        ax.set_xlabel("NA (transients)")
    fig.suptitle("Descriptive 95% paired-realization bootstrap intervals")
    save(fig, "03_bootstrap_intervals")

    fig, axes = plt.subplots(2, 2, figsize=(10, 6.8), layout="constrained")
    evaluation = [r for r in detail if r["na"] == "320" and r["method"] == "A3" and r["status"] == "success"]
    for ax, field, xlabel in zip(axes.flat[:3], ("within_hz_rmse", "relative_state_phase_rad_error", "pooled_input_median_hz"),
                                 ("Within-state frequency RMSE (Hz)", "Inter-state phase error (rad)", "Absolute pooled input gauge proxy (Hz)")):
        for s, color in (("drift", "#644d83"), ("mm_mismatch", "#14637f"), ("combined_adverse", "#b84b29")):
            chosen = [r for r in evaluation if r["scenario"] == s and r.get(field)]
            ax.scatter([abs(float(r[field])) for r in chosen], [float(r["projection_absolute_error"]) for r in chosen],
                       s=12, alpha=.52, color=color, label=LABELS[s], edgecolors="none")
        ax.set(xlabel=xlabel, ylabel="Absolute projection error")
        ax.grid(alpha=.16)
    axes[0, 0].legend(frameon=False, fontsize=8)
    overall = {r["method"]: r for r in failure_rows if r["scenario"] == "all"}
    x=np.arange(len(METHODS)); ax=axes.flat[-1]
    ax.bar(x-.16, [100*float(overall[m]["fallback_rate"]) for m in METHODS], .32, color="#14637f", label="Fallback")
    ax.bar(x+.16, [100*float(overall[m]["failure_rate"]) for m in METHODS], .32, color="#b84b29", label="Fit or technical failure")
    ax.set(ylabel="Windows (%)", xlabel="Method")
    ax.set_xticks(x, METHODS)
    ax.legend(frameon=False, fontsize=8)
    fig.suptitle("Registration diagnostics at NA 320 and all-window failure accounting")
    save(fig, "04_failure_boundaries")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("statistics", "benchmark", "out"):
        p.add_argument("--"+name, required=True, type=Path)
    a = p.parse_args()
    main(a.statistics, a.benchmark, a.out)
