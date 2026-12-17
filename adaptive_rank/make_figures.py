"""Generate both slide figures and the numerical summary from a run archive."""

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from benchmark import load_runs, summary, traces

ROOT = Path(__file__).resolve().parent
KINDS = ("RBF", "Digits", "Exp", "Deng")
BLUE, GREEN, ORANGE = "#1f77b4", "#248541", "#c66718"
plt.rcParams.update({"pdf.fonttype": 42, "font.size": 13})


def rows(tests):
    return {
        (k, r): summary(tests, k, r)
        for k in KINDS
        for r in ("fixed", "budget", "local", "full", "paper", "tuned")
        if any(s["kind"] == k and r in s["runs"] and s["n"] == 200 for s in tests)
    }


def save_table(data, dest):
    keys = ("kind", "method", "rmean", "rmed", "stream", "total", "fin", "maxerr", "miss")
    with dest.open("w", newline="", encoding="utf-8") as fp:
        out = csv.writer(fp, lineterminator="\n")
        out.writerow(
            (
                "family",
                "method",
                "mean_rank",
                "median_final_rank",
                "median_update_time_ms",
                "median_total_time_ms",
                "median_final_error_pct",
                "max_error_pct",
                "above_2_pct",
            )
        )
        out.writerows([s[k] for k in keys] for s in data.values())


def comparison(data):
    """One row per problem, with a common axis for baseline time / adaptive time."""
    fig = plt.figure(figsize=(11.8, 3.6))
    ax = fig.add_axes([0.205, 0.135, 0.345, 0.635])
    y = np.arange(len(KINDS))
    fixed = [data[k, "fixed"] for k in KINDS]
    adaptive = [data[k, "budget"] for k in KINDS]
    gain = np.array([a["stream"] / b["stream"] for a, b in zip(fixed, adaptive)])
    max_x = max(2.85, 1.24 * gain.max())
    ink = "#222222"
    ax.set_xlim(0, max_x)
    ax.set_ylim(len(y) - 0.5, -0.5)
    ax.set_yticks([])
    ax.set_xticks(np.arange(0, max_x, 0.5))
    ax.tick_params(axis="x", labelsize=12, length=3)
    for side in ["top", "left", "right"]:
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color("#a0a0a0")
    ax.set_axisbelow(True)
    ax.grid(axis="x", color="#e8e8e8")
    bars = ax.barh(y, gain, height=0.42, color=[GREEN if v >= 1 else ORANGE for v in gain])
    ax.axvline(1, ls="--", lw=1.5, color=ink, zorder=3)
    for i, val in enumerate(gain):
        ax.text(
            max(val + 0.05, 1.055) if 0.65 < val <= 1 else val + 0.05,
            i,
            f"{val:.2f}×",
            va="center",
            color=ink,
            weight="bold",
            fontsize=13.7,
        )

    def label(x, y0, s, align="center", color=ink, size=13.6, weight="normal"):
        fig.text(x, y0, s, ha=align, va="center", color=color, size=size, weight=weight)

    label(0.006, 0.86, "Test", "left", weight="bold")
    label(0.143, 0.906, "Mean rank", weight="bold", size=13)
    label(0.143, 0.816, "Adaptive", color=GREEN, size=12.4)
    label(0.377, 0.906, "Speedup over rank 100", weight="bold")
    label(0.377, 0.816, "1× means equal time", size=12.1)
    label(0.657, 0.906, "20 updates (ms)", weight="bold")
    label(0.887, 0.906, "Final relative error", weight="bold")
    for pos in (0.608, 0.839):
        label(pos, 0.816, "Fixed", color=BLUE, size=12.4, weight="bold")
        label(pos + 0.105, 0.816, "Adaptive", color=GREEN, size=12.4, weight="bold")
    for i, (k, a, b) in enumerate(zip(KINDS, fixed, adaptive)):
        yy = 0.135 + 0.635 * (1 - (i + 0.5) / len(KINDS))
        label(0.006, yy, k, "left", weight="bold", size=14.5)
        label(0.165, yy, f"{b['rmean']:.1f}", "right", size=14.2)
        for j, (s, color) in enumerate([(a, BLUE), (b, GREEN)]):
            label(0.639 + 0.105 * j, yy, f"{s['stream']:.1f}", "right", color, 14)
            err = s["fin"]
            fmt = f"{err:.3f}%" if err < 0.01 else f"{err:.2f}%"
            label(0.878 + 0.105 * j, yy, fmt, "right", color, 14)
    return fig


def digits(tests):
    fig, ax = plt.subplots(figsize=(4.8, 3.13))
    for mode, name, color in [
        ("local", "Local rule", ORANGE),
        ("budget", "Cumulative rule", GREEN),
    ]:
        values = 100 * np.median(traces(tests, "Digits", mode)[:, :, 2], axis=0)
        ax.plot(np.arange(1, 21), values, color=color, lw=2.6, label=name)
        ax.annotate(
            f"{values[-1]:.2f}%",
            xy=(20, values[-1]),
            xytext=(4, 0),
            textcoords="offset points",
            ha="left",
            va="center",
            fontsize=11.5,
        )
    ax.plot([1, 20], [2, 2], color="black", ls="--", lw=1.15)
    ax.text(13.6, 2.45, "2% target", fontsize=10)
    ax.set_xticks([1, 5, 10, 15, 20])
    ax.set_xlim(1, 24.5)
    ax.set_xlabel("Added vertices", fontsize=11.5)
    ax.set_title("Relative error on Digits", fontsize=13)
    ax.set_yticks([0, 2, 4, 6], ["0", "2%", "4%", "6%"])
    ax.tick_params(axis="both", labelsize=11)
    ax.set_ylim(0, 7)
    ax.set_axisbelow(True)
    ax.grid(axis="y", alpha=0.2)
    ax.spines[["right", "top"]].set_visible(False)
    ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, -0.51),
        frameon=False,
        ncol=2,
        fontsize=11.5,
        columnspacing=1.1,
        handlelength=1.65,
        handletextpad=0.45,
    )
    fig.subplots_adjust(left=0.11, right=0.974, bottom=0.34, top=0.88)
    return fig


def build(tests, out=ROOT):
    data = rows(tests)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    save_table(data, out / "data_summary.csv")
    for name, fig in [("comparison", comparison(data)), ("digits", digits(tests))]:
        fig.savefig(out / "figures" / f"{name}.pdf", bbox_inches="tight", pad_inches=0.04)
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", type=Path, default=None)
    parser.add_argument("--out", type=Path, default=ROOT)
    options = parser.parse_args()
    build(load_runs(options.runs), options.out)
