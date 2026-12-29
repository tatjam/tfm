#!/usr/bin/env python3
"""Plot results from code/figures/UTFeedback.jl.

Usage (from the repository root):
    notes/ut/.venv/bin/python notes/ut/plot_j2_feedback.py \
        notes/ut/j2_feedback_100_orbits.csv
"""

import csv
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def series(rows, method, oracle, column):
    selected = [
        r for r in rows
        if r["method"] == method and (r["oracle"] == "true") == oracle
    ]
    x = np.array([float(r["time_orbits"]) for r in selected])
    y = np.array([float(r[column]) if r[column] else np.nan for r in selected])
    return x, y


def main():
    source = Path(sys.argv[1] if len(sys.argv) > 1 else
                  "notes/ut/j2_feedback_100_orbits.csv")
    rows = list(csv.DictReader(source.open()))

    fig, axes = plt.subplots(3, 1, figsize=(10, 11), sharex=True)
    colors = {
        "UT": "#2166ac", "MUT": "#b2182b", "CL_MUT": "#1b7837",
        "NR_UT": "#e66101", "GR_MC": "#7b3294",
    }
    labels = {
        "UT": "sequential UT", "MUT": "sequential MUT",
        "CL_MUT": "sequential CL-MUT", "NR_UT": "no-resampling UT",
        "GR_MC": "Gaussian-reset MC",
    }

    ax = axes[0]
    for method in ("UT", "MUT", "CL_MUT", "NR_UT", "GR_MC"):
        x, y = series(rows, method, False, "rel_cov_error")
        if len(x):
            ax.semilogy(x, np.maximum(y, 1e-16), color=colors[method],
                        label=labels[method])
    for method in ("UT", "MUT"):
        x, y = series(rows, method, True, "rel_cov_error")
        ax.semilogy(x, np.maximum(y, 1e-16), "--", color=colors[method],
                    label=f"one-step oracle {method}")
    ax.set_ylabel("scaled covariance error")
    ax.set_title("J2 propagation: Gaussian projection, sigma points, and feedback")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(ncol=2)

    ax = axes[1]
    for method in ("UT", "MUT"):
        xs, ys = series(rows, method, False, "rel_cov_error")
        xo, yo = series(rows, method, True, "rel_cov_error")
        ratio = ys / np.maximum(yo, 1e-16)
        ax.semilogy(xs, ratio, color=colors[method], label=method)
    ax.axhline(1, color="black", linewidth=0.8)
    ax.set_ylabel("sequential / oracle error")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend()

    ax = axes[2]
    x, improvement = series(rows, "UT", True, "mut_rel_improvement")
    _, alignment = series(rows, "UT", True, "mut_alignment")
    ax.plot(x, improvement, color=colors["MUT"],
            label="MUT relative improvement")
    ax.plot(x, alignment, color="black", alpha=0.65,
            label="alignment of needed correction with $cc^T$")
    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_ylabel("improvement / alignment")
    ax.set_xlabel("time [nominal orbital periods]")
    ax.grid(True, alpha=0.25)
    ax.legend()

    fig.tight_layout()
    output = source.with_suffix(".svg")
    fig.savefig(output)
    print(output)


if __name__ == "__main__":
    main()
