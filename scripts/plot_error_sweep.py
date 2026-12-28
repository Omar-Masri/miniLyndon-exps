#!/usr/bin/env python3
"""
Plots how each tool gets worse as the error rate rises, one panel per error type.

    plot_error_sweep.py <results.tsv> <output folder>

Writes one PNG per measure, plus all of them in one PDF. Each point is the mean over the seeds,
with a bar for the standard deviation. The reads without errors (error type "none") are the
point at 0% of every panel.
"""

import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.backends.backend_pdf import PdfPages

MEASURES = [
    ("recall_1kb", "True overlaps found, 1 kb or more (%)"),
    ("recall_1_3kb", "True overlaps found, 1-3 kb (%)"),
    ("precision", "Reported overlaps that are true (%)"),
    ("NGA50", "NGA50 (kb)"),
    ("genome_fraction", "Genome covered (%)"),
    ("misassemblies", "Misassemblies"),
    ("time_s", "Time (s)"),
    ("memory_mb", "Memory (MB)"),
]
ERROR_TYPES = [("sub", "Substitutions"), ("ins", "Insertions"), ("del", "Deletions")]


def main():
    results, folder = sys.argv[1], sys.argv[2]
    os.makedirs(folder, exist_ok=True)
    data = pd.read_csv(results, sep="\t")
    data["NGA50"] = pd.to_numeric(data["NGA50"], errors="coerce") / 1000
    tools = sorted(data["tool"].unique(), key=lambda t: (t != "minimap2", t))

    # the reads without errors belong to every error type
    none = data[data["error_type"] == "none"]
    data = pd.concat([data[data["error_type"] != "none"]]
                     + [none.assign(error_type=e) for e, _ in ERROR_TYPES])

    with PdfPages(os.path.join(folder, "error_sweep.pdf")) as pdf:
        for column, label in MEASURES:
            values = data.assign(value=pd.to_numeric(data[column], errors="coerce"))
            fig, axes = plt.subplots(1, len(ERROR_TYPES), figsize=(13, 4), sharey=True)
            for ax, (error_type, title) in zip(axes, ERROR_TYPES):
                part = values[values["error_type"] == error_type]
                for tool in tools:
                    stats = part[part["tool"] == tool].groupby("error_rate")["value"].agg(["mean", "std"])
                    ax.errorbar(stats.index, stats["mean"], yerr=stats["std"], marker="o",
                                markersize=4, capsize=3, label=tool)
                ax.set_title(title)
                ax.set_xlabel("Error rate (%)")
                ax.grid(alpha=0.3)
            axes[0].set_ylabel(label)
            axes[-1].legend(fontsize=8)
            fig.tight_layout()
            fig.savefig(os.path.join(folder, f"{column}.png"), dpi=150)
            pdf.savefig(fig)
            plt.close(fig)


if __name__ == "__main__":
    main()
