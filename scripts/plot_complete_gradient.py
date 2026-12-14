#!/usr/bin/env python3
"""Plot native complete-gradient comparison; no third-party data downloads."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("csv")
    parser.add_argument("output")
    args = parser.parse_args()
    with open(args.csv, newline="") as stream:
        rows = list(csv.DictReader(stream))
    modes = [("nonuniform_independent", "Nonuniform, independent times (ratio 10)"),
             ("equal_independent", "Equal times, independent variables"),
             ("uniform_total", "Uniform, one total-time variable")]
    operations = [("backward", "Prepared partials + backward"),
                  ("generate_objective_backward", "Generate + objective + backward")]
    fig, axes = plt.subplots(2, 3, figsize=(13, 7), constrained_layout=True)
    positions = np.arange(3)
    for col, (mode, title) in enumerate(modes):
        for row, (operation, label) in enumerate(operations):
            selected = sorted((r for r in rows if r["timing"] == mode and
                               r["operation"] == operation and r["pieces"] == "64" and
                               r["sample_intervals"] == "8"), key=lambda r: int(r["order"]))
            if len(selected) != 3:
                raise ValueError(f"Expected three orders for {mode}/{operation}")
            ax = axes[row, col]
            for offset, key, color, name in [(-0.18, "nubs_us", "#2676b8", "NUBS"),
                                             (0.18, "minco_us", "#de8137", "MINCO")]:
                bars = ax.bar(positions + offset, [float(r[key]) for r in selected],
                              width=0.36, label=name, color=color)
                ax.bar_label(bars, fmt="%.1f", padding=3, fontsize=8)
            ax.set_xticks(positions, ["cubic", "quintic", "septic"])
            ax.set_ylabel("microseconds (lower is better)")
            ax.set_title(title if row == 0 else label, fontsize=10)
            ax.set_ylim(0, ax.get_ylim()[1] * 1.15)
            ax.grid(axis="y", alpha=0.2)
            ax.set_axisbelow(True)
            if row == 0:
                ax.set_xlabel(label)
            if col == 0 and row == 0:
                ax.legend(frameon=False)
    fig.suptitle("Complete gradients: 64 pieces, 8 trapezoid intervals per piece\n"
                 "Moving target + dynamic/obstacle penalties + exact energy + duration cost", fontsize=12)
    path = Path(args.output)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=160)
    plt.close(fig)
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
