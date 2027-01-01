#!/usr/bin/env python3
"""Plot epidemic curves from the simulation's CSV output.

    python3 plot_curves.py output2.csv -o curves.png

Reads the simulator's output as it comes: the configuration block at the top
is skipped as comments, and the runs may be in any order, since the workers
write them as they finish.
"""

import argparse
import os

import matplotlib
matplotlib.use("Agg")  # no display needed, so this works over ssh
import matplotlib.pyplot as plt
import pandas as pd

# The columns to plot, top panel first, each with its axis label.
PANELS = [
    ("animals_infected", "Infected animals"),
    ("cells_infected", "Infected cells"),
]


def parse_args():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv", help="a CSV written by the simulation")
    ap.add_argument("-o", "--out", default="curves.png", help="the PNG to write")
    ap.add_argument("--log", action="store_true",
                    help="logarithmic y axes, which drop any zeroes")
    return ap.parse_args()


def main():
    args = parse_args()
    df = pd.read_csv(args.csv, comment="#")
    missing = [c for c, _ in PANELS if c not in df.columns]
    if missing:
        raise SystemExit(f"{args.csv} has no column {' or '.join(missing)}")

    samples = sorted(df["sample"].unique())
    colours = plt.rcParams["axes.prop_cycle"].by_key()["color"]

    fig, axes = plt.subplots(len(PANELS), 1, sharex=True, figsize=(9, 7))
    for ax, (column, label) in zip(axes, PANELS):
        for i, sample in enumerate(samples):
            colour = colours[i % len(colours)]
            rows = df[df["sample"] == sample]
            # Every run faintly, so the spread between them is visible.
            for _, run in rows.groupby("run"):
                ax.plot(run["iteration"], run[column],
                        color=colour, alpha=0.25, linewidth=0.8)
            # The median over the runs, solid on top of them.
            median = rows.groupby("iteration")[column].median()
            ax.plot(median.index, median.values, color=colour, linewidth=2,
                    label=f"sample {sample}" if len(samples) > 1 else "median")
        ax.set_ylabel(label)
        ax.grid(True, alpha=0.3)
        if args.log:
            ax.set_yscale("log")

    axes[-1].set_xlabel("Day")
    runs = df.groupby("sample")["run"].nunique().max()
    axes[0].set_title(f"{os.path.basename(args.csv)}: "
                      f"{len(samples)} sample(s), {runs} run(s) each")
    if len(samples) <= 10:
        axes[0].legend(fontsize="small")

    fig.tight_layout()
    fig.savefig(args.out, dpi=150)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
