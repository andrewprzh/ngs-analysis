#!/usr/bin/env python3
"""Plot representative GL261 truth maps for sampled molecules, before sequencing errors."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


def plot(directory, output):
    p = str(directory / directory.name)
    config = json.loads(Path(p + ".config.json").read_text())
    size = config["cell_width"] * config["cell_height"]
    side = config["side"] * 2
    radius = side * np.sqrt(config["tumor_fraction"] / np.pi)
    cells = pd.read_csv(p + ".cells.tsv.gz", sep="\t")
    patterns = pd.read_csv(p + ".variant_patterns.tsv", sep="\t")
    panel = patterns.merge(pd.read_csv(p + ".variant_read_counts.tsv.gz", sep="\t"))
    edits = pd.read_csv(p + ".edits.tsv", sep="\t")
    edits["bit"] = edits.groupby("tx_index").cumcount()
    cuts = np.load(p + ".offsets.npy")
    records = np.load(p + ".molecules.npy", mmap_mode="r")

    ink, alt, ref, paper = "#18364a", "#bd2541", "#77a7b6", "#f7f8f6"
    fig, grid = plt.subplots(2, 3, figsize=(12, 9.7), facecolor="white")
    fig.subplots_adjust(left=.045, right=.965, top=.832, bottom=.075, wspace=.11, hspace=.36)
    fig.text(.05, .947, "GL261   /   Visium HD simulation", fontsize=21, weight="bold", color=ink)
    fig.text(.05, .905, f"{len(cells):,} cells    ·    {side/1000:g} mm square    ·    "
             f"{config['tumor_fraction']:.0%} tumor area    ·    "
             f"{cells.sequenced_molecules.sum():,} distinct sampled molecules", fontsize=12, color=ink)
    axes = list(grid.flat)

    def title(ax, text, subtitle):
        ax.text(0, 1.08, text, transform=ax.transAxes, weight="bold", color=ink, fontsize=12)
        ax.text(0, 1.021, subtitle, transform=ax.transAxes, color="#516977", fontsize=9)

    for ax in axes:
        ax.set(xlim=(0, side), ylim=(side, 0), aspect="equal", xticks=[], yticks=[])
        ax.set_facecolor(paper)
        ax.spines[:].set_visible(False)
        ax.add_patch(plt.Circle((side / 2, side / 2), radius, ec=ink, fc="none", lw=.9, zorder=5))
    labels = {"Tumour": "#763384", "TAM": "#e79635", "Other": "#d2e0e1"}
    colors = cells.cell_type.map(labels).fillna(labels["Other"])
    axes[0].scatter(cells.x, cells.y, c=colors, s=2.2, marker="s", linewidths=0)
    title(axes[0], "Cell types", "50 bins per cell, each 2 µm square")
    axes[0].legend(handles=[Line2D([], [], marker="s", label=k, color=v, linestyle="none")
                            for k, v in labels.items()], fontsize=9, ncol=3, loc="upper center",
                   bbox_to_anchor=(.5, 0), columnspacing=.7, frameon=False, handletextpad=.1)

    # Select by coverage rather than observed ALT enrichment. Use Imp3 for the
    # published control and common sites closest to 8,000 covering molecules.
    examples = [("Global", "global"), ("Tumor region", "tumor_region"),
                ("Malignant cells", "Imp3_D81N"), ("Upper-right quadrant", "upper_right"),
                ("Focal patch", "patch_left")]
    for ax, (name, code) in zip(axes[1:], examples):
        eligible = panel[(panel["mask"] == code) & (panel.carrier_vaf == .5) & (panel.panel == "common")]
        if code == "Imp3_D81N":
            eligible = panel[panel.control == code]
        if eligible.empty:
            ax.set_visible(False)
            continue
        row = panel.loc[(eligible.covering_molecules - 8000).abs().idxmin()]
        covered, positive = set(), set()
        for tx, bit in edits.loc[edits.variant_id == row.variant_id, ["tx_index", "bit"]].to_numpy():
            group = records[cuts[tx]:cuts[tx+1]]
            group = group[group["copies"] > 0]
            is_alt = (group["alt"][:, bit // 8] >> (bit % 8)) & 1
            ids = group["bin"] // size
            covered.update(ids)
            positive.update(ids[is_alt == 1])
        for indices, color, area in [(covered - positive, ref, 2), (positive, alt, 5)]:
            selected = cells.loc[sorted(indices)]
            ax.scatter(selected.x, selected.y, s=area, c=color, alpha=.86, linewidths=0)
        label = "Imp3 D81N" if code == "Imp3_D81N" else row.variant_id
        title(ax, name, f"{label}    ·    {len(positive):,} / {len(covered):,} covered cells with ALT")
    fig.legend(handles=[Line2D([], [], marker="o", color=v, linestyle="none", label=k)
                        for k, v in [("At least one ALT molecule", alt), ("Only REF molecules", ref),
                                     ("No coverage", "#e7ebea")]], frameon=False, loc="lower center",
               ncol=3, bbox_to_anchor=(.5, .012), fontsize=10)
    fig.savefig(output, dpi=160)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("-o", "--output", required=True, type=Path)
    args = parser.parse_args()
    plot(args.directory, args.output)
