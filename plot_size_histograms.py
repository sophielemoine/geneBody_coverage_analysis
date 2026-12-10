#!/usr/bin/env python3
"""Histograms of the spliced length of the transcripts retained in each size class.

Usage: python3 plot_size_histograms.py --outdir DIR [--bed-suffix METHOD] [--bins N] [--max-percentile P] [--config FILE]
Inputs: <bed_stem>.multiexonic_<class>.<method>.bed for the four size classes (default method: combined).
Outputs: size_histograms.{pdf,jpg} (one panel per class) and size_histograms.tsv (summary
statistics); existing files are not overwritten.
Spliced length = sum of exon sizes of the BED12 transcript. Each panel uses its own length range,
with the class boundaries drawn as dashed lines. The x axis of the open-ended very large class stops at the
--max-percentile of that class (default 99) so that a few very long transcripts do not stretch it; the number
of transcripts beyond is written in the panel."""

import argparse
import csv
import statistics
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from bed_utils import load_bed
from cdna_config import add_config_argument, config_from_args
from split_transcripts_by_size import CLASSES, CUTS

TITLES = {"small": "Small", "medium": "Medium", "large": "Large", "very_large": "Very large"}
COLORS = {"small": "#56B4E9", "medium": "#009E73", "large": "#E69F00", "very_large": "#CC79A7"}


def spliced_length(transcript):
    return sum(end - start for start, end in transcript.exons)


def percentile(values, p):
    """Linear-interpolated percentile p (0-100) of a list of numbers."""
    ordered = sorted(values)
    position = (len(ordered) - 1) * p / 100
    low = int(position)
    high = min(low + 1, len(ordered) - 1)
    return ordered[low] + (ordered[high] - ordered[low]) * (position - low)


def class_bounds(name):
    index = CLASSES.index(name)
    low = CUTS[index - 1] if index > 0 else 0
    high = CUTS[index] if index < len(CUTS) else None
    return low, high


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--bed-suffix", default="combined", help="BED selection method suffix (default: combined)")
    parser.add_argument("--bins", type=int, default=30, help="number of histogram bins per panel (default: 30)")
    parser.add_argument("--max-percentile", type=float, default=99,
                        help="x axis upper limit as a percentile of each class (default: 99; 100 = no limit)")
    add_config_argument(parser)
    args = parser.parse_args()
    if args.bins < 1:
        parser.error("--bins must be positive")
    if not 0 < args.max_percentile <= 100:
        parser.error("--max-percentile must be in ]0, 100]")
    cfg = config_from_args(args)

    lengths = {}
    for name in CLASSES:
        path = cfg.bed_dir / f"{cfg.bed_stem}.multiexonic_{name}.{args.bed_suffix}.bed"
        lengths[name] = [spliced_length(t) for t in load_bed(path)[0]]

    outputs = {ext: args.outdir / f"size_histograms.{ext}" for ext in ("pdf", "jpg", "tsv")}
    existing = [str(p) for p in outputs.values() if p.exists()]
    if existing:
        raise FileExistsError("Refusing to overwrite: " + ", ".join(existing))
    args.outdir.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(2, 2, figsize=(12, 8), facecolor="white")
    for ax, name in zip(axes.flat, CLASSES):
        values = lengths[name]
        low, high = class_bounds(name)
        # Only the open-ended class (very large) has a long right tail worth truncating.
        upper = percentile(values, args.max_percentile) if high is None else max(values)
        beyond = sum(v > upper for v in values)
        ax.hist(values, bins=args.bins, range=(min(values), upper), color=COLORS[name],
                edgecolor="#444444", linewidth=0.5)
        ax.set_xlim(right=upper)
        ax.margins(y=0.25)
        median = statistics.median(values)
        ax.axvline(median, color="black", linewidth=1.5, label=f"Median: {median:,.0f} nt".replace(",", " "))
        if beyond:
            ax.plot([], [], " ", label=f"{beyond} transcripts > {upper:,.0f} nt not shown "
                    f"(max {max(values):,} nt)".replace(",", " "))
        for bound in (low, high):
            if bound:
                ax.axvline(bound, color="grey", linestyle="--", linewidth=1)
        ax.set_title(f"{TITLES[name]} (n = {len(values)} transcripts)", fontweight="bold")
        ax.set_xlabel("Spliced transcript length (nt)")
        ax.set_ylabel("Number of transcripts")
        ax.legend(frameon=False, fontsize=9)
    fig.suptitle(f"Length of the retained transcripts per size class ({args.bed_suffix})",
                 fontsize=15, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    for ext in ("pdf", "jpg"):
        fig.savefig(outputs[ext], dpi=300, facecolor="white")
        print(f"Figure created: {outputs[ext]}")
    plt.close(fig)

    with outputs["tsv"].open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["class", "transcripts", "min_nt", "q1_nt", "median_nt", "q3_nt", "max_nt"])
        for name in CLASSES:
            values = sorted(lengths[name])
            q1, median, q3 = (statistics.quantiles(values, n=4) if len(values) > 1
                              else (values[0],) * 3)
            writer.writerow([name, len(values), values[0], round(q1), round(median), round(q3), values[-1]])
    print(f"Summary saved: {outputs['tsv']}")


if __name__ == "__main__":
    sys.exit(main())
