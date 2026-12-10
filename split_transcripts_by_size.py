#!/usr/bin/env python3
"""Compute read-length quartiles from Sequali FASTQ JSON files for configured projects
and split the Ensembl BED into transcript size classes, excluding single-exon models.

Usage: python3 split_transcripts_by_size.py [--config FILE] [--bed BED] [--output-dir DIRECTORY]
Inputs: Ensembl BED12 and Sequali FASTQ JSON files in configured project directories.
Outputs: <stem>.multiexonic_{small,medium,large,very_large}.bed,
         <stem>.read_length_quartiles.tsv, <stem>.size_subsets.summary.tsv.
Classes: <1000, 1000-2499, 2500-3499, >=3500 spliced nt.
Step 1 of the RSeQC pipeline (see README.md)."""

import argparse
import json
import sys
from pathlib import Path

import numpy as np

from cdna_config import add_config_argument, config_from_args

# Thresholds (spliced transcript nt) chosen from the quartiles; see synthesis.
CUTS = (1000, 2500, 3500)
CLASSES = ("small", "medium", "large", "very_large")
FRACTIONS = (0.25, 0.5, 0.75)


def cumulative(dist):
    xs, ys, total = [], [], 0
    for label, count in zip(dist["length_ranges"], dist["counts"]):
        low, _, high = label.partition("-")
        low, high = int(low), int(high or low) + 1
        if not xs:
            xs, ys = [low], [0]
        total += count
        xs.append(high)
        ys.append(total)
    return np.array(xs, float), np.array(ys, float)


def read_length_quartiles(cfg, label):
    per_sample, curves = {}, []
    for sample in cfg.samples:
        path = cfg.sequali_json(label, sample)
        dist = json.load(open(path, encoding="utf-8"))["sequence_length_distribution"]
        per_sample[sample] = [dist[k] for k in ("q25", "q50", "q75")] + [dist["n50"]]
        curves.append(cumulative(dist))
    grid = np.arange(0, 20000, 1.0)
    pooled = sum(np.interp(grid, x, y) for x, y in curves)
    pooled_q = [int(grid[np.searchsorted(pooled, f * pooled[-1])]) for f in FRACTIONS]
    return per_sample, pooled_q


def classify(length):
    for name, cut in zip(CLASSES, CUTS):
        if length < cut:
            return name
    return CLASSES[-1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    add_config_argument(parser)
    parser.add_argument("--bed", type=Path, help="Input BED12 (default: configured reference BED)")
    parser.add_argument("--output-dir", type=Path, help="Output directory (default: configured BED directory)")
    args = parser.parse_args()
    cfg = config_from_args(args)
    args.bed = args.bed or cfg.bed_dir / f"{cfg.bed_stem}.bed"
    args.output_dir = args.output_dir or cfg.bed_dir

    stem = args.bed.stem
    outputs = {c: args.output_dir / f"{stem}.multiexonic_{c}.bed" for c in CLASSES}
    quart_path = args.output_dir / f"{stem}.read_length_quartiles.tsv"
    summary_path = args.output_dir / f"{stem}.size_subsets.summary.tsv"
    for path in (*outputs.values(), quart_path, summary_path):
        if path.exists():
            raise SystemExit(f"Refusing to overwrite: {path}")

    with quart_path.open("w", encoding="utf-8") as q:
        q.write("project\tsample\tQ1\tmedian\tQ3\tN50\n")
        for name in cfg.projects:
            per_sample, pooled = read_length_quartiles(cfg, name)
            for sample, values in per_sample.items():
                q.write(f"{name}\t{sample}\t" + "\t".join(map(str, values)) + "\n")
            q.write(f"{name}\tall (pooled)\t" + "\t".join(map(str, pooled)) + "\t\n")

    handles = {c: p.open("w", encoding="utf-8") for c, p in outputs.items()}
    stats = {c: [] for c in CLASSES}
    total = mono = 0
    try:
        for line in open(args.bed, encoding="utf-8"):
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 12:
                raise SystemExit(f"BED12 expected: {line[:80]}")
            total += 1
            sizes = [int(x) for x in fields[10].rstrip(",").split(",")]
            if int(fields[9]) != len(sizes):
                raise SystemExit(f"Inconsistent blockCount: {fields[3]}")
            if len(sizes) == 1:
                mono += 1
                continue
            length = sum(sizes)
            c = classify(length)
            stats[c].append(length)
            handles[c].write(line if line.endswith("\n") else line + "\n")
    finally:
        for h in handles.values():
            h.close()

    with summary_path.open("w", encoding="utf-8") as s:
        retained = sum(len(v) for v in stats.values())
        s.write("class\tBED file\tinterval nt\ttranscripts retained\tpercent retained\tmin\tmedian\tmax\n")
        bounds = [0, *CUTS, None]
        for i, c in enumerate(CLASSES):
            v = stats[c]
            hi = f"{bounds[i + 1] - 1}" if bounds[i + 1] else "+"
            s.write(f"{c}\t{outputs[c].name}\t{bounds[i]}-{hi}\t{len(v)}\t{100 * len(v) / retained:.2f}"
                    f"\t{min(v)}\t{int(np.median(v))}\t{max(v)}\n")
        s.write(f"total retained\t\t\t{retained}\t100.00\t\t\t\n")
        s.write(f"single-exon excluded\t\t\t{mono}\t\t\t\t\n")
        s.write(f"original BED total\t{args.bed.name}\t\t{total}\t\t\t\t\n")
    assert total == mono + sum(len(v) for v in stats.values())
    print(summary_path.read_text(encoding="utf-8"))
    print(quart_path.read_text(encoding="utf-8"))


if __name__ == "__main__":
    sys.exit(main())
