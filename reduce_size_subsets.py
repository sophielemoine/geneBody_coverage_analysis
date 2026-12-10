#!/usr/bin/env python3
"""Reduce each multi-exon size-class BED by three methods:
  gene_max: the most expressed transcript per gene (counts pooled across projects and samples)
  random: randomly sample N transcripts (fixed seed), regardless of expression
  combined: the N most expressed transcripts among gene_max.

Usage: python3 reduce_size_subsets.py [--config FILE] [--n 3000] [--min-count 10] [--seed 42] [--output-dir DIRECTORY]
Inputs: size-class BED files from split_transcripts_by_size.py and configured Eoulsan expression tables.
Outputs: <stem>.multiexonic_<class>.{gene_max,random,combined}.bed and <stem>.reduction.summary.tsv.
Step 2. A gene may appear in multiple classes through its isoforms; see select_exclusive_genes.py.
Exports CLASSES and load_expression(cfg), returning (counts, gene)."""

import argparse
import csv
import random
import sys
from pathlib import Path

from cdna_config import add_config_argument, config_from_args
METHODS = ("gene_max", "random", "combined")
CLASSES = ("small", "medium", "large", "very_large")


def load_expression(cfg):
    counts, gene = {}, {}
    for label in cfg.projects:
        for path in cfg.expression_files(label):
            with path.open(encoding="utf-8", newline="") as f:
                for row in csv.DictReader(f, delimiter="\t"):
                    tid = row["Id"]
                    counts[tid] = counts.get(tid, 0.0) + float(row["Count"])
                    g = row["Gene stable ID"]
                    if gene.setdefault(tid, g) != g:
                        raise SystemExit(f"Inconsistent gene for {tid}")
    return counts, gene


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    add_config_argument(ap)
    ap.add_argument("--n", type=int, default=3000, help="sample size per class")
    ap.add_argument("--min-count", type=float, default=10, help="minimum pooled count for gene_max")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--output-dir", type=Path, help="Output directory (default: configured BED directory)")
    args = ap.parse_args()
    cfg = config_from_args(args)
    args.output_dir = args.output_dir or cfg.bed_dir

    counts, gene = load_expression(cfg)
    rows = [["class", "method", "original transcripts", "retained transcripts", "distinct genes",
             "retained pooled count percent of class total", "median length nt"]]
    out_paths = {}
    for c in CLASSES:
        for m in METHODS:
            p = args.output_dir / f"{cfg.bed_stem}.multiexonic_{c}.{m}.bed"
            if p.exists():
                raise SystemExit(f"Refusing to overwrite: {p}")
            out_paths[c, m] = p
    summary = args.output_dir / f"{cfg.bed_stem}.reduction.summary.tsv"
    if summary.exists():
        raise SystemExit(f"Refusing to overwrite: {summary}")

    for c in CLASSES:
        lines = (cfg.bed_dir / f"{cfg.bed_stem}.multiexonic_{c}.bed").read_text(encoding="utf-8").splitlines()
        recs = []
        for line in lines:
            f = line.split("\t")
            tid = f[3]
            if tid not in gene:
                raise SystemExit(f"Transcript absent from expression tables: {tid}")
            length = sum(int(x) for x in f[10].rstrip(",").split(","))
            recs.append((tid, gene[tid], counts[tid], length, line))
        total_count = sum(r[2] for r in recs)

        best = {}
        for r in recs:
            if r[2] < args.min_count:
                continue
            cur = best.get(r[1])
            if cur is None or (r[2], r[3], r[0]) > (cur[2], cur[3], cur[0]):
                best[r[1]] = r
        selections = {"gene_max": sorted(best.values(), key=lambda r: r[0])}
        rng = random.Random(args.seed)
        selections["random"] = sorted(rng.sample(recs, min(args.n, len(recs))), key=lambda r: r[0])

        ranked = sorted(selections["gene_max"], key=lambda r: (-r[2], -r[3], r[0]))[:args.n]
        selections["combined"] = sorted(ranked, key=lambda r: r[0])

        for m, sel in selections.items():
            out_paths[c, m].write_text("".join(r[4] + "\n" for r in sel), encoding="utf-8")
            lens = sorted(r[3] for r in sel)
            share = 100 * sum(r[2] for r in sel) / total_count if total_count else 0
            rows.append([c, m, len(recs), len(sel), len({r[1] for r in sel}),
                         f"{share:.1f}", lens[len(lens) // 2]])

    with summary.open("w", encoding="utf-8") as f:
        for r in rows:
            f.write("\t".join(map(str, r)) + "\n")
    print(summary.read_text(encoding="utf-8"))


if __name__ == "__main__":
    sys.exit(main())
