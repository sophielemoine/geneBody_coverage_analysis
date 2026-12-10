#!/usr/bin/env python3
"""Select transcripts by size class with gene exclusivity across classes.

A gene is retained only if all its expressed multi-exon transcripts (pooled count >= --min-count,
across two projects and four samples each) belong to one size class. Each class keeps the most
expressed transcript per gene, then the --n most expressed genes.
With --dominance F < 1, a gene is assigned to the class carrying at least fraction F of its
expressed count; its other isoforms are never selected in other classes.
With --random, --n eligible genes per class are sampled randomly (--seed) rather than ranked
by expression, producing .exclusive_random.bed files.
With --match-expression, each class gets the same number of genes in every expression bin
(producing .exclusive_matched.bed files, ignoring --n).
With --strict, all annotated transcripts of the gene count, expressed or not.

Recommended: python3 select_exclusive_genes.py --dominance 0.8 --match-expression
Usage: python3 select_exclusive_genes.py [--config FILE] [--n 3000] [--min-count 10]
       [--dominance F] [--random] [--match-expression] [--bin-width 0.25] [--strict]
       [--seed 42] [--dry-run] [--output-dir DIRECTORY]
Inputs: size-class BED files and expression tables (see reduce_size_subsets.py).
Outputs: <stem>.multiexonic_<class>.<method>.bed; existing files are not overwritten.
Step 3 of the RSeQC pipeline; --dry-run reports counts without writing."""

import argparse
import math
import random
import sys
from pathlib import Path

from cdna_config import add_config_argument, config_from_args
from reduce_size_subsets import CLASSES, load_expression

METHOD = "exclusive"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    add_config_argument(ap)
    ap.add_argument("--n", type=int, default=3000)
    ap.add_argument("--min-count", type=float, default=10)
    ap.add_argument("--strict", action="store_true")
    ap.add_argument("--random", action="store_true",
                    help="randomly sample --n eligible genes per class rather than the most expressed")
    ap.add_argument("--match-expression", action="store_true",
                    help="match classes by expression: same number of genes per class in every "
                         "count bin (--n is then ignored)")
    ap.add_argument("--bin-width", type=float, default=0.25, help="bin width in log10(count)")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--dominance", type=float, default=1.0,
                    help="minimum fraction of expressed gene count in its dominant class (1 = complete exclusivity)")
    ap.add_argument("--output-dir", type=Path, help="Output directory (default: configured BED directory)")
    ap.add_argument("--dry-run", action="store_true", help="do not write BED files")
    args = ap.parse_args()
    cfg = config_from_args(args)
    args.output_dir = args.output_dir or cfg.bed_dir

    counts, gene = load_expression(cfg)
    recs = {}
    for c in CLASSES:
        path = cfg.bed_dir / f"{cfg.bed_stem}.multiexonic_{c}.bed"
        recs[c] = []
        for line in path.read_text(encoding="utf-8").splitlines():
            f = line.split("\t")
            tid = f[3]
            if tid not in gene:
                raise SystemExit(f"Transcript absent from expression tables: {tid}")
            length = sum(int(x) for x in f[10].rstrip(",").split(","))
            recs[c].append((tid, gene[tid], counts[tid], length, line))

    gene_classes, class_counts = {}, {}
    for c, rs in recs.items():
        for r in rs:
            if args.strict or r[2] >= args.min_count:
                gene_classes.setdefault(r[1], set()).add(c)
            if r[2] >= args.min_count:
                per_class = class_counts.setdefault(r[1], {})
                per_class[c] = per_class.get(c, 0.0) + r[2]
    # gene -> unique class; the dominant class must carry >= --dominance of expressed gene count
    unique = {}
    for g, cs in gene_classes.items():
        if args.strict and len(cs) > 1:
            continue
        per_class = class_counts.get(g)
        if not per_class:
            continue
        top = max(per_class, key=per_class.get)
        if per_class[top] >= args.dominance * sum(per_class.values()) - 1e-9:
            unique[g] = top
    print(f"Genes with at least one considered transcript: {len(gene_classes)}")
    print(f"  assigned to a class: {len(unique)}; excluded: {len(gene_classes) - len(unique)}")

    method = METHOD + ("_matched" if args.match_expression else "_random" if args.random else "")
    best_by_class = {}
    for c in CLASSES:
        best = {}
        for r in recs[c]:
            if unique.get(r[1]) != c or r[2] < args.min_count:
                continue
            cur = best.get(r[1])
            if cur is None or (r[2], r[3], r[0]) > (cur[2], cur[3], cur[0]):
                best[r[1]] = r
        best_by_class[c] = best

    chosen = {}
    if args.match_expression:
        # same number of genes per class in each expression bin (log10 count)
        bins = {c: {} for c in CLASSES}
        for c, best in best_by_class.items():
            for r in best.values():
                bins[c].setdefault(math.floor(math.log10(r[2]) / args.bin_width), []).append(r)
        rng = random.Random(args.seed)
        for c in CLASSES:
            chosen[c] = []
        for b in sorted(set().union(*bins.values())):
            k = min(len(bins[c].get(b, [])) for c in CLASSES)
            for c in CLASSES:
                pool = sorted(bins[c].get(b, []), key=lambda r: r[1])
                chosen[c] += rng.sample(pool, k)
    else:
        for c, best in best_by_class.items():
            if args.random:
                pool = sorted(best.values(), key=lambda r: r[1])
                chosen[c] = random.Random(args.seed).sample(pool, min(args.n, len(pool)))
            else:
                chosen[c] = sorted(best.values(), key=lambda r: (-r[2], -r[3], r[0]))[:args.n]

    out = {}
    for c in CLASSES:
        p = args.output_dir / f"{cfg.bed_stem}.multiexonic_{c}.{method}.bed"
        if p.exists() and not args.dry_run:
            raise SystemExit(f"Refusing to overwrite: {p}")
        out[c] = (p, sorted(chosen[c], key=lambda r: r[0]), len(best_by_class[c]))

    sets = {}
    for c, (p, sel, avail) in out.items():
        lens = sorted(r[3] for r in sel)
        expr = sorted(r[2] for r in sel)
        print(f"{c}: {avail} genes available, {len(sel)} selected, "
              f"median length {lens[len(lens) // 2] if lens else 'NA'} nt, "
              f"median count {expr[len(expr) // 2] if expr else 'NA'}")
        sets[c] = {r[1] for r in sel}
    if any(sets[a] & sets[b] for a in CLASSES for b in CLASSES if a < b):
        raise SystemExit("Error: a gene appears in two classes")
    if not args.dry_run:
        for c, (p, sel, _) in out.items():
            p.write_text("".join(r[4] + "\n" for r in sel), encoding="utf-8")
            print(f"Written: {p}")


if __name__ == "__main__":
    sys.exit(main())
