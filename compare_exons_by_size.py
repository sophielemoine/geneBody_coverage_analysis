#!/usr/bin/env python3
"""Compare exons of small and very-large BED transcripts selected for RSeQC.

Usage: python3 compare_exons_by_size.py --outdir DIR [--bed-suffix METHOD] [--config FILE]
Inputs: *.multiexonic_{small,very_large}.<method>.bed and the expression table of the configured reference sample.
Outputs: summary.tsv, per_transcript.tsv, per_exon.tsv (existing files are not overwritten).
Compare same-gene exons: identical boundaries, overlap and shared bases. The load_models,
analyze and merged_intersection functions are reused by plot_exon_venn.py.
This describes annotation, not read coverage."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

from bed_utils import BIN_SIZE, load_bed
from test_isoform_coverage import intersect, length
from cdna_config import add_config_argument, config_from_args


def load_models(cfg, bed_suffix):
    models = {}
    for label in ("small", "very_large"):
        path = cfg.bed_dir / f"{cfg.bed_stem}.multiexonic_{label}.{bed_suffix}.bed"
        models[label] = load_bed(path)[0]
    wanted = {t.name for transcripts in models.values() for t in transcripts}
    if len(wanted) != sum(map(len, models.values())):
        raise ValueError("Duplicate transcript identifiers across the two BED files")
    genes = {}
    expression = cfg.expression_file(cfg.reference_project, cfg.reference_sample)
    with expression.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            tid = row["Id"]
            if tid not in wanted:
                continue
            gene = row["Gene stable ID"]
            if not gene or tid in genes:
                raise ValueError(f"Missing gene or duplicate transcript: {tid}")
            genes[tid] = gene
    missing = wanted - genes.keys()
    if missing:
        raise ValueError(f"Transcripts missing from expression table: {sorted(missing)[:10]}")
    for label, transcripts in models.items():
        gene_ids = [genes[t.name] for t in transcripts]
        if len(set(gene_ids)) != len(gene_ids):
            raise ValueError(f"Multiple transcripts from the same gene in {label}")
    return models, genes


def merged_intersection(exon, candidates):
    pieces = sorted(intersect((exon,), candidates))
    merged = []
    for start, end in pieces:
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
        else:
            merged.append((start, end))
    return length(merged)


def build_index(transcripts):
    bins = defaultdict(set)
    for transcript in transcripts:
        for start, end in transcript.exons:
            for number in range(start // BIN_SIZE, (end - 1) // BIN_SIZE + 1):
                bins[transcript.chrom, transcript.strand, number].add((start, end))
    return bins


def candidates_in_index(index, chrom, strand, exon):
    result = set()
    for number in range(exon[0] // BIN_SIZE, (exon[1] - 1) // BIN_SIZE + 1):
        result.update(index.get((chrom, strand, number), ()))
    return result


def analyze(models, genes):
    long_by_gene = {genes[t.name]: t for t in models["very_large"]}
    index = build_index(models["very_large"])
    exons = []
    transcripts = []
    for short in models["small"]:
        gene = genes[short.name]
        long = long_by_gene.get(gene)
        if long and (short.chrom, short.strand) != (long.chrom, long.strand):
            raise ValueError(f"Inconsistent chromosome or strand for gene {gene}")
        same_gene_exons = set(long.exons) if long else set()
        transcript_exons = []
        # Numbering follows the biological 5' -> 3' direction.
        ordered = short.exons if short.strand == "+" else reversed(short.exons)
        for number, exon in enumerate(ordered, 1):
            candidates = candidates_in_index(index, short.chrom, short.strand, exon)
            nt = exon[1] - exon[0]
            row = {
                "gene": gene, "small_transcript": short.name,
                "very_large_transcript_same_gene": long.name if long else "",
                "chromosome": short.chrom, "strand": short.strand, "exon_5_to_3": number,
                "bed_start": exon[0], "bed_end": exon[1], "length_nt": nt,
                "identical_same_gene": int(exon in same_gene_exons),
                "shared_nt_same_gene": merged_intersection(exon, same_gene_exons),
                "identical_any_gene_same_strand": int(exon in candidates),
                "shared_nt_any_gene_same_strand": merged_intersection(exon, candidates),
            }
            exons.append(row)
            transcript_exons.append(row)
        total = sum(row["length_nt"] for row in transcript_exons)
        transcripts.append({
            "gene": gene, "small_transcript": short.name,
            "very_large_transcript_same_gene": long.name if long else "",
            "chromosome": short.chrom, "strand": short.strand,
            "exon_count": len(transcript_exons), "length_nt": total,
            "identical_exons_same_gene": sum(row["identical_same_gene"] for row in transcript_exons),
            "overlapping_exons_same_gene": sum(row["shared_nt_same_gene"] > 0 for row in transcript_exons),
            "shared_nt_same_gene": sum(row["shared_nt_same_gene"] for row in transcript_exons),
            "identical_exons_any_gene_same_strand": sum(row["identical_any_gene_same_strand"] for row in transcript_exons),
            "overlapping_exons_any_gene_same_strand": sum(row["shared_nt_any_gene_same_strand"] > 0 for row in transcript_exons),
            "shared_nt_any_gene_same_strand": sum(row["shared_nt_any_gene_same_strand"] for row in transcript_exons),
        })
    return transcripts, exons


def summarize(transcripts, exons, label, scope):
    idkey = "identical_" + scope
    ntkey = "shared_nt_" + scope
    transcript_idkey = "identical_exons_" + scope
    transcript_overlapkey = "overlapping_exons_" + scope
    nt_total = sum(e["length_nt"] for e in exons)
    nt_shared = sum(e[ntkey] for e in exons)
    metrics = {
        "small_transcripts": (len(transcripts), None),
        "transcripts_with_at_least_one_identical_exon": (sum(t[transcript_idkey] > 0 for t in transcripts), len(transcripts)),
        "transcripts_with_at_least_one_overlapping_exon": (sum(t[transcript_overlapkey] > 0 for t in transcripts), len(transcripts)),
        "small_exons": (len(exons), None),
        "identical_exons": (sum(e[idkey] for e in exons), len(exons)),
        "overlapping_nonidentical_exons": (sum(e[ntkey] > 0 and not e[idkey] for e in exons), len(exons)),
        "exons_without_overlap": (sum(e[ntkey] == 0 for e in exons), len(exons)),
        "fully_covered_exons": (sum(e[ntkey] == e["length_nt"] for e in exons), len(exons)),
        "small_exonic_bases": (nt_total, None),
        "shared_exonic_bases": (nt_shared, nt_total),
    }
    return [{"population": label, "comparison": scope, "measure": key,
             "count": n, "denominator": denominator if denominator else "",
             "percentage": f"{100 * n / denominator:.2f}" if denominator else ""}
            for key, (n, denominator) in metrics.items()]


def write_rows(path, rows):
    with path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys(), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--bed-suffix", default="combined", help="BED selection method suffix (default: combined)")
    add_config_argument(parser)
    args = parser.parse_args()
    cfg = config_from_args(args)
    models, genes = load_models(cfg, args.bed_suffix)
    transcripts, exons = analyze(models, genes)
    common_transcripts = [t for t in transcripts if t["very_large_transcript_same_gene"]]
    common_exons = [e for e in exons if e["very_large_transcript_same_gene"]]
    summary = []
    for label, ts, es in (("all_small", transcripts, exons),
                           ("small_common_genes", common_transcripts, common_exons)):
        for scope in ("same_gene", "any_gene_same_strand"):
            summary.extend(summarize(ts, es, label, scope))
    args.outdir.mkdir(parents=True, exist_ok=True)
    outputs = [args.outdir / name for name in ("summary.tsv", "per_transcript.tsv", "per_exon.tsv")]
    for path in outputs:
        if path.exists():
            raise FileExistsError(f"Refusing to overwrite {path}")
    for path, rows in zip(outputs, (summary, transcripts, exons)):
        write_rows(path, rows)
    for row in summary:
        print("\t".join(str(v) for v in row.values()))


if __name__ == "__main__":
    main()
