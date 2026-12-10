#!/usr/bin/env python3
"""Test coverage and junctions of small/very-large isoform pairs.

Usage: python3 test_isoform_coverage.py --outdir DIR [--samples LABEL ...] [--max-per-group N] [--bed-suffix METHOD] [--config FILE]
Inputs: small/very-large BED variants, expression tables and BAMs for configured projects.
Outputs: inventory.tsv, pair_structures.tsv, <project>_<sample>.tsv and synthesis.tsv.
Tests whether shared 5' or 3' ends of same-gene isoforms may contribute to 5' bias
(raw, unnormalized depth; does not establish read origin)."""

import argparse
import csv
import statistics
import sys
from pathlib import Path

import pysam

from bed_utils import load_bed
from cdna_config import add_config_argument, config_from_args


EXCLUDED_FLAGS = 0xF04  # unmapped, secondary, supplementary, duplicate, QC-fail


def intersect(a, b):
    return [(max(x, u), min(y, v)) for x, y in a for u, v in b
            if max(x, u) < min(y, v)]


def subtract(a, b):
    result = []
    for start, end in a:
        pieces = [(start, end)]
        for u, v in b:
            next_pieces = []
            for x, y in pieces:
                if y <= u or v <= x:
                    next_pieces.append((x, y))
                else:
                    if x < u:
                        next_pieces.append((x, u))
                    if v < y:
                        next_pieces.append((v, y))
            pieces = next_pieces
        result.extend(pieces)
    return result


def length(intervals):
    return sum(end - start for start, end in intervals)


def transcript_slice(transcript, start_fraction, end_fraction):
    """Genomic intervals for a slice of the spliced transcript in 5' to 3' order."""
    total = length(transcript.exons)
    lower = int(total * start_fraction)
    upper = int(total * end_fraction)
    offset = 0
    result = []
    exons = transcript.exons if transcript.strand == "+" else reversed(transcript.exons)
    for start, end in exons:
        exon_length = end - start
        a = max(lower - offset, 0)
        b = min(upper - offset, exon_length)
        if a < b:
            if transcript.strand == "+":
                result.append((start + a, start + b))
            else:
                result.append((end - b, end - a))
        offset += exon_length
    return sorted(result)


def junctions(transcript):
    return {(a[1], b[0]) for a, b in zip(transcript.exons, transcript.exons[1:])}


def read_junctions(read):
    pos = read.reference_start
    result = set()
    for op, size in read.cigartuples or ():
        if op == 3:
            result.add((pos, pos + size))
        if op in (0, 2, 3, 7, 8):
            pos += size
    return result


def load_pairs(cfg, bed_suffix):
    transcripts = {}
    for label in ("small", "very_large"):
        path = cfg.bed_dir / f"{cfg.bed_stem}.multiexonic_{label}.{bed_suffix}.bed"
        for t in load_bed(path)[0]:
            if t.name in transcripts:
                raise ValueError(f"Duplicate transcript: {t.name}")
            transcripts[t.name] = (label, t)
    genes = {}
    expression = cfg.expression_file(cfg.reference_project, cfg.reference_sample)
    with expression.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            tid = row["Id"]
            if tid not in transcripts:
                continue
            group, transcript = transcripts[tid]
            gene = row["Gene stable ID"]
            if not gene:
                raise ValueError(f"Missing gene identifier: {tid}")
            record = genes.setdefault(gene, {})
            if group in record:
                raise ValueError(f"Multiple transcripts per gene and class: {gene} {group}")
            record[group] = transcript
    if sum(len(g) for g in genes.values()) != len(transcripts):
        raise ValueError("Some BED transcripts are missing from the expression table")

    pairs = []
    inventory = {"common_genes": 0, "5_end_only": 0, "3_end_only": 0,
                 "both": 0, "neither": 0, "different_chromosome_or_strand": 0}
    for gene, models in sorted(genes.items()):
        if set(models) != {"small", "very_large"}:
            continue
        inventory["common_genes"] += 1
        short, long = models["small"], models["very_large"]
        if (short.chrom, short.strand) != (long.chrom, long.strand):
            inventory["different_chromosome_or_strand"] += 1
            continue
        s5, s3 = (short.start, short.end) if short.strand == "+" else (short.end, short.start)
        l5, l3 = (long.start, long.end) if long.strand == "+" else (long.end, long.start)
        near5, near3 = abs(s5 - l5) <= 100, abs(s3 - l3) <= 100
        group = ("both" if near5 and near3 else
                 "5_end_only" if near5 else
                 "3_end_only" if near3 else "neither")
        inventory[group] += 1
        if group not in ("5_end_only", "3_end_only"):
            continue
        shared = intersect(short.exons, long.exons)
        short_only = subtract(short.exons, long.exons)
        long_only = subtract(long.exons, short.exons)
        if min(length(shared), length(short_only), length(long_only)) < 100:
            continue
        region5 = transcript_slice(long, 0.1, 0.2)
        region3 = transcript_slice(long, 0.8, 0.9)
        pairs.append({
            "gene": gene, "group": group, "short": short, "long": long,
            "dist5": abs(s5 - l5), "dist3": abs(s3 - l3),
            "shared": shared, "short_only": short_only, "long_only": long_only,
            "region5": region5, "region3": region3,
            "short_junctions": junctions(short) - junctions(long),
            "long_junctions": junctions(long) - junctions(short),
        })
    return sorted(pairs, key=lambda p: (p["long"].chrom, p["long"].start, p["gene"])), inventory


def overlaps_bases(blocks, regions):
    return sum(max(0, min(b, y) - max(a, x))
               for a, b in blocks for x, y in regions)


def count_pair(bam, pair):
    short, long = pair["short"], pair["long"]
    chrom = long.chrom
    if chrom not in bam.references:
        raise ValueError(f"Chromosome {chrom} missing from {bam.filename!r}")
    regions = ("shared", "short_only", "long_only", "region5", "region3")
    bases = {region: 0 for region in regions}
    n = {"exonic_region_alignments": 0, "short_only_junction": 0,
         "long_only_junction": 0, "short_and_long_junctions": 0,
         "no_discriminating_junction": 0}
    for read in bam.fetch(chrom, min(short.start, long.start), max(short.end, long.end)):
        if read.flag & EXCLUDED_FLAGS:
            continue
        blocks = read.get_blocks()
        shared_overlap = overlaps_bases(blocks, pair["shared"])
        short_overlap = overlaps_bases(blocks, pair["short_only"])
        long_overlap = overlaps_bases(blocks, pair["long_only"])
        if shared_overlap + short_overlap + long_overlap == 0:
            continue
        bases["shared"] += shared_overlap
        bases["short_only"] += short_overlap
        bases["long_only"] += long_overlap
        bases["region5"] += overlaps_bases(blocks, pair["region5"])
        bases["region3"] += overlaps_bases(blocks, pair["region3"])
        n["exonic_region_alignments"] += 1
        observed = read_junctions(read)
        has_short = bool(observed & pair["short_junctions"])
        has_long = bool(observed & pair["long_junctions"])
        key = ("short_and_long_junctions" if has_short and has_long else
               "short_only_junction" if has_short else
               "long_only_junction" if has_long else "no_discriminating_junction")
        n[key] += 1
    for region in regions:
        n["depth_" + region] = bases[region] / length(pair[region])
    d5, d3 = n["depth_region5"], n["depth_region3"]
    n["fraction_5_over_5_plus_3"] = d5 / (d5 + d3) if d5 + d3 else None
    return n


def write_rows(path, rows):
    if not rows:
        raise ValueError(f"No rows for {path}")
    with path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys(), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def structure_row(pair):
    short, long = pair["short"], pair["long"]
    regions = ("shared", "short_only", "long_only", "region5", "region3")
    return {
        "gene": pair["gene"], "group": pair["group"], "chromosome": long.chrom,
        "strand": long.strand, "small_transcript": short.name, "very_large_transcript": long.name,
        "small_length_nt": length(short.exons), "very_large_length_nt": length(long.exons),
        "genomic_distance_5_nt": pair["dist5"], "genomic_distance_3_nt": pair["dist3"],
        **{"length_" + region: length(pair[region]) for region in regions},
        "fraction_region5_shared": length(intersect(pair["region5"], pair["shared"])) / length(pair["region5"]),
        "fraction_region3_shared": length(intersect(pair["region3"], pair["shared"])) / length(pair["region3"]),
        "unique_junctions_small": len(pair["short_junctions"]),
        "unique_junctions_very_large": len(pair["long_junctions"]),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--samples", nargs="+", help="sample labels from [samples] (default: all)")
    parser.add_argument("--max-per-group", type=int, help="Limit each group for a technical test")
    parser.add_argument("--bed-suffix", default="combined", help="BED selection method suffix (default: combined)")
    add_config_argument(parser)
    args = parser.parse_args()
    cfg = config_from_args(args)
    samples = args.samples or list(cfg.samples)
    unknown = [s for s in samples if s not in cfg.samples]
    if unknown:
        parser.error(f"Unknown samples {unknown}; configured: {list(cfg.samples)}")
    if args.max_per_group is not None and args.max_per_group < 1:
        parser.error("--max-per-group must be positive")
    pairs, inventory = load_pairs(cfg, args.bed_suffix)
    if args.max_per_group:
        used = {}
        subset = []
        for pair in pairs:
            group = pair["group"]
            if used.get(group, 0) < args.max_per_group:
                subset.append(pair)
                used[group] = used.get(group, 0) + 1
        pairs = subset
    if not pairs:
        if inventory["common_genes"] == 0:
            print(f"No genes are shared between the small and very_large BED files "
                  f"for suffix '{args.bed_suffix}'. No coverage analysis was performed "
                  "and no output files were created.")
        else:
            print(f"No eligible isoform pairs among {inventory['common_genes']} shared genes "
                  f"for suffix '{args.bed_suffix}'. No coverage analysis was performed "
                  "and no output files were created.")
        return 0
    args.outdir.mkdir(parents=True, exist_ok=True)
    write_rows(args.outdir / "inventory.tsv", [{"criterion": k, "count": v} for k, v in inventory.items()])
    write_rows(args.outdir / "pair_structures.tsv", [structure_row(p) for p in pairs])
    summaries = []
    for project in cfg.projects:
        for sample in samples:
            output = args.outdir / f"{project}_{sample}.tsv"
            if output.exists():
                raise FileExistsError(f"Refusing to overwrite {output}")
            bam_path = cfg.bam_path(project, sample)
            print(f"Starting {project} {sample}, {len(pairs)} pairs", flush=True)
            rows = []
            with pysam.AlignmentFile(str(bam_path), "rb") as bam:
                if not bam.has_index():
                    raise ValueError(f"Missing index: {bam_path}")
                for index, pair in enumerate(pairs, 1):
                    rows.append({"project": project, "sample": sample, **structure_row(pair),
                                 **count_pair(bam, pair)})
                    if index % 20 == 0:
                        print(f"  {index}/{len(pairs)} pairs", flush=True)
            write_rows(output, rows)
            for group in ("5_end_only", "3_end_only"):
                subset = [r for r in rows if r["group"] == group]
                if not subset:
                    continue
                valid = [r["fraction_5_over_5_plus_3"] for r in subset
                         if r["fraction_5_over_5_plus_3"] is not None]
                summaries.append({
                    "project": project, "sample": sample, "group": group,
                    "pairs": len(subset), "pairs_with_5_or_3_coverage": len(valid),
                    "median_fraction_5_over_5_plus_3": statistics.median(valid) if valid else "",
                    "pairs_5_more_covered_than_3": sum(v > 0.5 for v in valid),
                    "alignments_with_short_only_junction": sum(r["short_only_junction"] for r in subset),
                    "alignments_with_long_only_junction": sum(r["long_only_junction"] for r in subset),
                    "alignments_with_short_and_long_junctions": sum(r["short_and_long_junctions"] for r in subset),
                    "alignments_without_discriminating_junction": sum(r["no_discriminating_junction"] for r in subset),
                })
            print(f"Finished: {output}", flush=True)
    write_rows(args.outdir / "synthesis.tsv", summaries)


if __name__ == "__main__":
    sys.exit(main())
