#!/usr/bin/env python3
"""Venn diagrams of bases and exons for genes common to both BED files.

Usage: python3 plot_exon_venn.py --outdir DIR [--bed-suffix METHOD] [--config FILE]
Inputs: the same inputs as compare_exons_by_size.py.
Outputs: PDF and JPEG Venn diagrams of exonic bases and identical exons, fully covered
small exons and coverage categories of very-large exons, plus venn_counts_common_genes.tsv.
Existing files are not overwritten. Circle and sector areas are proportional to counts.
Overlap describes annotation, not read coverage."""

import argparse
import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle

from compare_exons_by_size import analyze, load_models, merged_intersection
from cdna_config import add_config_argument, config_from_args


def format_count(value):
    return f"{value:,}".replace(",", " ")


def overlap_area(r1, r2, distance):
    if distance >= r1 + r2:
        return 0.0
    if distance <= abs(r1 - r2):
        return math.pi * min(r1, r2) ** 2
    x1 = (distance**2 + r1**2 - r2**2) / (2 * distance * r1)
    x2 = (distance**2 + r2**2 - r1**2) / (2 * distance * r2)
    product = ((-distance + r1 + r2) * (distance + r1 - r2)
               * (distance - r1 + r2) * (distance + r1 + r2))
    return (r1**2 * math.acos(max(-1, min(1, x1)))
            + r2**2 * math.acos(max(-1, min(1, x2)))
            - 0.5 * math.sqrt(max(0, product)))


def proportional_circles(short_total, long_total, common):
    if not (0 < common < short_total <= long_total):
        raise ValueError("Expected diagram: 0 < intersection < small <= very large")
    large_radius = 1.0
    small_radius = math.sqrt(short_total / long_total)
    target = math.pi * common / long_total
    lower, upper = large_radius - small_radius, large_radius + small_radius
    for _ in range(80):
        distance = (lower + upper) / 2
        if overlap_area(small_radius, large_radius, distance) > target:
            lower = distance
        else:
            upper = distance
    distance = (lower + upper) / 2
    if not math.isclose(overlap_area(small_radius, large_radius, distance),
                        target, rel_tol=1e-10, abs_tol=1e-12):
        raise ArithmeticError("Unable to calculate intersection area")
    return small_radius, large_radius, distance


def draw_venn(outdir, stem, title, unit, short_total, long_total, common, n_genes, note):
    small_radius, large_radius, distance = proportional_circles(short_total, long_total, common)
    small_only = short_total - common
    long_only = long_total - common

    fig = plt.figure(figsize=(12, 7), facecolor="white")
    fig.suptitle(title, fontsize=19, fontweight="bold", y=0.96)
    fig.text(0.5, 0.895, f"{format_count(n_genes)} common genes: one transcript per class and gene",
             ha="center", fontsize=11)
    ax = fig.add_axes((0.03, 0.27, 0.94, 0.55))
    ax.set_xlim(-2.45, 2.45)
    ax.set_ylim(-1.3, 1.3)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.add_patch(Circle((-distance, 0), small_radius, facecolor="#56B4E9",
                        edgecolor="#0072B2", alpha=0.45, linewidth=2))
    ax.add_patch(Circle((0, 0), large_radius, facecolor="#E69F00",
                        edgecolor="#B65F00", alpha=0.40, linewidth=2))
    small_point = ((-distance - small_radius - large_radius) / 2, 0)
    common_point = ((-large_radius - distance + small_radius) / 2, 0)
    large_point = ((large_radius - distance + small_radius) / 2, 0)
    for text, point, text_pos in (
        (f"Small only\n{format_count(small_only)}", small_point, (-2.25, 0.75)),
        (f"Shared\n{format_count(common)}", common_point, (-2.25, -0.75)),
        (f"Very large only\n{format_count(long_only)}", large_point, (1.1, 0.75)),
    ):
        ax.annotate(text, xy=point, xytext=text_pos, ha="left", va="center",
                    fontsize=11, fontweight="bold",
                    arrowprops={"arrowstyle": "->", "color": "#333333", "lw": 1.2})
    fig.text(0.24, 0.245, f"Small: {format_count(short_total)} {unit}",
             ha="center", fontsize=11, color="#0072B2", fontweight="bold")
    fig.text(0.76, 0.245, f"Very large: {format_count(long_total)} {unit}",
             ha="center", fontsize=11, color="#A25B00", fontweight="bold")
    fig.text(0.5, 0.185,
             f"Shared fraction: {100 * common / short_total:.1f} % of small; "
             f"{100 * common / long_total:.1f} % of very large".replace(".", ","),
             ha="center", fontsize=12, fontweight="bold")
    fig.text(0.5, 0.105, note, ha="center", fontsize=9.5)
    fig.text(0.5, 0.052, "Circle and intersection areas are proportional to counts.",
             ha="center", fontsize=9, color="#555555")
    for extension in ("pdf", "jpg"):
        output = outdir / f"{stem}.{extension}"
        fig.savefig(output, dpi=300, facecolor="white")
        print(f"Figure created: {output}")
    plt.close(fig)


def draw_exon_coverage(outdir, exons, n_genes, perspective):
    exact = sum(e["identical_same_gene"] for e in exons)
    full = sum(e["shared_nt_same_gene"] == e["length_nt"] for e in exons)
    partial = sum(0 < e["shared_nt_same_gene"] < e["length_nt"] for e in exons)
    absent = sum(e["shared_nt_same_gene"] == 0 for e in exons)
    total = len(exons)
    if not (0 < exact <= full < total and full + partial + absent == total):
        raise ValueError("Inconsistent exon coverage categories")

    if perspective == "very_large":
        draw_long_exon_categories(outdir, n_genes, exact, full, partial, absent)
        return
    if perspective == "small":
        source, other = "small", "very large"
        outer_color, outer_edge = "#56B4E9", "#0072B2"
        inner_color, inner_edge = "#F4CF73", "#B65F00"
    else:
        raise ValueError(f"Unknown perspective: {perspective}")

    fig = plt.figure(figsize=(12, 7), facecolor="white")
    fig.suptitle(f"Exon coverage of {source} transcripts", fontsize=19, fontweight="bold", y=0.96)
    fig.text(0.5, 0.895, f"{format_count(n_genes)} common genes: comparison with the {other} transcript of the same gene",
             ha="center", fontsize=11)
    ax = fig.add_axes((0.06, 0.23, 0.45, 0.59))
    ax.set_xlim(-1.3, 1.3)
    ax.set_ylim(-1.3, 1.3)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.add_patch(Circle((0, 0), 1, facecolor=outer_color, edgecolor=outer_edge, lw=2))
    ax.add_patch(Circle((0, 0), math.sqrt(full / total), facecolor=inner_color,
                        edgecolor=inner_edge, lw=2))
    center_label = f"{format_count(full)} exons\nfully covered"
    ax.text(0, 0.11, center_label, ha="center", va="center",
            fontsize=13, fontweight="bold")
    ax.text(0, -0.24, f"{100 * full / total:.1f} %".replace(".", ","),
            ha="center", va="center", fontsize=17, fontweight="bold")
    fig.text(0.285, 0.21, f"Outer circle: {format_count(total)} exons {source}",
             ha="center", fontsize=11, color=outer_edge, fontweight="bold")
    fig.text(0.55, 0.70, "Fully covered", fontsize=13,
             color=inner_edge, fontweight="bold")
    fig.text(0.55, 0.625, f"{format_count(exact)} with identical boundaries\n"
             f"{format_count(full - exact)} with different boundaries", fontsize=12, linespacing=1.6)
    fig.text(0.55, 0.48, "Not fully covered", fontsize=13,
             color=outer_edge, fontweight="bold")
    fig.text(0.55, 0.405, f"{format_count(partial)} with partial overlap\n"
             f"{format_count(absent)} without overlap", fontsize=12, linespacing=1.6)
    fig.text(0.5, 0.135,
             "An exon is fully covered if all its bases are present in the exons\n"
             f"of the {other} model, even if their boundaries differ.",
             ha="center", fontsize=10)
    fig.text(0.5, 0.06,
             f"The inner circle is a subset of {source} exons; areas are proportional.",
             ha="center", fontsize=9, color="#555555")
    for extension in ("pdf", "jpg"):
        output = outdir / f"venn_{perspective}_exons_fully_covered_common_genes.{extension}"
        fig.savefig(output, dpi=300, facecolor="white")
        print(f"Figure created: {output}")
    plt.close(fig)


def draw_long_exon_categories(outdir, n_genes, exact, full, partial, absent):
    total = full + partial + absent
    fig = plt.figure(figsize=(14, 8), facecolor="white")
    fig.suptitle("Exon overlap of very large transcripts",
                 fontsize=18, fontweight="bold", y=0.96)
    fig.text(0.5, 0.895,
             f"{format_count(n_genes)} common genes: comparison with the small transcript of the same gene",
             ha="center", fontsize=11)
    ax = fig.add_axes((0.03, 0.28, 0.45, 0.54))
    colors = ("#56B4E9", "#F4CF73", "#E6E6E6")
    wedges, _, _ = ax.pie(
        (full, partial, absent), colors=colors, startangle=90, counterclock=False,
        autopct=lambda pct: f"{pct:.1f} %".replace(".", ","), pctdistance=0.67,
        wedgeprops={"edgecolor": "#444444", "linewidth": 1},
        textprops={"fontsize": 13, "fontweight": "bold", "color": "#222222"},
    )
    wedges[1].set_hatch("///")
    ax.set_aspect("equal")

    legend = fig.add_axes((0.51, 0.23, 0.47, 0.62))
    legend.set_xlim(0, 1)
    legend.set_ylim(0, 1)
    legend.axis("off")

    def category(label, count, color, hatch, y):
        legend.add_patch(Rectangle((0.01, y - 0.012), 0.028, 0.026,
                                   facecolor=color, edgecolor="#444444", hatch=hatch))
        pct = f"{100 * count / total:.1f}".replace(".", ",")
        legend.text(0.05, y, f"{label} : {format_count(count)} ({pct} %)",
                    fontsize=10.5, fontweight="bold", va="center")

    def example(label, y, large, small):
        legend.text(0.05, y, label, fontsize=10, va="center")
        for row, name, interval, color in (
            (y + 0.020, "L", large, "#D88700"),
            (y - 0.020, "S", small, "#0072B2"),
        ):
            legend.text(0.51, row, name, fontsize=9, fontweight="bold", va="center")
            legend.add_patch(Rectangle((0.56 + 0.38 * interval[0], row - 0.013),
                                       0.38 * (interval[1] - interval[0]), 0.026,
                                       facecolor=color, edgecolor="none"))

    category("Fully covered", full, colors[0], None, 0.96)
    example(f"Identical boundaries: {format_count(exact)}", 0.86, (0.2, 0.7), (0.2, 0.7))
    example(f"Contained, different boundaries: {format_count(full - exact)}",
            0.74, (0.3, 0.6), (0.15, 0.8))
    category("Partial overlap", partial, colors[1], "///", 0.61)
    example("Only a part", 0.51, (0.1, 0.6), (0.4, 0.9))
    category("No overlap", absent, colors[2], None, 0.39)
    example("No shared bases", 0.29, (0.05, 0.35), (0.65, 0.95))
    legend.text(0.05, 0.13, "L: very large transcript exon     S: small transcript exon",
                fontsize=9, color="#333333")

    fig.text(0.5, 0.15,
             f"Total: {format_count(total)} exons of very large transcripts.",
             ha="center", fontsize=11, fontweight="bold")
    fig.text(0.5, 0.085,
             "Rectangles: example exons on the same genomic axis in each diagram.\n"
             "Annotation overlap, not read coverage; sectors are proportional to counts.",
             ha="center", fontsize=10)
    for extension in ("pdf", "jpg"):
        output = outdir / f"venn_very_large_exons_fully_covered_common_genes.{extension}"
        fig.savefig(output, dpi=300, facecolor="white")
        print(f"Figure created: {output}")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--bed-suffix", default="combined", help="BED selection method suffix (default: combined)")
    add_config_argument(parser)
    args = parser.parse_args()
    cfg = config_from_args(args)
    models, genes = load_models(cfg, args.bed_suffix)
    transcripts, exons = analyze(models, genes)
    selected = [t for t in transcripts if t["very_large_transcript_same_gene"]]
    selected_exons = [e for e in exons if e["very_large_transcript_same_gene"]]
    common_genes = {t["gene"] for t in selected}
    long_models = [t for t in models["very_large"] if genes[t.name] in common_genes]
    short_by_gene = {genes[t.name]: t for t in models["small"]}
    if not common_genes or len(selected) != len(common_genes) or len(long_models) != len(common_genes):
        raise ValueError("Inconsistent numbers of genes or transcripts per gene")

    measures = [
        ("exonic_bases", "Exonic bases: small and very large transcripts", "nt",
         sum(t["length_nt"] for t in selected),
         sum(end - start for t in long_models for start, end in t.exons),
         sum(t["shared_nt_same_gene"] for t in selected),
         "A base is shared if it belongs to exons of both models of the same gene.\n"
         "Bases are counted per gene, even if two genes overlap."),
        ("exons", "Exons: small and very large transcripts", "exons",
         sum(t["exon_count"] for t in selected),
         sum(len(t.exons) for t in long_models),
         sum(t["identical_exons_same_gene"] for t in selected),
         "An exon is shared if both boundaries are identical in both models of the same gene.\n"
         "Partially overlapping but nonidentical exons are not in the intersection."),
    ]
    args.outdir.mkdir(parents=True, exist_ok=True)
    counts = args.outdir / "venn_counts_common_genes.tsv"
    outputs = [counts] + [args.outdir / f"venn_{m[0]}_common_genes.{ext}"
                          for m in measures for ext in ("pdf", "jpg")]
    outputs.extend(args.outdir / f"venn_small_exons_fully_covered_common_genes.{ext}"
                   for ext in ("pdf", "jpg"))
    outputs.extend(args.outdir / f"venn_very_large_exons_fully_covered_common_genes.{ext}"
                   for ext in ("pdf", "jpg"))
    existing = [str(p) for p in outputs if p.exists()]
    if existing:
        raise FileExistsError("Refusing to overwrite: " + ", ".join(existing))

    rows = []
    for kind, title, unit, short, long, common, note in measures:
        draw_venn(args.outdir, f"venn_{kind}_common_genes", title, unit,
                  short, long, common, len(common_genes), note)
        rows.append({"measure": kind, "common_genes": len(common_genes),
                     "small_total": short, "small_only": short - common,
                     "shared": common, "very_large_only": long - common,
                     "very_large_total": long})
    draw_exon_coverage(args.outdir, selected_exons, len(common_genes), "small")
    long_exons = []
    for transcript in long_models:
        short = short_by_gene[genes[transcript.name]]
        if (transcript.chrom, transcript.strand) != (short.chrom, short.strand):
            raise ValueError(f"Inconsistent chromosome or strand for {genes[transcript.name]}")
        for exon in transcript.exons:
            long_exons.append({
                "length_nt": exon[1] - exon[0],
                "identical_same_gene": int(exon in short.exons),
                "shared_nt_same_gene": merged_intersection(exon, short.exons),
            })
    draw_exon_coverage(args.outdir, long_exons, len(common_genes), "very_large")
    with counts.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys(), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Counts saved: {counts}")


if __name__ == "__main__":
    main()
