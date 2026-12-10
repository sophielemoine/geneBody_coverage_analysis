# geneBody_coverage_analysis

Scripts to compare the 5′→3′ gene body coverage of several long-read RNA-seq protocols as a function of transcript length. They build transcript sets of comparable size classes (BED12) from an Ensembl annotation and expression tables, run RSeQC `geneBody_coverage.py` on them, plot the coverage profiles, and examine the annotated exons of small and very-large transcripts. Read-length distributions come from Sequali reports. Projects, samples and file locations are defined in a configuration file (see Configuration).

## Prerequisites

- Python 3 with `numpy`, `pysam`, and `matplotlib`. Keep the Python scripts together so they can import one another.
- R and `Rscript`; JPEG support is required for the subset figures.
- Docker and the RSeQC image named in `[rseqc] image` of the configuration file, available locally.
- Access to the configured analysis directories and their BAM, index, BED, expression, and Sequali inputs.

Install the Python dependencies in your chosen Python environment:

```bash
python3 -m pip install -r requirements.txt
```

R and Docker are installed separately.

## Configuration

Copy `config.example.ini` to `config.ini` and edit it. Set `[paths] analyses_dir` to the root containing the project directories; `[projects]` maps each project label to its directory name. Set `[reference] project` to the label whose BAM directory contains the reference BED files, and `bed_stem` to their common prefix. The `[layout]` section gives, relative to each project directory, the directories of the BAM files and their indexes (`bam_dir`), the expression tables (`expression_dir`) and the Sequali reports (`sequali_dir`), `[samples]` maps each sample label (used in figures and options such as `--samples`) to the identifier found in file names, and `[files]` gives the file name patterns (`{id}` = identifier, `{label}` = label; patterns with `*` are globs matching one file per sample) for BAM, expression table, Sequali JSON and global RSeQC result. `[reference] sample` is the sample whose expression table maps transcripts to genes, and `[rseqc] image` names the Docker image. These are the only places where paths, directory and file names, sample identifiers and the image are defined. An existing `config.ini` must receive the `[samples]` and `[files]` sections and `[reference] sample` from `config.example.ini`.

Configuration lookup uses the first existing file in this order: `--config FILE`, `$CDNA_CONFIG`, `./config.ini`, then `config.ini` beside the scripts. `$CDNA_ANALYSES_DIR` overrides `[paths] analyses_dir`; the shell runner also accepts `ANALYSES`, which takes precedence over both. `config.ini` is not versioned. The subset plotting script instead takes its input and output directories directly.

## Overview

| Part | Goal | Scripts |
|---|---|---|
| 1. Sequali reports | Read-length quartiles used to choose transcript size classes | `split_transcripts_by_size.py` (reads the Sequali FASTQ JSON files) |
| 2. BED construction | Build the transcript sets (BED12) given to RSeQC | `split_transcripts_by_size.py`, `reduce_size_subsets.py`, `select_exclusive_genes.py` |
| 3. RSeQC | Run `geneBody_coverage.py` on the BAM files | `run_gene_body_subsets.sh` |
| 4. Figures | Compare the two protocols' coverage curves | `plot_gene_body_subsets.R`, `compare_gene_body_coverage.R` |
| 5. Follow-up analyses | Shared isoform ends and exon overlap of small and very-large transcripts | `test_isoform_coverage.py`, `compare_exons_by_size.py`, `plot_exon_venn.py` |

Parts 2 to 4 form one chain; run them from this directory after configuring paths.

## Part 1 – Sequali report analysis (read lengths)

Sequali writes one FASTQ JSON report per sample (`<project>/Sequali_fastq/*.fastq.gz.json`). `split_transcripts_by_size.py` reads these reports for every configured project and writes `<bed_stem>.read_length_quartiles.tsv` (per-sample and pooled Q1, median, Q3 of read length). The quartiles are reference points to justify the size-class thresholds (1,000, 2,500 and 3,500 nt); they are read lengths, not transcript lengths, and the thresholds themselves are fixed in the script (`CUTS`). No other script uses the Sequali files.

## Part 2 – BED construction (transcript sets for RSeQC)

Inputs: the Ensembl BED12 annotation (the file `<bed_stem>.bed` in the reference project's `sam2bam_output`) and Eoulsan expression tables (`expressionresultsannotation_output`). BED names follow `<bed_stem>.multiexonic_<class>[.<method>].bed`.

1. **Split by spliced length** (also performs Part 1), excluding single-exon transcripts:
   ```bash
   python3 split_transcripts_by_size.py
   ```
   Classes: small (< 1,000 nt), medium (1,000–2,499), large (2,500–3,499), very large (≥ 3,500). Output: `<bed_stem>.multiexonic_<class>.bed` and `<bed_stem>.size_subsets.summary.tsv`. Options: `--bed`, `--output-dir`, `--config`.
2. **First reduction** to a manageable set per class, using cumulative expression (both projects, all samples): `gene_max` (most expressed isoform of each gene), `random`, `combined` (top N of `gene_max`). A gene may appear in several classes through different isoforms.
   ```bash
   python3 reduce_size_subsets.py
   ```
   Options: `--n`, `--min-count`, `--seed`, `--output-dir`, `--config`.
3. **Preferred selection: exclusive and expression-matched** (a gene appears in one class only; see the rule below):
   ```bash
   python3 select_exclusive_genes.py --dominance 0.8 --match-expression --dry-run   # counts only
   python3 select_exclusive_genes.py --dominance 0.8 --match-expression
   ```
   Options: `--random`, `--strict`, `--n`, `--min-count`, `--seed`, `--bin-width`, `--output-dir`, `--config`.

### Exclusive selection rule

Only multi-exonic transcripts with cumulative counts ≥ 10 across both projects and four samples per project are considered. A gene is assigned to the class carrying at least `--dominance` (0.8) of its counts; otherwise it is excluded. The most expressed eligible isoform from that class is used, so no gene appears in two classes.

With `--match-expression`, each expression bin (log10 count, width 0.25) contributes the same number of randomly selected genes to each class (`--seed 42`); `--n` is ignored. The observed result was 639 genes per class, median count ≈ 535, and median lengths ≈ 596 / 1,741 / 3,077 / 5,739 nt. `--random` selects randomly without expression matching; without either option the most highly expressed genes are selected, yielding a strongly imbalanced result. `--strict` also counts unexpressed isoforms.

4. **Length histograms of the retained transcripts** (check of the selection, one panel per class, PDF and JPEG):
   ```bash
   python3 plot_size_histograms.py --outdir size_histograms_exclusive_matched --bed-suffix exclusive_matched
   ```
   Spliced length of each transcript in the four BED files, with median and class boundaries; also writes `size_histograms.tsv` (min, quartiles, max). The x axis of the very large class (open-ended) stops at its 99th percentile (`--max-percentile`, 100 = no limit) so that a few very long transcripts do not stretch it; the number of transcripts beyond is written in the panel. Options: `--bins`, `--max-percentile`, `--bed-suffix`, `--config`.

Available BED suffixes: `combined`, `gene_max`, `random`, `exclusive`, `exclusive_random`, `exclusive_matched`.

## Part 3 – Running RSeQC

`run_gene_body_subsets.sh` runs `geneBody_coverage.py` (Docker image set by `[rseqc] image` in the configuration file) on the four BED files for each configured project (eight runs, `JOBS` in parallel). Each run uses all BAM files of the project's `sam2bam_output` directory and its own working directory. Existing results are skipped.

```bash
BED_SUFFIX=exclusive_matched ./run_gene_body_subsets.sh gene_body_subsets_exclusive_matched
```

Options and variables: `--config FILE` (first argument), `ANALYSES` (overrides the configured root), `JOBS` (default 4), `IMAGE` (overrides `[rseqc] image`), `BED_SUFFIX` (default `combined`). Outputs: `<label>_<class>.geneBodyCoverage.*` plus logs. The script can be run on a server independently of the other parts.

## Part 4 – Coverage figures

```bash
Rscript plot_gene_body_subsets.R gene_body_subsets_exclusive_matched figures_exclusive_matched
```

Draws one comparison per size class and a summary, in PDF and JPEG, from the RSeQC results of Part 3. `compare_gene_body_coverage.R [--config FILE]` does the same for the global (all transcripts) RSeQC result of each project.

Coverage curves are min-max normalized per sample: they show profile shape, not absolute levels. Overlap between annotated exons does not establish that an isoform is expressed.

## Part 5 – Follow-up analyses

These scripts examine the results of the size-class coverage. They read the small and very-large BED sets: pass the intended `--bed-suffix` explicitly when it is not `combined`.

`test_isoform_coverage.py` needs eligible small/very-large isoforms from the same gene. If none are found, it reports this and exits successfully without creating output files. In particular, exclusive selections cannot contain genes shared between classes.

| Script | Purpose |
|---|---|
| [test_isoform_coverage.py](test_isoform_coverage.py) | Test small/very-large isoform pairs from the same gene for shared-end contributions to 5′ bias (`--outdir`, `--samples`, `--max-per-group`, `--bed-suffix`, `--config`). |
| [compare_exons_by_size.py](compare_exons_by_size.py) | Compare identical, overlapping, and shared-base exons of small and very-large transcripts (`--outdir`, `--bed-suffix`, `--config`). |
| [plot_exon_venn.py](plot_exon_venn.py) | Plot proportional Venn and pie diagrams for these exons (`--outdir`, `--bed-suffix`, `--config`). |

Shared modules: [cdna_config.py](cdna_config.py) and [config_utils.R](config_utils.R) (configuration) and [bed_utils.py](bed_utils.py) (BED12 reader).

Files produced by the previous French-named version (e.g. `multiexoniques_petits...`, `*.exclusif_apparie.bed`, and `cDNA_Maison_*`) must be regenerated or renamed to match the new conventions. Figure texts are now in English. Results (BED, TSV, and figures) are not versioned here; check individual scripts' overwrite behavior before rerunning.

## License

This software is distributed under two licenses; you may use it under the terms of either one:

- GNU General Public License v3: [LICENSE.txt](LICENSE.txt)
- CeCILL v2 (French free software license): [LICENSE-CeCILL.txt](LICENSE-CeCILL.txt)
