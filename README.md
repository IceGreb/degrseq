# degrseq

[![CI](https://github.com/IceGreb/degrseq/actions/workflows/ci.yml/badge.svg)](https://github.com/IceGreb/degrseq/actions/workflows/ci.yml)

Command-line tools for RNA 5′-end sequencing: count 5′ ends from alignments, find 5′-end features, split them into capped and noncapped, and call small-RNA-directed cleavage sites.

degrseq holds the custom steps of the rnadegradome Nextflow pipeline (in development), a reimplementation of nanoPARE (Schon et al. 2018). Each step is one subcommand. Standard operations (trimming, alignment, interval arithmetic) are left to standard tools in the pipeline.

## Install

```bash
pip install degrseq
```

Python ≥ 3.12. Dependencies: numpy, pysam, scipy.

## Subcommands

| Subcommand | What it does | Replaces in nanoPARE | Main outputs |
|---|---|---|---|
| `end-counts` | Counts 5′ ends per nucleotide from STAR alignments; for 5P libraries also a cap track (reads with an untemplated 5′ G). Shares multimapped reads by nearby unique coverage | EndMap: `readmapIO.py` | `<prefix>.ends.{plus,minus}.bedgraph`, `<prefix>.cap.{plus,minus}.bedgraph` |
| `scale-factor` | One factor per sample that puts 5P and BODY libraries on the same scale | EndGraph: `gtf_quantify.py` + ratio | `<prefix>.scale_factor.txt` |
| `kde-peaks` | 5′-end features: scale × 5P − BODY, smoothed with a Laplace kernel, runs of positive density, peak and RPM filter | EndGraph: kernel density, threshold, peaks | `<prefix>.end_features.bed` |
| `cap-class` | Sums replicates over replicable features and splits them into capped and noncapped by their untemplated-G fraction | EndClass: feature coverage, uG filter | `<prefix>.capped.bed`, `<prefix>.noncapped.bed`, `<prefix>.peaks.bed` |
| `srna-shuffle` | Shuffled copies of each small RNA (same length and composition) as the null model for cleavage calling | EndCut: `sRNA_shuffler.py` | `<prefix>.shuffled.fa` |
| `cleavage-stats` | Significant cleavage sites: real vs shuffled small RNAs, empirical p-values, Fisher's method, Benjamini–Hochberg | EndCut step 2 (R) | `<prefix>.<class>.{detected,significant}_sites.tsv` |

Every subcommand also writes `<prefix>.<subcommand>.stats.json` (counts and parameters, for MultiQC). Run `degrseq <subcommand> --help` for the options.

Each subcommand is defined by a behavioural specification: inputs, outputs, numbered rules, edge cases and every difference from nanoPARE. See [`specs/`](https://github.com/IceGreb/degrseq/tree/main/specs).

## Example

```bash
# 5′ ends and cap track of a 5P library (alignments of each read adjacent, as STAR writes them)
degrseq end-counts --bam flower_1_5P.bam --fasta genome.fa --library 5P --prefix flower_1_5P
degrseq end-counts --bam flower_1_BODY.bam --library BODY --prefix flower_1_BODY

# scale factor, then 5′-end features
degrseq scale-factor \
    --ends_plus flower_1_5P.ends.plus.bedgraph --ends_minus flower_1_5P.ends.minus.bedgraph \
    --body_plus flower_1_BODY.ends.plus.bedgraph --body_minus flower_1_BODY.ends.minus.bedgraph \
    --regions gene_regions.bed --prefix flower_1
degrseq kde-peaks \
    --ends_plus flower_1_5P.ends.plus.bedgraph --ends_minus flower_1_5P.ends.minus.bedgraph \
    --body_plus flower_1_BODY.ends.plus.bedgraph --body_minus flower_1_BODY.ends.minus.bedgraph \
    --scale_factor flower_1.scale_factor.txt --lengths genome.fa.fai --prefix flower_1
```

The full chain, including the bedtools steps between subcommands, is the rnadegradome pipeline.

## Differences from nanoPARE

- **Default mode fixes the bugs found in nanoPARE.** Every fix is listed in the subcommand's spec with its effect on nanoPARE's test data.
- **`--nanopare_compat`** (`end-counts`, `kde-peaks`, `cap-class`, `cleavage-stats`) reproduces the original's behaviour. In this mode the outputs match nanoPARE's own outputs on its test set; these comparisons are part of the test suite.
- Outputs are identical across runs; random steps take `--seed`.
- degrseq is written from the specifications, not translated from nanoPARE's code (GPL-3), which is why it can be MIT-licensed.

## Not included yet

- Low-complexity read filter (nanoPARE's `fastq_complexity_filter.py`; off by default in nanoPARE).
- Sequence-bias correction (Wang et al.), used in the paper but off by default in nanoPARE's code.

## Development

```bash
uv lock --check && uv sync --frozen
uv run pre-commit install
uv run pre-commit run --all-files
uv run pytest
```

Contributor rules are in [`AGENTS.md`](https://github.com/IceGreb/degrseq/blob/main/AGENTS.md).

## Citation

If you use degrseq, please cite the method it implements:

Schon MA, Kellner MJ, Plotnikova A, Hofmann F, Nodine MD (2018). NanoPARE: parallel analysis of RNA 5′ ends from low-input RNA. *Genome Research* 28:1931–1942. https://doi.org/10.1101/gr.239202.118

## Licence

MIT. See [`LICENSE`](https://github.com/IceGreb/degrseq/blob/main/LICENSE).
