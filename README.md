# MutMap

[![GitHub release](https://img.shields.io/github/v/release/YuSugihara/MutMap.svg)](https://github.com/YuSugihara/MutMap/releases)
[![DOI](https://img.shields.io/badge/DOI-10.7717%2Fpeerj.13170-blue.svg)](https://doi.org/10.7717/peerj.13170)
[![Viewer](https://img.shields.io/badge/Viewer-SNPindexViewer-orange.svg)](https://yusugihara.github.io/SNPindexViewer/)

<img src="https://github.com/YuSugihara/MutMap/blob/master/images/1_logo.png" width="200" alt="MutMap logo">

**MutMap** ([Abe et al., 2012](https://www.nature.com/articles/nbt.2095); [Sugihara et al., 2022](https://doi.org/10.7717/peerj.13170)) is a bulked segregant analysis (BSA) pipeline for identifying EMS-induced or recessive causal mutations in F2 mutant bulks relative to the wild-type cultivar (or wild-type F2 bulk in MutMap+ mode).

#### Citation
- Yu Sugihara, Lester Young, Hiroki Yaegashi, Satoshi Natsume, Daniel J. Shea, Hiroki Takagi, Helen Booker, Hideki Innan, Ryohei Terauchi, Akira Abe (2022). [High performance pipeline for MutMap and QTL-seq](https://doi.org/10.7717/peerj.13170). *PeerJ*, 10:e13170.
- Akira Abe, Shunichi Kosugi, Kentaro Yoshida, Satoshi Natsume, Hiroki Takagi, Hiroyuki Kanzaki, Hideo Matsumura, Kakoto Yoshida, Chikako Mitsuoka, Muluneh Tamiru, Hideki Innan, Liliana Cano, Sophien Kamoun, Ryohei Terauchi (2012). [Genome sequencing reveals agronomically important loci in rice using MutMap](https://www.nature.com/articles/nbt.2095). *Nature Biotechnology*, 30:174-179.

## Table of Contents
- [Workflow](#workflow)
- [Quick Start](#quick-start)
- [What's New in v3.0.0](#whats-new-in-v300)
- [Installation](#installation)
- [Usage](#usage)
- [Outputs](#outputs)
- [Interactive Viewer](#interactive-viewer)
- [Exact Null Thresholds & Design Guide](docs/exact_null_thresholds.md)

---

## Workflow

<img src="images/3_workflow.svg" width="480" alt="MutMap workflow">

---

## Quick Start

Install directly from source using `environment.yml`:

```bash
git clone https://github.com/YuSugihara/MutMap.git && cd MutMap
conda env create -f environment.yml
conda activate mutmap
```

Run an end-to-end MutMap analysis (`fastp` trimming is enabled automatically for FASTQs) with built-in GFF3 gene annotation (`-g`):

```bash
mutmap -r reference.fasta \
       -c cultivar.1.fastq.gz,cultivar.2.fastq.gz \
       -b bulk.1.fastq.gz,bulk.2.fastq.gz \
       -n 20 -g genes.gff3 -t 8 -o results_mutmap
```

Open the auto-generated self-contained offline **`results_mutmap/report.html`** directly in any browser (zero installation/internet required; pass `--no-html-report` to skip), or drop `results_mutmap` onto **[SNPindexViewer](https://yusugihara.github.io/SNPindexViewer/)**. To verify your installation quickly on the bundled lightweight multi-chromosome example dataset (`example/`):

```bash
bash example/mutmap.sh
```

---

## What's New in v3.0.0
- **Standalone interactive HTML report (`OUT_DIR/report.html`)**: Automatically generates an offline, single-file interactive viewer report (zero installation or GitHub Pages needed; pass `--no-html-report` to skip), with the **[SNPindexViewer](https://yusugihara.github.io/SNPindexViewer/)** web app also available on GitHub Pages.
- **Simulation-free exact null thresholds (`--null-method exact`)**: Computes analytical p95/p99 thresholds directly from the exact discrete probability mass function by default — deterministic, zero Monte Carlo noise, and orders of magnitude faster (legacy simulation remains available via `--null-method sim`; see the [Exact Null Thresholds & Design Guide](docs/exact_null_thresholds.md)).
- **100% Java-free**: Replaced Trimmomatic with **`fastp`** (enabled by default for FASTQ inputs; skip with `--no-trim`) and replaced SnpEff as the primary annotator with a low-memory **pure-Python GFF3/GTF annotator** (`-g / --gff`; legacy `-e / --snpEff` remains optional).
- **QC-driven `auto` parameters & diagnostics**: Automatically tunes depth filters (`-d`, `-D`), sliding-window size/step (`-w`, `-s`), scaffold cutoff (`--min-contig-len`), and `fastp -l`, extracts FASTQ/BAM/VCF/window QC metrics into `qc/qc_metrics.json` and `qc/qc_summary.tsv` with actionable warnings, and records a copy-pasteable `reproducible_command` in `summary.json` (disable via `--no-auto-params`).
- **MutMap+ support (`--wt-bulk`)**: Compare a wild-type F2 bulk directly against a mutant F2 bulk ($\Delta\text{SNP-index}$) without parental resequencing, automatically filtering fixed-ALT (`>= 0.9` in both bulks) background polymorphisms (plus **v2.4.1** cultivar `1/1` polarization fix).
- **`minibwa` default aligner**: Uses [`minibwa`](https://github.com/lh3/minibwa) by default (`--minibwa-low-mem` supported for huge genomes), with `--aligner bwa` and `--aligner bwa-mem2` also supported.
- **Clean role-based outputs & genome-wide Manhattan plot**: Organizes results uniformly across both `mutmap` and `mutplot` (`plots/`, `candidates/`, `tables/`, `qc/`, `vcf/`, `report.html`, `summary.json`), alongside per-chromosome plots.
- **Modular architecture & Python API**: Clean-slate implementation under `mutmap/` (`cli`, `pipeline`, `exec`, `preprocess`, `align`, `calling`, `annotate`, `index`, `window`, `qc`, `plotting`) with $O(N + W)$ smoothing, `--resume` state validation, `--chroms` / automatic DPI clamping, and `mutmap.run_full_pipeline` / `mutmap.run_plot_pipeline`.

See [CHANGELOG.md](CHANGELOG.md) for full details and v2 migration notes.

---

## Installation

### Option 1: From source via `environment.yml`
Installs all native bioinformatics binaries (`minibwa`, `samtools`, `bcftools`, `htslib`, `fastp`) from `conda-forge`/`bioconda` together with the local `mutmap` package in one command (without requiring the `mutmap` Bioconda recipe):

```bash
git clone https://github.com/YuSugihara/MutMap.git
cd MutMap
conda env create -f environment.yml
conda activate mutmap
```

### Option 2: Via Bioconda
```bash
conda create -c bioconda -n mutmap mutmap
conda activate mutmap
```

### Option 3: Python package only (`mutplot` or pre-installed binaries)
If `minibwa` (or `bwa`/`bwa-mem2`), `samtools`, `bcftools`, `tabix`, and `fastp` are already on `PATH` (or if you only run `mutplot` on an existing VCF):

```bash
pip install git+https://github.com/YuSugihara/MutMap.git
```

### Dependencies
| Component | Requirement | Notes |
|---|---|---|
| Read aligner | [`minibwa`](https://github.com/lh3/minibwa) | Default (FASTQ inputs); `bwa` and `bwa-mem2` via `--aligner` |
| Alignment / Variant calling | SAMtools, BCFtools, Tabix (`htslib`) | Required for full pipeline |
| Read trimming | [`fastp`](https://github.com/OpenGene/fastp) | Default for FASTQ inputs; skip with `--no-trim` |
| Variant annotation | Built-in (`-g / --gff`) | Pure Python GFF3/GTF; legacy `-e / --snpEff` optional |
| Python (>=3.9) | `matplotlib`, `numpy`, `pandas` | Installed automatically via `pyproject.toml` |

> [!IMPORTANT]
> **Java is no longer required in v3.0.0.** Read trimming switched from Trimmomatic to **`fastp`**. If you specifically require Trimmomatic, please use **MutMap `v2.4.1` or earlier** (also preserved on the `v2` branch).

---

## Usage

- In standard MutMap mode (`-c`), you may use a reference genome from a line other than the wild-type cultivar; cultivar polarization (both `0/0` and `1/1`) is handled automatically from VCF genotypes (`CULTIVAR_GT` is shown in `candidate_variants.tsv`).
- In **MutMap+ (`--wt-bulk`)** mode, use a reference genome close to the wild-type line when possible (sites with ALT allele frequency `>= 0.9` in both bulks are filtered as `fixed_alt` background divergence).
- **`auto` parameter tuning (default)**: `-d / --min-depth`, `-D / --max-depth`, `-w / --window`, `-s / --step`, `--min-contig-len`, and `fastp -l` default to `auto` and scale from sample depth, chromosome length, variant density, and read length; resolved parameters and reasons are recorded in `summary.json` and `qc/qc_summary.tsv` (pass `--no-auto-params` to force classic fixed defaults `-d 8 -D 250 -w 2000 -s 100 --min-contig-len 0`, with out-of-band QC warnings).
- FASTQ inputs are trimmed with `fastp` by default (`--no-trim` skips trimming; `--null-method` defaults to `exact`, with legacy simulation via `--null-method sim`). For statistical details and bulk-size / read-depth lookup tables, see [docs/exact_null_thresholds.md](docs/exact_null_thresholds.md).
- For amplicon-based or targeted sequencing libraries where read coordinates align identically across independent templates (such as dpMIG-seq or RAD-seq), pass `--no-markdup` to skip `samtools markdup -r`.
- Small contigs excluded by `--min-contig-len` are grouped cleanly into the `Other (N)` summary bin on the Manhattan plot while remaining in all TSV tables.

<details>
<summary>All CLI options (<code>mutmap -h</code>)</summary>

```text
options:
  -r , --ref            Reference FASTA file. (required)
  -c , --cultivar       Cultivar BAM or comma-separated R1,R2 FASTQs (repeatable; omit in MutMap+ mode).
  --wt-bulk             Wild-type F2 bulk BAM or R1,R2 FASTQs (enables MutMap+ mode).
  -b , --bulk           Mutant bulk BAM or comma-separated R1,R2 FASTQs (repeatable). (required)
  -n , --N-bulk         Number of individuals in the mutant bulk. (required)
  --N-wt-bulk           Number of individuals in the WT bulk (MutMap+ mode; defaults to --N-bulk).
  -o , --out            Output directory (must not exist unless --resume is set). (required)
  --resume              Resume into an existing output directory, skipping completed steps.
  -t , --threads        Number of threads (<1 uses all CPUs). [2]
  -w , --window         Sliding-window size (kb) or "auto". [auto]
  -s , --step           Sliding-window step size (kb) or "auto". [auto]
  -D , --max-depth      Maximum depth per sample or "auto". [auto]
  -d , --min-depth      Minimum depth per sample or "auto". [auto]
  --null-method         Null threshold method: "exact" (analytical PMF, default) or "sim" (Monte Carlo simulation). [exact]
  -N , --N-rep          Monte Carlo replicates (used with --null-method sim). [5000]
  -m , --min-SNPindex   Minimum SNP-index cutoff [0, 1). [0.3]
  -S , --strand-bias    Strand bias cutoff (0 disables). [7]
  --seed                Random seed for reproducible Monte Carlo simulations (--null-method sim). [42]
  --no-auto-params      Disable automatic parameter tuning; use classic fixed defaults (-d 8 -D 250 -w 2000 -s 100 --min-contig-len 0).
  -T, --trim            Trim paired-end FASTQs using fastp (enabled by default for FASTQ inputs).
  --no-trim             Skip fastp read trimming for FASTQ inputs.
  -a , --adapter        Adapter FASTA for fastp (--adapter_fasta).
  --trim-params         Custom fastp arguments (replaces auto-scaled "-l" and default: "-q 20 -l 50 --cut_front --cut_tail --cut_window_size 4 --cut_mean_quality 15").
  --mem                 Memory per thread for samtools sort. [1G]
  -q , --min-MQ         Minimum mapping quality. [40]
  -Q , --min-BQ         Minimum base quality. [18]
  -C , --adjust-MQ      Mapping quality adjustment (-C). [50]
  --aligner             Read aligner (minibwa, bwa, bwa-mem2). [minibwa]
  --minibwa-low-mem     Use low-memory BWT indexing (minibwa index -l).
  --skip-indels         Skip INDEL calling in bcftools mpileup (-I).
  --no-markdup          Skip PCR duplicate removal (samtools markdup -r); recommended for amplicon / dpMIG-seq / RAD-seq data.
  -g , --gff            Built-in GFF3/GTF annotation (no Java/SnpEff required).
  -e , --snpEff         Optional legacy SnpEff database name (writes *.snpEff.vcf).
  --chroms              Comma-separated contig names to include in plots.
  --max-contigs         Maximum contigs to display in plots. [50]
  --min-contig-len      Minimum contig length (bp) for plotting or "auto". [auto]
  --dpi                 Raster DPI for output plots (clamped automatically for huge figures). [150]
  --line-colors         Colors for SNP-index,p95,p99 lines. ["#D55E00,#009E73,#0072B2"]
  --dot-color           Color for SNP-index dots. ["#7C9BB8"]
  --fig-width           Subplot width in inches. [6.1]
  --fig-height          Subplot height in inches. [2.7]
  --white-space         Vertical spacing between subplots. [0.9]
  -f , --format         Output image format (png/pdf/svg/...). [png]
  --igv                 Write IGV track files (.igv).
  --indel               Include INDELs in sliding windows and plots.
  -v, --version         show program's version number and exit
```

</details>

### Common Workflows

#### 1. From paired-end FASTQs (automatic `fastp` trimming, `auto` parameters, and GFF3 annotation)
```bash
mutmap -r reference.fasta \
       -c cultivar.1.fastq.gz,cultivar.2.fastq.gz \
       -b bulk.1.fastq.gz,bulk.2.fastq.gz \
       -n 20 -g genes.gff3 -t 8 -o example_dir
```

#### 2. From pre-aligned BAMs (or mixing multiple FASTQs and BAMs)
```bash
mutmap -r reference.fasta \
       -c cultivar.bam \
       -b bulk_lane1.1.fastq.gz,bulk_lane1.2.fastq.gz -b bulk_lane2.bam \
       -n 20 -o example_dir
```

#### 3. MutMap+ two-bulk mode (`--wt-bulk`)
```bash
mutmap -r reference.fasta \
       --wt-bulk wt_bulk.1.fastq.gz,wt_bulk.2.fastq.gz \
       -b mutant_bulk.1.fastq.gz,mutant_bulk.2.fastq.gz \
       --N-wt-bulk 20 -n 20 -o example_mutmap_plus
```

#### 4. Re-plot or annotate directly from an existing VCF (`mutplot`)
```bash
mutplot -v example_dir/vcf/mutmap.vcf.gz \
        -r reference.fasta -g genes.gff3 \
        -n 20 -o replot_dir
```
(`-r / --ref` is only required in `mutplot` when `-g / --gff` is passed.)

#### 5. Python Library API
```python
from mutmap import PlotConfig, run_plot_pipeline

summary = run_plot_pipeline(PlotConfig(
    vcf="example_dir/vcf/mutmap.vcf.gz",
    out="replot_dir",
    ref="reference.fasta",
    gff="genes.gff3",
    n_bulk=20,
    seed=42,
))
print(summary["candidate_regions"])
```

---

## Outputs

Inside `OUT_DIR` (identical result structure for both `mutmap` and `mutplot`):
```text
├── plots/
│   ├── snp_index.png                   # Per-chromosome SNP-index plots (delta_snp_index.png in MutMap+)
│   └── snp_index_manhattan.png         # Genome-wide Manhattan plot (delta_snp_index_manhattan.png in MutMap+)
├── candidates/
│   ├── candidate_regions.tsv           # Merged p95/p99 candidate intervals
│   └── candidate_variants.tsv          # Ranked variants with REF/ALT, CULTIVAR_GT & gene impact
├── tables/
│   ├── snp_index.tsv                   # Filtered variants & p95/p99 null thresholds
│   ├── sliding_window.tsv              # Smoothed window averages & thresholds
│   └── filter_summary.tsv              # Variant counts and discard reasons
├── qc/
│   ├── qc_summary.tsv                  # Flat FASTQ/BAM/VCF/window/parameter QC summary
│   ├── qc_metrics.json                 # Detailed QC metrics & parameter diagnostics
│   └── fastp/                          # (mutmap with FASTQ inputs) per-sample HTML/JSON reports
├── vcf/
│   ├── mutmap.vcf.gz (.tbi)            # Raw biallelic VCF
│   └── mutmap.annotated.vcf.gz         # When -g/--gff is used (-e writes mutmap.snpEff.vcf)
├── bam/                                # (mutmap full pipeline) cultivar/wt_bulk/bulk.bam (.bai)
├── ref/                                # (mutmap full pipeline) reference FASTA & indexes
├── fastq/                              # (mutmap with FASTQ inputs) fastp-trimmed FASTQs
├── logs/                               # minibwa.log, samtools.log, bcftools.log, tabix.log, fastp.log
├── report.html                         # Standalone offline interactive SNPindexViewer report (skip with --no-html-report)
└── summary.json                        # Machine-readable parameters, QC & results
```

<img src="images/4_manhattan.png" width="760" alt="MutMap Manhattan plot example">

---

## Interactive Viewer
Every `mutmap` / `mutplot` run automatically creates a self-contained offline **`OUT_DIR/report.html`** — open it directly in any browser without internet access or GitHub Pages to filter `HIGH`/`MODERATE` candidate causal mutations, zoom into linkage intervals with aligned gene/exon tracks, inspect QC diagnostics, and export PNG/SVG figures (pass `--no-html-report` to skip):

[![MutMap interactive demo in SNPindexViewer](https://raw.githubusercontent.com/YuSugihara/SNPindexViewer/main/assets/demo_mutmap.gif?v=a2f763d)](https://yusugihara.github.io/SNPindexViewer/)

You can also inspect any existing `OUT_DIR` (or `tables/` + `candidates/` + `qc/` + optional GFF3/GTF or annotated VCF) directly on the web with zero server uploads via GitHub Pages or the standalone viewer repository:
- GitHub Pages web app: **[SNPindexViewer](https://yusugihara.github.io/SNPindexViewer/)**
- Source & local CLI (`snpindex-viewer OUT_DIR`): **[YuSugihara/SNPindexViewer](https://github.com/YuSugihara/SNPindexViewer)**

---

## Development Note
Portions of the v3 rewrite and interactive viewer were developed with AI-assisted coding tools. All statistical methods, unit tests, and benchmark validations on published rice WGS datasets were reviewed and verified by the author.
