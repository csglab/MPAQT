# MPAQT <img src="man/figures/logo.png" align="right" height="139" alt="MPAQT logo" />

<!-- badges: start -->
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
<!-- badges: end -->

**M**ulti-**P**latform **A**ggregation and **Q**uantification of **T**ranscripts

MPAQT is an R package for estimating transcript abundance from short reads, long reads, or both. Use it for bulk RNA-seq samples or groups of cells in single-cell RNA-seq data.

**Documentation**: [csglab.github.io/MPAQT](https://csglab.github.io/MPAQT/)

Run the [MPAQT demo](https://csglab.github.io/MPAQT/demo/) or [download mpaqt-demo.zip](https://csglab.github.io/MPAQT/demo/mpaqt-demo.zip).

---

## Features

- **Multi-platform integration**: Analyze Illumina short reads and PacBio or Oxford Nanopore long reads separately or jointly
- **Bulk and single-cell**: Unified API for both analysis types
- **Positional bias correction**: Account for 3' or 5' sequencing biases
- **Prior integration**: Use transcript features such as GTEx expression PCs and UTR sequence features, or generate expression PCs with `generate_prior()`
- **Flexible inputs**: Start from FASTQ files or precomputed counts
- **Compiled kernels**: Use C++ for indexing, prequantification and quantification, or select the R implementation per call
- **Inferred counts**: Export transcript counts from short-read and joint fits with `mpaqt_save_inferred_counts()`

---

## Installation

For the 2.5.1 examples, install from [source](#local-installation) or use the [Apptainer image](#apptainer) on Zenodo.

| Method | Best For | Instructions |
|--------|----------|--------------|
| **Local** | Development, customization | [Jump to section](#local-installation) |
| **Conda** | Simple environment management | [Jump to section](#conda) |
| **Apptainer** | HPC clusters | [Jump to section](#apptainer) |

---

### Local Installation

#### Step 1: Install R and Dependencies

Install R (>= 4.0.0) from [CRAN](https://cran.r-project.org/) with a C++17 compiler, make, zlib and curl. The package installer resolves the `Rcpp` dependency.

Install the Bioconductor packages required by `mpaqt_index()`:

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(c("Biostrings", "rtracklayer"))
```

#### Step 2: Install MPAQT R Package

```r
install.packages("pak")
pak::pak("csglab/MPAQT")
```

The source repository is public. GitHub credentials are optional and can help
avoid API rate limits.

#### Step 3: Install System Tools

Install [kallisto](https://github.com/pachterlab/kallisto) (>= 0.50.1) and [bustools](https://github.com/BUStools/bustools) (>= 0.43.1).

Verify:
```bash
kallisto version
bustools version
```

---

### Conda

```bash
conda create -n mpaqt \
  -c csglab -c conda-forge -c bioconda -c defaults \
  r-mpaqt
conda activate mpaqt

R -e 'packageVersion("mpaqt")'
```

The Conda package includes `Biostrings`, `rtracklayer`, `kallisto`, and
`bustools`, which are required to create an index with `mpaqt_index()`.
The `defaults` channel supplies the `r-gpboost` dependency.

---

### Apptainer

Use the MPAQT 2.5.1 image from Zenodo on HPC clusters.

Use `--contain --cleanenv` when running MPAQT images to avoid interference
from host environment variables and home-directory R libraries (for example,
a host `Matrix` package that requires `libflexiblas.so.3`).

For scripts and data, see the [installation guide](https://csglab.github.io/MPAQT/articles/installation.html#apptainer) for folder binding examples.

```bash
# Download the tested 2.5.1 image from Zenodo
wget -O mpaqt-2.5.1.sif \
  "https://zenodo.org/records/25219483/files/mpaqt-2.5.1.sif?download=1"

# R API usage
apptainer exec --contain --cleanenv mpaqt-2.5.1.sif R -e 'library(mpaqt)'

# Run interactively
apptainer shell --contain --cleanenv mpaqt-2.5.1.sif
```

---

## Quick Start

Follow the [NeuroDiff bulk](https://csglab.github.io/MPAQT/demo/#bulk) and [LongBench H146 single-cell](https://csglab.github.io/MPAQT/demo/#single) examples to run MPAQT with public data. To save computation time, the demo loads [prepared indices, a 3′ bias profile and the GTEx+UTR prior](https://zenodo.org/records/25219483). Use `--full` to rebuild the indices and bias profile.

### R API

For a paired-end bulk library with 90 bp reads, use the following workflow. Set `read_length` to match your data.

```r
library(mpaqt)

# 1. Create index (run once)
index <- mpaqt_index(
  annotation = "gencode.v44.gtf",
  transcriptome = "gencode.v44.transcripts.fa",
  read_length = 90L,
  output_file = "mpaqt.index.rds"
)

# 2. Process short reads
sr_counts <- mpaqt_prepare_short_reads(
  index = index,
  fastq_1 = "sample_R1.fastq.gz",
  fastq_2 = "sample_R2.fastq.gz",
  paired = TRUE,
  output_dir = "results/"
)

# 3. Quantify
result <- mpaqt_quant(
  index = index,
  sr_counts = sr_counts
)

# 4. Get results
tpm_values <- tpm(result)
```

For a 3′-biased library, pass `positional_bias = "3p"` to `mpaqt_quant()`. To include long reads, supply `lr_counts`. For a long-read-only fit, supply `lr_counts` and omit `sr_counts`.

---

## Documentation

Full documentation: **https://csglab.github.io/MPAQT/**

| Guide | Description |
|-------|-------------|
| [Installation](https://csglab.github.io/MPAQT/articles/installation.html) | Detailed installation guide |
| [Bulk Workflow](https://csglab.github.io/MPAQT/articles/bulk-workflow.html) | Complete bulk RNA-seq analysis |
| [Single-Cell](https://csglab.github.io/MPAQT/articles/single-cell-workflow.html) | Cluster-level quantification |
| [MPAQT demo](https://csglab.github.io/MPAQT/demo/) | NeuroDiff and LongBench H146 examples with plots |
| [Download mpaqt-demo.zip](https://csglab.github.io/MPAQT/demo/mpaqt-demo.zip) | MPAQT 2.5.1 scripts and offline demo |
| [Simulation code](https://github.com/csglab/MPAQT/tree/main/benchmarks/simulations/) | Generate paired short reads and long-read counts |
| [API Reference](https://csglab.github.io/MPAQT/reference/index.html) | All functions |

---

## Citation

If you use MPAQT in your research, please cite:

> Apostolides M, Wang J, Saberi A, Choi B, Mittmann T, Poursina A, Mikaeili Namini A, Salehi D, Perron G, Navickas A, Soto LM, Sababi A, Goodarzi H, Najafabadi HS. [Accurate isoform quantification in bulk and single-cell RNA-seq by integrating multi-platform sequencing data and sequence-to-expression models](https://www.biorxiv.org/content/10.1101/2024.07.11.603067v2). *bioRxiv*. Version 2, 30 September 2026. [doi.org/10.1101/2024.07.11.603067](https://doi.org/10.1101/2024.07.11.603067).

---

## Contributing

We welcome contributions! See our [Package Structure](https://csglab.github.io/MPAQT/articles/package-structure.html) guide.

Report issues at: https://github.com/csglab/MPAQT/issues.

---

## License

MIT License
