# embedome

[![R-CMD-check](https://github.com/Yixuan39/embedome/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/Yixuan39/embedome/actions/workflows/R-CMD-check.yaml)
[![Codecov test coverage](https://codecov.io/gh/Yixuan39/embedome/branch/main/graph/badge.svg)](https://codecov.io/gh/Yixuan39/embedome)

**Comparing proteins and metaproteomes in protein embedding space**

`embedome` represents each sample as an abundance-weighted distribution over
protein embeddings and compares samples with maximum mean discrepancy (MMD),
giving a beta-diversity metric that is aware of protein structural similarity
rather than exact sequence identity alone. The same embeddings also cluster
proteins into homology-verified structural bins with the Leiden algorithm.

Structure-calibrated models (`tmvec2` default, ~210 MB; high-capacity `tmvec`
over ProtT5-XL; and the ~10 MB BiLSTM student `tmvec2s`) predict structural
TM-score via cosine similarity for both fold-level beta diversity and protein
binning; `esm2-8m`, `esm2-150m` and `esm2-650m` let `sample_mmd()` measure
continuous sequence-evolutionary beta diversity — a tree-free counterpart to
Generalized/Weighted UniFrac across whole metaproteomes.

![PCoA of 20 simulated samples under MMD, Bray-Curtis on proteins and Bray-Curtis on bins, each group's outermost samples joined](man/figures/README-simulation-pcoa.png)

Two groups of ten simulated samples share 100 background proteins of the NCBI
COG database (`95%` abundance). Each group-A sample puts `5%` of its abundance
on its own GrpE protein (`COG0576`) from ten distinct 30%-identity MMseqs2
clusters, and each group-B sample puts `5%` of its abundance on its own TpiA
protein (`COG0149`, triosephosphate isomerase) from ten distinct 30%-identity
MMseqs2 clusters — so richness is identical across samples while no protein or
sequence cluster is enriched in more than one sample. PERMANOVA, 999
permutations:

| Distance | R² | p |
| --- | --- | --- |
| MMD | 0.251 | 0.001 |
| Bray-Curtis (protein) | 0.044 | 0.767 |
| Bray-Curtis (bins) | 0.249 | 0.001 |

Protein-level Bray-Curtis misses the contrast; MMD and Bray-Curtis on bins
both recover it cleanly. This is the
[vignette](https://yixuan39.github.io/embedome/embedome.html)'s dataset,
`data(simulate_cog)`; see the
[documentation and benchmark site](https://yixuan39.github.io/embedome/) for
multi-database clustering benchmarks (COG, CATH FunFams, Swiss-Prot EC4), MMD
null/power benchmarks, and a mouse gut metaproteomics case study.

## What you need

| Input | Typical file | Read with |
| --- | --- | --- |
| Protein sequences | FASTA, one record per protein, the protein ID as the first word of the header | `embed_proteins()` |
| Protein counts | tab-separated, samples in rows, sample IDs in the first column, protein IDs as column names (e.g. PSM or spectral counts) | `as.matrix(read.delim(f, row.names = 1, check.names = FALSE))` |
| Sample metadata | tab-separated, one row per sample, in the count table's row order | `read.delim()` |

`inst/extdata` ships one of each, 100 proteins of a mouse gut metaproteome in
23 samples on two diets; the end of the [Quick start](#quick-start) reads them.

Python, conda and git do not need to be installed: the first `embed_proteins()`
call downloads a standalone Python and sets up a private, version-pinned
environment (up to a few GB, once), on Windows, macOS and Linux.

**New to embedome? Start with the
[vignette](https://yixuan39.github.io/embedome/embedome.html)**
(`vignette("embedome")`), a worked example on simulated data with a known
answer: embeddings, catalog QC, protein bins, beta diversity and `limma-voom`
differential abundance.

## Simulated example data

```r
data(simulate_cog, package = "embedome")
dim(simulate_cog$counts) # 20 samples by 120 proteins
```

`simulate_cog` holds the protein sequences with precomputed TM-Vec embeddings,
simulated counts, sample groups, and COG annotations marking the GrpE and TpiA
proteins and the sample each is spiked into. Loading it needs no model
download. [DATA_PROVENANCE.md](inst/scripts/DATA_PROVENANCE.md) explains how
it was built.

## Install

After acceptance into Bioconductor:

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("embedome", dependencies = TRUE)
```

Until then, install the development version with Bioconductor dependencies.
You need R >= 4.5; Rtools is not needed on Windows. On Linux, R compiles some
dependencies from source and needs these system libraries first:

```sh
# Debian/Ubuntu
sudo apt-get install -y curl build-essential gfortran cmake libcurl4-openssl-dev libssl-dev libpng-dev libuv1-dev libbz2-dev libicu-dev
# Fedora/RHEL
sudo dnf install -y curl gcc-c++ gcc-gfortran cmake libcurl-devel openssl-devel libpng-devel libuv-devel bzip2-devel libicu-devel
```

Then, in R:

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install(c("basilisk", "BiocFileCache", "BiocParallel",
    "Biostrings", "igraph", "limma", "pwalign", "S4Vectors"))
if (!requireNamespace("remotes", quietly = TRUE))
    install.packages("remotes")
remotes::install_github("Yixuan39/embedome", dependencies = TRUE)
```

## Quick start

This runs as shown, on the bundled `simulate_cog` data, with no model download
and no file of your own:

```r
library(embedome)

data(simulate_cog, package = "embedome")
proteins <- simulate_cog$proteins # AAStringSet, embeddings in mcols()$embedding
counts <- simulate_cog$counts     # 20 samples x 120 proteins
meta <- simulate_cog$samples      # one row per sample; `group` is "A" or "B"

# Beta diversity between samples
D <- sample_mmd(counts, proteins)
vegan::adonis2(D ~ group, data = meta)
plot_pcoa(D, color = meta$group)

# Structure-level protein bins, e.g. for biomarker discovery
S <- protein_similarity(proteins, max_evalue = 0.01)
set.seed(1)  # Leiden is randomised
bins <- bin_proteins(S, resolution = 0.05)
bin_counts <- bin_glom(counts, bins) # samples x bins
vegan::adonis2(vegan::vegdist(bin_counts / rowSums(bin_counts)) ~ group,
    data = meta) # Bray-Curtis on bins
```

The bins need only `proteins`, not `counts` or any sample, and MMD needs no
bins, so each can be used without the other. `protein_similarity()` screens
candidate pairs in representation space (`min_sim = 0.5`, the conventional
TM-score fold boundary, and `min_length_ratio = 0.5`), aligns only those
same-fold candidates (`max_evalue = 0.01`), and weights surviving edges by
shared-nearest-neighbour topological overlap times cosine similarity. On
typical metaproteomes `min_sim = 0.5` skips ~95% of all-pairs alignments.
`bin_proteins()` runs Leiden on the resulting sparse graph.

Set `as_table = TRUE` in `sample_mmd()` for a sample-by-sample distance matrix,
and adjust `alpha` (`0.5` Hellinger default, `1` raw relative abundances, `0`
presence/absence) to change how strongly abundant proteins are weighted.

The same from files, with the examples in `inst/extdata`; swap in your own
paths. `embed_proteins()` downloads the model on first use:

```r
ex <- function(f) system.file("extdata", f, package = "embedome")
proteins <- embed_proteins(ex("metaproteomics.fasta"))
counts <- as.matrix(read.delim(ex("metaproteomics_counts.tsv"),
    row.names = 1, check.names = FALSE))
meta <- read.delim(ex("metaproteomics_samples.tsv"))
D <- sample_mmd(counts, proteins)
vegan::adonis2(D ~ diet, data = meta,
    permutations = permute::how(blocks = meta$subject, nperm = 999))
```

## Alignment-free fast mode

For interactive exploration on very large catalogs, skip sequence alignment by
setting `max_evalue = Inf` with a stricter fold similarity floor:

```r
S_fast <- protein_similarity(proteins, min_sim = 0.65, max_evalue = Inf,
    k_snn = 20L)
set.seed(1)
bins_fast <- bin_proteins(S_fast)
```

## License

Package code: MIT. Example data: the metaproteomics files are CC BY 4.0, and
`simulate_cog` comes from NCBI's COG database, which NCBI distributes without
restrictions; see
[the data provenance and attribution](inst/scripts/DATA_PROVENANCE.md).
