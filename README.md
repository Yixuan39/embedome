# embedome <a href="https://yixuan39.github.io/embedome/"><img src="man/figures/logo.png" align="right" height="138" alt="embedome website" /></a>

[![R-CMD-check](https://github.com/Yixuan39/embedome/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/Yixuan39/embedome/actions/workflows/R-CMD-check.yaml)
[![Codecov test coverage](https://codecov.io/gh/Yixuan39/embedome/branch/main/graph/badge.svg)](https://codecov.io/gh/Yixuan39/embedome)

**Comparing proteins and metaproteomes in protein embedding space**

`embedome` represents each sample as an abundance-weighted distribution over
protein embeddings and compares samples with maximum mean discrepancy (MMD),
giving a beta-diversity metric sensitive to structural and evolutionary
relatedness rather than exact accession identity alone. The same embeddings
group proteins into homology-verified structural bins via Leiden clustering for
abundance aggregation (`bin_glom()`) and `limma` differential abundance testing
(`limma-voom` for spectral counts; `limma-trend` for LFQ intensities).

Structure-calibrated models (`tmvec2` default, ~210 MB; `tmvec` over ProtT5-XL;
and the ~10 MB BiLSTM student `tmvec2s`) predict structural TM-score via cosine
similarity for both fold-level beta diversity (`sample_mmd()`) and protein
binning (`protein_similarity()`, `bin_proteins()`). Mean-pooled ESM-2 models
(`esm2-8m`, `esm2-150m`, `esm2-650m`) measure continuous sequence-evolutionary
beta diversity — a tree-free counterpart to Generalized/Weighted UniFrac across
whole metaproteomes.

![PCoA of 20 simulated samples under MMD, Bray-Curtis on proteins and Bray-Curtis on bins](man/figures/README-simulation-pcoa.png)

On `data(simulate_cog)` (`vignette("embedome")`), 20 simulated samples share 100
background NCBI COG proteins (`95%` abundance), while each Group-A sample puts
`5%` abundance on its own `<30%`-identity `GrpE` (`COG0576`) homolog and each
Group-B sample puts `5%` on its own `<30%`-identity `TpiA` (`COG0149`) homolog:

| Distance | R² | p |
| --- | --- | --- |
| MMD | 0.251 | 0.001 |
| Bray-Curtis (protein) | 0.044 | 0.767 |
| Bray-Curtis (bins) | 0.249 | 0.001 |

Accession-level Bray-Curtis and per-protein `limma` (`0` hits at `q < 0.05`)
miss the shift because every enriched homolog is sparse across samples; MMD,
bin-level Bray-Curtis, and `bin_glom()` + `limma` (`limma-voom` on counts,
`limma-trend` on LFQ intensities) recover both `GrpE` and `TpiA` cleanly
(`q < 0.05`, zero false positives). See **[Get started](https://yixuan39.github.io/embedome/embedome.html)**
and the **[documentation and benchmark site](https://yixuan39.github.io/embedome/)**
for function reference, MMD power/null benchmarks, COG/CATH/EC4 clustering
benchmarks, and a mouse gut metaproteomics case study.

## Install

Requires R >= 4.5. Python, conda, and git are **not** required: on first call,
`embed_proteins()` provisions an isolated, version-pinned Python environment
automatically via `basilisk`.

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

```r
library(embedome)

# From files: proteins <- embed_proteins("proteins.fasta") # default: "tmvec2"
data(simulate_cog, package = "embedome")
proteins <- simulate_cog$proteins # AAStringSet with mcols()$embedding
counts   <- simulate_cog$counts   # samples x proteins (or SummarizedExperiment)
samples  <- simulate_cog$samples

# 1. Structure-aware beta diversity
D <- sample_mmd(counts, proteins)
vegan::adonis2(D ~ group, data = samples)
plot_pcoa(D, color = samples$group)

# 2. Homology-verified protein bins & count aggregation
S <- protein_similarity(proteins)
set.seed(1)
bins <- bin_proteins(S)
bin_counts <- bin_glom(counts, bins)
```

## License

MIT (`LICENSE`). Example data provenance and open licenses (`CC BY 4.0` and
public-domain NCBI COG 2024): [DATA_PROVENANCE.md](inst/scripts/DATA_PROVENANCE.md).
