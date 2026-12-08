# embedome

[![R-CMD-check](https://github.com/Yixuan39/embedome/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/Yixuan39/embedome/actions/workflows/R-CMD-check.yaml)
[![Codecov test
coverage](https://codecov.io/gh/Yixuan39/embedome/branch/main/graph/badge.svg)](https://codecov.io/gh/Yixuan39/embedome)

**Comparing proteins and metaproteomes in protein embedding space**

`embedome` represents each sample as an abundance-weighted distribution
over protein embeddings and compares samples with maximum mean
discrepancy (MMD), giving a beta-diversity metric sensitive to
structural and evolutionary relatedness rather than exact accession
identity alone. The same embeddings group proteins into
alignment-verified structural bins via Leiden clustering for abundance
aggregation
([`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md))
and `limma` differential abundance testing (`limma-voom` for spectral
counts; `limma-trend` for LFQ intensities).

Structure-calibrated models (`tmvec2` default over Lobster-24M, ~210 MB;
and high-capacity `tmvec` over ProtT5-XL, ~10.9 GB) predict structural
TM-score via cosine similarity for both fold-level beta diversity
([`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md))
and protein binning
([`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md),
[`bin_proteins()`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)).
Mean-pooled ESM-2 models (`esm2-8m`, `esm2-150m`, `esm2-650m`) measure
continuous sequence-evolutionary beta diversity — a tree-free
counterpart to Generalized/Weighted UniFrac across whole metaproteomes.

![PCoA of 20 simulated samples under MMD, Bray-Curtis on proteins and
Bray-Curtis on bins](reference/figures/README-simulation-pcoa.png)

PCoA of 20 simulated samples under MMD, Bray-Curtis on proteins and
Bray-Curtis on bins

On `data(simulate_cog)`
([`vignette("embedome")`](https://yixuan39.github.io/embedome/articles/embedome.md)),
20 simulated samples share 100 background NCBI COG proteins (`95%`
expected abundance), while each Group-A sample puts `5%` expected
abundance on its own `<30%`-identity `GrpE` (`COG0576`) homolog and each
Group-B sample puts `5%` on its own `<30%`-identity `TpiA` (`COG0149`)
homolog (a single-sample-per-homolog design where accession-level tests
have no replication by construction):

| Distance              | R²    | p     |
|-----------------------|-------|-------|
| MMD                   | 0.257 | 0.001 |
| Bray-Curtis (protein) | 0.044 | 0.767 |
| Bray-Curtis (bins)    | 0.227 | 0.001 |

Accession-level Bray-Curtis and per-protein `limma` (`0` hits at
`q < 0.05`) miss the shift because every enriched homolog appears in
only one sample; MMD, bin-level Bray-Curtis, and
[`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md) +
`limma` (`limma-voom` on counts, `limma-trend` on LFQ intensities)
recover both `GrpE` and `TpiA` cleanly (`q < 0.05`, zero false
positives). See **[Get
started](https://yixuan39.github.io/embedome/articles/embedome.html)**
and the **[documentation and benchmark
site](https://yixuan39.github.io/embedome/)** for function reference,
MMD power/null benchmarks, COG/CATH/EC4 clustering benchmarks, and a
mouse gut metaproteomics case study.

## Install

Requires R \>= 4.5 on Linux, Apple Silicon macOS, or Windows (note:
PyTorch \>= 2.6 does not ship Intel macOS wheels, and default PyPI
Windows wheels are CPU-only). Python, conda, and git are **not**
required: on first call,
[`embed_proteins()`](https://yixuan39.github.io/embedome/reference/embed_proteins.md)
provisions an isolated, version-pinned Python (`3.11.9`) environment
automatically via `basilisk`.

\
`if`` ``(``!`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"BiocManager"``, quietly ``=`` ``TRUE``)``)`\
`    `[`install.packages`](https://rdrr.io/r/utils/install.packages.html)`(``"BiocManager"``)`\
`BiocManager``::`[`install`](https://bioconductor.github.io/BiocManager/reference/install.html)`(``"Yixuan39/embedome"``, dependencies ``=`` ``TRUE``)`

## Quick start

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`embedome`](https://yixuan39.github.io/embedome/)`)`\
\
`# From files: proteins <- embed_proteins("proteins.fasta") # default: "tmvec2"`\
[`data`](https://rdrr.io/r/utils/data.html)`(``simulate_cog``, package ``=`` ``"embedome"``)`\
`proteins`` ``<-`` ``simulate_cog``$``proteins`` ``# AAStringSet with mcols()$embedding`\
`counts``   ``<-`` ``simulate_cog``$``counts``   ``# samples x proteins (or SummarizedExperiment)`\
`samples``  ``<-`` ``simulate_cog``$``samples`\
\
`# 1. Structure-aware beta diversity`\
`D`` ``<-`` `[`sample_mmd`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)`(``counts``, ``proteins``)`\
`vegan``::`[`adonis2`](https://vegandevs.github.io/vegan/reference/adonis.html)`(``D`` ``~`` ``group``, data ``=`` ``samples``)`\
[`plot_pcoa`](https://yixuan39.github.io/embedome/reference/plot_pcoa.md)`(``D``, color ``=`` ``samples``$``group``)`\
\
`# 2. Alignment-verified protein bins & count aggregation`\
`S`` ``<-`` `[`protein_similarity`](https://yixuan39.github.io/embedome/reference/protein_similarity.md)`(``proteins``)`\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`\
`bins`` ``<-`` `[`bin_proteins`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)`(``S``)`\
`bin_counts`` ``<-`` `[`bin_glom`](https://yixuan39.github.io/embedome/reference/bin_glom.md)`(``counts``, ``bins``)`

## License

MIT ([LICENSE.md](https://yixuan39.github.io/embedome/LICENSE.md)).
Bundled simulation data provenance (public-domain NCBI COG 2024) and
upstream model licenses:
[DATA_PROVENANCE.md](https://yixuan39.github.io/embedome/inst/scripts/DATA_PROVENANCE.md).
