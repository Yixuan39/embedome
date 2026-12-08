# embedome

[![R-CMD-check](https://github.com/Yixuan39/embedome/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/Yixuan39/embedome/actions/workflows/R-CMD-check.yaml)
[![Codecov test
coverage](https://codecov.io/gh/Yixuan39/embedome/branch/main/graph/badge.svg)](https://codecov.io/gh/Yixuan39/embedome)

**Embedded omics: pairing protein representations with sample
abundances**

Omics data are fundamentally entity representations paired with their
abundances across samples. Standard workflows represent proteins only as
discrete accession IDs, treating distinct accessions as unrelated even
when they have similar properties. `embedome` (*embedded omics*) embeds
protein catalogs in pretrained structural or sequence representation
space for two independent tasks:

- **Comparing samples
  ([`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md))**:
  represents each sample as a power-weighted distribution over protein
  embeddings (`alpha = 0.5` square-root weighting by default) and
  compares samples by maximum mean discrepancy (MMD) under a data-driven
  multi-scale Gaussian kernel — using either structure-calibrated
  **TM-Vec 2 / TM-Vec** (`"tmvec2"` default over Lobster-24M, ~210 MB;
  `"tmvec"` over ProtT5-XL, ~10.9 GB) or sequence-evolutionary **ESM-2**
  (`"esm2-8m"`, `"esm2-150m"`, `"esm2-650m"`, a tree-free evolutionary
  sample distance analogous to Generalized/Weighted UniFrac in
  metaproteomics).
- **Grouping proteins
  ([`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md),
  [`bin_proteins()`](https://yixuan39.github.io/embedome/reference/bin_proteins.md),
  [`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md))**:
  screens candidate pairs by predicted TM-score (`min_sim = 0.5`) and
  length compatibility (`min_length_ratio = 0.5`), verifies
  local-alignment significance and bidirectional coverage
  (`max_evalue = 0.01`, `min_coverage = 0.25`), weights edges by
  topological overlap times similarity, and partitions the sparse graph
  with Leiden for bin-level `limma` differential abundance (`limma-voom`
  on spectral counts; `limma-trend` on linear LFQ intensities).

## Install

Requires R \>= 4.5 on Linux, Apple Silicon macOS, or Windows (PyTorch
\>= 2.6 does not ship Intel macOS wheels, and default PyPI Windows
wheels are CPU-only). Python, conda, and git are **not** required: on
first call,
[`embed_proteins()`](https://yixuan39.github.io/embedome/reference/embed_proteins.md)
provisions an isolated, version-pinned Python (`3.11.9`) environment
automatically via `basilisk`.

\
`if`` ``(``!`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"BiocManager"``, quietly ``=`` ``TRUE``)``)`\
`    `[`install.packages`](https://rdrr.io/r/utils/install.packages.html)`(``"BiocManager"``)`\
`BiocManager``::`[`install`](https://rdrr.io/pkg/BiocManager/man/install.html)`(``"Yixuan39/embedome"``, dependencies ``=`` ``TRUE``)`

## Usage

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`embedome`](https://yixuan39.github.io/embedome/)`)`\
`proteins`` ``<-`` `[`embed_proteins`](https://yixuan39.github.io/embedome/reference/embed_proteins.md)`(``"proteins.fasta"``)`` ``# default model: "tmvec2"`\
\
`# 1. Sample-level distance`\
`D`` ``<-`` `[`sample_mmd`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)`(``counts``, ``proteins``)`\
`vegan``::`[`adonis2`](https://rdrr.io/pkg/vegan/man/adonis.html)`(``D`` ``~`` ``group``, data ``=`` ``samples``)`\
[`plot_pcoa`](https://yixuan39.github.io/embedome/reference/plot_pcoa.md)`(``D``, color ``=`` ``samples``$``group``)`\
\
`# 2. Alignment-verified protein bins & abundance aggregation`\
`S`` ``<-`` `[`protein_similarity`](https://yixuan39.github.io/embedome/reference/protein_similarity.md)`(``proteins``)`\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`\
`bins`` ``<-`` `[`bin_proteins`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)`(``S``)`\
`bin_counts`` ``<-`` `[`bin_glom`](https://yixuan39.github.io/embedome/reference/bin_glom.md)`(``counts``, ``bins``)`

## License

MIT ([LICENSE.md](https://yixuan39.github.io/embedome/LICENSE.md)).
Bundled simulation data provenance (public-domain NCBI COG 2024) and
upstream model licenses:
[DATA_PROVENANCE.md](https://yixuan39.github.io/embedome/inst/scripts/DATA_PROVENANCE.md).
