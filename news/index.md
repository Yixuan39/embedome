# Changelog

## embedome 0.99.1

- Model registry streamlined around structure-calibrated TM-Vec 2
  (`"tmvec2"` default, ~210 MB) and Lobster (`"lobster-24m"`,
  `"lobster-150m"`) sequence language models with pinned HuggingFace
  revisions in
  [`embed_proteins()`](https://yixuan39.github.io/embedome/reference/embed_proteins.md)
  and
  [`known_models()`](https://yixuan39.github.io/embedome/reference/known_models.md),
  removing legacy `tmvec` and `BiocFileCache` dependencies.
- First-principles three-gate
  `protein_similarity(min_sim = 0.5, min_bitscore = 26, min_coverage = 0.5)`
  backed by 16-lane SIMD C++17 Gotoh Smith-Waterman alignment with
  symmetric Hauser 41-residue sliding-window compositional bias
  correction and `BiocParallel` multi-threading.
- Memory-bounded sparse `dgCMatrix` streaming and `vctrs`
  duplicate-embedding collapse in
  [`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md),
  plus `NA`-preserving sparse/dense aggregation in
  [`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md).
- End-to-end `SummarizedExperiment` support across
  [`embed_proteins()`](https://yixuan39.github.io/embedome/reference/embed_proteins.md),
  [`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md),
  [`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md),
  [`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md),
  [`plot_embedding_qc()`](https://yixuan39.github.io/embedome/reference/plot_embedding_qc.md),
  and
  [`plot_tsne()`](https://yixuan39.github.io/embedome/reference/plot_tsne.md),
  documented in
  [`vignette("embedome")`](https://yixuan39.github.io/embedome/articles/embedome.md)
  and the updated real-data `pkgdown` case study (PRIDE `PXD041586`).

## embedome 0.99.0

- Initial Bioconductor submission: pairing pretrained protein
  representations with sample abundances for sample-level maximum mean
  discrepancy
  ([`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)),
  homology-verified Leiden structural binning
  ([`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md),
  [`bin_proteins()`](https://yixuan39.github.io/embedome/reference/bin_proteins.md),
  [`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md)),
  and catalog/sample visualisation
  ([`plot_embedding_qc()`](https://yixuan39.github.io/embedome/reference/plot_embedding_qc.md),
  [`plot_tsne()`](https://yixuan39.github.io/embedome/reference/plot_tsne.md),
  [`plot_bin_similarity()`](https://yixuan39.github.io/embedome/reference/plot_bin_similarity.md),
  [`plot_pcoa()`](https://yixuan39.github.io/embedome/reference/plot_pcoa.md)).
