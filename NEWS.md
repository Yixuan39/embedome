# embedome 0.99.1

* Model registry streamlined around structure-calibrated TM-Vec 2 (`"tmvec2"`
  default, ~210 MB) and Lobster (`"lobster-24m"`, `"lobster-150m"`) sequence
  language models with pinned HuggingFace revisions in `embed_proteins()` and
  `known_models()`, removing legacy `tmvec` and `BiocFileCache` dependencies.
* First-principles three-gate `protein_similarity(min_sim = 0.5,
  min_bitscore = 26, min_coverage = 0.5)` backed by 16-lane SIMD C++17 Gotoh
  Smith-Waterman alignment with symmetric Hauser 41-residue sliding-window
  compositional bias correction and `BiocParallel` multi-threading.
* Memory-bounded sparse `dgCMatrix` streaming and `vctrs` duplicate-embedding
  collapse in `sample_mmd()`, plus `NA`-preserving sparse/dense aggregation in
  `bin_glom()`.
* End-to-end `SummarizedExperiment` support across `embed_proteins()`,
  `sample_mmd()`, `protein_similarity()`, `bin_glom()`, `plot_embedding_qc()`,
  and `plot_tsne()`, documented in `vignette("embedome")` and the updated
  real-data `pkgdown` case study (PRIDE `PXD041586`).

# embedome 0.99.0

* Initial Bioconductor submission: pairing pretrained protein representations
  with sample abundances for sample-level maximum mean discrepancy
  (`sample_mmd()`), homology-verified Leiden structural binning
  (`protein_similarity()`, `bin_proteins()`, `bin_glom()`), and catalog/sample
  visualisation (`plot_embedding_qc()`, `plot_tsne()`,
  `plot_bin_similarity()`, `plot_pcoa()`).
