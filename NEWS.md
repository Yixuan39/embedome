# embedome 0.99.0

* Pretrained protein representations and abundance integration:
  structure-calibrated TM-Vec 2 (`"tmvec2"` default over Lobster-24M) and
  Lobster (`"lobster-24m"`, `"lobster-150m"`) sequence language model embeddings
  via an isolated `basilisk` + `processx` Python environment
  (`embed_proteins()`, `known_models()`, `read_fasta()`).
* Sample-level distance: power-weighted maximum mean discrepancy (MMD) under a
  multi-scale Gaussian kernel (`sample_mmd()`), streaming sparse `dgCMatrix`
  compositions and `vctrs` duplicate-embedding collapse in bounded memory.
* Homology-verified structural binning: 16-lane SIMD-accelerated C++17 Gotoh
  Smith-Waterman alignment with symmetric Hauser 41-residue sliding-window
  compositional bias correction and three orthogonal gates (`min_sim = 0.5`,
  `min_bitscore = 26`, `min_coverage = 0.5`) weighted by full-neighbourhood
  topological overlap (`protein_similarity()`), Leiden CPM clustering with
  compact `embedome_bins` S3 console printing (`bin_proteins()`), and linear or
  sparse abundance aggregation (`bin_glom()`).
* End-to-end `SummarizedExperiment` support across `embed_proteins()`,
  `sample_mmd()`, `protein_similarity()`, `bin_glom()`, `plot_embedding_qc()`,
  and `plot_tsne()`, plus average-linkage dendrogram bin heatmaps
  (`plot_bin_similarity()`) and sample PCoA (`plot_pcoa()`).
* Vignette `vignette("embedome")` on `data(simulate_cog)` (20 simulated samples
  over 120 NCBI COG 2024 proteins across 20 distinct `<30%`-identity sequence
  clusters, paired with `inst/extdata/simulate_cog.fasta`).
