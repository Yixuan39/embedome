# embedome 0.99.0

* First Bioconductor submission: TM-Vec 2 / TM-Vec structural and ESM-2
  sequence protein embeddings (`embed_proteins()`, `known_models()`),
  power-weighted MMD sample distances under a multi-scale Gaussian kernel
  (`sample_mmd()`), structural bins by Leiden clustering of a fold-screened,
  alignment-verified topological-overlap similarity graph
  (`protein_similarity()` with `max_evalue`, bidirectional `min_coverage`, and
  `BiocParallel` `BPPARAM`, `bin_proteins()`, `bin_glom()`),
  `SummarizedExperiment` interoperability (`assay.type`), and QC/ordination
  plots (`plot_embedding_qc()`, `plot_tsne()`, `plot_bin_similarity()` with
  average-linkage dendrogram, `plot_pcoa()`).
* One vignette, `vignette("embedome")`, on `data(simulate_cog)`: 20 simulated
  samples over 120 NCBI COG 2024 proteins with precomputed TM-Vec 2 embeddings,
  symmetrically contrasting GrpE (`COG0576`, group A) and TpiA (`COG0149`,
  group B) across 20 distinct 30%-identity sequence clusters. Covers
  `read_fasta()`, embeddings, catalog QC, protein bins, beta diversity and
  `limma` differential abundance across spectral counts (`limma-voom`) and LFQ
  intensities (`limma-trend`). `inst/extdata/simulate_cog.fasta` ships the
  dataset's FASTA sequences.
