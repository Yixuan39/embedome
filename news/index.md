# Changelog

## embedome 0.99.0

- First Bioconductor submission: TM-Vec 2 / TM-Vec structural and ESM-2
  sequence protein embeddings
  ([`embed_proteins()`](https://yixuan39.github.io/embedome/reference/embed_proteins.md),
  [`known_models()`](https://yixuan39.github.io/embedome/reference/known_models.md)),
  power-weighted MMD sample distances under a multi-scale Gaussian
  kernel
  ([`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)),
  structural bins by Leiden clustering of a fold-screened,
  alignment-verified topological-overlap similarity graph
  ([`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md)
  with `max_evalue`, bidirectional `min_coverage`, and `BiocParallel`
  `BPPARAM`,
  [`bin_proteins()`](https://yixuan39.github.io/embedome/reference/bin_proteins.md),
  [`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md)),
  `SummarizedExperiment` interoperability (`assay.type`), and
  QC/ordination plots
  ([`plot_embedding_qc()`](https://yixuan39.github.io/embedome/reference/plot_embedding_qc.md),
  [`plot_tsne()`](https://yixuan39.github.io/embedome/reference/plot_tsne.md),
  [`plot_bin_similarity()`](https://yixuan39.github.io/embedome/reference/plot_bin_similarity.md)
  with average-linkage dendrogram,
  [`plot_pcoa()`](https://yixuan39.github.io/embedome/reference/plot_pcoa.md)).
- One vignette,
  [`vignette("embedome")`](https://yixuan39.github.io/embedome/articles/embedome.md),
  on `data(simulate_cog)`: 20 simulated samples over 120 NCBI COG 2024
  proteins with precomputed TM-Vec 2 embeddings and paired linear LFQ
  intensities (`$lfq`) and spectral counts (`$counts`), symmetrically
  contrasting GrpE (`COG0576`, group A) and TpiA (`COG0149`, group B)
  across 20 distinct 30%-identity sequence clusters. Covers sample-level
  comparison
  ([`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md),
  [`plot_pcoa()`](https://yixuan39.github.io/embedome/reference/plot_pcoa.md)),
  protein bins
  ([`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md),
  [`bin_proteins()`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)),
  `limma-trend` differential abundance
  ([`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md)),
  and intra-bin inspection
  ([`plot_bin_similarity()`](https://yixuan39.github.io/embedome/reference/plot_bin_similarity.md)).
  `inst/extdata/simulate_cog.fasta` ships the dataset’s FASTA sequences.
