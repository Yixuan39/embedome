# Embedded omics: pairing protein representations with sample abundances

Embed protein sequences with
[`read_fasta()`](https://yixuan39.github.io/embedome/reference/read_fasta.md)
and
[`embed_proteins()`](https://yixuan39.github.io/embedome/reference/embed_proteins.md),
which gives an `AAStringSet` with the embeddings in `mcols()`.

## Details

[`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md)
builds the protein-by-protein similarity graph from candidate fold
matches, length compatibility, optional alignment E-value verification
and topological overlap.
[`bin_proteins()`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)
groups proteins into structural bins by Leiden clustering of it;
[`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md)
sums a count or linear intensity table (or `SummarizedExperiment`) to
those bins.
[`plot_embedding_qc()`](https://yixuan39.github.io/embedome/reference/plot_embedding_qc.md)
summarises nearest-neighbour similarities across a catalog,
[`plot_tsne()`](https://yixuan39.github.io/embedome/reference/plot_tsne.md)
maps the embeddings,
[`plot_bin_similarity()`](https://yixuan39.github.io/embedome/reference/plot_bin_similarity.md)
shows the pairwise similarities inside one bin, and
[`plot_pcoa()`](https://yixuan39.github.io/embedome/reference/plot_pcoa.md)
plots principal coordinates of sample distances.

[`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)
computes sample-level distances (e.g. beta diversity in metaproteomics):
it represents each sample as a weighted distribution over the same
embeddings and compares samples by maximum mean discrepancy under a
multi-scale Gaussian kernel, accepting either a sample-by-protein matrix
or a `SummarizedExperiment`.

See
[`vignette("embedome")`](https://yixuan39.github.io/embedome/articles/embedome.md)
for sample-level comparison, protein bins and differential abundance.

## References

Gretton et al. (2012). A Kernel Two-Sample Test. JMLR 13, 723-773.
<https://jmlr.org/papers/v13/gretton12a.html>.

Keluskar et al. (2026). TM-Vec 2: Accelerated Protein Homology Detection
for Structural Similarity.
[doi:10.64898/2026.02.05.704073](https://doi.org/10.64898/2026.02.05.704073)
.

Hamamsy et al. (2024). Protein remote homology detection and structural
alignment using deep learning.
[doi:10.1038/s41587-023-01917-2](https://doi.org/10.1038/s41587-023-01917-2)
.

## See also

Source and issue tracker: <https://github.com/Yixuan39/embedome>

## Author

**Maintainer**: Yixuan Yang <yixuanyang309@icloud.com>
([ORCID](https://orcid.org/0009-0003-5064-6512))

Authors:

- Yixuan Yang <yixuanyang309@icloud.com>
  ([ORCID](https://orcid.org/0009-0003-5064-6512))

- J. Alfredo Blakeley-Ruiz
  ([ORCID](https://orcid.org/0000-0001-7638-5849))

- Manuel Kleiner ([ORCID](https://orcid.org/0000-0001-6904-0287))

- Benjamin J. Callahan ([ORCID](https://orcid.org/0000-0002-8752-117X))
