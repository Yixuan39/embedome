# Inspect nearest-neighbour similarities across a protein catalog

Computes each protein's highest cosine similarity to another protein in
`x` in memory-bounded blocks (up to 2,048 proteins) and plots a stacked
histogram alongside the fold-similarity threshold `min_sim`. Proteins to
the left of `min_sim` have no same-fold candidate in the catalog and
remain singletons in
[`bin_proteins()`](https://yixuan39.github.io/embedome/reference/bin_proteins.md).

## Usage

``` r
plot_embedding_qc(x, min_sim = 0.5, group = NULL)
```

## Arguments

- x:

  Proteins with embeddings from
  [`embed_proteins()`](https://yixuan39.github.io/embedome/reference/embed_proteins.md)
  (`AAStringSet` or `SummarizedExperiment`), at least 2.

- min_sim:

  Reference similarity line (default `0.5`, the conventional TM-score
  fold boundary used by
  [`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md)).

- group:

  Optional discrete label per protein (named by protein, or in the order
  of `x`) to compare stacked distributions across subsets such as
  annotated vs unannotated proteins.

## Value

A ggplot object whose `data` holds `protein`, `length`, `nn_sim` (and
`group_var` when supplied). Needs the `ggplot2` package.

## Examples

``` r
data(simulate_cog, package = "embedome")
role <- simulate_cog$annotation$role
grp <- ifelse(role == "background", "background", "enriched COG")
if (requireNamespace("ggplot2", quietly = TRUE)) {
    plot_embedding_qc(simulate_cog$proteins, min_sim = 0.5, group = grp)
}
```
