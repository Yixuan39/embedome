# Plot protein embeddings with t-SNE

Two-dimensional t-SNE of the unit-norm protein embeddings, one point per
protein. On unit-norm rows squared Euclidean distance equals twice one
minus cosine similarity, so t-SNE's Gaussian affinities reflect cosine
distance (one minus the predicted TM-score for TM-Vec) while scaling in
`O(n log n)` time and linear memory via a vantage-point tree. Read it
for neighbourhoods: proteins that sit together are close in embedding
space, but t-SNE does not preserve the distances between clusters or
their sizes. The layout is stochastic; call
[`set.seed()`](https://rdrr.io/r/base/Random.html) first to reproduce
it.

## Usage

``` r
plot_tsne(x, perplexity = NULL, color = NULL)
```

## Arguments

- x:

  Proteins with embeddings from
  [`embed_proteins()`](https://yixuan39.github.io/embedome/reference/embed_proteins.md):
  either an `AAStringSet` or a `SummarizedExperiment`.

- perplexity:

  t-SNE perplexity. Defaults to 30, or the largest value t-SNE accepts
  when there are fewer than 91 proteins.

- color:

  Optional labels to colour by, such as a functional class: a vector
  named by protein. The 12 most frequent labels get colours, the rest
  are drawn as `"other"`, and proteins without a label are grey.

## Value

A ggplot object whose `data` holds the t-SNE coordinates (and the
`label` used for colour). Needs the `ggplot2` and `Rtsne` packages.

## Examples

``` r
data(simulate_cog, package = "embedome")
x <- simulate_cog$proteins
if (requireNamespace("ggplot2", quietly = TRUE) &&
    requireNamespace("Rtsne", quietly = TRUE)) {
    set.seed(1)
    plot_tsne(x)
}
```
