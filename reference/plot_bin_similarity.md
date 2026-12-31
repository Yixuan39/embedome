# Plot the similarity matrix and dendrogram inside one bin

Heatmap of every pairwise similarity among one bin's members, anchored
at the bin representative and ordered by average-linkage clustering,
with an optional dendrogram above the matrix. Colour is the pair's edge
weight in `S`; a light-grey cell is not a direct edge. A single outlier
bridged into the bin shows a mostly grey row/column and an outer
dendrogram branch; two merged subfamilies show two diagonal blocks split
at the root of the dendrogram with grey cells between them.

## Usage

``` r
plot_bin_similarity(
  bins,
  bin,
  S,
  label_max = 20L,
  name_max = 25L,
  show_tree = TRUE
)
```

## Arguments

- bins:

  Result of
  [`bin_proteins()`](https://yixuan39.github.io/embedome/reference/bin_proteins.md).

- bin:

  Bin name, e.g. `"bin1"`.

- S:

  The similarity matrix given to
  [`bin_proteins()`](https://yixuan39.github.io/embedome/reference/bin_proteins.md).

- label_max:

  Above this many members, accessions and numeric labels are dropped.

- name_max:

  Accessions longer than this are elided in the middle.

- show_tree:

  Draw the average-linkage dendrogram above the heatmap (default
  `TRUE`).

## Value

A ggplot object whose `data` holds each pair's `similarity` (`NA` where
not an edge). Needs the `ggplot2` package (and `ggdendro` when
`show_tree = TRUE`).

## Examples

``` r
data(simulate_cog, package = "embedome")
S <- protein_similarity(simulate_cog$proteins)
if (requireNamespace("ggplot2", quietly = TRUE) &&
    requireNamespace("ggdendro", quietly = TRUE)) {
    plot_bin_similarity(bin_proteins(S), "bin1", S)
}
```
