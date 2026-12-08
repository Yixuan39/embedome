# Principal coordinates plot of sample distances

Two-dimensional principal coordinates analysis
([`stats::cmdscale()`](https://rdrr.io/r/stats/cmdscale.html)) of a
sample-by-sample distance matrix or `dist` object such as
[`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)
or
[`vegan::vegdist()`](https://vegandevs.github.io/vegan/reference/vegdist.html),
reporting the percentage of positive eigenvalue variance on each axis
and optionally outlining groups by their convex hulls.

## Usage

``` r
plot_pcoa(D, color = NULL, shape = NULL, hull = TRUE)
```

## Arguments

- D:

  A `dist` object or symmetric non-negative numeric distance matrix over
  at least 3 named samples.

- color:

  Optional sample grouping or numeric covariate for point colour, either
  named by sample or in the sample order of `D`.

- shape:

  Optional discrete sample variable for point shape, named by sample or
  in the sample order of `D`.

- hull:

  Logical (default `TRUE`). When `color` is discrete, outline each group
  of at least 3 samples by its convex hull.

## Value

A ggplot object whose `data` holds `sample`, `PCo1`, `PCo2` (and `label`
/ `shape_var` when supplied). Needs the `ggplot2` package.

## Examples

``` r
data(simulate_cog, package = "embedome")
D <- sample_mmd(simulate_cog$counts, simulate_cog$proteins)
if (requireNamespace("ggplot2", quietly = TRUE)) {
    plot_pcoa(D, color = simulate_cog$samples$group)
}
```
