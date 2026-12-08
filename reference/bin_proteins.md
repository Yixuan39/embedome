# Cluster proteins into structural bins

Partitions the similarity graph from
[`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md)
with the Leiden algorithm, optimising the Constant Potts Model (CPM).
Every nonzero pair is an edge weighted by its similarity. Bins are named
`bin1`, `bin2`, ... from largest to smallest; proteins with no edge are
singleton bins.

## Usage

``` r
bin_proteins(S, resolution = 0.05)
```

## Arguments

- S:

  Protein similarity matrix from
  [`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md).

- resolution:

  CPM resolution, greater than 0 (default 0.05). Higher values give
  more, finer bins.

## Value

A list:

- `clusters`:

  Named list of member accessions per bin.

- `membership`:

  Bin of each protein, in the order of `S`.

- `representatives`:

  Medoid of each bin: the member with the highest total similarity to
  the others.

- `resolution`:

  The resolution used.

- `graph`:

  Counts of `proteins`, `edges`, `isolated` proteins, connected
  `components` and the `largest_component` size.

## Details

Under CPM with resolution \\\gamma = \mathrm{resolution}\\, Leiden
maximises over partitions \\\\C_k\\\\: \$\$\mathcal{H}\_{\mathrm{CPM}} =
\sum\_{k} \left( \sum\_{i \< j \in C_k} S\_{ij} - \gamma
\binom{\|C_k\|}{2} \right)\$\$ Two groups of proteins therefore share a
bin only if the mean similarity between them in `S`, counting pairs
without an edge as `0`, exceeds `resolution`. So the gate applies to
edges, not to all pairs: a bin can hold pairs joined only through shared
neighbours (see
[`plot_bin_similarity()`](https://yixuan39.github.io/embedome/reference/plot_bin_similarity.md)).
Leiden bins are always connected. Leiden is randomised, so call
[`set.seed()`](https://rdrr.io/r/base/Random.html) first to reproduce
bins exactly. Collapse a counts table to bins with
[`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md).

## References

Traag VA, Waltman L, van Eck NJ (2019). From Louvain to Leiden:
guaranteeing well-connected communities. Scientific Reports 9, 5233.

## Examples

``` r
data(simulate_cog, package = "embedome")
x <- simulate_cog$proteins
set.seed(1)
b <- bin_proteins(protein_similarity(x))
#> Aligning 605 protein pairs for their E-values.
head(lengths(b$clusters))
#> bin1 bin2 bin3 bin4 bin5 bin6 
#>   10    9    4    2    2    2 
```
