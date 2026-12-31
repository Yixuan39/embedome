# MMD distance between samples

Treats each sample as a weighted distribution over unit-norm protein
embeddings and returns the maximum mean discrepancy (MMD) between those
distributions under a positive-semidefinite multi-scale Gaussian mixture
kernel: \$\$\mathrm{MMD}^2(P, Q) = \sum\_{i,j} w_i w_j\\ k(z_i, z_j) - 2
\sum\_{i,j} w_i u_j\\ k(z_i, z_j) + \sum\_{i,j} u_i u_j\\ k(z_i,
z_j)\$\$ with kernel over \\M\\ bandwidths \\\sigma_1, \dots,
\sigma_M\\: \$\$k(z_i, z_j) = \frac{1}{M} \sum\_{m=1}^{M}
\exp\\\left(-\frac{\lVert z_i - z_j \rVert_2^2}{2\sigma_m^2}\right) =
\frac{1}{M} \sum\_{m=1}^{M} \exp\\\left(-\frac{1 - \langle z_i, z_j
\rangle}{\sigma_m^2}\right)\$\$ For TM-Vec 2 embeddings, the cosine
similarity \\\langle z_i, z_j \rangle\\ predicts structural TM-score.

## Usage

``` r
sample_mmd(
  counts,
  x = NULL,
  alpha = 0.5,
  sigma = NULL,
  as_table = FALSE,
  assay.type = 1L
)
```

## Arguments

- counts:

  Numeric matrix of counts or relative abundances, a sparse `Matrix`
  (samples in rows, proteins in columns), or a `SummarizedExperiment`
  (proteins in rows, samples in columns). Every sample must have a
  positive total. Sample and protein names must be unique, non-missing
  and non-empty.

- x:

  Proteins with embeddings from
  [`embed_proteins()`](https://yixuan39.github.io/embedome/reference/embed_proteins.md),
  covering the proteins in `counts`. May be omitted when `counts` is a
  `SummarizedExperiment` carrying `rowData(counts)$embedding`.

- alpha:

  Non-negative abundance power exponent (default `0.5`, square-root
  weighting). `1` uses raw relative abundances; `0` uses
  presence/absence.

- sigma:

  Numeric vector of positive Gaussian kernel bandwidths, or `NULL`
  (default) for the data-driven three-scale mixture; see the Bandwidth
  section.

- as_table:

  Return a square sample-by-sample distance matrix when `TRUE`.

- assay.type:

  Assay name or index to extract when `counts` is a
  `SummarizedExperiment` (default `1L`).

## Value

A `dist` object for
[`vegan::adonis2()`](https://vegandevs.github.io/vegan/reference/adonis.html)
or a named numeric matrix when `as_table = TRUE`. Both store the
bandwidth vector as `attr(, "sigma")`.

## Details

Proteins with zero abundance in every sample are dropped first. Within
each sample, relative abundances \\p_i\\ are raised to `alpha` and
renormalised to \\w_i = p_i^\alpha / \sum_j p_j^\alpha\\ (power-`alpha`
weighting, analogous to Generalized UniFrac). The default `alpha = 0.5`
(square-root weighting) moderates the influence of hyper-abundant
housekeeping proteins while retaining abundance information; `alpha = 1`
uses untransformed relative abundances (invariant to splitting an
accession across identical embeddings) and `alpha = 0` gives every
detected protein equal weight (presence/absence).

## Estimator

This is the exact MMD between the observed weighted distributions,
including within-sample diagonal terms (square root of the plug-in
V-statistic). It is a genuine Euclidean pseudometric, safe for PCoA and
PERMANOVA, whereas the unbiased U-statistic can be negative and is
undefined for continuous or power-weighted compositions. Because
within-sample self terms depend on effective richness, large differences
in protein detection depth across groups can contribute to distance;
check group dispersion or include richness as a covariate when sampling
depths differ sharply.

## Memory

Zero-abundance proteins are removed across all samples in `counts`
first, and sparse `Matrix` inputs remain sparse (`dgCMatrix`) throughout
weight normalisation and duplicate-embedding collapse without dense
sample-by-protein coercion. Sample-by-sample Gram inner products \\G =
\sum_b (P K\_{:, b}) P\_{:, b}^\top\\ are streamed in memory-bounded
protein blocks (up to 2,048 proteins per block, scaled down
automatically so neither the kernel block nor the projected sample block
exceeds ~128 MB), avoiding both full protein-by-protein and full
sample-by-protein dense intermediate matrices.

## Bandwidth

`sigma = NULL` uses an equal-weight mixture of three Gaussian kernels
(\\M = 3\\) set at the 1%, 10% and 50% quantiles of the positive
pairwise Euclidean distances \\\lVert z_i - z_j \rVert_2 = \sqrt{2(1 -
\langle z_i, z_j \rangle)}\\ between the unique retained proteins (on
catalogs above 4,096 proteins, estimated deterministically over an
accession-ordered grid of 4,096 proteins). It therefore moves when a new
sample brings in new proteins; the bandwidth vector used is returned as
`attr(, "sigma")`, so pass it back to hold the kernel fixed. Supplying a
single number uses one Gaussian kernel; for TM-Vec 2 embeddings,
`sigma = sqrt(1 - t)` puts that kernel's `1/e` point at predicted
TM-score `t`.

## References

Gretton A, Borgwardt KM, Rasch MJ, Scholkopf B, Smola A (2012). A Kernel
Two-Sample Test. JMLR 13, 723-773.

Muandet K, Fukumizu K, Sriperumbudur B, Scholkopf B (2017). Kernel Mean
Embedding of Distributions: A Review and Beyond. Foundations and Trends
in Machine Learning 10(1-2), 1-141.
[doi:10.1561/2200000060](https://doi.org/10.1561/2200000060) .

## Examples

``` r
x <- Biostrings::AAStringSet(c(p1 = "MKV", p2 = "MAL", p3 = "MKL"))
S4Vectors::mcols(x)$embedding <- rbind(c(1, 0), c(0, 1), c(1, 1))
counts <- rbind(s1 = c(8, 1, 1), s2 = c(1, 8, 1))
colnames(counts) <- names(x)
D <- sample_mmd(counts, x)
attr(D, "sigma")
#> [1] 0.7653669 0.7653669 0.7653669
```
