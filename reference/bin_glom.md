# Aggregate protein abundances within bins

Collapses a sample-by-protein table (or a protein-by-sample
`SummarizedExperiment`) to bin level by summing each bin's members on
the linear scale, as `tax_glom()` in phyloseq does for taxa, so observed
sample totals are unchanged. Pass either unique/razor spectral or PSM
counts (for count-based
[`limma::voom()`](https://rdrr.io/pkg/limma/man/voom.html), avoiding
double-counting peptides shared across bin members) or linear
precursor/LFQ intensities (before sample-scale normalisation, setting
undetected `0`s to `NA`, and `log2` transformation for
`limma::eBayes(..., trend = TRUE)`). Never pass already log-transformed
values; note that summing linear intensities across distinct homologs
aggregates observed instrument signal under comparable response scales.
Missing entries (`NA`) are ignored when summing detected members of a
bin (implicitly treating undetected members as zero within a partially
detected bin), while sample-bin cells with no non-`NA` member remain
`NA`.

## Usage

``` r
bin_glom(counts, bins, assay.type = 1L)
```

## Arguments

- counts:

  Non-negative numeric matrix or sparse `Matrix` (samples in rows,
  proteins in columns named as in `bins`), or a `SummarizedExperiment`
  (proteins in rows, samples in columns), holding raw counts or linear
  intensities.

- bins:

  Result of
  [`bin_proteins()`](https://yixuan39.github.io/embedome/reference/bin_proteins.md).

- assay.type:

  Assay name or index to aggregate when `counts` is a
  `SummarizedExperiment` (default `1L`). Only the selected assay is
  aggregated; `colData` and `metadata` are preserved.

## Value

Samples-by-bins matrix (sparse if `counts` is sparse, including when
`counts` carries explicit `NA` entries), or a bin-by-sample
`SummarizedExperiment` preserving `colData` and `metadata`, with
`rowData` storing `representative`, `n_proteins` (members present in
`counts`), and `bin_size` (total members in `bins`), ordered as in
`bins`.

## Examples

``` r
x <- Biostrings::AAStringSet(c(
    p1 = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ",
    p2 = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVE",
    p3 = "WWPPGGCCWWPPGGCCWWPPGGCCWWPPGGCCW"
))
S4Vectors::mcols(x)$embedding <- rbind(c(1, 0), c(0.95, 0.05), c(0, 1))
b <- bin_proteins(protein_similarity(x, min_bitscore = -Inf))
counts <- rbind(s1 = c(p1 = 5, p2 = 3, p3 = 1), s2 = c(0, 2, 7))
bin_glom(counts, b)
#>    bin1 bin2
#> s1    8    1
#> s2    2    7
```
