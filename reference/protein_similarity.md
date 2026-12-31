# Protein similarity graph from embeddings

Builds the sparse symmetric similarity graph that
[`bin_proteins()`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)
clusters, governed by three orthogonal biological gates — structural
fold similarity (`min_sim`), composition-adjusted local-alignment
homology (`min_bitscore`), and bidirectional domain coverage
(`min_coverage`) — followed by full-neighbourhood topological overlap
weighting.

## Usage

``` r
protein_similarity(
  x,
  min_sim = 0.5,
  min_bitscore = 26,
  min_coverage = 0.5,
  BPPARAM = BiocParallel::SerialParam(),
  progress = interactive()
)
```

## Arguments

- x:

  Proteins with embeddings from
  [`embed_proteins()`](https://yixuan39.github.io/embedome/reference/embed_proteins.md):
  either an `AAStringSet` (`mcols(x)$embedding`) or a
  `SummarizedExperiment` (`rowData(x)$embedding` plus amino-acid
  sequences in `rowData(x)`).

- min_sim:

  Minimum cosine similarity in `[0, 1]` for a candidate edge (default
  `0.5`, TM-score's same-fold threshold).

- min_bitscore:

  Minimum composition-adjusted local alignment score on the BLOSUM62
  11/1 bit scale (default `26`); values `<= 0` (such as `0` or `-Inf`)
  skip sequence alignment and build an alignment-free graph.

- min_coverage:

  Minimum bidirectional alignment-span coverage
  `min(span_i / len_i, span_j / len_j)` in `[0, 1]` (default `0.5`; `0`
  disables coverage filtering). When `min_bitscore <= 0`, enforces
  `min(len_i, len_j) / max(len_i, len_j) >= min_coverage`.

- BPPARAM:

  A `BiocParallelParam` instance controlling C++ alignment worker
  threads via `BiocParallel::bpnworkers(BPPARAM)` (default
  [`BiocParallel::SerialParam()`](https://rdrr.io/pkg/BiocParallel/man/SerialParam-class.html)).
  Pass e.g. `BiocParallel::MulticoreParam(4)` or
  `BiocParallel::SnowParam(4)` for multi-threaded shared-memory
  alignment.

- progress:

  Show progress messages over alignment batches (default: in interactive
  sessions only, so knitr output stays clean).

## Value

Sparse symmetric numeric matrix (`dsCMatrix`) of similarities in
`[0, 1]`, with 1 on the diagonal and 0 for pairs without an edge.

## Details

Sequences shorter than `30` residues are always retained as isolated
singletons (diagonal `1`), even when sequence alignment or similarity
gates are disabled: TM-Vec 2 structural fold calibration is trained on
structural domains of at least `30` residues, so shorter peptides lack
calibrated fold-similarity predictions. Among proteins of length
`>= 30`, candidate pairs must have positive embedding cosine similarity
(for TM-Vec 2 embeddings, the predicted TM-score) of at least `min_sim`
(default `0.5`, the conventional same-fold boundary) and pass an exact,
lossless affine-gap length feasibility bound derived from
`(min_bitscore, min_coverage)`.

When `min_bitscore > 0` (default `26`), candidate pairs are aligned
locally in streaming batches by 16-lane SIMD-accelerated Gotoh
Smith-Waterman (BLOSUM62, gap opening `11`, extension `1`) with
symmetric Hauser-inspired 41-residue sliding-window local amino-acid
compositional bias correction against Robinson-Robinson background
frequencies, suppressing spurious coiled-coil, transmembrane, and
low-complexity bridges without hard sequence masking. Adjusted alignment
scores are mapped onto the conventional BLOSUM62 11/1 bit scale
(`(0.267 * score - log(0.041)) / log(2)`), providing a
catalog-size-invariant homology score gate rather than a formal
Karlin-Altschul E-value or graph-wide FDR guarantee. Pairs must reach
`min_bitscore` and bidirectional alignment-span coverage
`min(span_i / len_i, span_j / len_j) >= min_coverage` (default `0.5`).
Set `min_bitscore <= 0` (e.g. `-Inf`) to skip sequence alignment and
build an alignment-free structural graph (where `min_coverage > 0`
bounds the shorter-to-longer sequence length ratio
`len_short / len_long >= min_coverage`).

Surviving edges are weighted by Szymkiewicz-Simpson topological overlap
times cosine similarity over each protein's full verified neighbourhood
\\N(i)\\ (self included): \$\$W\_{ij} = \mathrm{TOM}(i, j)\\ s\_{ij},
\qquad \mathrm{TOM}(i, j) = \frac{\|N(i) \cap N(j)\|}{\min(\|N(i)\|,
\|N(j)\|)}\$\$ so large conserved families remain intact under
[`bin_proteins()`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)'s
Constant Potts Model (CPM) while sparse bridges between paralogous
subfamilies are down-weighted.

## References

Hauser M, Steinegger M, Soding J (2016). MMseqs software suite for fast
and deep clustering and searching of large protein sequence sets.
Bioinformatics 32(9), 1323-1330.
[doi:10.1093/bioinformatics/btw006](https://doi.org/10.1093/bioinformatics/btw006)
.

Karlin S, Altschul SF (1990). Methods for assessing the statistical
significance of molecular sequence features by using general scoring
schemes. PNAS 87, 2264-2268.
[doi:10.1073/pnas.87.6.2264](https://doi.org/10.1073/pnas.87.6.2264) .

Ravasz E, Somera AL, Mongru DA, Oltvai ZN, Barabasi AL (2002).
Hierarchical organization of modularity in metabolic networks. Science
297, 1551-1555.
[doi:10.1126/science.1073374](https://doi.org/10.1126/science.1073374) .

Smith TF, Waterman MS (1981). Identification of common molecular
subsequences. Journal of Molecular Biology 147(1), 195-197.
[doi:10.1016/0022-2836(81)90087-5](https://doi.org/10.1016/0022-2836%2881%2990087-5)
.

## Examples

``` r
x <- Biostrings::AAStringSet(c(
    p1 = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ",
    p2 = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVE",
    p3 = "MKVLAA"
))
S4Vectors::mcols(x)$embedding <- rbind(c(1, 0), c(0.9, 0.1), c(0, 1))
protein_similarity(x, min_bitscore = -Inf)
#> 3 x 3 sparse Matrix of class "dsCMatrix"
#>           p1        p2 p3
#> p1 1.0000000 0.9938837  .
#> p2 0.9938837 1.0000000  .
#> p3 .         .          1
protein_similarity(x)
#> 3 x 3 sparse Matrix of class "dsCMatrix"
#>           p1        p2 p3
#> p1 1.0000000 0.9938837  .
#> p2 0.9938837 1.0000000  .
#> p3 .         .          1
```
