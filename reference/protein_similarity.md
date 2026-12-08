# Protein similarity graph from embeddings

Builds the sparse symmetric similarity graph that
[`bin_proteins()`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)
clusters, combining representation-space fold screening, sequence length
compatibility, optional local-alignment E-value and coverage
verification, and topological overlap weighting.

## Usage

``` r
protein_similarity(
  x,
  min_sim = 0.5,
  min_length_ratio = 0.5,
  max_evalue = 0.01,
  min_coverage = 0.25,
  k_snn = Inf,
  BPPARAM = BiocParallel::SerialParam(),
  progress = interactive()
)
```

## Arguments

- x:

  Proteins with embeddings from
  [`embed_proteins()`](https://yixuan39.github.io/embedome/reference/embed_proteins.md).

- min_sim:

  Minimum cosine similarity in `[0, 1]` for a candidate edge (default
  `0.5`, TM-score's same-fold threshold).

- min_length_ratio:

  Minimum shorter-to-longer sequence length ratio in `[0, 1]` for a
  candidate edge (default `0.5`).

- max_evalue:

  Largest alignment E-value kept (default `0.01`); `Inf` skips sequence
  alignment and builds an alignment-free graph.

- min_coverage:

  Minimum bidirectional local-alignment coverage
  `min(span_i / len_i, span_j / len_j)` in `[0, 1]` for a verified edge
  (default `0.25`; `0` disables coverage filtering). Ignored when
  `max_evalue = Inf`.

- k_snn:

  Neighbourhood cap for topological-overlap weighting: `Inf` (default)
  uses all surviving edges of each protein, a positive integer (e.g.
  `20L`) restricts to top `k_snn` cosine neighbours, and `NULL` keeps
  unmodulated cosine weights.

- BPPARAM:

  A `BiocParallelParam` instance for parallelising sequence alignments
  (default
  [`BiocParallel::SerialParam()`](https://rdrr.io/pkg/BiocParallel/man/SerialParam-class.html)).
  For multi-core runs, pass `BiocParallel::MulticoreParam(4)` on
  macOS/Linux or `BiocParallel::SnowParam(4)` on Windows.

- progress:

  Show a progress bar over the alignments (default: in interactive
  sessions only, so knitr output stays clean). Overrides `BPPARAM`'s
  progressbar setting when supplied or when using the default `BPPARAM`.

## Value

Sparse symmetric numeric matrix (`dsCMatrix`) of similarities in
`[0, 1]`, with 1 on the diagonal and 0 for pairs without an edge.

## Details

Candidate protein pairs must have positive embedding cosine similarity
(for TM-Vec embeddings, the predicted TM-score) of at least `min_sim`
(default `0.5`, the conventional same-fold boundary) and a
shorter-to-longer sequence length ratio of at least `min_length_ratio`
(default `0.5`). On typical metaproteomes `min_sim = 0.5` eliminates
~95% of all pairs in a fast blocked matrix product before any sequence
alignment runs.

When `max_evalue` is finite (default `0.01`), surviving candidate pairs
are aligned locally (BLOSUM62, gap opening 11, extension 1, via
[`pwalign::pairwiseAlignment()`](https://rdrr.io/pkg/pwalign/man/pairwiseAlignment.html))
and dropped unless the alignment E-value is at most `max_evalue` and the
bidirectional sequence coverage (the smaller of the two aligned residue
spans divided by their full protein lengths) is at least `min_coverage`
(default `0.25`). The E-value uses BLAST's search space for the shorter
protein searched against all of `x`, from the Karlin-Altschul statistics
of BLOSUM62 with these gaps (lambda 0.267, K 0.041) without length
correction, composition-based statistics, or low-complexity masking.
Because the search space scales with total catalog residues, the gate
provides catalog-level false-positive control (edges become slightly
stricter on larger catalogs). Requiring `min_coverage = 0.25` prevents
short promiscuous modules (such as cell-wall anchoring or repeat domains
shared between otherwise unrelated multi-domain proteins) from bridging
distinct protein families, while accommodating local alignment
end-clipping in remote homologs. Set `max_evalue = Inf` (for example
with `min_sim = 0.65` and `k_snn = 20L`) for an alignment-free
structural graph.

Passing edges are weighted by topological overlap times embedding cosine
similarity \\s\_{ij} = \langle z_i, z_j \rangle\\: \$\$W\_{ij} =
\mathrm{TOM}(i, j)\\ s\_{ij}, \qquad \mathrm{TOM}(i, j) = \frac{\|N(i)
\cap N(j)\|}{\min(\|N(i)\|, \|N(j)\|)}\$\$ where \\N(i)\\ is the
verified graph neighbourhood of protein \\i\\ (with \\i \in N(i)\\). By
default (`k_snn = Inf`), \\N(i)\\ spans all surviving edges of protein
\\i\\, so large families retain full intra-family connectivity under
[`bin_proteins()`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)'s
Constant Potts Model (CPM) while sparse bridges between paralogous
subfamilies are down-weighted. Finite `k_snn` (e.g. `20L`) restricts
\\N(i)\\ and surviving edges to each protein's top `k_snn` verified
cosine neighbours (aligning candidates progressively in decreasing
cosine order); note that capping node degrees splits families larger
than `~k_snn / resolution` under CPM, so keep `k_snn = Inf` on large
catalogs with conserved families. `k_snn = NULL` keeps unmodulated
cosine weights \\s\_{ij}\\.

## References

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
    p1 = "MKTAYIAKQRQISFVKSHFSRQ", p2 = "MKTAYIAKQRQISFVKSHFSRA",
    p3 = "MKVLAA"
))
S4Vectors::mcols(x)$embedding <- rbind(c(1, 0), c(0.9, 0.1), c(0, 1))
protein_similarity(x, max_evalue = Inf)
#> 3 x 3 sparse Matrix of class "dsCMatrix"
#>           p1        p2 p3
#> p1 1.0000000 0.9938837  .
#> p2 0.9938837 1.0000000  .
#> p3 .         .          1
protein_similarity(x)
#> Aligning 1 protein pairs for their E-values.
#> 3 x 3 sparse Matrix of class "dsCMatrix"
#>           p1        p2 p3
#> p1 1.0000000 0.9938837  .
#> p2 0.9938837 1.0000000  .
#> p3 .         .          1
```
