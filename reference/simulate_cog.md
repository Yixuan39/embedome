# Simulated symmetric two-COG metaproteome

Twenty simulated samples, ten in group A and ten in group B, over 120
bacterial and archaeal proteins of the NCBI COG 2024 release, each
carrying a single full-length COG assignment (membership class 0,
50-1000 residues). 100 shared background proteins from other COGs are
present in every sample. Each group-A sample puts 5% of its abundance on
its own GrpE protein (COG0576, nucleotide exchange factor of HSP-70)
drawn from ten distinct 30%-identity MMseqs2 clusters; symmetrically,
each group-B sample puts 5% of its abundance on its own TpiA protein
(COG0149, triosephosphate isomerase) drawn from ten distinct
30%-identity MMseqs2 clusters. Both groups therefore have identical
richness and sparsity, while no protein or sequence cluster is enriched
in more than one sample. Load with
`data(simulate_cog, package = "embedome")`; the sequences alone are in
`system.file("extdata", "simulate_cog.fasta", package = "embedome")`.

## Usage

``` r
data(simulate_cog)
```

## Format

A list of six elements:

- `proteins`: `AAStringSet` of the sequences, with TM-Vec 2 embeddings
  rounded to 4 decimals in `mcols(proteins)$embedding` (120 x 512) and
  model provenance in `metadata(proteins)`.

- `counts`: integer matrix, 20 samples x 120 proteins (spectral counts).

- `lfq`: numeric matrix, 20 samples x 120 proteins of linear label-free
  intensities (`0` when undetected).

- `samples`: data frame with `sample`, `group` (`"A"` or `"B"`),
  `spiked_role` (`"GrpE"` or `"TpiA"`), and `spiked_protein`.

- `annotation`: data frame, one row per protein: `protein` (NCBI protein
  id), `role` (`"GrpE"`, `"TpiA"`, or `"background"`), `enriched_in`
  (the sample a treatment protein is spiked into), `cog`, `cog_name`,
  `gene`, `category` and `category_name`, `length`, `organism`, and
  `mmseqs30` (MMseqs2 30%-identity cluster representative).

- `provenance`: source, license, design, seeds and session.

## Source

NCBI COG 2024, <https://ftp.ncbi.nih.gov/pub/COG/COG2024/data/>. Built
by `inst/scripts/make_simulate_cog.R`; see
`inst/scripts/DATA_PROVENANCE.md`.

## References

Galperin MY, Vera Alvarez R, Karamycheva S, Makarova KS, Wolf YI,
Landsman D, Koonin EV (2025). COG database update 2024. Nucleic Acids
Research 53(D1), D356-D363.
[doi:10.1093/nar/gkae983](https://doi.org/10.1093/nar/gkae983) .

## Examples

``` r
data(simulate_cog, package = "embedome")
dim(simulate_cog$counts)
#> [1]  20 120
table(simulate_cog$annotation$role)
#> 
#>       GrpE       TpiA background 
#>         10         10        100 
```
