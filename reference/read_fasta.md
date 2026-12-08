# Read and validate protein sequences from a FASTA file

Read and validate protein sequences from a FASTA file

## Usage

``` r
read_fasta(path)
```

## Arguments

- path:

  Path to an amino-acid FASTA file.

## Value

Named character vector, names taken from the first whitespace-delimited
token of each header. Sequences are uppercased and terminal stops are
removed. Invalid, empty, duplicate-named, and model-incompatible records
are rejected.

## Examples

``` r
fa <- tempfile(fileext = ".fasta")
writeLines(c(">p1 first protein", "ACDEFGHIKL", ">p2", "MNPQRSTVWY"), fa)
read_fasta(fa)
#>           p1           p2 
#> "ACDEFGHIKL" "MNPQRSTVWY" 
```
