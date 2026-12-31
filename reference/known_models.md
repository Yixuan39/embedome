# Registered protein embedding models

Model definitions live in `inst/extdata/models.json`, keyed by model
name, covering two complementary representation families:

- **Structure-calibrated model** (`"tmvec2"` default): row cosine
  similarity predicts symmetric structural TM-score via TM-Vec 2 over
  Lobster-24M (~210 MB total; suited to both
  [`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)
  and
  [`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md)).

- **Sequence evolutionary models** (`"lobster-24m"`, `"lobster-150m"`):
  mean-pooled Lobster protein language models (`"lobster-24m"` reuses
  the exact cached backbone of `"tmvec2"` with zero extra download)
  capturing continuous sequence-level evolutionary similarity for
  [`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md).

## Usage

``` r
known_models()
```

## Value

Named list keyed by model, each entry carrying `description` (what the
embedding measures and when to pick this model), `license` (upstream
model weight license), `head` (`"tmvec2"` or `"lobster"`), `backbone`
(HuggingFace repo), `backbone_revision` (immutable commit SHA), and
`training_max_length` (the training crop length, recorded for reference;
all registered architectures run on longer full-length sequences without
truncation). `"tmvec2"` also carries `head_repo` and `head_revision`.

## Details

Unregistered HuggingFace repos are rejected, since the pinned Python
environment fixes which architectures can be loaded.

## Examples

``` r
str(known_models())
#> List of 3
#>  $ tmvec2      :List of 8
#>   ..$ head               : chr "tmvec2"
#>   ..$ head_repo          : chr "scikit-bio/TMVec-2"
#>   ..$ backbone           : chr "asalam91/lobster_24M"
#>   ..$ description        : chr "Structure-calibrated representation (default, ~210 MB total): row cosine similarity predicts symmetric structur"| __truncated__
#>   ..$ license            : chr "BSD-3-Clause (TM-Vec 2 head); Apache-2.0 (Lobster-24M backbone)"
#>   ..$ training_max_length: int 512
#>   ..$ backbone_revision  : chr "9c36ae05d277e312ac319cbc41b5759472f5bd90"
#>   ..$ head_revision      : chr "91fbaaefbacd72ff6bc2f2126e8a0c165b2a9d92"
#>  $ lobster-24m :List of 6
#>   ..$ head               : chr "lobster"
#>   ..$ backbone           : chr "asalam91/lobster_24M"
#>   ..$ description        : chr "Sequence evolutionary representation (10 layers, 24M params, 408-dim, ~95 MB; reuses the exact cached backbone "| __truncated__
#>   ..$ license            : chr "Apache-2.0"
#>   ..$ training_max_length: int 512
#>   ..$ backbone_revision  : chr "9c36ae05d277e312ac319cbc41b5759472f5bd90"
#>  $ lobster-150m:List of 6
#>   ..$ head               : chr "lobster"
#>   ..$ backbone           : chr "asalam91/lobster_150M"
#>   ..$ description        : chr "Sequence evolutionary representation (27 layers, 150M params, 768-dim, ~580 MB): higher-capacity mean-pooled Lo"| __truncated__
#>   ..$ license            : chr "Apache-2.0"
#>   ..$ training_max_length: int 512
#>   ..$ backbone_revision  : chr "b3eff2d0b2bed53ab8b9fcd0c1a633e2f41ce518"
```
