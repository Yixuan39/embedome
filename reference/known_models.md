# Registered protein embedding models

Model definitions live in `inst/extdata/models.json`, keyed by model
name, covering two complementary representation families:

- **Structure-calibrated models** (`"tmvec2"` default, `"tmvec"`): row
  cosine similarity predicts structural TM-score (suited to both
  [`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)
  and
  [`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md)).
  `"tmvec2"` runs TM-Vec 2 over Lobster-24M (~210 MB total); `"tmvec"`
  runs the high-capacity TM-Vec head over ProtT5-XL (~10.9 GB).

- **Sequence evolutionary models** (`"esm2-8m"`, `"esm2-150m"`,
  `"esm2-650m"`): mean-pooled ESM-2 protein language models capturing
  continuous sequence-level evolutionary similarity for
  [`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md).

## Usage

``` r
known_models()
```

## Value

Named list keyed by model, each entry carrying `description` (what the
embedding measures and when to pick this model), `license` (upstream
model weight license), `head` (`"tmvec2"`, `"tmvec1-large"`, or
`"esm2"`), `backbone` (HuggingFace repo), and `training_max_length` (the
training crop length, recorded for reference; all registered
architectures run on longer full-length sequences without truncation).
`backbone_revision` pins the backbone to an immutable commit; `"tmvec2"`
also carries `head_repo` and `head_revision`, while `"tmvec1-large"`
carries `url`, `sha256`, and `config`.

## Details

Unregistered HuggingFace repos are rejected, since the pinned Python
environment fixes which architectures can be loaded.

## Examples

``` r
str(known_models())
#> List of 5
#>  $ tmvec2   :List of 8
#>   ..$ head               : chr "tmvec2"
#>   ..$ head_repo          : chr "scikit-bio/TMVec-2"
#>   ..$ backbone           : chr "asalam91/lobster_24M"
#>   ..$ description        : chr "Accelerated structural similarity (default, ~210 MB total): row cosine similarity predicts symmetric structural"| __truncated__
#>   ..$ license            : chr "BSD-3-Clause (TM-Vec 2 head); Apache-2.0 (Lobster-24M backbone)"
#>   ..$ training_max_length: int 512
#>   ..$ backbone_revision  : chr "9c36ae05d277e312ac319cbc41b5759472f5bd90"
#>   ..$ head_revision      : chr "91fbaaefbacd72ff6bc2f2126e8a0c165b2a9d92"
#>  $ tmvec    :List of 9
#>   ..$ head               : chr "tmvec1-large"
#>   ..$ backbone           : chr "Rostlab/prot_t5_xl_uniref50"
#>   ..$ description        : chr "High-capacity structural similarity (~10.9 GB): row cosine similarity predicts structural TM-score via a TM-Vec"| __truncated__
#>   ..$ license            : chr "BSD-3-Clause (TM-Vec head); AFL-3.0 (ProtT5-XL weights)"
#>   ..$ training_max_length: int 1000
#>   ..$ url                : chr "https://ndownloader.figshare.com/files/49181530"
#>   ..$ sha256             : chr "59584bbfa81dd7756fef0b5f385fb7bccd78d7c30785ca1de6f26d199e6c8755"
#>   ..$ config             :List of 7
#>   .. ..$ d_model        : int 1024
#>   .. ..$ nhead          : int 4
#>   .. ..$ num_layers     : int 4
#>   .. ..$ dim_feedforward: int 2048
#>   .. ..$ out_dim        : int 512
#>   .. ..$ dropout        : num 0.1
#>   .. ..$ activation     : chr "relu"
#>   ..$ backbone_revision  : chr "973be27c52ee6474de9c945952a8008aeb2a1a73"
#>  $ esm2-8m  :List of 6
#>   ..$ head               : chr "esm2"
#>   ..$ backbone           : chr "facebook/esm2_t6_8M_UR50D"
#>   ..$ description        : chr "Sequence evolutionary representation (6 layers, 8M params, 320-dim, ~30 MB): fast CPU-friendly mean-pooled ESM-"| __truncated__
#>   ..$ license            : chr "MIT"
#>   ..$ training_max_length: int 1022
#>   ..$ backbone_revision  : chr "c731040fcd8d73dceaa04b0a8e6329b345b0f5df"
#>  $ esm2-150m:List of 6
#>   ..$ head               : chr "esm2"
#>   ..$ backbone           : chr "facebook/esm2_t30_150M_UR50D"
#>   ..$ description        : chr "Sequence evolutionary representation (30 layers, 150M params, 640-dim, ~580 MB): mid-scale mean-pooled ESM-2 em"| __truncated__
#>   ..$ license            : chr "MIT"
#>   ..$ training_max_length: int 1022
#>   ..$ backbone_revision  : chr "a695f6045e2e32885fa60af20c13cb35398ce30c"
#>  $ esm2-650m:List of 6
#>   ..$ head               : chr "esm2"
#>   ..$ backbone           : chr "facebook/esm2_t33_650M_UR50D"
#>   ..$ description        : chr "Sequence evolutionary representation (33 layers, 650M params, 1280-dim, ~2.5 GB): full-scale mean-pooled ESM-2 "| __truncated__
#>   ..$ license            : chr "MIT"
#>   ..$ training_max_length: int 1022
#>   ..$ backbone_revision  : chr "08e4846e537177426273712802403f7ba8261b6c"
```
