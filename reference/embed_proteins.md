# Embed protein sequences with TM-Vec 2 or Lobster

Computes protein representations in a version-pinned Python environment,
supporting structure-calibrated TM-Vec 2 embeddings (`"tmvec2"` default,
whose row cosine similarity predicts symmetric structural TM-score) and
mean-pooled Lobster sequence language model embeddings (`"lobster-24m"`,
`"lobster-150m"`, capturing sequence-level evolutionary similarity for
[`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md),
with `"lobster-24m"` sharing `"tmvec2"`'s cached backbone).

## Usage

``` r
embed_proteins(
    seqs,
    model = "tmvec2",
    device = c("auto", "mps", "cuda", "cpu"),
    batch_size = 16L,
    progress = interactive(),
    seq_col = "sequence"
)
```

## Arguments

- seqs:

  Named character vector or `AAStringSet` of amino-acid sequences, a
  path to a FASTA file (see
  [`read_fasta()`](https://yixuan39.github.io/embedome/reference/read_fasta.md)),
  **or** a `SummarizedExperiment` (proteins in rows, samples in columns)
  carrying amino-acid sequences in `rowData(seqs)[[seq_col]]`. Names (or
  `rownames(seqs)`) must be unique, non-missing and non-empty. A
  terminal stop `*` is removed; gaps, whitespace, internal stops,
  non-standard letters like `J`, empty sequences, and missing values are
  rejected.

- model:

  A key from
  [`known_models()`](https://yixuan39.github.io/embedome/reference/known_models.md):
  structure-calibrated `"tmvec2"` (default, Lobster-24M + TM-Vec 2, ~210
  MB) for both
  [`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)
  and
  [`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md);
  or a Lobster sequence language model (`"lobster-24m"`,
  `"lobster-150m"`) for sequence-level sample distances in
  [`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md).

- device:

  `"auto"` picks CUDA, then MPS, then CPU. An explicit `"mps"`, `"cuda"`
  or `"cpu"` errors if unavailable rather than falling back. A device
  too small for the catalog is not an error: batches that exhaust device
  memory are split and retried, and a model or single sequence that
  still does not fit is embedded on the CPU with a warning.

- batch_size:

  Maximum number of sequences per model batch, a positive integer. A
  throughput knob, not a correctness one: lower it to reduce peak memory
  when sharing a device with other processes.

- progress:

  Show a progress bar (default: in interactive sessions only).

- seq_col:

  Column name in `rowData(seqs)` holding amino-acid sequences when
  `seqs` is a `SummarizedExperiment` (default `"sequence"`). Ignored for
  `AAStringSet`, character vector, and FASTA inputs.

## Value

For sequence or FASTA inputs, an `AAStringSet` named by accession, with
one unit-norm embedding row per protein in `mcols(x)$embedding` and
model provenance in `metadata(x)` (preserving existing `mcols()`). For a
`SummarizedExperiment` input, the updated `SummarizedExperiment` with
unit-norm embeddings stored in `rowData(seqs)$embedding` and provenance
stored in `metadata(seqs)$embedome`, ready for direct use in
[`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md),
[`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md),
[`plot_embedding_qc()`](https://yixuan39.github.io/embedome/reference/plot_embedding_qc.md),
[`plot_tsne()`](https://yixuan39.github.io/embedome/reference/plot_tsne.md),
and
[`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md).

## Details

Python, conda and git do not need to be installed. On the first call a
standalone Python (`3.11.9`) is downloaded with `uv` (through
`reticulate`) and `basilisk` installs the pinned packages, torch
included, into a private environment on Linux, Apple Silicon macOS, or
Windows (note: PyTorch \>= 2.6 does not ship Intel macOS wheels, and
default PyPI Windows torch wheels are CPU-only): up to a few GB, an
internet connection, and several minutes, once. Later calls reuse it,
offline. The Python backend runs in an isolated subprocess via
`processx` so all model and accelerator memory is released when
`embed_proteins()` returns. Model weights are cached under
`tools::R_user_dir("embedome", "cache")` by default (respecting
`HF_HUB_CACHE`, `HUGGINGFACE_HUB_CACHE`, or `HF_HOME` when set), with
HuggingFace weights and tokenizers pinned to immutable commit revisions.
Floating-point differences can still occur across devices and numerical
libraries.

Every sequence is embedded whole and returned in input order: nothing is
truncated, subset, or silently dropped, and no length limit is imposed
(all registered architectures use rotary positional encodings that run
on full-length multi-domain proteins; note that structural heads were
trained on crops up to `training_max_length`). Sequences are sorted by
length internally before batching to reduce padding and peak memory,
then restored to input order. A sequence too large for device memory
even in a batch of its own is embedded on the CPU with a warning; only
running out of CPU memory is an error. Batches are capped at
`batch_size` sequences (and an internal padded-token limit); a batch
that still exceeds device memory is split and retried automatically.

## References

Keluskar et al. (2026). TM-Vec 2: Accelerated Protein Homology Detection
for Structural Similarity. bioRxiv.
[doi:10.64898/2026.02.05.704073](https://doi.org/10.64898/2026.02.05.704073)
.

Hamamsy et al. (2024). Protein remote homology detection and structural
alignment using deep learning. Nature Biotechnology.
[doi:10.1038/s41587-023-01917-2](https://doi.org/10.1038/s41587-023-01917-2)
.

Frey NC et al. (2024). Cramming Protein Language Model Training in 24
GPU Hours. bioRxiv.
[doi:10.1101/2024.05.14.594108](https://doi.org/10.1101/2024.05.14.594108)
.

## Examples

``` r
# Inspect a precomputed embed_proteins() object bundled with the package:
data(simulate_cog, package = "embedome")
head(names(simulate_cog$proteins))
#> [1] "UXE58635.1"     "CDZ16608.1"     "WP_306719158.1" "WP_231158789.1"
#> [5] "WP_196817319.1" "WP_103425579.1"
dim(S4Vectors::mcols(simulate_cog$proteins)$embedding)
#> [1] 120 512

# \donttest{
# Not run by R CMD check: the first call installs the Python environment
# and downloads the Lobster-24M backbone and TM-Vec 2 head weights.
seqs <- c(
    p1 = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ",
    p2 = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVE"
)
x <- embed_proteins(seqs)
#> Downloading uv...
#> Done!
#> Using Python: /home/runner/.cache/R/reticulate/uv/python/cpython-3.11.9-linux-x86_64-gnu/bin/python3.11
#> Creating virtual environment '/home/runner/.cache/R/basilisk/1.24.0/embedome/0.99.1/embedome-embed' ... 
#> + /home/runner/.cache/R/reticulate/uv/python/cpython-3.11.9-linux-x86_64-gnu/bin/python3.11 -m venv /home/runner/.cache/R/basilisk/1.24.0/embedome/0.99.1/embedome-embed
#> Done!
#> Installing packages: pip, wheel, setuptools
#> + /home/runner/.cache/R/basilisk/1.24.0/embedome/0.99.1/embedome-embed/bin/python -m pip install --upgrade pip wheel setuptools
#> Installing packages: 'torch==2.6.0', 'transformers==4.46.3', 'safetensors==0.4.5', 'huggingface_hub==0.26.5', 'numpy==1.26.4'
#> + /home/runner/.cache/R/basilisk/1.24.0/embedome/0.99.1/embedome-embed/bin/python -m pip install --upgrade --no-user 'torch==2.6.0' 'transformers==4.46.3' 'safetensors==0.4.5' 'huggingface_hub==0.26.5' 'numpy==1.26.4'
#> Virtual environment '/home/runner/.cache/R/basilisk/1.24.0/embedome/0.99.1/embedome-embed' successfully created.
dim(S4Vectors::mcols(x)$embedding)
#> [1]   2 512
# }
```
