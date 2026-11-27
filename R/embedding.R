# Everything here is plain R. The torch code is inst/python/embedome_embed.py,
# run inside the pinned basilisk environment defined in R/basilisk.R.

#' Read and validate protein sequences from a FASTA file
#'
#' @param path Path to an amino-acid FASTA file.
#' @return Named character vector, names taken from the first
#'   whitespace-delimited token of each header. Sequences are uppercased and
#'   terminal stops are removed. Invalid, empty, duplicate-named, and
#'   model-incompatible records are rejected.
#' @examples
#' fa <- tempfile(fileext = ".fasta")
#' writeLines(c(">p1 first protein", "ACDEFGHIKL", ">p2", "MNPQRSTVWY"), fa)
#' read_fasta(fa)
#' @export
read_fasta <- function(path) {
    if (!is.character(path) || length(path) != 1L || !file.exists(path) ||
        dir.exists(path)) {
        stop("FASTA file not found: ", path, call. = FALSE)
    }
    aa <- withCallingHandlers(
        Biostrings::readAAStringSet(path),
        warning = function(w) stop(conditionMessage(w), call. = FALSE)
    )
    names(aa) <- sub("\\s.*", "", names(aa))
    .check_sequences(aa)
}

# Sample and protein names are how counts, embeddings and similarity matrices
# are matched, so every entry point that takes them checks them here.
.check_ids <- function(ids, what) {
    if (is.null(ids) || anyNA(ids) || anyDuplicated(ids) ||
        any(!nzchar(trimws(ids)))) {
        stop(
            what, " names must be unique, non-missing and non-empty.",
            call. = FALSE
        )
    }
}

# Validate once for every public entry point that accepts protein sequences,
# or a FASTA path. Returns the cleaned named character vector.
.check_sequences <- function(seqs) {
    # One unnamed string is a path: sequences must be named, so it cannot be
    # a sequence, and a mistyped path should say so rather than fail on names.
    if (is.character(seqs) && length(seqs) == 1L && is.null(names(seqs))) {
        return(read_fasta(seqs))
    }
    ids <- names(seqs)
    seqs <- as.character(seqs)
    if (!length(seqs)) {
        stop("`seqs` must contain at least one sequence.", call. = FALSE)
    }
    .check_ids(ids, "`seqs`")
    if (anyNA(seqs)) {
        stop("`seqs` must not contain missing values.", call. = FALSE)
    }

    seqs <- toupper(sub("\\*$", "", seqs))
    if (any(empty <- !nzchar(seqs))) {
        stop(
            "`seqs` contains empty sequence(s): ",
            paste(ids[empty], collapse = ", "), call. = FALSE
        )
    }
    # Gaps, internal stops and stray symbols reach the tokenizer as <unk> and
    # embed to noise without complaint; an aligned FASTA is the usual way in.
    if (any(off <- grepl("[^ACDEFGHIKLMNPQRSTVWYBXZUO]", seqs))) {
        stop(
            "model-incompatible symbol(s): ",
            paste(ids[off], collapse = ", "), call. = FALSE
        )
    }
    stats::setNames(seqs, ids)
}

#' Registered protein embedding models
#'
#' Model definitions live in `inst/extdata/models.json`, keyed by model name,
#' covering two complementary representation families across three scales each:
#' - **Structure-calibrated models** (`"tmvec2"` default, `"tmvec"`,
#'   `"tmvec2s"`): row cosine similarity predicts structural TM-score (suited to
#'   both [sample_mmd()] and [protein_similarity()]). `"tmvec2"` runs TM-Vec 2
#'   over Lobster-24M (~210 MB total); `"tmvec"` runs the high-capacity TM-Vec
#'   head over ProtT5-XL (~10.9 GB); `"tmvec2s"` is a standalone 2-layer BiLSTM
#'   student (~10 MB, no PLM backbone).
#' - **Sequence evolutionary models** (`"esm2-8m"`, `"esm2-150m"`,
#'   `"esm2-650m"`): mean-pooled ESM-2 protein language models capturing
#'   continuous sequence-level evolutionary similarity for [sample_mmd()].
#'
#' Unregistered HuggingFace repos are rejected, since the pinned Python
#' environment fixes which architectures can be loaded.
#'
#' @return Named list keyed by model, each entry carrying `description`
#'   (what the embedding measures and when to pick this model), `head`
#'   (`"tmvec2"`, `"tmvec1-large"`, `"tmvec2s"`, or `"esm2"`), `backbone`
#'   (HuggingFace repo), and `training_max_length` (the training crop length,
#'   recorded for reference only; all registered architectures extrapolate to
#'   longer full-length sequences without truncation). `backbone_revision` pins
#'   the backbone to an immutable commit; `"tmvec2"` also carries `head_repo`
#'   and `head_revision`, while `"tmvec1-large"` carries `url`, `sha256`, and
#'   `config`.
#' @examples
#' str(known_models())
#' @export
known_models <- function() {
    jsonlite::fromJSON(
        system.file(
            "extdata", "models.json", package = "embedome", mustWork = TRUE
        ),
        simplifyVector = FALSE
    )
}

# Weights for heads with no HuggingFace release, from the `url`/`sha256` the
# registry gives them. Hash-checked on every load because they are deserialised
# as torch weights; a mismatch also covers a truncated or partial download.
.cached_weights <- function(spec, model) {
    bfc <- BiocFileCache::BiocFileCache(ask = FALSE)
    path <- BiocFileCache::bfcrpath(bfc, spec$url)
    if (digest::digest(path, algo = "sha256", file = TRUE) != spec$sha256) {
        BiocFileCache::bfcremove(
            bfc,
            BiocFileCache::bfcquery(
                bfc, spec$url, "rname", exact = TRUE
            )$rid
        )
        stop(
            "Cached weights for model `", model,
            "` failed their SHA-256 check. ",
            "They have been dropped from the cache; ",
            "retry to download them again.", call. = FALSE
        )
    }
    path
}

# Default HuggingFace cache under tools::R_user_dir() unless the user explicitly
# configured HF_HOME or HUGGINGFACE_HUB_CACHE.
.hf_cache_dir <- function() {
    if (nzchar(Sys.getenv("HUGGINGFACE_HUB_CACHE")) ||
        nzchar(Sys.getenv("HF_HOME"))) {
        return("")
    }
    file.path(tools::R_user_dir("embedome", "cache"), "huggingface")
}

# The registry entry for `model`, with the weights its head needs: a
# HuggingFace repo for a released head, or a hash-checked download.
.model_spec <- function(model) {
    if (!is.character(model) || length(model) != 1L || is.na(model) ||
        !nzchar(model)) {
        stop(
            "`model` must be one non-missing string from known_models().",
            call. = FALSE
        )
    }
    registry <- known_models()
    spec <- registry[[model]]
    if (is.null(spec)) {
        stop(
            "Unknown model `", model, "`. Registered models are: ",
            paste(names(registry), collapse = ", "),
            ". To use embeddings from another model, attach them to an ",
            "AAStringSet via S4Vectors::mcols(x)$embedding <- Z.",
            call. = FALSE
        )
    }
    weights <- switch(spec$head,
        `tmvec1-large` = .cached_weights(spec, model),
        tmvec2 = spec$head_repo,
        tmvec2s = "",
        esm2 = "",
        stop(
            "Unknown head type `", spec$head, "` for model `", model, "`.",
            call. = FALSE
        )
    )
    if (is.null(weights)) {
        stop(
            "Registry entry `", model, "` has head `", spec$head,
            "` but no `head_repo` naming its weights.", call. = FALSE
        )
    }
    list(spec = spec, weights = weights)
}

# Runs in the basilisk process, so Python is touched only here.
.embed_worker <- function(seqs, spec, weights, device, batch_size, cache_dir) {
    py <- reticulate::import_from_path(
        "embedome_embed",
        path = system.file("python", package = "embedome", mustWork = TRUE)
    )
    py$embed(seqs, spec, weights, device, batch_size, cache_dir)
}

.run_embed_chunks <- function(seqs, resolved, device, batch_size, progress) {
    cache_dir <- .hf_cache_dir()
    .standalone_python()
    proc <- basilisk::basiliskStart(embedome_env)
    on.exit(basilisk::basiliskStop(proc), add = TRUE)
    spec <- as.character(jsonlite::toJSON(resolved$spec, auto_unbox = TRUE))

    # Sorted shortest-first so batches pad little, then restored to input order.
    # Sent in ~100 chunks, each a multiple of `batch_size`, so the progress
    # bar moves; the model stays loaded in `proc` between chunks.
    n <- length(seqs)
    ord <- order(nchar(seqs))
    seqs_ord <- seqs[ord]
    chunk <- batch_size * ceiling(n / (100 * batch_size))
    chunks <- split(seq_len(n), ceiling(seq_len(n) / chunk))
    if (progress) {
        pb <- utils::txtProgressBar(max = n, style = 3, file = stderr())
        on.exit(close(pb), add = TRUE)
    }
    Z <- lapply(chunks, function(idx) {
        z <- basilisk::basiliskRun(
            proc, .embed_worker, as.list(unname(seqs_ord[idx])), spec,
            resolved$weights, device, batch_size, cache_dir
        )
        if (!is.matrix(z) || !is.numeric(z) || nrow(z) != length(idx) ||
            ncol(z) < 1L || any(!is.finite(z)) ||
            any(abs(rowSums(z^2) - 1) > 1e-6)) {
            stop(
                "Embedding backend returned invalid or non-unit rows.",
                call. = FALSE
            )
        }
        if (progress) utils::setTxtProgressBar(pb, max(idx))
        z
    })
    Z <- do.call(rbind, unname(Z))
    Z[order(ord), , drop = FALSE]
}

#' Embed protein sequences with TM-Vec 2, TM-Vec, or ESM-2
#'
#' Computes protein representations in a version-pinned Python environment,
#' supporting structure-calibrated TM-Vec 2 / TM-Vec embeddings (`"tmvec2"`
#' default, high-capacity `"tmvec"`, and the lightweight BiLSTM student
#' `"tmvec2s"`, whose row cosine similarity predicts structural TM-score) and
#' mean-pooled ESM-2 sequence language model embeddings (`"esm2-8m"`,
#' `"esm2-150m"`, `"esm2-650m"`, capturing sequence-level evolutionary
#' similarity for [sample_mmd()]).
#'
#' Python, conda and git do not need to be installed. On the first call a
#' standalone Python is downloaded with `uv` (through `reticulate`) and
#' `basilisk` installs the pinned packages, torch included, into a private
#' environment: up to a few GB, an internet connection, and several minutes,
#' once. Later calls reuse it, offline. Model weights are cached under
#' `tools::R_user_dir("embedome", "cache")` by default (respecting `HF_HOME` or
#' `HUGGINGFACE_HUB_CACHE` when set; the large TM-Vec head uses
#' `BiocFileCache`). HuggingFace weights and tokenizers are pinned to commit
#' revisions, and Figshare weights are checked against a SHA-256 digest.
#' Floating-point differences can still occur across devices and numerical
#' libraries.
#'
#' Every sequence is embedded whole and returned in input order: nothing is
#' truncated, subset, or silently dropped, and no length limit is imposed
#' (all registered architectures use rotary, relative, or recurrent positional
#' encodings that extrapolate cleanly to full-length multi-domain proteins).
#' Sequences are sorted by length internally before batching to reduce padding
#' and peak memory, then restored to input order. A sequence too large for
#' device memory even in a batch of its own is embedded on the CPU with a
#' warning; only running out of CPU memory is an error. Batches are capped at
#' `batch_size` sequences (and an internal padded-token limit); a batch that
#' still exceeds device memory is split and retried automatically.
#'
#' @param seqs Named character vector or `AAStringSet` of amino-acid
#'   sequences, **or** a path to a FASTA file (see [read_fasta()]). Names
#'   must be unique, non-missing and non-empty. A terminal stop `*` is
#'   removed; gaps, whitespace, internal stops, non-standard letters like
#'   `J`, empty sequences, and missing values are rejected.
#' @param model A key from [known_models()]: structure-calibrated `"tmvec2"`
#'   (default, Lobster-24M + TM-Vec 2, ~210 MB), `"tmvec"` (ProtT5-XL + TM-Vec,
#'   ~10.9 GB), or `"tmvec2s"` (lightweight BiLSTM student, ~10 MB) for both
#'   [sample_mmd()] and [protein_similarity()]; or an ESM-2 sequence language
#'   model (`"esm2-8m"`, `"esm2-150m"`, `"esm2-650m"`) for sequence-level beta
#'   diversity in [sample_mmd()].
#' @param device `"auto"` picks CUDA, then MPS, then CPU. An explicit
#'   `"mps"`, `"cuda"` or `"cpu"` errors if unavailable rather
#'   than falling back. A device too small for the catalog is not an error:
#'   batches that exhaust device memory are split and retried, and a single
#'   sequence that still does not fit is embedded on the CPU with a warning.
#' @param batch_size Maximum number of sequences per model batch, a positive
#'   integer. A throughput knob, not a correctness one: lower it to reduce
#'   peak memory when sharing a device with other processes.
#' @param progress Show a progress bar (default: in interactive sessions
#'   only).
#' @return An `AAStringSet` of the sequences, named by accession, with one
#'   unit-norm embedding row per protein in the matrix `mcols(x)$embedding` and
#'   the model metadata recorded in `metadata(x)`.
#'   To use embeddings from another model, build the same object:
#'   `x <- Biostrings::AAStringSet(seqs)` then
#'   `S4Vectors::mcols(x)$embedding <- Z`.
#' @usage embed_proteins(
#'     seqs,
#'     model = "tmvec2",
#'     device = c("auto", "mps", "cuda", "cpu"),
#'     batch_size = 16L,
#'     progress = interactive()
#' )
#' @references Keluskar et al. (2026). TM-Vec 2: Accelerated Protein Homology
#'   Detection for Structural Similarity. bioRxiv.
#'   \doi{10.64898/2026.02.05.704073}.
#'
#'   Hamamsy et al. (2024). Protein remote homology detection and structural
#'   alignment using deep learning. Nature Biotechnology.
#'   \doi{10.1038/s41587-023-01917-2}.
#'
#'   Lin et al. (2023). Evolutionary-scale prediction of atomic-level protein
#'   structure with a language model. Science 379, 1123-1130.
#'   \doi{10.1126/science.ade2574}.
#' @examples
#' \donttest{
#' # Not run by R CMD check: the first call installs the Python environment
#' # and downloads the Lobster-24M backbone and TM-Vec 2 head weights.
#' seqs <- c(
#'     p1 = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ",
#'     p2 = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVE"
#' )
#' x <- embed_proteins(seqs)
#' dim(S4Vectors::mcols(x)$embedding)
#' }
#' @export
embed_proteins <- function(
    seqs, model = "tmvec2",
    device = c("auto", "mps", "cuda", "cpu"), batch_size = 16L,
    progress = interactive()
) {
    device <- match.arg(device)
    stopifnot(isTRUE(progress) || isFALSE(progress))
    if (!is.numeric(batch_size) || length(batch_size) != 1L ||
        !is.finite(batch_size) || batch_size < 1 ||
        batch_size != floor(batch_size) || batch_size > .Machine$integer.max) {
        stop("`batch_size` must be a single positive integer.", call. = FALSE)
    }
    seqs <- .check_sequences(seqs)
    resolved <- .model_spec(model)
    ids <- names(seqs)
    Z <- .run_embed_chunks(seqs, resolved, device, as.integer(batch_size),
        progress)
    dimnames(Z) <- list(ids, paste0("d", seq_len(ncol(Z))))
    x <- Biostrings::AAStringSet(seqs)
    S4Vectors::mcols(x)$embedding <- Z
    S4Vectors::metadata(x) <- list(model = model, head = resolved$spec$head)
    x
}

# The unit-norm embedding matrix of an embed_proteins() result, rows named by
# accession.
.embeddings <- function(x) {
    Z <- if (inherits(x, "AAStringSet")) S4Vectors::mcols(x)$embedding
    if (!is.matrix(Z) || !is.numeric(Z) || nrow(Z) != length(x)) {
        stop(
            "`x` must be an AAStringSet with an `embedding` matrix in ",
            "mcols(), as returned by embed_proteins().", call. = FALSE
        )
    }
    .check_ids(names(x), "Protein")
    rownames(Z) <- names(x)
    Z <- Z / sqrt(rowSums(Z^2))
    if (any(bad <- !is.finite(rowSums(Z)))) {
        stop(
            "Embedding row(s) with zero or non-finite norm, e.g. ",
            names(x)[which(bad)[1]], ".", call. = FALSE
        )
    }
    Z
}
