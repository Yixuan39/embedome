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
    if (!BiocBaseUtils::isScalarCharacter(path) || !file.exists(path) ||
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
#' covering two complementary representation families:
#' - **Structure-calibrated model** (`"tmvec2"` default): row cosine similarity
#'   predicts symmetric structural TM-score via TM-Vec 2 over Lobster-24M
#'   (~210 MB total; suited to both [sample_mmd()] and [protein_similarity()]).
#' - **Sequence evolutionary models** (`"lobster-24m"`, `"lobster-150m"`):
#'   mean-pooled Lobster protein language models (`"lobster-24m"` reuses the
#'   exact cached backbone of `"tmvec2"` with zero extra download) capturing
#'   continuous sequence-level evolutionary similarity for [sample_mmd()].
#'
#' Unregistered HuggingFace repos are rejected, since the pinned Python
#' environment fixes which architectures can be loaded.
#'
#' @return Named list keyed by model, each entry carrying `description`
#'   (what the embedding measures and when to pick this model), `license`
#'   (upstream model weight license), `head` (`"tmvec2"` or `"lobster"`),
#'   `backbone` (HuggingFace repo), `backbone_revision` (immutable commit SHA),
#'   and `training_max_length` (the training crop length, recorded for
#'   reference; all registered architectures run on longer full-length
#'   sequences without truncation). `"tmvec2"` also carries `head_repo` and
#'   `head_revision`.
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

# Default HuggingFace cache under tools::R_user_dir() unless the user
# configured HF_HUB_CACHE, HUGGINGFACE_HUB_CACHE, or HF_HOME.
.hf_cache_dir <- function() {
    if (nzchar(Sys.getenv("HF_HUB_CACHE")) ||
        nzchar(Sys.getenv("HUGGINGFACE_HUB_CACHE")) ||
        nzchar(Sys.getenv("HF_HOME"))) {
        return("")
    }
    file.path(tools::R_user_dir("embedome", "cache"), "huggingface")
}

.model_spec <- function(model) {
    if (!BiocBaseUtils::isScalarCharacter(model)) {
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
        tmvec2 = spec$head_repo,
        lobster = "",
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

# Invokes the standalone basilisk Python executable via processx (no shell
# quoting, automatic child process-tree cleanup on interrupt).
.invoke_embed_python <- function(py, args, progress) {
    res <- processx::run(
        command = py,
        args = args,
        error_on_status = FALSE,
        stderr = if (progress) "" else "|",
        cleanup_tree = TRUE
    )
    out_lines <- c(res$stdout, res$stderr)
    out_lines <- out_lines[nzchar(trimws(out_lines))]
    tail_txt <- if (length(out_lines)) {
        lns <- unlist(strsplit(paste(out_lines, collapse = "\n"), "\n",
            fixed = TRUE))
        paste(utils::tail(lns, 20L), collapse = "\n")
    } else {
        ""
    }
    list(status = res$status, log = tail_txt)
}

.parse_embed_meta <- function(meta_file, status, log_txt) {
    if (!file.exists(meta_file)) {
        stop(
            "Embedding Python subprocess failed",
            if (nzchar(log_txt)) c(":\n", log_txt) else ".",
            call. = FALSE
        )
    }
    meta <- tryCatch(
        jsonlite::fromJSON(meta_file, simplifyVector = TRUE),
        error = function(e) NULL
    )
    if (!is.list(meta)) {
        stop(
            "Embedding Python subprocess wrote unreadable metadata",
            if (nzchar(log_txt)) c(":\n", log_txt) else ".",
            call. = FALSE
        )
    }
    if (!isTRUE(meta$ok)) {
        err <- if (is.character(meta$error) && nzchar(meta$error)) {
            meta$error
        } else {
            "Embedding Python subprocess failed."
        }
        stop(err, call. = FALSE)
    }
    status_int <- suppressWarnings(as.integer(status)[1L])
    if (is.na(status_int) || status_int != 0L) {
        stop(
            "Embedding Python subprocess exited with status ", status,
            if (nzchar(log_txt)) c(":\n", log_txt) else ".",
            call. = FALSE
        )
    }
    meta
}

.read_embed_output <- function(
    out_file, meta_file, n_expected, status = 0L, log_txt = ""
) {
    meta <- .parse_embed_meta(meta_file, status, log_txt)
    for (w in unique(as.character(meta$warnings))) {
        if (nzchar(w)) warning(w, call. = FALSE)
    }
    nr <- as.integer(meta$nrow)
    nc <- as.integer(meta$ncol)
    n_vals <- as.numeric(nr) * as.numeric(nc)
    if (is.na(nr) || is.na(nc) || nr != n_expected || nc < 1L ||
        !file.exists(out_file) || file.info(out_file)$size != n_vals * 8) {
        stop(
            "Embedding backend returned invalid or non-unit rows.",
            call. = FALSE
        )
    }
    z <- matrix(
        readBin(
            out_file, what = "double", n = n_vals,
            size = 8L, endian = "little"
        ),
        nrow = nr, ncol = nc
    )
    if (any(!is.finite(z)) || any(abs(rowSums(z^2) - 1) > 1e-6)) {
        stop(
            "Embedding backend returned invalid or non-unit rows.",
            call. = FALSE
        )
    }
    z
}

.run_embed_chunks <- function(seqs, resolved, device, batch_size, progress) {
    .check_platform()
    cache_dir <- .hf_cache_dir()
    py <- .embed_python_binary()
    script <- system.file(
        "python", "embedome_embed.py", package = "embedome", mustWork = TRUE
    )
    req_file <- tempfile("embedome-req-", fileext = ".json")
    out_file <- tempfile("embedome-out-", fileext = ".bin")
    meta_file <- tempfile("embedome-meta-", fileext = ".json")
    on.exit(unlink(c(req_file, out_file, meta_file)), add = TRUE)

    payload <- list(
        seqs = as.list(unname(seqs)),
        ids = as.list(names(seqs)),
        spec = resolved$spec,
        weights = unname(as.character(resolved$weights)),
        device = device,
        batch_size = as.integer(batch_size),
        cache_dir = cache_dir,
        progress = isTRUE(progress)
    )
    writeLines(
        jsonlite::toJSON(payload, auto_unbox = TRUE),
        req_file, useBytes = TRUE
    )
    args <- c(
        script,
        "--request", req_file,
        "--output", out_file,
        "--meta", meta_file
    )
    run_res <- .invoke_embed_python(py, args, progress)
    .read_embed_output(
        out_file, meta_file, length(seqs),
        status = run_res$status, log_txt = run_res$log
    )
}

.embed_provenance <- function(model, spec, seq_col = NULL) {
    Filter(Negate(is.null), list(
        model = model,
        head = spec$head,
        backbone = spec$backbone,
        backbone_revision = spec$backbone_revision,
        head_revision = spec$head_revision,
        seq_col = seq_col
    ))
}

.extract_se_sequences <- function(se, seq_col = NULL) {
    .need_pkg("SummarizedExperiment", "a SummarizedExperiment input")
    if (is.null(seq_col)) {
        md <- S4Vectors::metadata(se)
        seq_col <- if (is.list(md$embedome) && !is.null(md$embedome$seq_col)) {
            md$embedome$seq_col
        } else {
            "sequence"
        }
    }
    if (!BiocBaseUtils::isScalarCharacter(seq_col) ||
        !nzchar(trimws(seq_col))) {
        stop(
            "`seq_col` must be a single non-empty column name in `rowData()`.",
            call. = FALSE
        )
    }
    ids <- rownames(se)
    .check_ids(ids, "Protein")
    rd <- SummarizedExperiment::rowData(se)
    raw <- rd[[seq_col]]
    if (is.null(raw)) {
        stop(
            "Column `", seq_col, "` not found in `rowData()`; store ",
            "amino-acid sequences there or pass `seq_col`.", call. = FALSE
        )
    }
    .check_sequences(stats::setNames(as.character(raw), ids))
}

.attach_se_embeddings <- function(se, Z, model, spec, seq_col) {
    rd <- SummarizedExperiment::rowData(se)
    rd$embedding <- Z
    se <- getExportedValue("SummarizedExperiment", "rowData<-")(se, value = rd)
    md <- S4Vectors::metadata(se)
    md$embedome <- .embed_provenance(model, spec, seq_col = seq_col)
    getExportedValue("S4Vectors", "metadata<-")(se, value = md)
}

#' Embed protein sequences with TM-Vec 2 or Lobster
#'
#' Computes protein representations in a version-pinned Python environment,
#' supporting structure-calibrated TM-Vec 2 embeddings (`"tmvec2"` default,
#' whose row cosine similarity predicts symmetric structural TM-score) and
#' mean-pooled Lobster sequence language model embeddings (`"lobster-24m"`,
#' `"lobster-150m"`, capturing sequence-level evolutionary similarity for
#' [sample_mmd()], with `"lobster-24m"` sharing `"tmvec2"`'s cached backbone).
#'
#' Python, conda and git do not need to be installed. On the first call a
#' standalone Python (`3.11.9`) is downloaded with `uv` (through `reticulate`)
#' and `basilisk` installs the pinned packages, torch included, into a private
#' environment on Linux, Apple Silicon macOS, or Windows (note: PyTorch >= 2.6
#' does not ship Intel macOS wheels, and default PyPI Windows torch wheels are
#' CPU-only): up to a few GB, an internet connection, and several minutes,
#' once. Later calls reuse it, offline. The Python backend runs in an isolated
#' subprocess via `processx` so all model and accelerator memory is released
#' when `embed_proteins()` returns. Model weights are cached under
#' `tools::R_user_dir("embedome", "cache")` by default (respecting
#' `HF_HUB_CACHE`, `HUGGINGFACE_HUB_CACHE`, or `HF_HOME` when set), with
#' HuggingFace weights and tokenizers pinned to immutable commit revisions.
#' Floating-point differences can still occur across devices and numerical
#' libraries.
#'
#' Every sequence is embedded whole and returned in input order: nothing is
#' truncated, subset, or silently dropped, and no length limit is imposed
#' (all registered architectures use rotary positional encodings that run on
#' full-length multi-domain proteins; note that structural heads were trained
#' on crops up to `training_max_length`). Sequences are sorted by length
#' internally before batching to reduce padding and peak memory, then restored
#' to input order. A sequence too large for device memory even in a batch of
#' its own is embedded on the CPU with a warning; only running out of CPU
#' memory is an error. Batches are capped at `batch_size` sequences (and an
#' internal padded-token limit); a batch that still exceeds device memory is
#' split and retried automatically.
#'
#' @param seqs Named character vector or `AAStringSet` of amino-acid
#'   sequences, a path to a FASTA file (see [read_fasta()]), **or** a
#'   `SummarizedExperiment` (proteins in rows, samples in columns) carrying
#'   amino-acid sequences in `rowData(seqs)[[seq_col]]`. Names (or
#'   `rownames(seqs)`) must be unique, non-missing and non-empty. A terminal
#'   stop `*` is removed; gaps, whitespace, internal stops, non-standard
#'   letters like `J`, empty sequences, and missing values are rejected.
#' @param model A key from [known_models()]: structure-calibrated `"tmvec2"`
#'   (default, Lobster-24M + TM-Vec 2, ~210 MB) for both [sample_mmd()] and
#'   [protein_similarity()]; or a Lobster sequence language model
#'   (`"lobster-24m"`, `"lobster-150m"`) for sequence-level sample distances in
#'   [sample_mmd()].
#' @param device `"auto"` picks CUDA, then MPS, then CPU. An explicit
#'   `"mps"`, `"cuda"` or `"cpu"` errors if unavailable rather than falling
#'   back. A device too small for the catalog is not an error: batches that
#'   exhaust device memory are split and retried, and a model or single
#'   sequence that still does not fit is embedded on the CPU with a warning.
#' @param batch_size Maximum number of sequences per model batch, a positive
#'   integer. A throughput knob, not a correctness one: lower it to reduce
#'   peak memory when sharing a device with other processes.
#' @param progress Show a progress bar (default: in interactive sessions
#'   only).
#' @param seq_col Column name in `rowData(seqs)` holding amino-acid sequences
#'   when `seqs` is a `SummarizedExperiment` (default `"sequence"`). Ignored
#'   for `AAStringSet`, character vector, and FASTA inputs.
#' @return For sequence or FASTA inputs, an `AAStringSet` named by accession,
#'   with one unit-norm embedding row per protein in `mcols(x)$embedding` and
#'   model provenance in `metadata(x)` (preserving existing `mcols()`). For a
#'   `SummarizedExperiment` input, the updated `SummarizedExperiment` with
#'   unit-norm embeddings stored in `rowData(seqs)$embedding` and provenance
#'   stored in `metadata(seqs)$embedome`, ready for direct use in
#'   [sample_mmd()], [protein_similarity()], [plot_embedding_qc()],
#'   [plot_tsne()], and [bin_glom()].
#' @usage embed_proteins(
#'     seqs,
#'     model = "tmvec2",
#'     device = c("auto", "mps", "cuda", "cpu"),
#'     batch_size = 16L,
#'     progress = interactive(),
#'     seq_col = "sequence"
#' )
#' @references Keluskar et al. (2026). TM-Vec 2: Accelerated Protein Homology
#'   Detection for Structural Similarity. bioRxiv.
#'   \doi{10.64898/2026.02.05.704073}.
#'
#'   Hamamsy et al. (2024). Protein remote homology detection and structural
#'   alignment using deep learning. Nature Biotechnology.
#'   \doi{10.1038/s41587-023-01917-2}.
#'
#'   Frey NC et al. (2024). Cramming Protein Language Model Training in 24 GPU
#'   Hours. bioRxiv. \doi{10.1101/2024.05.14.594108}.
#' @examples
#' # Inspect a precomputed embed_proteins() object bundled with the package:
#' data(simulate_cog, package = "embedome")
#' head(names(simulate_cog$proteins))
#' dim(S4Vectors::mcols(simulate_cog$proteins)$embedding)
#'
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
    progress = interactive(), seq_col = "sequence"
) {
    device <- match.arg(device)
    if (!BiocBaseUtils::isTRUEorFALSE(progress)) {
        stop("`progress` must be TRUE or FALSE.", call. = FALSE)
    }
    if (!BiocBaseUtils::isScalarNumber(batch_size) || batch_size < 1 ||
        batch_size != floor(batch_size) || batch_size > .Machine$integer.max) {
        stop("`batch_size` must be a single positive integer.", call. = FALSE)
    }
    is_se <- inherits(seqs, "SummarizedExperiment")
    if (is_se) {
        clean_seqs <- .extract_se_sequences(seqs, seq_col = seq_col)
    } else {
        old_mc <- if (inherits(seqs, "AAStringSet")) S4Vectors::mcols(seqs)
        clean_seqs <- .check_sequences(seqs)
    }
    resolved <- .model_spec(model)
    ids <- names(clean_seqs)
    seq_vals <- unname(clean_seqs)
    u_idx <- which(!duplicated(seq_vals))
    map_idx <- match(seq_vals, seq_vals[u_idx])
    Z_u <- .run_embed_chunks(
        clean_seqs[u_idx], resolved, device, as.integer(batch_size), progress
    )
    Z <- Z_u[map_idx, , drop = FALSE]
    dimnames(Z) <- list(ids, paste0("d", seq_len(ncol(Z))))
    if (is_se) {
        return(.attach_se_embeddings(seqs, Z, model, resolved$spec, seq_col))
    }
    x <- Biostrings::AAStringSet(clean_seqs)
    if (!is.null(old_mc) && nrow(old_mc) == length(x)) {
        S4Vectors::mcols(x) <- old_mc
    }
    S4Vectors::mcols(x)$embedding <- Z
    S4Vectors::metadata(x) <- .embed_provenance(model, resolved$spec)
    x
}

# Validate, name-align, and scale-safely L2-normalise an embedding matrix.
.normalize_embeddings <- function(Z, ids, n_expected, context) {
    if (!is.matrix(Z) || !is.numeric(Z) || nrow(Z) != n_expected ||
        ncol(Z) < 1L) {
        stop(context, call. = FALSE)
    }
    .check_ids(ids, "Protein")
    if (!is.null(rownames(Z))) {
        .check_ids(rownames(Z), "Embedding row")
        if (!setequal(rownames(Z), ids)) {
            stop(
                "Embedding rownames do not match protein names ",
                "(check row alignment or stale rownames after renaming).",
                call. = FALSE
            )
        }
        Z <- Z[ids, , drop = FALSE]
    }
    rownames(Z) <- ids
    if (any(!is.finite(Z))) {
        bad <- which(!is.finite(rowSums(Z)))[1L]
        stop(
            "Embedding row(s) with zero or non-finite norm, e.g. ",
            ids[bad], ".", call. = FALSE
        )
    }
    scale <- apply(abs(Z), 1L, max)
    if (any(zero <- scale == 0)) {
        stop(
            "Embedding row(s) with zero or non-finite norm, e.g. ",
            ids[which(zero)[1L]], ".", call. = FALSE
        )
    }
    Zs <- Z / scale
    Zs / sqrt(rowSums(Zs^2))
}

.embed_metadata <- function(x) {
    md <- S4Vectors::metadata(x)
    if (inherits(x, "SummarizedExperiment") && is.list(md$embedome)) {
        md$embedome
    } else {
        md
    }
}

# The unit-norm embedding matrix of an embed_proteins() result (either an
# AAStringSet or a SummarizedExperiment), rows named by accession.
.embeddings <- function(x) {
    if (inherits(x, "SummarizedExperiment")) {
        .need_pkg("SummarizedExperiment", "a SummarizedExperiment input")
        return(.normalize_embeddings(
            SummarizedExperiment::rowData(x)$embedding,
            rownames(x), nrow(x),
            paste0(
                "`x` must be an AAStringSet (with `mcols(x)$embedding`) or ",
                "SummarizedExperiment (with `rowData(x)$embedding`), as ",
                "returned by embed_proteins()."
            )
        ))
    }
    Z <- if (inherits(x, "AAStringSet")) S4Vectors::mcols(x)$embedding
    .normalize_embeddings(
        Z, names(x), length(x),
        paste0(
            "`x` must be an AAStringSet (with `mcols(x)$embedding`) or ",
            "SummarizedExperiment (with `rowData(x)$embedding`), as ",
            "returned by embed_proteins()."
        )
    )
}
