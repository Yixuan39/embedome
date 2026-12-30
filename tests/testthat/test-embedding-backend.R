# Helper to write a mock column-major float64 binary matrix + metadata JSON,
# matching embedome_embed.py's _run_cli() output format.
write_mock_embed_files <- function(args, Z, warnings = character(), ok = TRUE,
                                   error = NULL) {
    unq <- function(s) gsub("^['\"]|['\"]$", "", s)
    out_idx <- match("--output", args)
    meta_idx <- match("--meta", args)
    out_path <- unq(args[[out_idx + 1L]])
    meta_path <- unq(args[[meta_idx + 1L]])
    if (isTRUE(ok)) {
        if (is.matrix(Z) && length(Z) > 0L) {
            writeBin(as.numeric(Z), out_path, size = 8L, endian = "little")
        } else {
            file.create(out_path)
        }
        meta <- list(
            ok = TRUE,
            nrow = if (is.matrix(Z)) nrow(Z) else 0L,
            ncol = if (is.matrix(Z)) ncol(Z) else 0L,
            warnings = as.list(as.character(warnings))
        )
    } else {
        meta <- list(ok = FALSE, error = error)
    }
    writeLines(
        jsonlite::toJSON(meta, auto_unbox = TRUE),
        meta_path, useBytes = TRUE
    )
    0L
}

read_mock_request <- function(args) {
    unq <- function(s) gsub("^['\"]|['\"]$", "", s)
    req_idx <- match("--request", args)
    jsonlite::fromJSON(unq(args[[req_idx + 1L]]), simplifyVector = FALSE)
}

test_that("R dispatch preserves sequences, mcols, warnings, and validates output", {
    s <- Biostrings::AAStringSet(c(p1 = "ACDE", p2 = "KLMN"))
    S4Vectors::mcols(s)$note <- c("first", "second")
    mock_Z <- diag(2)
    mock_warn <- character()
    mock_ok <- TRUE
    mock_err <- NULL

    testthat::local_mocked_bindings(
        .check_platform = function() NULL,
        .embed_python_binary = function() "/mock/python",
        .invoke_embed_python = function(py, args, progress, log_file) {
            expect_identical(py, "/mock/python")
            req <- read_mock_request(args)
            expect_identical(req$seqs, as.list(unname(as.character(s))))
            expect_identical(req$ids, as.list(names(s)))
            expect_identical(req$device, "cpu")
            expect_identical(req$batch_size, 2L)
            expect_type(req$cache_dir, "character")
            expect_false(isTRUE(req$progress))
            expect_match(req$spec$backbone_revision, "^[0-9a-f]{40}$")
            write_mock_embed_files(
                args, mock_Z, warnings = mock_warn, ok = mock_ok,
                error = mock_err
            )
        }
    )

    x <- embed_proteins(s, device = "cpu", batch_size = 2, progress = FALSE)
    expect_s4_class(x, "AAStringSet")
    expect_identical(as.character(x), as.character(s))
    expect_identical(S4Vectors::mcols(x)$note, c("first", "second"))
    expect_identical(S4Vectors::metadata(x)$model, "tmvec2")
    expect_identical(S4Vectors::metadata(x)$head, "tmvec2")
    expect_match(S4Vectors::metadata(x)$backbone_revision, "^[0-9a-f]{40}$")
    expect_match(S4Vectors::metadata(x)$head_revision, "^[0-9a-f]{40}$")
    expect_identical(rownames(S4Vectors::mcols(x)$embedding), names(s))
    expect_equal(unname(S4Vectors::mcols(x)$embedding), diag(2))

    # CPU-fallback notes from Python surface once (deduplicated) as R warnings
    mock_warn <- c("embedding on the CPU instead", "embedding on the CPU instead")
    w_seen <- character()
    withCallingHandlers(
        embed_proteins(s, "tmvec2", "cpu", 2, progress = FALSE),
        warning = function(w) {
            w_seen <<- c(w_seen, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    expect_identical(w_seen, "embedding on the CPU instead")

    mock_warn <- character()
    x_esm <- embed_proteins(s, "esm2-8m", "cpu", 2, progress = FALSE)
    expect_identical(S4Vectors::metadata(x_esm)$model, "esm2-8m")
    expect_identical(S4Vectors::metadata(x_esm)$head, "esm2")

    for (bad in list(matrix(0, 2, 2), matrix(NA_real_, 2, 2), diag(3))) {
        mock_Z <- bad
        expect_error(
            embed_proteins(s, "tmvec2", "cpu", 2, progress = FALSE),
            "backend"
        )
    }

    # Explicit Python error (e.g. zero-norm sequence identifier) propagates verbatim
    mock_ok <- FALSE
    mock_err <- "Embedding row for 'p2' (sequence 2) has zero or non-finite norm."
    expect_error(
        embed_proteins(s, "tmvec2", "cpu", 2, progress = FALSE),
        "'p2' \\(sequence 2\\)"
    )
})

test_that("crashed or truncated Python subprocess output fails cleanly", {
    s <- c(p1 = "ACDE", p2 = "KLMN")
    testthat::local_mocked_bindings(
        .check_platform = function() NULL,
        .embed_python_binary = function() "/mock/python",
        .invoke_embed_python = function(py, args, progress, log_file) {
            writeLines("Fatal Python import crash", log_file)
            1L
        }
    )
    expect_error(
        embed_proteins(s, "tmvec2", "cpu", 2, progress = FALSE),
        "Fatal Python import crash"
    )

    # Truncated binary output file is rejected by byte-length check
    testthat::local_mocked_bindings(
        .invoke_embed_python = function(py, args, progress, log_file) {
            unq <- function(v) gsub("^['\"]|['\"]$", "", v)
            out_path <- unq(args[[match("--output", args) + 1L]])
            meta_path <- unq(args[[match("--meta", args) + 1L]])
            writeBin(1.0, out_path, size = 8L, endian = "little")
            writeLines(
                jsonlite::toJSON(
                    list(ok = TRUE, nrow = 2L, ncol = 2L, warnings = list()),
                    auto_unbox = TRUE
                ),
                meta_path
            )
            0L
        }
    )
    expect_error(
        embed_proteins(s, "tmvec2", "cpu", 2, progress = FALSE),
        "invalid or non-unit"
    )

    # Non-zero exit status is rejected even if ok=TRUE files were written
    testthat::local_mocked_bindings(
        .invoke_embed_python = function(py, args, progress, log_file) {
            write_mock_embed_files(args, diag(2))
            writeLines("teardown crash", log_file)
            139L
        }
    )
    expect_error(
        embed_proteins(s, "tmvec2", "cpu", 2, progress = FALSE),
        "exited with status 139"
    )

    # Corrupt/unreadable JSON metadata fails with diagnostic message
    testthat::local_mocked_bindings(
        .invoke_embed_python = function(py, args, progress, log_file) {
            unq <- function(v) gsub("^['\"]|['\"]$", "", v)
            meta_path <- unq(args[[match("--meta", args) + 1L]])
            writeLines("{corrupt json", meta_path)
            writeLines("disk full while writing meta", log_file)
            1L
        }
    )
    expect_error(
        embed_proteins(s, "tmvec2", "cpu", 2, progress = FALSE),
        "unreadable metadata"
    )
})

test_that("embed_proteins deduplicates identical sequences before inference", {
    s <- Biostrings::AAStringSet(c(
        p1 = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ",
        p2 = "ACDEFGHIKLMNPQRSTVWY",
        p3 = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ*"
    ))
    S4Vectors::mcols(s)$tag <- c("a", "b", "c")
    seen_seqs <- NULL
    testthat::local_mocked_bindings(
        .check_platform = function() NULL,
        .embed_python_binary = function() "/mock/python",
        .invoke_embed_python = function(py, args, progress, log_file) {
            req <- read_mock_request(args)
            seen_seqs <<- unlist(req$seqs)
            # Perturb output slightly by batch position to prove p1 and p3
            # come from a single unique inference row
            Z_u <- rbind(
                c(cos(0.1), sin(0.1)),
                c(cos(1.2), sin(1.2))
            )
            write_mock_embed_files(args, Z_u[seq_along(seen_seqs), , drop = FALSE])
        }
    )
    x <- embed_proteins(s, "tmvec2", "cpu", 2, progress = FALSE)
    expect_identical(length(seen_seqs), 2L)
    expect_identical(names(x), c("p1", "p2", "p3"))
    expect_identical(S4Vectors::mcols(x)$tag, c("a", "b", "c"))
    Z <- S4Vectors::mcols(x)$embedding
    expect_identical(unname(Z["p1", ]), unname(Z["p3", ]))

    # Single unique sequence repeated across multiple accessions
    s_same <- c(a = "ACDEFG", b = "ACDEFG", d = "ACDEFG")
    x_same <- embed_proteins(s_same, "tmvec2", "cpu", 2, progress = FALSE)
    expect_identical(length(seen_seqs), 1L)
    Z_same <- S4Vectors::mcols(x_same)$embedding
    expect_identical(nrow(Z_same), 3L)
    expect_identical(unname(Z_same[1, ]), unname(Z_same[3, ]))

    # Lock-guarded prune does not delete an env repaired before lock acquired
    env_parent <- tempfile("envparent-")
    env_dir <- file.path(env_parent, "embedome-embed")
    py_ok <- file.path(env_dir, "bin", "python")
    dir.create(dirname(py_ok), recursive = TRUE)
    file.create(py_ok)
    on.exit(unlink(env_parent, recursive = TRUE), add = TRUE)
    testthat::with_mocked_bindings(
        getPythonBinary = function(envpath) py_ok,
        {
            .prune_broken_env(env_dir)
            expect_true(dir.exists(env_dir))
            expect_true(file.exists(py_ok))
        },
        .package = "basilisk"
    )
})

test_that("default HF cache uses R_user_dir unless an HF cache env var is set", {
    vars <- c("HF_HUB_CACHE", "HF_HOME", "HUGGINGFACE_HUB_CACHE")
    old <- Sys.getenv(vars, unset = NA)
    on.exit({
        Sys.unsetenv(vars[is.na(old)])
        if (any(!is.na(old))) do.call(Sys.setenv, as.list(old[!is.na(old)]))
    })
    Sys.unsetenv(vars)
    expect_identical(
        .hf_cache_dir(),
        file.path(tools::R_user_dir("embedome", "cache"), "huggingface")
    )
    Sys.setenv(HF_HOME = "/custom/hf")
    expect_identical(.hf_cache_dir(), "")
    Sys.unsetenv("HF_HOME")
    Sys.setenv(HF_HUB_CACHE = "/custom/hub")
    expect_identical(.hf_cache_dir(), "")
})

test_that("embeddings validate rownames, zero columns, and extreme norms", {
    x <- Biostrings::AAStringSet(c(p1 = "ACDE", p2 = "FGHI"))
    Z_rev <- rbind(p2 = c(0, 1), p1 = c(1, 0))
    S4Vectors::mcols(x)$embedding <- Z_rev
    expect_equal(.embeddings(x), rbind(p1 = c(1, 0), p2 = c(0, 1)))

    # Mismatched or stale rownames after renaming x fail loudly
    S4Vectors::mcols(x)$embedding <- rbind(p1 = c(1, 0), wrong = c(0, 1))
    expect_error(.embeddings(x), "do not match")

    # Zero-column matrix fails loudly
    S4Vectors::mcols(x)$embedding <- matrix(numeric(0), 2L, 0L)
    expect_error(.embeddings(x), "AAStringSet")

    # Extreme scales normalise safely without overflow or underflow
    S4Vectors::mcols(x)$embedding <- rbind(c(1e200, 1e200), c(1e-200, 1e-200))
    Zn <- .embeddings(x)
    expect_equal(unname(Zn), matrix(1 / sqrt(2), 2L, 2L), tolerance = 1e-12)
})

test_that("cached Figshare weights evict corrupt files on SHA-256 mismatch", {
    tmp_file <- tempfile(fileext = ".ckpt")
    writeBin(as.raw(1:16), tmp_file)
    removed <- NULL
    testthat::local_mocked_bindings(
        BiocFileCache = function(cache, ask = FALSE) structure(cache, class = "mock_bfc"),
        bfcrpath = function(bfc, url) stats::setNames(tmp_file, "BFC1"),
        bfcremove = function(bfc, rids) {
            removed <<- rids
            TRUE
        },
        .package = "BiocFileCache"
    )
    spec <- list(url = "https://example.invalid/w.ckpt", sha256 = strrep("0", 64))
    expect_error(.cached_weights(spec, "tmvec"), "SHA-256")
    expect_identical(removed, "BFC1")

    spec$sha256 <- digest::digest(tmp_file, algo = "sha256", file = TRUE)
    expect_identical(unname(.cached_weights(spec, "tmvec")), tmp_file)
})

test_that("sequences exceeding training_max_length embed without truncation", {
    s <- c(p1 = strrep("A", 1200), p2 = "KLMN")
    testthat::local_mocked_bindings(
        .check_platform = function() NULL,
        .embed_python_binary = function() "/mock/python",
        .invoke_embed_python = function(py, args, progress, log_file) {
            req <- read_mock_request(args)
            n <- length(req$seqs)
            write_mock_embed_files(args, cbind(rep(1, n), rep(0, n)))
        }
    )
    expect_silent(
        x <- embed_proteins(s, "tmvec2", "cpu", 2, progress = FALSE)
    )
    expect_identical(names(x), names(s))
    expect_identical(Biostrings::width(x), nchar(unname(s)))
})

test_that("column-major binary matrix round-trip preserves exact protein rows", {
    set.seed(42)
    lens <- sample(1:60)
    s <- stats::setNames(strrep("A", lens), paste0("p", seq_along(lens)))
    expected_Z <- cbind(cos(lens), sin(lens))
    testthat::local_mocked_bindings(
        .check_platform = function() NULL,
        .embed_python_binary = function() "/mock/python",
        .invoke_embed_python = function(py, args, progress, log_file) {
            req <- read_mock_request(args)
            n <- nchar(unlist(req$seqs))
            write_mock_embed_files(args, cbind(cos(n), sin(n)))
        }
    )
    x <- embed_proteins(s, "tmvec2", "cpu", 4, progress = FALSE)
    expect_identical(names(x), names(s))
    expect_identical(as.character(x), s)
    expect_equal(unname(S4Vectors::mcols(x)$embedding), expected_Z)
})

test_that("all remote model artifacts have immutable revisions", {
    for (model in known_models()) {
        expect_match(model$backbone_revision, "^[0-9a-f]{40}$")
        if (!is.null(model$head_repo)) {
            expect_match(model$head_revision, "^[0-9a-f]{40}$")
        }
    }
})

test_that("a uv Python is handed to basilisk only before the env is built", {
    var <- paste0("BASILISK_CUSTOM_PYTHON_",
        gsub(".", "_", embedome_python, fixed = TRUE))
    keep <- c(var, "BASILISK_EXTERNAL_DIR", "BASILISK_USE_SYSTEM_DIR")
    old <- Sys.getenv(keep, unset = NA)
    on.exit({
        Sys.unsetenv(keep[is.na(old)])
        if (any(!is.na(old))) do.call(Sys.setenv, as.list(old[!is.na(old)]))
    })
    Sys.unsetenv(c(var, "BASILISK_USE_SYSTEM_DIR"))
    Sys.setenv(BASILISK_EXTERNAL_DIR = tempfile())
    py <- tempfile()
    file.create(py)
    calls <- 0
    testthat::local_mocked_bindings(uv_run_tool = function(...) {
        calls <<- calls + 1
        c("Downloading cpython", paste0(" ", py, " "), "")
    }, .package = "reticulate")

    .standalone_python()
    expect_identical(Sys.getenv(var), py)
    .standalone_python()
    expect_identical(calls, 1)

    Sys.unsetenv(var)
    built_dir <- file.path(basilisk::getExternalDir(), "embedome",
        utils::packageVersion("embedome"), "embedome-embed")
    built_py <- basilisk::getPythonBinary(built_dir)
    dir.create(dirname(built_py), recursive = TRUE)
    # Directory alone without a live python target still re-provisions uv python
    .standalone_python()
    expect_identical(calls, 2)
    expect_identical(Sys.getenv(var), py)

    Sys.unsetenv(var)
    file.create(built_py)
    .standalone_python()
    expect_identical(calls, 2)
    expect_identical(Sys.getenv(var), "")
})

test_that(".embed_python_binary resolves basilisk python and cleans up temp env var", {
    var <- paste0("BASILISK_CUSTOM_PYTHON_",
        gsub(".", "_", embedome_python, fixed = TRUE))
    old <- Sys.getenv(var, unset = NA_character_)
    on.exit({
        if (is.na(old)) Sys.unsetenv(var)
        else do.call(Sys.setenv, stats::setNames(list(old), var))
    }, add = TRUE)

    fake_env <- tempfile("env-")
    fake_py <- file.path(fake_env, "bin", "python")
    dir.create(dirname(fake_py), recursive = TRUE)
    file.create(fake_py)
    on.exit(unlink(fake_env, recursive = TRUE), add = TRUE)

    seen_during_obtain <- NA_character_
    testthat::local_mocked_bindings(
        .standalone_python = function() {
            do.call(Sys.setenv, stats::setNames(list("/uv/python"), var))
        }
    )
    testthat::local_mocked_bindings(
        obtainEnvironmentPath = function(...) {
            seen_during_obtain <<- Sys.getenv(var)
            fake_env
        },
        getPythonBinary = function(envpath) fake_py,
        .package = "basilisk"
    )

    Sys.unsetenv(var)
    expect_identical(.embed_python_binary(), fake_py)
    expect_identical(seen_during_obtain, "/uv/python")
    # Temporary BASILISK_CUSTOM_PYTHON_* is cleaned up on exit
    expect_identical(Sys.getenv(var), "")

    # Missing Python binary fails loudly
    testthat::local_mocked_bindings(
        getPythonBinary = function(envpath) file.path(envpath, "missing-py"),
        .package = "basilisk"
    )
    expect_error(.embed_python_binary(), "Python binary not found")
})

test_that("platform, cache, progress, and normalisation edge cases are handled", {
    testthat::with_mocked_bindings(
        Sys.info = function() c(sysname = "Darwin", machine = "x86_64"),
        expect_error(.check_platform(), "Intel macOS"),
        .package = "base"
    )

    var <- paste0("BASILISK_CUSTOM_PYTHON_",
        gsub(".", "_", embedome_python, fixed = TRUE))
    keep <- c(var, "BASILISK_EXTERNAL_DIR", "BASILISK_USE_SYSTEM_DIR", "HF_HOME")
    old <- Sys.getenv(keep, unset = NA)
    on.exit({
        Sys.unsetenv(keep[is.na(old)])
        if (any(!is.na(old))) do.call(Sys.setenv, as.list(old[!is.na(old)]))
    }, add = TRUE)

    Sys.unsetenv(c(var, "BASILISK_USE_SYSTEM_DIR"))
    Sys.setenv(BASILISK_EXTERNAL_DIR = tempfile(), HF_HOME = "/tmp/hf")
    expect_identical(.hf_cache_dir(), "")
    Sys.unsetenv("HF_HOME")

    testthat::with_mocked_bindings(
        uv_run_tool = function(...) stop("no network"),
        expect_message(.standalone_python(), "falling back to basilisk"),
        .package = "reticulate"
    )

    tmp_w <- tempfile()
    writeLines("weights", tmp_w)
    good_sha <- digest::digest(tmp_w, algo = "sha256", file = TRUE)
    removed <- character()
    testthat::with_mocked_bindings(
        BiocFileCache = function(...) list(),
        bfcrpath = function(...) stats::setNames(tmp_w, "BFC1"),
        bfcremove = function(bfc, rids) removed <<- rids,
        {
            expect_equal(
                unname(.cached_weights(list(url = "u", sha256 = good_sha), "m")),
                tmp_w
            )
            expect_error(
                .cached_weights(list(url = "u", sha256 = "bad"), "m"),
                "SHA-256"
            )
            expect_identical(removed, "BFC1")
        },
        .package = "BiocFileCache"
    )

    # Progress flag forwarding in .run_embed_chunks
    saw_progress <- NA
    testthat::with_mocked_bindings(
        .embed_python_binary = function(...) "/mock/python",
        .invoke_embed_python = function(py, args, progress, log_file) {
            saw_progress <<- progress
            write_mock_embed_files(args, diag(2))
        },
        {
            out <- .run_embed_chunks(
                c(a = "MKV", b = "MAL"),
                list(spec = list(head = "tmvec2"), weights = "w"),
                "cpu", 2L, progress = TRUE
            )
            expect_true(saw_progress)
            expect_equal(dim(out), c(2L, 2L))
        },
        .package = "embedome"
    )

    bad_rn <- matrix(c(1, 0, 0, 1), 2, 2, dimnames = list(c("a", "wrong"), NULL))
    expect_error(
        .normalize_embeddings(bad_rn, c("a", "b"), 2L, "bad"),
        "do not match"
    )
    nan_z <- matrix(c(1, NaN, 0, 1), 2, 2, dimnames = list(c("a", "b"), NULL))
    expect_error(
        .normalize_embeddings(nan_z, c("a", "b"), 2L, "bad"),
        "zero or non-finite"
    )
})
