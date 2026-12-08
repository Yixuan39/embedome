test_that("R dispatch preserves sequences, mcols, warnings, and validates output", {
    s <- Biostrings::AAStringSet(c(p1 = "ACDE", p2 = "KLMN"))
    S4Vectors::mcols(s)$note <- c("first", "second")
    result <- list(Z = diag(2), warnings = character())
    saw_shared <- NA
    saw_fork <- NA
    testthat::local_mocked_bindings(
        .check_platform = function() NULL,
        .standalone_python = function() NULL
    )
    testthat::local_mocked_bindings(
        obtainEnvironmentPath = function(...) "",
        basiliskStart = function(env, fork = TRUE, shared = TRUE, ...) {
            saw_fork <<- fork
            saw_shared <<- shared
            NULL
        },
        basiliskStop = function(...) NULL,
        basiliskRun = function(
            proc, fun, seqs, spec, weights, device, batch, cache_dir
        ) {
            expect_identical(seqs, as.list(unname(as.character(s))))
            expect_identical(device, "cpu")
            expect_identical(batch, 2L)
            expect_type(cache_dir, "character")
            expect_match(
                jsonlite::fromJSON(spec)$backbone_revision,
                "^[0-9a-f]{40}$"
            )
            result
        }, .package = "basilisk"
    )
    x <- embed_proteins(s, device = "cpu", batch_size = 2, progress = FALSE)
    expect_false(saw_fork)
    expect_false(saw_shared)
    expect_s4_class(x, "AAStringSet")
    expect_identical(as.character(x), as.character(s))
    expect_identical(S4Vectors::mcols(x)$note, c("first", "second"))
    expect_identical(S4Vectors::metadata(x)$model, "tmvec2")
    expect_identical(S4Vectors::metadata(x)$head, "tmvec2")
    expect_match(S4Vectors::metadata(x)$backbone_revision, "^[0-9a-f]{40}$")
    expect_match(S4Vectors::metadata(x)$head_revision, "^[0-9a-f]{40}$")
    expect_identical(rownames(S4Vectors::mcols(x)$embedding), names(s))
    expect_equal(unname(S4Vectors::mcols(x)$embedding), diag(2))

    # CPU-fallback notes from Python surface as real catchable R warnings
    result <- list(Z = diag(2), warnings = "embedding on the CPU instead")
    expect_warning(
        embed_proteins(s, "tmvec2", "cpu", 2, progress = FALSE),
        "CPU instead"
    )

    result <- list(Z = diag(2), warnings = character())
    x_esm <- embed_proteins(s, "esm2-8m", "cpu", 2, progress = FALSE)
    expect_identical(S4Vectors::metadata(x_esm)$model, "esm2-8m")
    expect_identical(S4Vectors::metadata(x_esm)$head, "esm2")
    for (bad in list(matrix(0, 2, 2), matrix(NA_real_, 2, 2), diag(3))) {
        result <- list(Z = bad, warnings = character())
        expect_error(
            embed_proteins(s, "tmvec2", "cpu", 2, progress = FALSE),
            "backend"
        )
    }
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
        .standalone_python = function() NULL
    )
    testthat::local_mocked_bindings(
        obtainEnvironmentPath = function(...) "",
        basiliskStart = function(...) NULL,
        basiliskStop = function(...) NULL,
        basiliskRun = function(proc, fun, seqs, ...) {
            n <- length(seqs)
            list(Z = cbind(rep(1, n), rep(0, n)), warnings = character())
        }, .package = "basilisk"
    )
    expect_silent(
        x <- embed_proteins(s, "tmvec2", "cpu", 2, progress = FALSE)
    )
    expect_identical(names(x), names(s))
    expect_identical(Biostrings::width(x), nchar(unname(s)))
})

test_that("chunked embedding sorts by length and restores input order", {
    set.seed(42)
    lens <- sample(1:250)
    s <- stats::setNames(strrep("A", lens), paste0("p", seq_along(lens)))
    calls <- 0L
    seen_lens <- integer()
    testthat::local_mocked_bindings(
        .check_platform = function() NULL,
        .standalone_python = function() NULL
    )
    testthat::local_mocked_bindings(
        obtainEnvironmentPath = function(...) "",
        basiliskStart = function(...) NULL,
        basiliskStop = function(...) NULL,
        basiliskRun = function(proc, fun, seqs, ...) {
            calls <<- calls + 1L
            n <- nchar(unlist(seqs))
            seen_lens <<- c(seen_lens, n)
            list(Z = cbind(cos(n), sin(n)), warnings = character())
        }, .package = "basilisk"
    )
    x <- embed_proteins(s, "tmvec2", "cpu", 1, progress = FALSE)
    expect_gt(calls, 1L)
    expect_false(is.unsorted(seen_lens))
    expect_identical(names(x), names(s))
    expect_identical(as.character(x), s)
    expect_equal(unname(S4Vectors::mcols(x)$embedding),
        cbind(cos(lens), sin(lens)))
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
    dir.create(file.path(basilisk::getExternalDir(), "embedome",
        utils::packageVersion("embedome"), "embedome-embed"), recursive = TRUE)
    .standalone_python()
    expect_identical(calls, 1)
    expect_identical(Sys.getenv(var), "")
})

test_that(".start_embed_worker preloads libtorch_cpu on Linux and restores env", {
    old <- Sys.getenv("LD_PRELOAD", unset = NA_character_)
    on.exit(
        if (is.na(old)) {
            Sys.unsetenv("LD_PRELOAD")
        } else {
            Sys.setenv(LD_PRELOAD = old)
        },
        add = TRUE
    )
    fake_env <- tempfile("env-")
    dir.create(fake_env, recursive = TRUE)
    on.exit(unlink(fake_env, recursive = TRUE), add = TRUE)
    fake_env <- normalizePath(fake_env, winslash = "/")
    lib <- file.path(
        fake_env, "lib", "python3.11", "site-packages",
        "torch", "lib", "libtorch_cpu.so"
    )
    dir.create(dirname(lib), recursive = TRUE)
    file.create(lib)

    seen_preload <- NA_character_
    obtained <- 0L
    testthat::local_mocked_bindings(
        obtainEnvironmentPath = function(...) {
            obtained <<- obtained + 1L
            fake_env
        },
        basiliskStart = function(env, fork = TRUE, shared = TRUE, ...) {
            seen_preload <<- Sys.getenv("LD_PRELOAD", unset = NA_character_)
            NULL
        },
        .package = "basilisk"
    )

    Sys.unsetenv("LD_PRELOAD")
    .start_embed_worker(sysname = "Linux")
    expect_identical(seen_preload, lib)
    expect_true(is.na(Sys.getenv("LD_PRELOAD", unset = NA_character_)))

    Sys.setenv(LD_PRELOAD = "/other/lib.so")
    .start_embed_worker(sysname = "Linux")
    expect_identical(seen_preload, paste(lib, "/other/lib.so", sep = ":"))
    expect_identical(Sys.getenv("LD_PRELOAD"), "/other/lib.so")

    obtained_before <- obtained
    .start_embed_worker(sysname = "Darwin")
    expect_identical(obtained, obtained_before)
    expect_identical(seen_preload, "/other/lib.so")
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

    # Progress bar and bare-matrix return path in .run_embed_chunks
    testthat::with_mocked_bindings(
        .standalone_python = function(...) invisible(),
        .start_embed_worker = function(...) NULL,
        {
            testthat::with_mocked_bindings(
                basiliskRun = function(proc, fun, seqs, ...) {
                    diag(1, length(seqs), 2L)
                },
                basiliskStop = function(...) invisible(NULL),
                {
                    out <- .run_embed_chunks(
                        c(a = "MKV", b = "MAL"),
                        list(spec = list(head = "tmvec2"), weights = "w"),
                        "cpu", 2L, progress = TRUE
                    )
                    expect_equal(dim(out), c(2L, 2L))
                },
                .package = "basilisk"
            )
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
