test_that("R dispatch preserves sequences and validates backend output", {
    s <- c(p1 = "ACDE", p2 = "KLMN")
    result <- diag(2)
    testthat::local_mocked_bindings(.standalone_python = function() NULL)
    testthat::local_mocked_bindings(
        basiliskStart = function(...) NULL,
        basiliskStop = function(...) NULL,
        basiliskRun = function(
            proc, fun, seqs, spec, weights, device, batch, cache_dir
        ) {
            expect_identical(seqs, as.list(unname(s)))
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
    expect_s4_class(x, "AAStringSet")
    expect_identical(as.character(x), s)
    expect_identical(S4Vectors::metadata(x)$model, "tmvec2")
    expect_identical(S4Vectors::metadata(x)$head, "tmvec2")
    expect_identical(rownames(S4Vectors::mcols(x)$embedding), names(s))
    expect_equal(unname(S4Vectors::mcols(x)$embedding), diag(2))

    x_s <- embed_proteins(s, "tmvec2s", "cpu", 2, progress = FALSE)
    expect_identical(S4Vectors::metadata(x_s)$head, "tmvec2s")

    x_esm <- embed_proteins(s, "esm2-8m", "cpu", 2, progress = FALSE)
    expect_identical(S4Vectors::metadata(x_esm)$model, "esm2-8m")
    expect_identical(S4Vectors::metadata(x_esm)$head, "esm2")
    for (bad in list(matrix(0, 2, 2), matrix(NA_real_, 2, 2), diag(3))) {
        result <- bad
        expect_error(
            embed_proteins(s, "tmvec2", "cpu", 2, progress = FALSE),
            "backend"
        )
    }
})

test_that("default HF cache uses R_user_dir unless HF_HOME is set", {
    vars <- c("HF_HOME", "HUGGINGFACE_HUB_CACHE")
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
})

test_that("sequences exceeding training_max_length embed without truncation", {
    s <- c(p1 = strrep("A", 1200), p2 = "KLMN")
    testthat::local_mocked_bindings(.standalone_python = function() NULL)
    testthat::local_mocked_bindings(
        basiliskStart = function(...) NULL,
        basiliskStop = function(...) NULL,
        basiliskRun = function(proc, fun, seqs, ...) {
            n <- length(seqs)
            cbind(rep(1, n), rep(0, n))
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
    testthat::local_mocked_bindings(.standalone_python = function() NULL)
    testthat::local_mocked_bindings(
        basiliskStart = function(...) NULL,
        basiliskStop = function(...) NULL,
        basiliskRun = function(proc, fun, seqs, ...) {
            calls <<- calls + 1L
            n <- nchar(unlist(seqs))
            seen_lens <<- c(seen_lens, n)
            cbind(cos(n), sin(n))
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
        c("Downloading cpython", py)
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
