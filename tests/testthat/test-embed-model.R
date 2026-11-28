# The only test that runs a real model: embed_proteins() through the basilisk
# Python environment, which downloads the environment and the model weights
# (up to a few GB) on first use. Every other test uses the fabricated
# embeddings of helper-embedome.R. It is skipped unless the EMBEDOME_CHECK_MODEL
# environment variable names a model from known_models(), set in the shell
# that runs the tests, e.g.:
#   EMBEDOME_CHECK_MODEL=tmvec2 Rscript -e 'devtools::test()'
test_that("a registered model embeds in order, unit-norm, batch-invariant", {
    model <- Sys.getenv("EMBEDOME_CHECK_MODEL")
    skip_if(!nzchar(model), "EMBEDOME_CHECK_MODEL is not set")
    s <- c(
        p1 = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ",
        p2 = "ACDEFGHIKL", p3 = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ"
    )
    x1 <- embed_proteins(s, model, "cpu", 1, progress = FALSE)
    x3 <- embed_proteins(s, model, "cpu", 3, progress = FALSE)
    z1 <- S4Vectors::mcols(x1)$embedding
    z3 <- S4Vectors::mcols(x3)$embedding
    expect_identical(rownames(z1), names(s))
    expect_identical(S4Vectors::metadata(x1)$model, model)
    expect_match(S4Vectors::metadata(x1)$backbone_revision, "^[0-9a-f]{40}$")
    expect_equal(unname(rowSums(z1^2)), rep(1, 3), tolerance = 1e-6)
    expect_equal(z1[1, ], z1[3, ], tolerance = 1e-6)
    expect_equal(z1, z3, tolerance = 1e-5)

    # Run embedded Python helper self-checks (batching, OOM tensor release,
    # MPS buffer-size detection, Lobster expected missing keys) in basilisk env.
    proc <- basilisk::basiliskStart(
        embedome:::embedome_env, fork = FALSE, shared = FALSE
    )
    on.exit(basilisk::basiliskStop(proc), add = TRUE)
    py_ok <- basilisk::basiliskRun(proc, function(script) {
        reticulate::py_run_file(script)
        TRUE
    }, script = system.file(
        "python", "embedome_embed.py", package = "embedome", mustWork = TRUE
    ))
    expect_true(py_ok)
})
