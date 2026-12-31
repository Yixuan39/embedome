test_that("invalid sequences are rejected before model resolution", {
    testthat::local_mocked_bindings(
        .model_spec = function(...) stop("Model resolution must not run")
    )
    expect_error(embed_proteins(c("ACDE", "KLMN")), "names")
    expect_error(embed_proteins(c(p1 = "")), "empty")
    expect_error(embed_proteins(c(p1 = "AC-DE")), "model-incompatible")
    expect_error(embed_proteins(c(p1 = NA_character_)), "missing")
    expect_error(embed_proteins(c(p1 = "ACDE")), "Model resolution must not run")
})

test_that("duplicate, missing, or empty names are rejected", {
    expect_error(embed_proteins(c("ACDE", "KLMN")), "names")
    expect_error(embed_proteins(c(p1 = "ACDE", p1 = "KLMN")), "unique")
    expect_error(
        embed_proteins(stats::setNames(c("ACDE", "KLMN"), c("p1", ""))),
        "names"
    )
    expect_error(embed_proteins(stats::setNames("ACDE", NA_character_)), "names")
    expect_error(embed_proteins(stats::setNames("ACDE", " ")), "names")
})

test_that("NA and empty sequences are rejected", {
    expect_error(
        embed_proteins(stats::setNames(character(), character())),
        "at least one"
    )
    expect_error(embed_proteins(c(p1 = "ACDE", p2 = NA)), "missing")
    expect_error(embed_proteins(c(p1 = "ACDE", p2 = "")), "empty")
    expect_error(embed_proteins(c(p1 = "*")), "empty")
})

test_that("gaps, internal stops and stray symbols are rejected", {
    expect_error(embed_proteins(c(p1 = "AC-DE")), "model-incompatible")
    expect_error(embed_proteins(c(p1 = "AC DE")))
    expect_error(embed_proteins(c(p1 = "AC*DE")), "model-incompatible")
    expect_error(embed_proteins(c(p1 = "ACJDE")), "model-incompatible")
})

test_that("registered TM-Vec 2 and Lobster models have expected metadata", {
    models <- known_models()
    expect_identical(
        names(models),
        c("tmvec2", "lobster-24m", "lobster-150m")
    )
    expect_equal(models$tmvec2$training_max_length, 512)
    expect_equal(models[["lobster-24m"]]$training_max_length, 512)
    expect_equal(models[["lobster-150m"]]$training_max_length, 512)
    expect_identical(
        models$tmvec2$backbone_revision,
        models[["lobster-24m"]]$backbone_revision
    )
    expect_true(all(nzchar(vapply(models, function(m) m$license, character(1)))))
    expect_true(all(vapply(
        models, function(m) is.null(m$context_max_length),
        logical(1)
    )))
})

test_that("batch_size is validated before model loading", {
    seqs <- c(p1 = "ACDE")
    expect_error(embed_proteins(seqs, batch_size = 0), "batch_size")
    expect_error(embed_proteins(seqs, batch_size = c(4, 8)), "batch_size")
    expect_error(embed_proteins(seqs, batch_size = NA), "batch_size")
    for (bad in list(1.5, 2^31, TRUE, "2", NULL)) {
        expect_error(embed_proteins(seqs, batch_size = bad), "batch_size")
    }
    for (bad in list(3, NA_character_, character(), c("tmvec", "tmvec2"))) {
        expect_error(embed_proteins(seqs, model = bad), "model")
    }
})

test_that("an unregistered model is rejected before Python starts", {
    seqs <- c(p1 = "ACDE")
    expect_error(
        embed_proteins(seqs, model = "esm2-8m"),
        "Unknown model"
    )
    expect_error(
        embed_proteins(seqs, model = "tmvec"),
        "Unknown model"
    )
    expect_error(embed_proteins(seqs, model = "tmvec-300"), "tmvec2, lobster-24m")
})
