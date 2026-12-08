test_that("simulate_cog is symmetric, aligned and matches its two-COG design", {
    data("simulate_cog", package = "embedome", envir = environment())
    x <- simulate_cog
    ids <- names(x$proteins)
    expect_length(ids, 120L)
    expect_identical(x$annotation$protein, ids)
    expect_identical(nrow(S4Vectors::mcols(x$proteins)$embedding), length(ids))
    expect_identical(colnames(x$counts), ids)
    expect_identical(rownames(x$counts), x$samples$sample)
    expect_type(x$counts, "integer")
    expect_identical(colnames(x$lfq), ids)
    expect_identical(rownames(x$lfq), x$samples$sample)
    expect_type(x$lfq, "double")
    expect_true(all(is.finite(x$lfq) & x$lfq >= 0))
    expect_identical(S4Vectors::metadata(x$proteins)$model, "tmvec2")
    expect_identical(x$provenance$model, "embed_proteins(model = 'tmvec2')")

    grpe <- x$annotation[x$annotation$role == "GrpE", ]
    tpia <- x$annotation[x$annotation$role == "TpiA", ]
    expect_equal(nrow(grpe), 10L)
    expect_equal(nrow(tpia), 10L)
    expect_setequal(grpe$enriched_in, x$samples$sample[x$samples$group == "A"])
    expect_setequal(tpia$enriched_in, x$samples$sample[x$samples$group == "B"])
    expect_false(anyDuplicated(grpe$mmseqs30) > 0)
    expect_false(anyDuplicated(tpia$mmseqs30) > 0)
    expect_length(intersect(grpe$mmseqs30, tpia$mmseqs30), 0L)

    # Each spiked protein is counted only in its own assigned sample
    spiked <- rbind(grpe, tpia)
    own <- outer(x$samples$spiked_protein, spiked$protein, "==")
    expect_true(all(x$counts[, spiked$protein][!own] == 0L))
    expect_true(all(x$counts[, spiked$protein][own] > 0L))
})
