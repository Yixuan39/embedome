test_that("SummarizedExperiment flows end-to-end through embedome", {
    skip_if_not_installed("SummarizedExperiment")

    data("simulate_cog", package = "embedome", envir = environment())
    sub_ids <- names(simulate_cog$proteins)[1:16]
    aa_sub <- simulate_cog$proteins[sub_ids]
    Z_true <- unname(S4Vectors::mcols(aa_sub)$embedding)
    Z_true <- Z_true / sqrt(rowSums(Z_true^2))
    seqs_chr <- as.character(aa_sub)
    # Inject a duplicate sequence to verify SE deduplication during embedding
    seqs_chr[[2L]] <- paste0(seqs_chr[[1L]], "*")
    Z_mock <- Z_true
    Z_mock[2L, ] <- Z_mock[1L, ]

    counts_ps <- t(simulate_cog$counts[1:6, sub_ids])
    se_in <- SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = counts_ps),
        rowData = S4Vectors::DataFrame(
            gene = simulate_cog$annotation$gene[1:16],
            aa_seq = unname(seqs_chr),
            row.names = sub_ids
        ),
        colData = S4Vectors::DataFrame(
            group = simulate_cog$samples$group[1:6],
            row.names = colnames(counts_ps)
        ),
        metadata = list(study = "cog_demo")
    )

    seen_n <- NA_integer_
    testthat::with_mocked_bindings(
        .check_platform = function() NULL,
        .embed_python_binary = function() "/mock/python",
        .invoke_embed_python = function(py, args, progress) {
            req_idx <- match("--request", args)
            req <- jsonlite::fromJSON(
                gsub("^['\"]|['\"]$", "", args[[req_idx + 1L]]),
                simplifyVector = FALSE
            )
            seen_n <<- length(req$seqs)
            u_seqs <- unlist(req$seqs)
            clean_all <- sub("\\*$", "", unname(seqs_chr))
            Z_u <- Z_mock[match(u_seqs, clean_all), , drop = FALSE]
            out_path <- gsub(
                "^['\"]|['\"]$", "", args[[match("--output", args) + 1L]]
            )
            meta_path <- gsub(
                "^['\"]|['\"]$", "", args[[match("--meta", args) + 1L]]
            )
            writeBin(as.numeric(Z_u), out_path, size = 8L, endian = "little")
            writeLines(
                jsonlite::toJSON(
                    list(
                        ok = TRUE, nrow = nrow(Z_u), ncol = ncol(Z_u),
                        warnings = list()
                    ),
                    auto_unbox = TRUE
                ),
                meta_path
            )
            list(status = 0L, log = "")
        },
        {
            se_emb <- embed_proteins(
                se_in, model = "tmvec2", device = "cpu", batch_size = 8L,
                progress = FALSE, seq_col = "aa_seq"
            )
        }
    )

    expect_s4_class(se_emb, "SummarizedExperiment")
    expect_equal(seen_n, length(unique(sub("\\*$", "", seqs_chr))))
    expect_identical(SummarizedExperiment::rowData(se_emb)$gene,
        simulate_cog$annotation$gene[1:16])
    expect_identical(S4Vectors::metadata(se_emb)$study, "cog_demo")
    expect_identical(S4Vectors::metadata(se_emb)$embedome$model, "tmvec2")
    expect_identical(S4Vectors::metadata(se_emb)$embedome$seq_col, "aa_seq")

    # Build equivalent AAStringSet reference to verify bit-exact parity
    aa_ref <- Biostrings::AAStringSet(sub("\\*$", "", seqs_chr))
    S4Vectors::mcols(aa_ref)$embedding <-
        SummarizedExperiment::rowData(se_emb)$embedding
    S4Vectors::metadata(aa_ref) <- S4Vectors::metadata(se_emb)$embedome

    # 1. sample_mmd(se) matches sample_mmd(t(counts), aa_ref)
    D_se <- sample_mmd(se_emb)
    D_aa <- sample_mmd(t(counts_ps), aa_ref)
    expect_equal(D_se, D_aa)

    # 2. protein_similarity(se) finds metadata$embedome$seq_col ("aa_seq") and
    # matches protein_similarity(aa_ref) identically
    S_se <- protein_similarity(se_emb, progress = FALSE)
    S_aa <- protein_similarity(aa_ref, progress = FALSE)
    expect_identical(S_se, S_aa)

    # 3. bin_proteins(S_se) + bin_glom(se_emb, bins)
    set.seed(1)
    bins <- bin_proteins(S_se)
    se_bins <- bin_glom(se_emb, bins)
    expect_s4_class(se_bins, "SummarizedExperiment")
    expect_equal(
        sum(SummarizedExperiment::assay(se_bins)),
        sum(SummarizedExperiment::assay(se_emb))
    )

    # 4. Row subsetting `se_emb[idx, ]` keeps rowData$embedding aligned
    se_sub <- se_emb[c(4L, 1L, 7L, 10L), ]
    expect_identical(
        protein_similarity(se_sub, progress = FALSE),
        protein_similarity(aa_ref[c(4L, 1L, 7L, 10L)], progress = FALSE)
    )

    # 5. plot_embedding_qc(se) and plot_tsne(se) work directly on SE
    if (requireNamespace("ggplot2", quietly = TRUE)) {
        p_qc_se <- plot_embedding_qc(se_emb)
        p_qc_aa <- plot_embedding_qc(aa_ref)
        expect_equal(p_qc_se$data, p_qc_aa$data)

        # SE carrying only rowData$embedding (without sequences) still plots QC
        se_noseq <- SummarizedExperiment::SummarizedExperiment(
            assays = list(counts = counts_ps),
            rowData = S4Vectors::DataFrame(
                embedding = I(SummarizedExperiment::rowData(se_emb)$embedding),
                row.names = sub_ids
            )
        )
        rd_ns <- SummarizedExperiment::rowData(se_noseq)
        rd_ns$embedding <- SummarizedExperiment::rowData(se_emb)$embedding
        SummarizedExperiment::rowData(se_noseq) <- rd_ns
        p_ns <- plot_embedding_qc(se_noseq)
        expect_true(all(is.na(p_ns$data$length)))
        expect_equal(p_ns$data$nn_sim, p_qc_aa$data$nn_sim)
    }
    if (requireNamespace("ggplot2", quietly = TRUE) &&
        requireNamespace("Rtsne", quietly = TRUE)) {
        set.seed(7)
        p_ts_se <- plot_tsne(se_emb)
        set.seed(7)
        p_ts_aa <- plot_tsne(aa_ref)
        expect_equal(p_ts_se$data, p_ts_aa$data)
    }

    # 6. Sequence-LM warning propagates from metadata(se)$embedome$head
    se_lob <- se_emb
    md_lob <- S4Vectors::metadata(se_lob)
    md_lob$embedome$model <- "lobster-24m"
    md_lob$embedome$head <- "lobster"
    S4Vectors::metadata(se_lob) <- md_lob
    expect_warning(
        protein_similarity(se_lob, min_bitscore = -Inf), "lobster-24m"
    )
    if (requireNamespace("ggplot2", quietly = TRUE)) {
        expect_warning(plot_embedding_qc(se_lob), "lobster-24m")
    }

    # 7. Validation errors on malformed SE inputs
    expect_error(embed_proteins(se_in), "Column `sequence` not found")
    expect_error(embed_proteins(se_in, seq_col = ""), "seq_col")
    expect_error(embed_proteins(se_in, seq_col = c("a", "b")), "seq_col")
    se_unnamed <- se_in
    rownames(se_unnamed) <- NULL
    expect_error(
        embed_proteins(se_unnamed, seq_col = "aa_seq"),
        "Protein names must be unique"
    )
})
