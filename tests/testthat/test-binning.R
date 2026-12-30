set.seed(0)

base <- rbind(c(1, 0, 0), c(0, 1, 0), c(0, 0, 1))
Z <- do.call(rbind, lapply(1:3, function(k) {
    matrix(base[k, ], 5, 3, byrow = TRUE) + matrix(rnorm(15, 0, 0.03), 5, 3)
}))
Z <- Z / sqrt(rowSums(Z^2))
rownames(Z) <- paste0("p", 1:15)
family <- rep(1:3, each = 5)
S <- cosine_graph(Z, 0.5)

test_that("bin_proteins returns clusters, membership, medoids, resolution, graph", {
    out <- bin_proteins(S)
    expect_named(out, c(
        "clusters", "membership", "representatives", "resolution", "graph"
    ))
    expect_equal(out$resolution, 0.05)
    expect_named(out$graph, c(
        "proteins", "edges", "isolated", "components", "largest_component"
    ))
    expect_false(is.unsorted(rev(lengths(out$clusters))))
    expect_equal(unname(lengths(out$clusters)), c(5L, 5L, 5L))
    for (fam in 1:3) {
        expect_length(unique(out$membership[family == fam]), 1L)
    }
})

test_that("every protein appears in exactly one bin", {
    set.seed(5)
    W <- unit(matrix(rnorm(80 * 6), 80, 6))
    rownames(W) <- paste0("q", 1:80)
    for (t in c(0.3, 0.6, 0.9)) {
        out <- bin_proteins(cosine_graph(W, t))
        members <- unlist(out$clusters, use.names = FALSE)
        expect_setequal(members, rownames(W))
        expect_false(anyDuplicated(members) > 0)
        expect_identical(names(out$membership), rownames(W))
        expect_identical(
            out$membership,
            stats::setNames(
                rep(names(out$clusters), lengths(out$clusters)), members
            )[rownames(W)]
        )
    }
})

test_that("isolated proteins stay separate singleton bins", {
    W <- unit(rbind(
        a1 = c(1, 0, 0), a2 = c(0.99, 0.14, 0), b = c(0, 1, 0), c = c(0, 0, 1)
    ))
    out <- bin_proteins(cosine_graph(W, 0.9))
    expect_setequal(
        lapply(out$clusters, sort),
        list(c("a1", "a2"), "b", "c")
    )
    expect_equal(out$graph[["edges"]], 1)
    expect_equal(out$graph[["isolated"]], 2)
    expect_equal(out$graph[["components"]], 3)
})

test_that("a single protein, empty candidate graph, or diagonal gives singletons", {
    x <- as_proteins(matrix(1, 1, 1, dimnames = list("a", NULL)))
    S1 <- protein_similarity(x, max_evalue = Inf)
    expect_s4_class(S1, "dsCMatrix")
    expect_equal(S1[1, 1], 1)
    expect_equal(protein_similarity(x), S1)
    expect_equal(unname(bin_proteins(S1)$graph["edges"]), 0)

    # Multi-protein catalog with zero pairs passing min_sim
    x_orth <- as_proteins(rbind(a = c(1, 0, 0), b = c(0, 1, 0), c = c(0, 0, 1)))
    S0 <- protein_similarity(x_orth, max_evalue = Inf)
    expect_s4_class(S0, "dsCMatrix")
    expect_equal(as.matrix(S0), diag(3), ignore_attr = TRUE)
    expect_identical(dimnames(S0), list(c("a", "b", "c"), c("a", "b", "c")))
    b0 <- bin_proteins(S0)
    expect_equal(b0$graph[["edges"]], 0L)
    expect_equal(b0$graph[["isolated"]], 3L)

    diagonal <- Matrix::Diagonal(2L)
    dimnames(diagonal) <- list(c("a", "b"), c("a", "b"))
    expect_equal(bin_proteins(diagonal)$clusters, list(bin1 = "a", bin2 = "b"))
})

test_that("bins never span disconnected components", {
    set.seed(3)
    centres <- unit(rbind(
        c(1, 0.3, 0, 0), c(1, -0.3, 0, 0), c(0, 0, 1, 0.3), c(0, 0, 1, -0.3)
    ))
    W <- unit(centres[rep(1:4, each = 6), ] + matrix(rnorm(96, 0, 0.02), 24))
    rownames(W) <- paste0("q", 1:24)
    side <- rep(1:2, each = 12)
    G <- cosine_graph(W, 0.5)
    for (resolution in c(0.001, 0.05, 0.5, 0.9)) {
        out <- bin_proteins(G, resolution = resolution)
        expect_equal(out$graph[["components"]], 2)
        for (members in out$clusters) {
            expect_length(unique(side[match(members, rownames(W))]), 1L)
        }
    }
})

test_that("two groups merge only above the resolution", {
    set.seed(1)
    W <- unit(rbind(
        matrix(rep(c(1, 0, 0), 8), 8, byrow = TRUE),
        matrix(rep(c(0.6, 0.8, 0), 8), 8, byrow = TRUE)
    ) + matrix(rnorm(48, 0, 0.02), 16))
    rownames(W) <- paste0("q", 1:16)
    G <- cosine_graph(W, 0.5)
    count <- function(resolution) length(bin_proteins(G, resolution)$clusters)
    expect_equal(count(0.5), 1)
    expect_equal(count(0.7), 2)
})

test_that("clustering is reproducible under set.seed()", {
    set.seed(6)
    W <- unit(matrix(rnorm(120 * 5), 120, 5))
    rownames(W) <- paste0("q", 1:120)
    G <- cosine_graph(W, 0.4)
    set.seed(1)
    a <- bin_proteins(G)
    set.seed(1)
    expect_identical(bin_proteins(G), a)
})

test_that("representatives are members and within-bin medoids", {
    set.seed(7)
    W <- unit(matrix(rnorm(60 * 4), 60, 4))
    rownames(W) <- paste0("q", 1:60)
    G <- cosine_graph(W, 0.6)
    out <- bin_proteins(G)
    expect_named(out$representatives, names(out$clusters))
    for (bin in names(out$clusters)) {
        members <- out$clusters[[bin]]
        expect_true(out$representatives[[bin]] %in% members)
        expect_equal(
            out$representatives[[bin]],
            members[which.max(colSums(G[members, members, drop = FALSE]))]
        )
    }
})

test_that("protein_similarity applies min_sim, length ratio, and SNN weights", {
    set.seed(14)
    W <- matrix(rnorm(30 * 4), 30, 4, dimnames = list(paste0("p", 1:30), NULL))
    W <- W / sqrt(rowSums(W^2))
    cosine <- tcrossprod(W)
    off <- upper.tri(cosine)

    # With k_snn = NULL and min_sim = 0, matches clipped positive cosine
    G_raw <- suppressMessages(
        protein_similarity(as_proteins(W), min_sim = 0, k_snn = NULL,
            progress = FALSE)
    )
    expect_s4_class(G_raw, "dsCMatrix")
    expect_true(Matrix::isSymmetric(G_raw))
    expect_identical(dimnames(G_raw), list(rownames(W), rownames(W)))
    expect_equal(unname(Matrix::diag(G_raw)), rep(1, 30))
    expect_equal(as.matrix(G_raw)[off], pmax(cosine[off], 0))

    # min_length_ratio cuts mismatched sequence lengths
    seqs_lr <- c(a = strrep("MKTAY", 10), b = strrep("MKTAY", 9),
        c = strrep("MKTAY", 2))
    W_lr <- rbind(a = c(1, 0), b = c(0.98, 0.2), c = c(0.98, -0.2))
    G_lr <- protein_similarity(as_proteins(W_lr, seqs_lr),
        min_length_ratio = 0.5, max_evalue = Inf)
    expect_gt(G_lr["a", "b"], 0)
    expect_equal(G_lr["a", "c"], 0)

    # Full-graph TOM (k_snn = Inf) preserves large cliques without top-k
    # shattering while still damping sparse cross-cluster bridges
    W_two <- unit(rbind(
        matrix(rep(c(1, 0, 0), 8), 8, byrow = TRUE) +
            matrix(rnorm(24, 0, 0.01), 8, 3),
        matrix(rep(c(0, 1, 0), 8), 8, byrow = TRUE) +
            matrix(rnorm(24, 0, 0.01), 8, 3)
    ))
    W_two[8:9, ] <- unit(rbind(c(0.75, 0.65, 0), c(0.65, 0.75, 0)))
    rownames(W_two) <- paste0("u", 1:16)
    G_cos <- protein_similarity(as_proteins(W_two), min_sim = 0.7,
        k_snn = NULL, max_evalue = Inf)
    G_tom <- protein_similarity(as_proteins(W_two), min_sim = 0.7,
        k_snn = Inf, max_evalue = Inf)
    G_snn <- protein_similarity(as_proteins(W_two), min_sim = 0.7,
        k_snn = 3L, max_evalue = Inf)
    expect_lt(G_tom["u8", "u9"], G_cos["u8", "u9"])
    expect_equal(G_tom["u1", "u2"], G_cos["u1", "u2"])
    # G_tom keeps all 28 intra-clique edges of the 8-member clique, whereas
    # finite k_snn = 3 truncates each node's neighbourhood
    expect_equal(sum(G_tom[1:7, 1:7] > 0), 49L)
    expect_lt(sum(G_snn[1:7, 1:7] > 0), 49L)

    # Full-graph TOM (k_snn = Inf) keeps a 120-member homologous family as a
    # single CPM bin instead of shattering it at finite k_snn
    set.seed(15)
    W_fam <- unit(
        matrix(rep(c(1, 0, 0), 120), 120, byrow = TRUE) +
            matrix(rnorm(360, 0, 0.04), 120, 3)
    )
    rownames(W_fam) <- paste0("f", seq_len(120))
    S_fam_inf <- protein_similarity(as_proteins(W_fam), min_sim = 0.5,
        k_snn = Inf, max_evalue = Inf)
    set.seed(1)
    b_fam_inf <- bin_proteins(S_fam_inf, resolution = 0.05)
    expect_length(b_fam_inf$clusters, 1L)
    expect_equal(length(b_fam_inf$clusters[[1]]), 120L)

    # rows are normalised, with similarity clipped at 1
    rounded <- rbind(a = c(1 + 1e-7, 0), b = c(3, 0), c = c(-1, 0))
    G_rounded <- suppressMessages(
        protein_similarity(as_proteins(rounded), progress = FALSE)
    )
    expect_equal(unname(as.matrix(G_rounded)),
        rbind(c(1, 1, 0), c(1, 1, 0), c(0, 0, 1)))

    expect_error(protein_similarity(W), "AAStringSet")
    expect_error(protein_similarity(as_proteins(unname(W))), "names")
    expect_error(protein_similarity(as_proteins(rbind(W[1:3, ], dead = 0))),
        "zero or non-finite norm, e.g. dead")
    for (bad in list(1L, "serial", NULL, NA)) {
        expect_error(protein_similarity(as_proteins(W), BPPARAM = bad),
            "BPPARAM")
    }
    for (bad in list(-0.1, 1.1, Inf, NaN, NA, c(0.3, 0.5), "0.5")) {
        expect_error(protein_similarity(as_proteins(W), min_sim = bad),
            "min_sim")
        expect_error(protein_similarity(as_proteins(W), min_length_ratio = bad),
            "min_length_ratio")
        expect_error(protein_similarity(as_proteins(W), min_coverage = bad),
            "min_coverage")
    }
    for (bad in list(0, -1, 1.5, -Inf, NaN, NA, c(5, 10), "10")) {
        expect_error(protein_similarity(as_proteins(W), k_snn = bad), "k_snn")
    }
    for (bad in list(-1, 0, NA, c(1e-3, 1), "1e-3")) {
        expect_error(protein_similarity(as_proteins(W), max_evalue = bad),
            "max_evalue")
    }
})

test_that("E-values match BLAST's bit scores", {
    aa <- Biostrings::AAStringSet(c(
        long = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKAL",
        short = "GGKTAYIAKQRQISFVKAHFSRQLEERLGLIEVQAPWLSRVGDGTQ"))
    E <- embedome:::.evalue(rbind(1:2), aa)
    w <- Biostrings::width(aa)
    bits <- -log2(E / (min(w) * sum(w)))
    # blastp -comp_based_stats 0 on this pair: raw score 205, 83.6 bits
    expect_equal(bits, 83.6, tolerance = 0.05 / 83.6)
})

test_that("E-values do not overflow on a large protein set", {
    motif <- "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKAL"
    a <- substr(strrep(motif, 20), 1, 1000)
    aa <- Biostrings::AAStringSet(c(a = a, b = a,
        filler = strrep("A", 3e6)))
    E <- embedome:::.evalue(rbind(1:2), aa)
    expect_false(is.na(E))
    expect_lt(E, 1e-100)
})

test_that("the E-value gate cuts similar embeddings of unrelated sequences", {
    W <- rbind(a = c(1, 0), b = c(0.95, 0.05), c = c(0.9, 0.1), d = c(0, 1))
    seqs <- c(a = "MKTAYIAKQRQISFVKSHFSRQ", b = "MKTAYIAKQRQISFVKSHFSRA",
        c = "WWGGPPCCWWGGPPCCWWGG", d = "WWWWWWWWWWWWWWWWWWWW")
    x <- as_proteins(W, seqs)
    plain <- protein_similarity(x, k_snn = NULL, max_evalue = Inf)
    gated <- suppressMessages(protein_similarity(x, k_snn = NULL,
        progress = FALSE))
    ab <- c("a", "b")
    expect_equal(as.matrix(gated[ab, ab]), as.matrix(plain[ab, ab]))
    expect_gt(plain["a", "c"], 0)
    expect_equal(gated[ab, "c"], c(a = 0, b = 0))
    lenient <- suppressMessages(protein_similarity(x, k_snn = NULL,
        max_evalue = 1e6, min_coverage = 0, progress = FALSE))
    expect_gt(lenient["a", "c"], 0)
    expect_true(Matrix::isSymmetric(gated))

    # only pairs passing min_sim and min_length_ratio are aligned
    aligned <- 0L
    testthat::local_mocked_bindings(.evalue = function(ij, ...) {
        aligned <<- aligned + nrow(ij)
        rep(0, nrow(ij))
    })
    expect_equal(suppressMessages(protein_similarity(x, k_snn = NULL,
        min_coverage = 0, progress = FALSE)), plain)
    expect_equal(aligned, sum(Matrix::triu(plain, k = 1L) > 0))
})

test_that("min_coverage cuts short-domain bridges while keeping truncations", {
    anchor <- "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEV" # 32 aa shared anchor
    body_a <- paste0(
        "ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY",
        "HIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWYACDEFG",
        "MNPQRSTVWYACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY"
    ) # 170 aa distinct body A
    body_b <- paste0(
        "WWPPGGCCWWPPGGCCWWPPGGCCWWPPGGCCWWPPGGCCWWPPGGCCWWPPGGCCWWPP",
        "GGCCWWPPGGCCWWPPGGCCWWPPGGCCWWPPGGCCWWPPGGCCWWPPGGCCWWPPGGCC",
        "WWPPGGCCWWPPGGCCWWPPGGCCWWPPGGCCWWPPGGCCWWPPGGCCWW"
    ) # 170 aa distinct body B
    seqs <- c(
        nterm_slh = paste0(anchor, body_a), # 202 aa (N-term anchor + body A)
        cterm_slh = paste0(body_b, anchor), # 202 aa (body B + C-term anchor)
        trunc_a = substr(body_a, 1L, 140L)  # 140 aa 5'-truncated body A
    )
    W <- unit(rbind(
        nterm_slh = c(1, 0), cterm_slh = c(0.95, 0.05), trunc_a = c(0.95, -0.05)
    ))
    x <- as_proteins(W, seqs)

    # Without coverage gate, the 32-aa (~16%) shared anchor bridges A and B
    S_nocov <- suppressMessages(
        protein_similarity(x, min_coverage = 0, k_snn = NULL, progress = FALSE)
    )
    expect_gt(S_nocov["nterm_slh", "cterm_slh"], 0)
    expect_gt(S_nocov["nterm_slh", "trunc_a"], 0)

    # Default min_coverage = 0.25 cuts the ~16% anchor bridge while keeping the
    # ~69% 5'-truncated homolog, and runs in a single alignment pass without
    # mutating the caller's BPPARAM or printing when progress = FALSE
    bp_custom <- BiocParallel::SerialParam(progressbar = TRUE)
    expect_silent(
        S_def <- protein_similarity(
            x, BPPARAM = bp_custom, k_snn = NULL, progress = FALSE
        )
    )
    expect_true(BiocParallel::bpprogressbar(bp_custom))
    expect_equal(S_def["nterm_slh", "cterm_slh"], 0)
    expect_gt(S_def["nterm_slh", "trunc_a"], 0)
    expect_message(
        protein_similarity(x, k_snn = NULL, progress = TRUE),
        "Aligning "
    )
})

test_that("parallel and serial E-value gates agree and multi-pair matches single", {
    set.seed(2)
    W <- matrix(rnorm(12 * 3), 12, 3, dimnames = list(paste0("p", 1:12), NULL))
    seqs <- vapply(1:12, function(i) {
        paste(sample(Biostrings::AA_STANDARD, 30 + 2 * i, TRUE), collapse = "")
    }, "")
    names(seqs) <- rownames(W)
    x <- as_proteins(abs(W), seqs)
    bp <- if (.Platform$OS.type == "windows") {
        BiocParallel::SnowParam(2L)
    } else {
        BiocParallel::MulticoreParam(2L)
    }
    expect_identical(
        suppressMessages(protein_similarity(x, max_evalue = 10, BPPARAM = bp,
            progress = FALSE)),
        suppressMessages(protein_similarity(x, max_evalue = 10,
            progress = FALSE))
    )

    # Multi-pair .evalue matches single-pair calls identically
    aa <- Biostrings::AAStringSet(seqs)
    expect_identical(
        .evalue(rbind(c(1L, 2L), c(3L, 4L)), aa),
        c(.evalue(rbind(c(1L, 2L)), aa), .evalue(rbind(c(3L, 4L)), aa))
    )

    # Large finite k_snn does not overflow step arithmetic
    expect_no_warning(suppressMessages(
        protein_similarity(x[1:4], max_evalue = 10, k_snn = 536870912L,
            progress = FALSE)
    ))
})

test_that("finite k_snn progressive alignment matches full alignment", {
    set.seed(19)
    n <- 24L
    W <- unit(matrix(abs(rnorm(n * 3)), n, 3,
        dimnames = list(paste0("p", seq_len(n)), NULL)))
    # Inject exact cosine ties to exercise tie-breaking order
    W[2, ] <- W[1, ]
    W[6, ] <- W[5, ]
    seqs <- vapply(seq_len(n), function(i) {
        if (i %% 3 == 0) {
            paste(sample(Biostrings::AA_STANDARD, 40, TRUE), collapse = "")
        } else {
            paste0("MKTAYIAKQRQISFVKSHFSRQLEERLGL",
                paste(sample(Biostrings::AA_STANDARD, 12, TRUE), collapse = ""))
        }
    }, "")
    names(seqs) <- rownames(W)
    x <- as_proteins(W, seqs)
    cand_all <- .candidate_pairs(.embeddings(x), nchar(seqs), 0.5, 0.5)
    aa <- Biostrings::AAStringSet(seqs)
    keep <- suppressMessages(
        .alignment_pass(
            cbind(cand_all$i, cand_all$j), aa, 0.05, 0.4,
            BiocParallel::SerialParam()
        )
    )
    for (k in c(1L, 3L, 5L, 10L)) {
        S_ref <- .snn_graph(
            cand_all$i[keep], cand_all$j[keep], cand_all$s[keep],
            n, rownames(W), k
        )
        S_opt <- suppressMessages(
            protein_similarity(x, min_sim = 0.5, max_evalue = 0.05,
                min_coverage = 0.4, k_snn = k, progress = FALSE)
        )
        expect_identical(S_opt, S_ref)
    }
})

test_that("bin_glom sums members and conserves totals", {
    out <- bin_proteins(S)
    set.seed(4)
    counts <- matrix(rpois(4 * 15, 20), 4, 15,
        dimnames = list(paste0("s", 1:4), sample(rownames(Z)))
    )
    agg <- bin_glom(counts, out)
    expect_equal(rowSums(agg), rowSums(counts))
    expect_identical(colnames(agg), names(out$clusters))
    for (bin in colnames(agg)) {
        expect_equal(
            agg[, bin], rowSums(counts[, out$clusters[[bin]], drop = FALSE])
        )
    }
    sparse <- bin_glom(Matrix::Matrix(counts, sparse = TRUE), out)
    expect_s4_class(sparse, "sparseMatrix")
    expect_equal(as.matrix(sparse), agg)
    part <- bin_glom(counts[, out$clusters$bin2], out)
    expect_identical(colnames(part), "bin2")
    expect_error(bin_glom(counts = cbind(counts, extra = 1), bins = out),
        "in no bin")
    expect_error(bin_glom(counts, list(clusters = 1)), "bin_proteins")
    lsparse <- Matrix::Matrix(counts > 0, sparse = TRUE)
    expect_error(bin_glom(lsparse, out), "numeric")
    expect_error(bin_glom(counts - 100, out), "non-negative")
    bad_inf <- counts
    bad_inf[1, 1] <- Inf
    expect_error(bin_glom(bad_inf, out), "Inf or NaN")

    # LFQ intensity matrices with NA for undetected proteins sum observed
    # members linearly while keeping wholly undetected sample-bin cells as NA
    lfq <- counts * 1e6
    lfq[1, out$clusters$bin1[-1]] <- NA_real_
    lfq[2, out$clusters$bin1] <- NA_real_
    agg_lfq <- bin_glom(lfq, out)
    expect_equal(agg_lfq[1, "bin1"], lfq[1, out$clusters$bin1[1]])
    expect_true(is.na(agg_lfq[2, "bin1"]))
    expect_equal(rowSums(agg_lfq, na.rm = TRUE), rowSums(lfq, na.rm = TRUE))

    lfq_sp_dense <- lfq
    lfq_sp_dense[3, ] <- 0
    lfq_sp_dense[3, out$clusters$bin2[1]] <- NA_real_
    lfq_sp <- methods::as(
        Matrix::Matrix(lfq_sp_dense, sparse = TRUE), "CsparseMatrix"
    )
    agg_lfq_sp <- bin_glom(lfq_sp, out)
    expect_s4_class(agg_lfq_sp, "sparseMatrix")
    expect_equal(as.matrix(agg_lfq_sp), bin_glom(lfq_sp_dense, out))
    lfq_triplet <- methods::as(lfq_sp, "TsparseMatrix")
    expect_equal(
        as.matrix(bin_glom(lfq_triplet, out)), bin_glom(lfq_sp_dense, out)
    )

    if (requireNamespace("SummarizedExperiment", quietly = TRUE)) {
        se <- SummarizedExperiment::SummarizedExperiment(
            assays = list(log_dummy = t(counts) - 5, counts = t(counts)),
            colData = S4Vectors::DataFrame(group = c("A", "A", "B", "B"),
                row.names = rownames(counts)),
            metadata = list(study = "demo")
        )
        se_bin <- bin_glom(se, out, assay.type = "counts")
        expect_s4_class(se_bin, "SummarizedExperiment")
        expect_equal(SummarizedExperiment::assay(se_bin, "counts"), t(agg))
        expect_identical(SummarizedExperiment::colData(se_bin)$group,
            c("A", "A", "B", "B"))
        expect_identical(S4Vectors::metadata(se_bin), list(study = "demo"))
        expect_identical(
            SummarizedExperiment::rowData(se_bin)$representative,
            unname(out$representatives[rownames(se_bin)])
        )
        expect_identical(
            SummarizedExperiment::rowData(se_bin)$n_proteins,
            as.integer(lengths(out$clusters[rownames(se_bin)]))
        )
        expect_identical(
            SummarizedExperiment::rowData(se_bin)$bin_size,
            as.integer(lengths(out$clusters[rownames(se_bin)]))
        )

        # Subsetted SE distinguishes n_proteins present vs full bin_size
        se_sub <- se[out$clusters$bin1[1:2], ]
        se_sub_bin <- bin_glom(se_sub, out, assay.type = "counts")
        expect_identical(SummarizedExperiment::rowData(se_sub_bin)$n_proteins, 2L)
        expect_identical(
            SummarizedExperiment::rowData(se_sub_bin)$bin_size,
            length(out$clusters$bin1)
        )
    }
})

test_that("invalid resolution and similarity matrices are rejected", {
    for (bad in list(0, -0.1, c(0.1, 0.2), Inf, NA, "0.1")) {
        expect_error(bin_proteins(S, resolution = bad))
    }
    bad <- S
    bad[1, 2] <- 0.3
    expect_error(bin_proteins(bad), "symmetric")
    expect_error(bin_proteins(S[, -1]), "symmetric")
    bad <- S
    bad[1, 2] <- bad[2, 1] <- NA
    expect_error(bin_proteins(bad), "symmetric")
    expect_error(bin_proteins(2 * S), "\\[0, 1\\]")
    expect_error(bin_proteins(-S), "\\[0, 1\\]")
    expect_error(bin_proteins(unname(S)), "names")

    # Duplicate triplets in dgTMatrix summing above 1 are rejected, and valid
    # duplicate triplets collapse without injecting parallel edges
    T_over <- methods::new("dgTMatrix",
        i = c(0L, 0L, 1L, 1L, 0L, 1L, 2L), j = c(1L, 1L, 0L, 0L, 0L, 1L, 2L),
        x = c(0.6, 0.6, 0.6, 0.6, 1, 1, 1), Dim = c(3L, 3L),
        Dimnames = list(c("p1", "p2", "p3"), c("p1", "p2", "p3")))
    expect_error(bin_proteins(T_over), "\\[0, 1\\]")
    T_ok <- methods::new("dgTMatrix",
        i = c(0L, 0L, 1L, 1L, 0L, 1L, 2L), j = c(1L, 1L, 0L, 0L, 0L, 1L, 2L),
        x = c(0.4, 0.4, 0.4, 0.4, 1, 1, 1), Dim = c(3L, 3L),
        Dimnames = list(c("p1", "p2", "p3"), c("p1", "p2", "p3")))
    expect_identical(bin_proteins(T_ok)$graph[["edges"]], 1L)

    # dgCMatrix with missing colnames is rejected
    G_nullcol <- methods::as(Matrix::Matrix(diag(2), sparse = TRUE), "generalMatrix")
    dimnames(G_nullcol) <- list(c("p1", "p2"), NULL)
    expect_error(bin_proteins(G_nullcol), "identical row and column")
})

test_that("protein_similarity aligns U and O as X and rejects a gapped x", {
    seqs <- c(a = "MKTAYIAKQRQISFVKSHFSRQULEERLGL",
        b = "MKTAYIAKQRQISFVKSHFSRQOLEERLGL",
        c = "MKTAYIAKQRQISFVKSHFSRQXLEERLGL")
    x <- as_proteins(unit(rbind(a = c(1, 0), b = c(0.9, 0.1), c = c(0.8, 0.2))),
        seqs)
    S_uo <- suppressMessages(protein_similarity(x, progress = FALSE))
    expect_true(all(as.matrix(S_uo) > 0))
    gapped <- as_proteins(unit(rbind(a = c(1, 0), b = c(0.9, 0.1))),
        c(a = "MKTAY-IAKQ", b = "MKTAYIAKQ"))
    expect_error(suppressMessages(protein_similarity(gapped)),
        "model-incompatible")

    esm_x <- as_proteins(unit(rbind(a = c(1, 0), b = c(0.9, 0.1))))
    S4Vectors::metadata(esm_x) <- list(model = "esm2-8m", head = "esm2")
    expect_warning(protein_similarity(esm_x, max_evalue = Inf), "esm2-8m")
})

test_that("min_sim = 1, finite k_snn tie-breaking, and non-unit diagonal medoids are exact", {
    # min_sim = 1 retains identical (1, 1) unit vectors despite 1 - 1.1e-16 dot
    # product while rejecting genuinely distinct near-1 vectors
    W_one <- rbind(
        a = c(1, 1),
        b = c(1, 1),
        c = c(1, 0),
        d = c(1, 1e-8)
    )
    S_one <- protein_similarity(
        as_proteins(W_one), min_sim = 1, k_snn = NULL, max_evalue = Inf
    )
    expect_equal(S_one["a", "b"], 1)
    expect_equal(S_one["c", "d"], 0)

    # Finite k_snn breaks exact cosine ties deterministically by accession ID
    W_tie <- rbind(a = c(1, 0), b = c(1, 0), c = c(1, 0), d = c(1, 0))
    seqs_tie <- stats::setNames(
        rep("MKTAYIAKQRQISFVKSHFSRQLEERLGL", 4L), rownames(W_tie)
    )
    x_tie <- as_proteins(W_tie, seqs_tie)
    S_orig <- suppressMessages(
        protein_similarity(x_tie, k_snn = 1L, progress = FALSE)
    )
    perm <- c(1L, 3L, 2L, 4L)
    S_perm <- suppressMessages(
        protein_similarity(x_tie[perm], k_snn = 1L, progress = FALSE)
    )
    expect_equal(as.matrix(S_perm[rownames(W_tie), rownames(W_tie)]),
        as.matrix(S_orig))

    # Custom similarity matrix with unequal diagonal picks medoid by off-diagonal sum
    S_custom <- matrix(
        c(1, 0.7, 0.5,
          0.7, 0, 0.7,
          0.5, 0.7, 0),
        nrow = 3L, ncol = 3L,
        dimnames = list(c("a", "b", "c"), c("a", "b", "c"))
    )
    b_custom <- bin_proteins(S_custom, resolution = 0.05)
    expect_identical(unname(b_custom$representatives[["bin1"]]), "b")
})

test_that("bin_glom covers non-numeric matrices and SummarizedExperiment assay naming", {
    b <- bin_proteins(S)
    ch <- matrix("1", 2, ncol(S), dimnames = list(c("s1", "s2"), rownames(S)))
    expect_error(bin_glom(ch, b), "numeric")

    skip_if_not_installed("SummarizedExperiment")
    mat <- matrix(1, nrow(S), 2, dimnames = list(rownames(S), c("s1", "s2")))
    se_named <- SummarizedExperiment::SummarizedExperiment(
        assays = list(lfq = mat)
    )
    out_named <- bin_glom(se_named, b, assay.type = 1L)
    expect_identical(SummarizedExperiment::assayNames(out_named), "lfq")

    se_unnamed <- SummarizedExperiment::SummarizedExperiment(
        assays = list(mat)
    )
    out_unnamed <- bin_glom(se_unnamed, b, assay.type = 1L)
    expect_length(SummarizedExperiment::assayNames(out_unnamed), 0L)

    bad_bins <- b
    bad_bins$representatives <- 1L
    expect_error(bin_glom(se_named, bad_bins), "bin_proteins")

    orig_req <- base::requireNamespace
    testthat::with_mocked_bindings(
        requireNamespace = function(package, ...) {
            if (identical(package, "SummarizedExperiment")) FALSE
            else orig_req(package, ...)
        },
        expect_error(bin_glom(se_named, b), "SummarizedExperiment"),
        .package = "base"
    )
})
