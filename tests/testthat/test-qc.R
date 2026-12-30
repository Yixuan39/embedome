set.seed(3)
Z <- unit(matrix(rnorm(90), 30, 3, dimnames = list(paste0("p", 1:30), NULL)))

test_that("plot_bin_similarity shows one bin's pairwise similarities", {
    skip_if_not_installed("ggplot2")
    skip_if_not_installed("ggdendro")
    W <- unit(rbind(
        p1 = c(1, 0), p2 = c(0.99, 0.14), p3 = c(0.97, 0.24), p4 = c(0, 1)
    ))
    G <- cosine_graph(W, 0.9)
    b <- bin_proteins(G)
    expect_type(b$graph, "integer")
    p <- plot_bin_similarity(b, "bin1", G)
    expect_s3_class(p, "ggplot")
    members <- b$clusters$bin1
    S <- G[members, members]
    # the whole square, every cell a similarity
    expect_equal(nrow(p$data), length(members)^2)
    expect_setequal(as.character(p$data$protein), members)
    expect_equal(sort(p$data$similarity), sort(as.numeric(S)))
    expect_s3_class(p$layers[[1]]$geom, "GeomTile")
    expect_equal(p$scales$get_scales("fill")$limits, c(0, 1))
    expect_identical(p$scales$get_scales("colour")$palette(2),
        c(`FALSE` = "white", `TRUE` = "black"))
    # the representative comes first, and y is reversed against x so the
    # diagonal falls from the upper left; tree builds cleanly without subtitle
    expect_identical(levels(p$data$protein)[1], b$representatives[["bin1"]])
    expect_identical(levels(p$data$partner), rev(levels(p$data$protein)))
    expect_match(p$labels$title, sprintf("bin1: %d proteins", length(members)))
    expect_null(p$labels$subtitle)
    expect_no_warning(ggplot2::ggplot_build(p))
    p_plain <- plot_bin_similarity(b, "bin1", G, show_tree = FALSE)
    expect_length(p_plain$layers, 2L) # tile + cell text
    expect_no_warning(ggplot2::ggplot_build(p_plain))

    expect_error(plot_bin_similarity(b, 1L, G), "must name one")
    expect_error(plot_bin_similarity(b, "bin99", G), "must name one")
    expect_error(
        plot_bin_similarity(list(clusters = 1), "bin1", G), "bin_proteins"
    )
    expect_error(plot_bin_similarity("not_a_list", "bin1", G), "bin_proteins")
    expect_error(plot_bin_similarity(1L, "bin1", G), "bin_proteins")
    expect_error(plot_bin_similarity(b, "bin1", G, label_max = -1), "label_max")
    expect_error(plot_bin_similarity(b, "bin1", G, name_max = 1), "name_max")
    singleton <- names(which(lengths(b$clusters) == 1L))[[1]]
    expect_error(plot_bin_similarity(b, singleton, G), "no pair")
})

test_that("a bin can hold pairs that are not edges and keeps subclusters contiguous", {
    skip_if_not_installed("ggplot2")
    skip_if_not_installed("ggdendro")
    # a chain: neighbours clear the floor, the two ends do not
    ang <- c(0, 0.5, 1, 1.5)
    W <- cbind(cos(ang), sin(ang))
    rownames(W) <- paste0("c", 1:4)
    G <- cosine_graph(W, 0.8)
    b <- bin_proteins(G)
    expect_length(b$clusters, 1L)
    p <- plot_bin_similarity(b, "bin1", G)
    # edges carry their weight in G; the 3 pairs that are not edges are NA
    # (grey), on both sides of the diagonal
    R <- G[levels(p$data$protein), levels(p$data$protein)]
    R[R == 0] <- NA
    expect_equal(p$data$similarity, as.numeric(R))
    expect_equal(sum(is.na(p$data$similarity)), 6L)
    expect_null(p$labels$subtitle)
    # no value is printed on a grey cell
    expect_equal(nrow(p$layers[[2]]$data), 10L)
    # the ungated matrix is not the graph that was clustered
    S_all <- protein_similarity(as_proteins(W), min_sim = 0, k_snn = NULL,
        max_evalue = Inf)
    expect_error(plot_bin_similarity(b, "bin1", S_all),
        "6 edges but `bins` was built from 3")
    # the right edges under reordered names are not the graph either
    expect_error(plot_bin_similarity(b, "bin1", G[4:1, 4:1]), "same order")
})

test_that("plot_tsne embeds unit-norm rows directly via VP-tree", {
    skip_if_not_installed("ggplot2")
    skip_if_not_installed("Rtsne")
    x <- as_proteins(Z)
    set.seed(1)
    p <- plot_tsne(x)
    expect_s3_class(p, "ggplot")
    expect_equal(p$data$protein, rownames(Z))
    expect_equal(dim(p$data[c("tsne1", "tsne2")]), c(30L, 2L))
    expect_null(p$labels$title)
    expect_null(p$labels$subtitle)
    Zn <- .embeddings(x)
    set.seed(1)
    fit <- Rtsne::Rtsne(Zn, pca = FALSE, check_duplicates = FALSE,
        perplexity = 9)
    expect_equal(as.matrix(p$data[c("tsne1", "tsne2")]), fit$Y,
        ignore_attr = TRUE, tolerance = 1e-6)
    expect_error(plot_tsne(as_proteins(Z[1:3, ])), "at least 4")
    expect_error(plot_tsne(Z), "AAStringSet")
    for (bad_p in list(0, -1, 10, c(1, 2), NA, "5")) {
        expect_error(plot_tsne(x, perplexity = bad_p), "perplexity")
    }
    expect_identical(nchar(.elide_names("abcdefghij", 3L)), 3L)
    expect_identical(nchar(.elide_names("abcdefghij", 5L)), 5L)
    expect_identical(nchar(.elide_names("abcdefghij", 6L)), 6L)
})

test_that("plot_tsne colours the 12 most frequent labels", {
    skip_if_not_installed("ggplot2")
    skip_if_not_installed("Rtsne")
    labels <- c(rep(LETTERS[1:13], each = 2), "N", NA)
    names(labels) <- rownames(Z)[1:28] # p29 and p30 get no label
    set.seed(1)
    p <- plot_tsne(as_proteins(Z), color = labels)
    lab <- p$data$label[match(rownames(Z), p$data$protein)]
    expect_identical(levels(lab), c(LETTERS[1:12], "other"))
    expect_equal(as.character(lab[25:28]), c("other", "other", "other", NA))
    expect_true(all(is.na(lab[29:30])))
    set.seed(1)
    p <- plot_tsne(as_proteins(Z), color = labels[1:6])
    expect_identical(levels(p$data$label), c("A", "B", "C"))
    expect_error(plot_tsne(as_proteins(Z), color = unname(labels)), "named")
    expect_error(
        plot_tsne(as_proteins(Z), color = c(p1 = "A", p1 = "B")),
        "duplicate names"
    )
})

test_that("plot_tsne keeps a user label named 'other' distinct from overflow", {
    skip_if_not_installed("ggplot2")
    skip_if_not_installed("Rtsne")
    labels <- c(rep("other", 4), rep(LETTERS[1:11], each = 2), "L", "M", "N")
    names(labels) <- rownames(Z)[seq_along(labels)]
    set.seed(1)
    p <- plot_tsne(as_proteins(Z), color = labels)
    lab <- p$data$label[match(rownames(Z), p$data$protein)]
    expect_true("other" %in% levels(lab))
    expect_true("(other)" %in% levels(lab))
    expect_equal(as.character(lab[1:4]), rep("other", 4))
    expect_equal(as.character(lab[27:29]), rep("(other)", 3))
    expect_no_warning(ggplot2::ggplot_build(p))

    small <- c(rep("other", 3), rep("A", 3))
    names(small) <- rownames(Z)[1:6]
    set.seed(1)
    p2 <- plot_tsne(as_proteins(Z), color = small)
    expect_setequal(levels(p2$data$label), c("other", "A"))
    expect_no_warning(ggplot2::ggplot_build(p2))

    set.seed(1)
    p3 <- plot_tsne(as_proteins(Z), color = c(nonexistent = "A"))
    expect_true(all(is.na(p3$data$label)))
    expect_no_warning(ggplot2::ggplot_build(p3))
})

test_that("plot_pcoa plots coordinates, variance shares and convex hulls", {
    skip_if_not_installed("ggplot2")
    pts <- rbind(
        s1 = c(0, 0), s2 = c(0.1, 0.2), s3 = c(0.2, 0),
        s4 = c(2, 0), s5 = c(2.1, 0.2), s6 = c(2.2, 0)
    )
    D <- stats::dist(pts)
    grp <- c("A", "A", "A", "B", "B", "B")
    shp <- stats::setNames(c("x", "x", "y", "x", "y", "y"), rownames(pts))

    p <- plot_pcoa(D, color = grp, shape = shp, hull = TRUE)
    expect_s3_class(p, "ggplot")
    expect_identical(p$data$sample, rownames(pts))
    expect_match(p$labels$x, "^PCo1 \\([0-9.]+%\\)$")
    expect_match(p$labels$y, "^PCo2 \\([0-9.]+%\\)$")
    expect_length(p$layers, 2L) # polygon hull + points
    expect_no_warning(ggplot2::ggplot_build(p))

    # matrix and dense Matrix input, hull = FALSE, and all-zero distance
    p_mat <- plot_pcoa(as.matrix(D), color = seq_len(6), hull = FALSE)
    expect_length(p_mat$layers, 1L)
    expect_no_warning(ggplot2::ggplot_build(p_mat))
    p_dmat <- plot_pcoa(Matrix::Matrix(as.matrix(D), sparse = FALSE), hull = FALSE)
    expect_s3_class(p_dmat, "ggplot")
    D_zero <- stats::dist(rbind(s1 = c(0, 0), s2 = c(0, 0), s3 = c(0, 0)))
    expect_no_warning(plot_pcoa(D_zero, color = c("A", "A", "A")))

    sim_m <- matrix(c(1, 0.5, 0.2, 0.5, 1, 0.3, 0.2, 0.3, 1), 3, 3,
        dimnames = list(c("s1", "s2", "s3"), c("s1", "s2", "s3")))
    expect_error(plot_pcoa(sim_m), "zero diagonal")
    eps_m <- as.matrix(D)
    diag(eps_m) <- 1e-15
    expect_s3_class(plot_pcoa(eps_m, hull = FALSE), "ggplot")
    expect_error(plot_pcoa("bad"), "dist")
    expect_error(plot_pcoa(stats::dist(pts[1:2, ])), "at least 3")
    expect_error(plot_pcoa(D, color = c("A", "B")), "length 6")
})

test_that("plot_embedding_qc computes exact nearest-neighbour similarities", {
    skip_if_not_installed("ggplot2")
    x <- Biostrings::AAStringSet(c(
        p1 = strrep("A", 100),
        p2 = strrep("A", 200),
        p3 = strrep("A", 1200)
    ))
    W <- unit(rbind(p1 = c(1, 0), p2 = c(0.8, 0.6), p3 = c(0, -1)))
    S4Vectors::mcols(x)$embedding <- W
    p <- plot_embedding_qc(x, min_sim = 0.5,
        group = c(p1 = "known", p2 = "known", p3 = "novel"))
    expect_s3_class(p, "ggplot")
    expect_s3_class(p$layers[[1]]$position, "PositionStack")
    expect_true(is.na(p$layers[[1]]$aes_params$alpha %||% NA))
    S_ref <- tcrossprod(W)
    diag(S_ref) <- -Inf
    expect_equal(p$data$nn_sim, unname(apply(S_ref, 1L, max)), tolerance = 1e-7)
    expect_identical(p$labels$y, "Count")
    expect_null(p$labels$title)
    expect_null(p$labels$subtitle)
    expect_no_warning(ggplot2::ggplot_build(p))

    expect_error(plot_embedding_qc(x[1]), "at least 2")
    expect_error(plot_embedding_qc(x, min_sim = 2), "min_sim")
    expect_error(plot_embedding_qc(x, group = c("a", "b")), "named by protein")
    expect_error(
        plot_embedding_qc(x, group = c(p1 = "a", p1 = "b")), "duplicate names"
    )
    S4Vectors::metadata(x) <- list(model = "esm2-8m", head = "esm2")
    expect_warning(plot_embedding_qc(x), "esm2-8m")
})

test_that("plot helpers fail cleanly when Suggests packages are absent", {
    W <- unit(rbind(p1 = c(1, 0), p2 = c(0.99, 0.14), p3 = c(0, 1)))
    G <- cosine_graph(W, 0.9)
    b <- bin_proteins(G)
    D <- stats::dist(W)
    testthat::local_mocked_bindings(
        requireNamespace = function(pkg, ...) pkg != "ggplot2",
        .package = "base"
    )
    expect_error(plot_tsne(as_proteins(Z)), "ggplot2")
    expect_error(plot_bin_similarity(b, "bin1", G), "ggplot2")
    expect_error(plot_pcoa(D), "ggplot2")
    expect_error(plot_embedding_qc(as_proteins(W)), "ggplot2")

    testthat::local_mocked_bindings(
        requireNamespace = function(pkg, ...) pkg != "Rtsne",
        .package = "base"
    )
    expect_error(plot_tsne(as_proteins(Z)), "Rtsne")

    testthat::local_mocked_bindings(
        requireNamespace = function(pkg, ...) pkg != "ggdendro",
        .package = "base"
    )
    expect_error(plot_bin_similarity(b, "bin1", G), "ggdendro")
    if (base::requireNamespace("ggplot2", quietly = TRUE)) {
        expect_s3_class(
            plot_bin_similarity(b, "bin1", G, show_tree = FALSE), "ggplot"
        )
    }
})

test_that("QC plots cover small-N, overflow-label, 1D-PCoA, and shape-only cases", {
    expect_error(plot_tsne(as_proteins(Z[1:3, ])), "at least 4")
    expect_error(plot_tsne(as_proteins(Z[1:6, ]), perplexity = 10), "perplexity")

    # Overflow label collision when both 'other' and '(other)' are top classes
    n_ov <- 30L
    Z_ov <- unit(matrix(seq_len(n_ov * 2L), n_ov, 2L,
        dimnames = list(paste0("p", seq_len(n_ov)), NULL)))
    top_12 <- c("other", "(other)", paste0("c", 1:10))
    lbls <- stats::setNames(
        c(rep(top_12, each = 2L), paste0("rare", 1:6)),
        rownames(Z_ov)
    )
    res_lbl <- .resolve_tsne_labels(lbls, rownames(Z_ov))
    expect_true("(other)*" %in% levels(res_lbl$label))

    # 2-member bin ordering in plot_bin_similarity
    S2 <- Matrix::sparseMatrix(
        i = c(1L, 2L, 1L, 2L), j = c(1L, 2L, 2L, 1L),
        x = c(1, 1, 0.8, 0.8), dims = c(2L, 2L),
        dimnames = list(c("p1", "p2"), c("p1", "p2"))
    )
    S2 <- Matrix::forceSymmetric(S2)
    b2 <- bin_proteins(S2)
    expect_s3_class(plot_bin_similarity(b2, "bin1", S2), "ggplot")

    # Collinear 1D distance matrix and shape-only aesthetics in plot_pcoa
    D_1d <- stats::dist(c(s1 = 0, s2 = 1, s3 = 3))
    p_shp <- plot_pcoa(D_1d, shape = c("g1", "g1", "g2"))
    expect_s3_class(p_shp, "ggplot")
})
