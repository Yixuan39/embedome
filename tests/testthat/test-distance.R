set.seed(0)

# three tight clusters of unit-norm embeddings
Z <- unit(rbind(
    matrix(rnorm(10 * 4, 0, 0.05), 10, 4) + rep(c(1, 0, 0, 0), each = 10),
    matrix(rnorm(10 * 4, 0, 0.05), 10, 4) + rep(c(0, 1, 0, 0), each = 10),
    matrix(rnorm(10 * 4, 0, 0.05), 10, 4) + rep(c(0, 0, 1, 1), each = 10)
))
rownames(Z) <- paste0("p", 1:30)
x <- as_proteins(Z)
counts <- matrix(
    rpois(6 * 30, 20) + 1L, 6, 30,
    dimnames = list(paste0("s", 1:6), rownames(Z))
)

test_that("sample_mmd takes the proteins, not a matrix or dist", {
    expect_error(sample_mmd(counts, Z), "AAStringSet")
    expect_error(sample_mmd(counts, stats::dist(Z)), "AAStringSet")
})

test_that("sample_mmd matches a dense multi-scale reference", {
    ord <- order(rownames(Z))
    G_ord <- as.matrix(stats::dist(Z[ord, ]))
    d <- G_ord[upper.tri(G_ord)]
    sigma <- stats::quantile(d[d > 0], c(0.01, 0.10, 0.50), names = FALSE)

    G <- as.matrix(stats::dist(Z))
    K <- Reduce(`+`, lapply(sigma, function(s) exp(-G^2 / (2 * s^2)))) /
        length(sigma)
    diag(K) <- 1

    for (alpha in c(0, 0.5, 1)) {
        W <- if (alpha == 0) sign(counts) else (counts / rowSums(counts))^alpha
        P <- W / rowSums(W)
        PKP <- P %*% K %*% t(P)
        M2 <- outer(diag(PKP), diag(PKP), "+") - 2 * PKP
        D <- sample_mmd(counts, x, alpha = alpha)
        expect_equal(attr(D, "sigma"), sigma)
        expect_equal(as.numeric(D),
            as.numeric(stats::as.dist(sqrt(pmax(M2, 0)))))
    }
})

test_that("embeddings are normalised to unit rows", {
    expect_equal(sample_mmd(counts, as_proteins(3 * Z)),
        sample_mmd(counts, x))
})

test_that("sample_mmd is invariant to sample totals and relative abundances", {
    for (alpha in c(0, 0.5, 1)) {
        reference <- sample_mmd(counts, x, alpha = alpha)
        expect_equal(sample_mmd(counts / rowSums(counts), x, alpha = alpha),
            reference)
        expect_equal(sample_mmd(counts * seq_len(nrow(counts)), x,
            alpha = alpha), reference)
    }
})

test_that("sample_mmd preserves sparse counts without dense S x R coercion", {
    sparse_counts <- counts
    sparse_counts[(row(sparse_counts) + col(sparse_counts)) %% 4 != 0] <- 0L
    sparse_counts[, c(2, 5, 9)] <- 0L
    sparse <- Matrix::Matrix(sparse_counts, sparse = TRUE)
    triplet <- methods::as(sparse, "TsparseMatrix")
    for (alpha in c(0, 0.5, 1)) {
        inp_sp <- embedome:::.sample_inputs(sparse, x, alpha)
        expect_s4_class(inp_sp$P, "sparseMatrix")
        expect_equal(sample_mmd(sparse, x, alpha = alpha),
            sample_mmd(sparse_counts, x, alpha = alpha))
        expect_equal(sample_mmd(triplet, x, alpha = alpha),
            sample_mmd(sparse_counts, x, alpha = alpha))
    }
    Z_sp_dup <- rbind(Z, p_dup = Z[1L, ])
    x_sp_dup <- as_proteins(Z_sp_dup)
    sp_dup <- cbind(sparse, p_dup = sparse[, 1L])
    inp_dup <- embedome:::.sample_inputs(sp_dup, x_sp_dup, 0.5)
    ded_dup <- embedome:::.dedup_embeddings(inp_dup$P, inp_dup$Z)
    expect_s4_class(ded_dup$P, "sparseMatrix")
    expect_equal(
        sample_mmd(sp_dup, x_sp_dup, alpha = 1),
        sample_mmd(as.matrix(sp_dup), x_sp_dup, alpha = 1)
    )
    lsparse <- Matrix::Matrix(sparse_counts > 0, sparse = TRUE)
    expect_error(sample_mmd(lsparse, x), "numeric")
})

test_that("embedding rows and bandwidths are invariant to protein order", {
    cc <- counts[1:3, 1:7]
    cc[, 7] <- 0L
    for (alpha in c(0, 0.5, 1)) {
        expect_equal(sample_mmd(cc, x[30:1], alpha = alpha),
            sample_mmd(cc[, 1:6], x[1:6], alpha = alpha))
        expect_equal(sample_mmd(cc[, 6:1], x, alpha = alpha),
            sample_mmd(cc[, 1:6], x[1:6], alpha = alpha))
    }
})

test_that("sample_mmd returns a dist that adonis2 accepts", {
    skip_if_not_installed("vegan")
    D <- sample_mmd(counts, x)
    expect_s3_class(D, "dist")
    expect_equal(attr(D, "Size"), nrow(counts))
    expect_equal(labels(D), rownames(counts))

    md <- data.frame(group = rep(c("A", "B"), each = 3))
    a <- suppressMessages( # 6 samples have fewer than minperm permutations
        vegan::adonis2(D ~ group, data = md, permutations = 99))
    expect_true(is.finite(a$F[1]))
})

test_that("MMD is symmetric, non-negative, and zero on the diagonal", {
    for (alpha in c(0, 0.5, 1)) {
        D <- as.matrix(sample_mmd(counts, x, alpha = alpha))
        expect_true(isSymmetric(D))
        expect_true(all(D >= 0))
        expect_equal(diag(D), setNames(rep(0, nrow(D)), rownames(D)))
    }
})

test_that("identical composition gives zero distance", {
    cc <- rbind(a = c(10, 0, 0), b = c(10, 0, 0), d = c(0, 10, 0))
    colnames(cc) <- rownames(Z)[c(1, 11, 21)]
    D <- as.matrix(sample_mmd(cc, x))
    expect_equal(D["a", "b"], 0)
    expect_gt(D["a", "d"], 0)
})

test_that("alpha = 0 uses support rather than abundance", {
    xb <- as_proteins(rbind(p1 = c(1, 0), p2 = c(0, 1), p3 = c(-1, 0)))
    cc <- rbind(a = c(98, 1, 1), b = c(1, 1, 98))
    colnames(cc) <- names(xb)

    expect_gt(as.numeric(sample_mmd(cc, xb, alpha = 0.5)), 0.1)
    expect_gt(as.numeric(sample_mmd(cc, xb, alpha = 1)), 0.1)
    expect_equal(as.numeric(sample_mmd(cc, xb, alpha = 0)), 0)
})

test_that("alpha = 0 matches sign(abundance) at any positive alpha", {
    cc <- rbind(a = c(90, 5, 5, 0), b = c(1, 1, 1, 97))
    colnames(cc) <- rownames(Z)[c(1, 11, 21, 2)]

    unweighted <- sample_mmd(cc, x, alpha = 0)
    expect_equal(unweighted, sample_mmd(sign(cc), x, alpha = 1))
    expect_false(isTRUE(all.equal(
        as.numeric(unweighted), as.numeric(sample_mmd(cc, x, alpha = 0.5))
    )))
})

test_that("MMD sees mass rearranged at a fixed weighted mean", {
    xb <- as_proteins(rbind(
        p1 = c(1, 0), p2 = c(-1, 0), p3 = c(0, 1), p4 = c(0, -1)
    ))
    cc <- rbind(a = c(50, 50, 0, 0), b = c(0, 0, 50, 50))
    colnames(cc) <- names(xb)
    # both samples have mean embedding zero
    expect_gt(as.numeric(sample_mmd(cc, xb)), 0)
})

test_that("MMD treats identical proteins as one", {
    x_id <- as_proteins(rbind(a = c(1, 0), a2 = c(1, 0),
        c = c(0.5, sqrt(0.75))))
    cc <- rbind(s1 = c(a = 2, a2 = 0, c = 1),
        s2 = c(a = 0, a2 = 2, c = 1), s3 = c(a = 0, a2 = 0, c = 3))
    D <- as.matrix(sample_mmd(cc, x_id))
    expect_equal(D[1, 2], 0)
    expect_gt(D[1, 3], 0.1)
})

test_that("duplicate embeddings do not collapse automatic bandwidths", {
    set.seed(1)
    v <- rnorm(512)
    dup_Z <- rbind(
        matrix(rep(v, 20), 20, 512, byrow = TRUE),
        3 * v, # scaled copy that differs in float64 normalisation
        rnorm(512)
    )
    rownames(dup_Z) <- paste0("d", seq_len(nrow(dup_Z)))
    cc <- rbind(
        s1 = c(100, rep(0, 20), 5),
        s2 = c(0, 100, rep(0, 19), 5),
        s3 = c(rep(0, 20), 100, 5),
        s4 = rep(1, 22)
    )
    colnames(cc) <- rownames(dup_Z)
    D <- sample_mmd(cc, as_proteins(dup_Z))
    expect_true(all(attr(D, "sigma") > 0.1))
    M <- as.matrix(D)
    expect_equal(M["s1", "s2"], 0, tolerance = 1e-12)
    expect_equal(M["s1", "s3"], 0, tolerance = 1e-12)
    expect_gt(M["s1", "s4"], 0)
})

test_that("missing or unnamed proteins fail loudly", {
    expect_error(sample_mmd(counts, x[1:5]), "have no embedding in `x`, e.g. p")
    expect_error(sample_mmd(t(counts), x), "samples in rows")
    expect_error(sample_mmd(counts, unname(x)), "names")
    expect_error(sample_mmd(counts, as_proteins(rbind(Z, Z[1, ]))),
        "names")
})

test_that("sample_mmd rejects malformed counts and alpha", {
    bad_names <- counts
    colnames(bad_names) <- NULL
    expect_error(sample_mmd(bad_names, x))

    negative <- counts
    negative[1, 1] <- -1
    expect_error(sample_mmd(negative, x))

    nonfinite <- counts
    nonfinite[1, 1] <- NA
    expect_error(sample_mmd(nonfinite, x))

    empty_row <- counts
    empty_row[1, ] <- 0
    expect_error(sample_mmd(empty_row, x))

    for (bad_alpha in list(-0.1, NA, NaN, Inf, "0.5", TRUE, c(0.5, 1))) {
        expect_error(sample_mmd(counts, x, alpha = bad_alpha), "alpha")
    }
})

test_that("globally zero-count proteins are dropped before the bandwidth", {
    extra <- as_proteins(rbind(Z, junk = c(0, 0, 0, 1)))
    cc <- cbind(counts, junk = 0L)
    expect_equal(sample_mmd(cc, extra), sample_mmd(counts, x))
})

test_that("one retained protein gives zero sample distance", {
    cc <- rbind(a = 10, b = 20)
    colnames(cc) <- "p1"
    expect_equal(as.numeric(sample_mmd(cc, x)), 0)
})

test_that("a degenerate bandwidth is an error, not a NaN kernel", {
    same <- Z[rep(1, nrow(Z)), ] # every protein identical
    rownames(same) <- rownames(Z)
    expect_error(sample_mmd(counts, as_proteins(same)),
        "identical embeddings")
    near <- same
    near[, 2] <- near[, 2] + seq_len(nrow(near)) * 1e-6
    expect_true(all(is.finite(sample_mmd(counts, as_proteins(near)))))
    expect_error(sample_mmd(counts, x, sigma = 0), "positive")
    expect_error(sample_mmd(counts, x, sigma = -1), "positive")
    expect_error(sample_mmd(counts, x, sigma = c(0.5, 0)), "positive")
    for (bad in list("1", TRUE, NaN, Inf, numeric(0), NA, c(0.5, NA))) {
        expect_error(sample_mmd(counts, x, sigma = bad), "sigma")
    }
})

test_that("sample and protein IDs are valid before alignment", {
    for (bad in list(c("x", "x"), c(NA, "y"), c(" ", "y"))) {
        cc <- counts[1:2, , drop = FALSE]
        rownames(cc) <- bad
        expect_error(sample_mmd(cc, x), "names")
        cc <- counts[, 1:2, drop = FALSE]
        colnames(cc) <- bad
        expect_error(sample_mmd(cc, x), "names")
    }
})

test_that("sample_mmd reports its bandwidths and holds them when passed", {
    D <- sample_mmd(counts, x)
    expect_length(attr(D, "sigma"), 3L)
    expect_equal(sample_mmd(counts, x, sigma = attr(D, "sigma")), D)

    # Single scalar sigma is also accepted.
    D1 <- sample_mmd(counts, x, sigma = 0.7)
    expect_equal(attr(D1, "sigma"), 0.7)

    # The default moves with the retained proteins; an explicit sigma does not.
    cc <- counts
    cc[, 11:30] <- 0 # six samples on one cluster
    cc7 <- rbind(cc, s7 = c(rep(0, 10), rep(5, 20))) # a seventh adds the rest
    d6 <- as.matrix(sample_mmd(cc, x))
    expect_false(isTRUE(all.equal(
        d6, as.matrix(sample_mmd(cc7, x))[1:6, 1:6]
    )))
    sigma6 <- attr(sample_mmd(cc, x), "sigma")
    fixed <- sample_mmd(cc7, x, sigma = sigma6)
    expect_equal(as.matrix(fixed)[1:6, 1:6], d6)
})

test_that("sample_mmd can return a labelled distance table", {
    D <- sample_mmd(counts, x)
    tab <- sample_mmd(counts, x, as_table = TRUE)
    expect_equal(tab, structure(as.matrix(D), sigma = attr(D, "sigma")))
    expect_error(sample_mmd(counts, x, as_table = NA), "`as_table`")
})

test_that("sample_mmd accepts a SummarizedExperiment and assay.type", {
    skip_if_not_installed("SummarizedExperiment")
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(log_dummy = t(counts) - 5, counts = t(counts))
    )
    expect_equal(sample_mmd(se, x, assay.type = "counts"), sample_mmd(counts, x))

    se1 <- SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = t(counts))
    )
    expect_equal(sample_mmd(se1, x), sample_mmd(counts, x))

    emb_rev <- S4Vectors::mcols(x[rev(rownames(se1))])$embedding
    SummarizedExperiment::rowData(se1)$embedding <- emb_rev
    expect_equal(sample_mmd(se1), sample_mmd(counts, x))

    orig_req <- base::requireNamespace
    testthat::with_mocked_bindings(
        requireNamespace = function(package, ...) {
            if (identical(package, "SummarizedExperiment")) FALSE
            else orig_req(package, ...)
        },
        expect_error(sample_mmd(se1, x), "SummarizedExperiment"),
        .package = "base"
    )
})

test_that("sample_mmd handles non-numeric matrices, >4096 subsampling, and adaptive blocks", {
    ch <- matrix("1", 2, 2, dimnames = list(c("s1", "s2"), c("p1", "p2")))
    expect_error(sample_mmd(ch, x), "numeric")

    theta <- seq(0, pi / 2, length.out = 4200L)
    Z_big <- cbind(cos(theta), sin(theta))
    rownames(Z_big) <- sprintf("p%04d", seq_along(theta))
    sig <- .default_sigma(Z_big)
    expect_length(sig, 3L)
    expect_true(all(is.finite(sig) & sig > 0))

    expect_identical(.block_width(500L), 2048L)
    expect_lte(.block_width(200000L) * 200000 * 8, 2^27)

    Z_tiny <- rbind(p1 = c(1, 0), p2 = c(1, 1e-15))
    Z_tiny <- Z_tiny / sqrt(rowSums(Z_tiny^2))
    expect_error(.default_sigma(Z_tiny), "distances are zero")
})

test_that("1D embeddings, >4096 duplicate alias permutations, and extreme alpha/counts work", {
    # 1-column embedding matrix with duplicates does not fail on row names
    Z_1d <- matrix(c(1, 1, -1), ncol = 1L, dimnames = list(c("p2", "p1", "p3"), NULL))
    x_1d <- as_proteins(Z_1d)
    cc_1d <- rbind(
        s1 = c(p2 = 10, p1 = 0, p3 = 2),
        s2 = c(p2 = 0, p1 = 10, p3 = 2),
        s3 = c(p2 = 0, p1 = 0, p3 = 12)
    )
    D_1d <- as.matrix(sample_mmd(cc_1d, x_1d))
    expect_equal(D_1d["s1", "s2"], 0)
    expect_gt(D_1d["s1", "s3"], 0)

    # Multi-column duplicates sharing identical leading coordinates resolve cleanly
    Z_tie <- rbind(
        a = c(1, 0, 0), b = c(0.6, 0, 0.8), c = c(0.6, 0.8, 0),
        b_dup = c(0.6, 0, 0.8), c_dup = c(0.6, 0.8, 0)
    )
    cc_tie <- rbind(
        s1 = c(a = 1, b = 5, c = 0, b_dup = 0, c_dup = 0),
        s2 = c(a = 1, b = 0, c = 0, b_dup = 5, c_dup = 0),
        s3 = c(a = 1, b = 0, c = 5, b_dup = 0, c_dup = 0)
    )
    D_tie <- as.matrix(sample_mmd(cc_tie, as_proteins(Z_tie)))
    expect_equal(D_tie["s1", "s2"], 0)
    expect_gt(D_tie["s1", "s3"], 0.1)

    # >4096 unique embeddings + duplicate alias: default sigma is invariant to
    # whether the alias appears first or last in input column order
    n <- 8192L
    i <- seq_len(n)
    theta <- ifelse(i %% 2L == 1L, i * 1e-5, i * 1e-4 + 1)
    theta[4096:n] <- (4096:n) * 1e-5
    Z_grid <- cbind(cos(theta), sin(theta))
    rownames(Z_grid) <- sprintf("P%05d", i)
    Z_grid <- rbind(Z_grid, zzz = Z_grid[1L, ])
    P_one <- matrix(1 / (n + 1L), 1L, n + 1L)
    u_fwd <- .dedup_embeddings(P_one, Z_grid)
    u_perm <- .dedup_embeddings(P_one, Z_grid[c(n + 1L, i), ])
    expect_identical(.default_sigma(u_fwd$Z), .default_sigma(u_perm$Z))

    # Extreme alpha = 2000 and huge finite counts (1e308) do not underflow/overflow to NaN
    D_hi_alpha <- sample_mmd(counts, x, alpha = 2000)
    expect_true(all(is.finite(D_hi_alpha)))
    huge_counts <- counts * 1e305
    D_huge <- sample_mmd(huge_counts, x, alpha = 0.5)
    expect_equal(D_huge, sample_mmd(counts, x, alpha = 0.5))

    # Symmetric dsCMatrix and unit-triangular dtCMatrix expand cleanly to dgCMatrix
    x_two <- as_proteins(rbind(p1 = c(1, 0), p2 = c(0, 1)))
    cc_sym <- Matrix::forceSymmetric(
        Matrix::Matrix(
            c(1, 2, 2, 4), 2L, 2L,
            dimnames = list(c("p1", "p2"), c("p1", "p2")), sparse = TRUE
        ),
        uplo = "U"
    )
    expect_equal(
        sample_mmd(cc_sym, x_two, alpha = 1, sigma = 1),
        sample_mmd(as.matrix(cc_sym), x_two, alpha = 1, sigma = 1)
    )
    cc_utri <- methods::as(
        Matrix::Matrix(
            c(0, 0, 2, 0), 2L, 2L,
            dimnames = list(c("s1", "s2"), c("p1", "p2")), sparse = TRUE
        ),
        "dtCMatrix"
    )
    cc_utri@diag <- "U"
    expect_equal(
        sample_mmd(cc_utri, x_two, alpha = 0.5, sigma = 1),
        sample_mmd(as.matrix(cc_utri), x_two, alpha = 0.5, sigma = 1)
    )
})
