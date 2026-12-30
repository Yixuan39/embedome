.need_pkg <- function(pkg, fn = NULL) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
        msg <- if (is.null(fn)) {
            paste0("Package `", pkg, "` is required.")
        } else {
            paste0("Package `", pkg, "` is required for ", fn, ".")
        }
        stop(msg, call. = FALSE)
    }
}

.unpack_se_mmd <- function(counts, x, assay.type = 1L) {
    if (!inherits(counts, "SummarizedExperiment")) {
        return(list(counts = counts, Z = .embeddings(x)))
    }
    .need_pkg("SummarizedExperiment", "a SummarizedExperiment input")
    mat <- Matrix::t(SummarizedExperiment::assay(counts, i = assay.type))
    Z <- if (is.null(x)) {
        .normalize_embeddings(
            SummarizedExperiment::rowData(counts)$embedding,
            rownames(counts), nrow(counts),
            paste0(
                "Supply `x` (an AAStringSet from embed_proteins()) or store ",
                "an `embedding` matrix in `rowData(counts)$embedding`."
            )
        )
    } else {
        .embeddings(x)
    }
    list(counts = mat, Z = Z)
}

.as_dgc_matrix <- function(m) {
    if (!inherits(m, "dMatrix")) {
        stop("`counts` must be numeric.", call. = FALSE)
    }
    methods::as(
        methods::as(methods::as(m, "dMatrix"), "generalMatrix"),
        "CsparseMatrix"
    )
}

.power_weights_sparse <- function(counts, alpha) {
    PT <- Matrix::t(Matrix::drop0(.as_dgc_matrix(counts)))
    ci <- rep.int(seq_len(ncol(PT)), diff(PT@p))
    if (alpha == 0) {
        PT@x <- rep.int(1, length(PT@x))
    } else {
        cmax <- vapply(seq_len(ncol(PT)), function(s) {
            max(PT@x[(PT@p[[s]] + 1L):PT@p[[s + 1L]]])
        }, numeric(1L))
        PT@x <- (PT@x / cmax[ci])^alpha
    }
    cs <- Matrix::colSums(PT)
    PT@x <- PT@x / cs[ci]
    if (any(!is.finite(PT@x))) {
        stop("Non-finite sample weights encountered in `sample_mmd()`.",
            call. = FALSE)
    }
    Matrix::t(PT)
}

.power_weights_dense <- function(counts, alpha) {
    W <- if (alpha == 0) {
        sign(counts)
    } else {
        rmax <- apply(counts, 1L, max)
        (counts / rmax)^alpha
    }
    P <- W / rowSums(W)
    if (any(!is.finite(P))) {
        stop("Non-finite sample weights encountered in `sample_mmd()`.",
            call. = FALSE)
    }
    P
}

.coerce_sample_counts <- function(counts) {
    sparse <- inherits(counts, "sparseMatrix")
    if (sparse) {
        counts <- .as_dgc_matrix(counts)
        vals <- counts@x
    } else {
        counts <- as.matrix(counts)
        if (!is.numeric(counts)) {
            stop("`counts` must be numeric.", call. = FALSE)
        }
        vals <- counts
    }
    if (any(!is.finite(vals)) || any(vals < 0)) {
        stop(
            "`counts` must contain finite, non-negative numbers ",
            "(replace `NA` with 0 if undetected proteins are encoded as `NA`).",
            call. = FALSE
        )
    }
    list(counts = counts, sparse = sparse)
}

# Power-weighted compositions `P` (preserving CsparseMatrix sparsity when
# `counts` is sparse) over the proteins seen in any sample, and their unit-norm
# embeddings `Z` in the same order.
.sample_inputs <- function(counts, x, alpha, assay.type = 1L) {
    unpacked <- .unpack_se_mmd(counts, x, assay.type = assay.type)
    Z <- unpacked$Z
    if (!BiocBaseUtils::isScalarNumber(alpha) || alpha < 0) {
        stop(
            "`alpha` must be a single finite, non-negative number.",
            call. = FALSE
        )
    }
    cc <- .coerce_sample_counts(unpacked$counts)
    counts <- cc$counts
    sparse <- cc$sparse
    .check_ids(rownames(counts), "Sample")
    .check_ids(colnames(counts), "Protein")
    missing <- setdiff(colnames(counts), rownames(Z))
    if (length(missing)) {
        stop(
            length(missing), " of ", ncol(counts), " protein(s) in `counts` ",
            "have no embedding in `x`, e.g. ", missing[[1]], ". `counts` ",
            "needs samples in rows and proteins in columns.", call. = FALSE
        )
    }
    nz <- counts > 0
    rs_pos <- if (sparse) Matrix::rowSums(nz) else rowSums(nz)
    if (any(empty <- rs_pos == 0)) {
        stop(
            "Sample(s) with no counts: ",
            paste(rownames(counts)[empty], collapse = ", "), ".", call. = FALSE
        )
    }
    cs_pos <- if (sparse) Matrix::colSums(nz) else colSums(nz)
    counts <- counts[, cs_pos > 0, drop = FALSE]
    P <- if (sparse) {
        .power_weights_sparse(counts, alpha)
    } else {
        .power_weights_dense(counts, alpha)
    }
    list(P = P, Z = Z[colnames(counts), , drop = FALSE])
}

# Collapse exact duplicate normalised rows of `Z` after computing `P` using C
# row-hashing in `vctrs::vec_duplicate_id()`, preserving sparse `P` when sparse.
.dedup_embeddings <- function(P, Z) {
    if (!is.null(rownames(Z))) {
        ord <- order(rownames(Z), method = "radix")
        Z <- Z[ord, , drop = FALSE]
        P <- P[, ord, drop = FALSE]
    }
    first_id <- vctrs::vec_duplicate_id(unname(Z) + 0)
    u_idx <- which(first_id == seq_along(first_id))
    if (length(u_idx) == nrow(Z)) return(list(P = P, Z = Z))
    g <- match(first_id, u_idx)
    A <- Matrix::sparseMatrix(
        i = seq_along(g), j = g, x = 1, dims = c(nrow(Z), length(u_idx))
    )
    P_u <- P %*% A
    if (!inherits(P, "sparseMatrix")) P_u <- as.matrix(P_u)
    list(P = P_u, Z = Z[u_idx, , drop = FALSE])
}

# Column width for blocked matrix products (~128 MB per double matrix on very
# large catalogs, capped at 2,048 columns for cache locality).
.block_width <- function(n) {
    max(1L, min(2048L, as.integer(floor(2^24 / max(as.numeric(n), 1)))))
}

# Exact -0.5 * ||z_i - z_j||^2 for near-coincident pairs, computed in bounded
# chunks to avoid large intermediate difference matrices.
.exact_half_sqdist <- function(Z1, Z2, i, j) {
    m <- length(i)
    out <- numeric(m)
    for (s in seq(1L, m, by = 4096L)) {
        k <- s:min(m, s + 4095L)
        diff <- Z1[i[k], , drop = FALSE] - Z2[j[k], , drop = FALSE]
        out[k] <- -0.5 * rowSums(diff^2)
    }
    out
}

# sample_mmd()'s default multi-scale bandwidths: the 1%, 10% and 50% quantiles
# of positive pairwise Euclidean distances between unique unit-norm proteins.
.default_sigma <- function(Z) {
    r <- nrow(Z)
    if (r < 2L) return(c(1, 1, 1))
    Z <- Z[order(rownames(Z)), , drop = FALSE]
    if (r > 4096L) {
        idx <- unique(round(seq(1L, r, length.out = 4096L)))
        Z <- Z[idx, , drop = FALSE]
    }
    S <- tcrossprod(Z)
    d2 <- pmax(2 * (1 - S), 0)
    near <- which(upper.tri(S) & d2 < 2e-10, arr.ind = TRUE)
    if (nrow(near)) {
        d2[near] <- -2 * .exact_half_sqdist(Z, Z, near[, 1L], near[, 2L])
    }
    d <- sqrt(d2[upper.tri(d2)])
    d <- d[d > 1e-12]
    if (!length(d)) {
        stop(
            "All protein distances are zero. Check for identical ",
            "embeddings, or pass a positive `sigma`.", call. = FALSE
        )
    }
    stats::quantile(d, probs = c(0.01, 0.10, 0.50), names = FALSE)
}

.stream_mmd_gram <- function(P, Z, inv_s2) {
    s_n <- nrow(P)
    r <- ncol(P)
    G <- matrix(0, s_n, s_n, dimnames = list(rownames(P), rownames(P)))
    block <- .block_width(max(r, s_n))
    for (start in seq(1L, r, by = block)) {
        idx <- start:min(r, start + block - 1L)
        Z_blk <- Z[idx, , drop = FALSE]
        d2 <- pmin(tcrossprod(Z, Z_blk) - 1, 0)
        near <- which(d2 > -1e-10, arr.ind = TRUE)
        if (nrow(near)) {
            off <- near[, 1L] != idx[near[, 2L]]
            if (any(off)) {
                near <- near[off, , drop = FALSE]
                d2[near] <- .exact_half_sqdist(
                    Z, Z_blk, near[, 1L], near[, 2L]
                )
            }
        }
        if (length(inv_s2) == 1L) {
            K_blk <- exp(d2 * inv_s2)
        } else {
            K_blk <- matrix(0, nrow(d2), ncol(d2))
            for (s2 in inv_s2) K_blk <- K_blk + exp(d2 * s2)
            K_blk <- K_blk * (1 / length(inv_s2))
        }
        K_blk[cbind(idx, seq_along(idx))] <- 1
        PK_blk <- as.matrix(P %*% K_blk)
        G <- G + as.matrix(Matrix::tcrossprod(PK_blk, P[, idx, drop = FALSE]))
    }
    0.5 * (G + t(G))
}

#' MMD distance between samples
#'
#' Treats each sample as a weighted distribution over unit-norm protein
#' embeddings and returns the maximum mean discrepancy (MMD) between those
#' distributions under a positive-semidefinite multi-scale Gaussian mixture
#' kernel:
#' \deqn{\mathrm{MMD}^2(P, Q) = \sum_{i,j} w_i w_j\, k(z_i, z_j)
#'   - 2 \sum_{i,j} w_i u_j\, k(z_i, z_j) + \sum_{i,j} u_i u_j\, k(z_i, z_j)}
#' with kernel over \eqn{M} bandwidths \eqn{\sigma_1, \dots, \sigma_M}:
#' \deqn{k(z_i, z_j) = \frac{1}{M} \sum_{m=1}^{M}
#'   \exp\!\left(-\frac{\lVert z_i - z_j \rVert_2^2}{2\sigma_m^2}\right) =
#'   \frac{1}{M} \sum_{m=1}^{M}
#'   \exp\!\left(-\frac{1 - \langle z_i, z_j \rangle}{\sigma_m^2}\right)}
#' For TM-Vec 2 embeddings, the cosine similarity
#' \eqn{\langle z_i, z_j \rangle} predicts structural TM-score.
#'
#' Proteins with zero abundance in every sample are dropped first. Within each
#' sample, relative abundances \eqn{p_i} are raised to `alpha` and renormalised
#' to \eqn{w_i = p_i^\alpha / \sum_j p_j^\alpha} (power-`alpha` weighting,
#' analogous to Generalized UniFrac). The default `alpha = 0.5` (square-root
#' weighting) moderates the influence of hyper-abundant housekeeping proteins
#' while retaining abundance information; `alpha = 1` uses untransformed
#' relative abundances (invariant to splitting an accession across identical
#' embeddings) and `alpha = 0` gives every detected protein equal weight
#' (presence/absence).
#'
#' @section Estimator:
#' This is the exact MMD between the observed weighted distributions,
#' including within-sample diagonal terms (square root of the plug-in
#' V-statistic). It is a genuine Euclidean pseudometric, safe for PCoA and
#' PERMANOVA, whereas the unbiased U-statistic can be negative and is undefined
#' for continuous or power-weighted compositions. Because within-sample self
#' terms depend on effective richness, large differences in protein detection
#' depth across groups can contribute to distance; check group dispersion or
#' include richness as a covariate when sampling depths differ sharply.
#'
#' @section Memory:
#' Zero-abundance proteins are removed across all samples in `counts` first,
#' and sparse `Matrix` inputs remain sparse (`dgCMatrix`) throughout weight
#' normalisation and duplicate-embedding collapse without dense
#' sample-by-protein coercion. Sample-by-sample Gram inner products
#' \eqn{G = \sum_b (P K_{:, b}) P_{:, b}^\top} are streamed in memory-bounded
#' protein blocks (up to 2,048 proteins per block, scaled down automatically so
#' neither the kernel block nor the projected sample block exceeds ~128 MB),
#' avoiding both full protein-by-protein and full sample-by-protein dense
#' intermediate matrices.
#'
#' @section Bandwidth:
#' `sigma = NULL` uses an equal-weight mixture of three Gaussian kernels
#' (\eqn{M = 3}) set at the 1%, 10% and 50% quantiles of the positive pairwise
#' Euclidean distances
#' \eqn{\lVert z_i - z_j \rVert_2 = \sqrt{2(1 - \langle z_i, z_j \rangle)}}
#' between the unique retained proteins (on catalogs above 4,096 proteins,
#' estimated deterministically over an accession-ordered grid of 4,096
#' proteins). It therefore moves when a new sample brings in new proteins; the
#' bandwidth vector used is returned as `attr(, "sigma")`, so pass it back to
#' hold the kernel fixed. Supplying a single number uses one Gaussian kernel;
#' for TM-Vec 2 embeddings, `sigma = sqrt(1 - t)` puts that kernel's `1/e`
#' point at predicted TM-score `t`.
#'
#' @param counts Numeric matrix of counts or relative abundances, a sparse
#'   `Matrix` (samples in rows, proteins in columns), or a
#'   `SummarizedExperiment` (proteins in rows, samples in columns). Every
#'   sample must have a positive total. Sample and protein names must be
#'   unique, non-missing and non-empty.
#' @param x Proteins with embeddings from [embed_proteins()], covering the
#'   proteins in `counts`. May be omitted when `counts` is a
#'   `SummarizedExperiment` carrying `rowData(counts)$embedding`.
#' @param alpha Non-negative abundance power exponent (default `0.5`,
#'   square-root weighting). `1` uses raw relative abundances; `0` uses
#'   presence/absence.
#' @param sigma Numeric vector of positive Gaussian kernel bandwidths, or
#'   `NULL` (default) for the data-driven three-scale mixture; see the
#'   Bandwidth section.
#' @param as_table Return a square sample-by-sample distance matrix when `TRUE`.
#' @param assay.type Assay name or index to extract when `counts` is a
#'   `SummarizedExperiment` (default `1L`).
#' @return A `dist` object for `vegan::adonis2()` or a named numeric matrix when
#'   `as_table = TRUE`. Both store the bandwidth vector as `attr(, "sigma")`.
#' @references Gretton A, Borgwardt KM, Rasch MJ, Scholkopf B, Smola A (2012).
#'   A Kernel Two-Sample Test. JMLR 13, 723-773.
#'
#'   Muandet K, Fukumizu K, Sriperumbudur B, Scholkopf B (2017). Kernel Mean
#'   Embedding of Distributions: A Review and Beyond. Foundations and Trends in
#'   Machine Learning 10(1-2), 1-141. \doi{10.1561/2200000060}.
#' @examples
#' x <- Biostrings::AAStringSet(c(p1 = "MKV", p2 = "MAL", p3 = "MKL"))
#' S4Vectors::mcols(x)$embedding <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' counts <- rbind(s1 = c(8, 1, 1), s2 = c(1, 8, 1))
#' colnames(counts) <- names(x)
#' D <- sample_mmd(counts, x)
#' attr(D, "sigma")
#' @export
sample_mmd <- function(
    counts, x = NULL, alpha = 0.5, sigma = NULL, as_table = FALSE,
    assay.type = 1L
) {
    if (!BiocBaseUtils::isTRUEorFALSE(as_table)) {
        stop("`as_table` must be TRUE or FALSE.", call. = FALSE)
    }
    input <- .sample_inputs(counts, x, alpha, assay.type = assay.type)
    n_raw <- ncol(input$P)
    dedup <- .dedup_embeddings(input$P, input$Z)
    P <- dedup$P
    Z <- dedup$Z
    if (is.null(sigma)) {
        if (n_raw >= 2L && nrow(Z) < 2L) {
            stop(
                "All protein distances are zero. Check for identical ",
                "embeddings, or pass a positive `sigma`.", call. = FALSE
            )
        }
        sigma <- .default_sigma(Z)
    }
    if (!is.numeric(sigma) || !length(sigma) || any(!is.finite(sigma)) ||
        any(sigma <= 0)) {
        stop("`sigma` must contain finite, positive number(s).", call. = FALSE)
    }
    G <- .stream_mmd_gram(P, Z, 1 / sigma^2)
    g <- diag(G)
    D <- stats::as.dist(sqrt(pmax(outer(g, g, "+") - 2 * G, 0)))
    if (as_table) D <- as.matrix(D)
    attr(D, "sigma") <- sigma
    D
}
