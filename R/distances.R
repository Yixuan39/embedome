.unpack_se_mmd <- function(counts, x) {
    if (!inherits(counts, "SummarizedExperiment")) {
        return(list(counts = counts, Z = .embeddings(x)))
    }
    if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
        stop(
            "Package `SummarizedExperiment` is required to pass a ",
            "SummarizedExperiment object.", call. = FALSE
        )
    }
    mat <- Matrix::t(SummarizedExperiment::assay(counts))
    if (is.null(x)) {
        Z <- SummarizedExperiment::rowData(counts)$embedding
        if (!is.matrix(Z) || !is.numeric(Z) || nrow(Z) != nrow(counts)) {
            stop(
                "Supply `x` (an AAStringSet from embed_proteins()) or store ",
                "an `embedding` matrix in `rowData(counts)$embedding`.",
                call. = FALSE
            )
        }
        .check_ids(rownames(counts), "Protein")
        rownames(Z) <- rownames(counts)
        Z <- Z / sqrt(rowSums(Z^2))
        if (any(bad <- !is.finite(rowSums(Z)))) {
            stop(
                "Embedding row(s) with zero or non-finite norm, e.g. ",
                rownames(counts)[which(bad)[1]], ".", call. = FALSE
            )
        }
    } else {
        Z <- .embeddings(x)
    }
    list(counts = mat, Z = Z)
}

# Power-weighted compositions `P` over the proteins seen in any sample, and
# their unit-norm embeddings `Z` in the same order.
.sample_inputs <- function(counts, x, alpha) {
    unpacked <- .unpack_se_mmd(counts, x)
    counts <- unpacked$counts
    Z <- unpacked$Z
    if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
        alpha < 0) {
        stop(
            "`alpha` must be a single finite, non-negative number.",
            call. = FALSE
        )
    }
    sparse <- inherits(counts, "sparseMatrix")
    if (sparse) {
        if (!inherits(counts, "dMatrix")) {
            stop("`counts` must be numeric.", call. = FALSE)
        }
        stopifnot(all(is.finite(counts@x)), all(counts@x >= 0))
    } else {
        counts <- as.matrix(counts)
        stopifnot(
            is.numeric(counts), all(is.finite(counts)), all(counts >= 0)
        )
    }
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
    rs <- if (sparse) Matrix::rowSums(counts) else rowSums(counts)
    if (any(empty <- rs == 0)) {
        stop(
            "Sample(s) with no counts: ",
            paste(rownames(counts)[empty], collapse = ", "), ".", call. = FALSE
        )
    }
    cs <- if (sparse) Matrix::colSums(counts) else colSums(counts)
    counts <- counts[, cs > 0, drop = FALSE]
    if (sparse) counts <- as.matrix(counts)
    W <- if (alpha == 0) sign(counts) else (counts / rowSums(counts))^alpha
    list(P = W / rowSums(W), Z = Z[colnames(counts), , drop = FALSE])
}

# sample_mmd()'s default multi-scale bandwidths: the 1%, 10% and 50% quantiles
# of positive pairwise Euclidean distances between unit-norm proteins. Sorted by
# accession first so column order never changes tie-breaking or grid subsampling
# on large catalogs.
.default_sigma <- function(Z) {
    r <- nrow(Z)
    if (r < 2L) return(c(1, 1, 1))
    Z <- Z[order(rownames(Z)), , drop = FALSE]
    if (r > 5000L) {
        idx <- unique(round(seq(1L, r, length.out = 4096L)))
        Z <- Z[idx, , drop = FALSE]
    }
    S <- tcrossprod(Z)
    d <- sqrt(pmax(2 * (1 - S[upper.tri(S)]), 0))
    d <- d[d > 0]
    if (!length(d)) {
        stop(
            "All protein distances are zero. Check for identical ",
            "embeddings, or pass a positive `sigma`.", call. = FALSE
        )
    }
    stats::quantile(d, probs = c(0.01, 0.10, 0.50), names = FALSE)
}

#' MMD distance between samples
#'
#' Treats each sample as a weighted distribution over protein embeddings and
#' returns the maximum mean discrepancy between those distributions under a
#' positive-semidefinite Gaussian mixture kernel on Euclidean distance. On the
#' unit-norm embeddings each component kernel is
#' `exp(-(1 - cosine similarity) / sigma_m^2)`; for TM-Vec, cosine similarity
#' is the predicted TM-score.
#'
#' Proteins with zero abundance in every sample are dropped first. Within each
#' sample, relative abundances `p_i` are raised to `alpha` and renormalised to
#' `p_i^alpha / sum_j p_j^alpha`. The default `alpha = 0.5` (Hellinger
#' weighting) moderates the influence of hyper-abundant housekeeping proteins
#' while retaining abundance information; `alpha = 1` uses untransformed
#' relative abundances and `alpha = 0` gives every detected protein equal
#' weight (presence/absence).
#'
#' @section Estimator:
#' This is the exact MMD between the observed weighted distributions,
#' including within-sample diagonal terms. As an estimate of a population MMD
#' it is the biased plug-in form. The unbiased U-statistic estimates squared
#' population MMD and can be negative, so it is not used as a sample distance
#' for ordination or PERMANOVA.
#'
#' @section Memory:
#' Zero-abundance proteins are removed across all samples in `counts` first.
#' Sample-by-kernel products are accumulated in protein blocks rather than
#' materialising the full protein-by-protein kernel at once, keeping memory
#' linear in the number of retained proteins.
#'
#' @section Bandwidth:
#' `sigma = NULL` uses an equal-weight mixture of three Gaussian kernels set at
#' the 1%, 10% and 50% quantiles of the positive pairwise Euclidean distances
#' between the retained proteins (on catalogs above 5,000 proteins, estimated
#' deterministically over an accession-ordered grid of 4,096 proteins). It
#' therefore moves when a new sample brings in new proteins; the bandwidth
#' vector used is returned as `attr(, "sigma")`, so pass it back to hold the
#' kernel fixed. Supplying a single number uses one Gaussian kernel; for TM-Vec
#' embeddings, `sigma = sqrt(1 - t)` puts that kernel's `1/e` point at
#' predicted TM-score `t`.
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
#'   Hellinger weighting). `1` uses raw relative abundances; `0` uses
#'   presence/absence.
#' @param sigma Numeric vector of positive Gaussian kernel bandwidths, or
#'   `NULL` (default) for the data-driven three-scale mixture; see the
#'   Bandwidth section.
#' @param as_table Return a square sample-by-sample distance matrix when `TRUE`.
#' @return A `dist` object for `vegan::adonis2()` or a named numeric matrix when
#'   `as_table = TRUE`. Both store the bandwidth vector as `attr(, "sigma")`.
#' @references Gretton et al. (2012). A Kernel Two-Sample Test. JMLR 13,
#'   723-773.
#' @examples
#' x <- Biostrings::AAStringSet(c(p1 = "MKV", p2 = "MAL", p3 = "MKL"))
#' S4Vectors::mcols(x)$embedding <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' counts <- rbind(s1 = c(8, 1, 1), s2 = c(1, 8, 1))
#' colnames(counts) <- names(x)
#' D <- sample_mmd(counts, x)
#' attr(D, "sigma")
#' @export
sample_mmd <- function(
    counts, x = NULL, alpha = 0.5, sigma = NULL, as_table = FALSE
) {
    if (!isTRUE(as_table) && !isFALSE(as_table)) {
        stop("`as_table` must be TRUE or FALSE.", call. = FALSE)
    }
    input <- .sample_inputs(counts, x, alpha)
    P <- input$P
    Z <- input$Z
    if (is.null(sigma)) sigma <- .default_sigma(Z)
    if (!is.numeric(sigma) || !length(sigma) || any(!is.finite(sigma)) ||
        any(sigma <= 0)) {
        stop("`sigma` must contain finite, positive number(s).", call. = FALSE)
    }

    r <- ncol(P)
    PK <- matrix(0, nrow(P), r)
    inv_s2 <- 1 / sigma^2
    block <- 2048L
    for (start in seq(1L, r, by = block)) {
        idx <- start:min(r, start + block - 1L)
        d2 <- pmin(tcrossprod(Z, Z[idx, , drop = FALSE]) - 1, 0)
        if (length(inv_s2) == 1L) {
            K_blk <- exp(d2 * inv_s2)
        } else {
            K_blk <- matrix(0, nrow(d2), ncol(d2))
            for (s2 in inv_s2) K_blk <- K_blk + exp(d2 * s2)
            K_blk <- K_blk * (1 / length(inv_s2))
        }
        K_blk[cbind(idx, seq_along(idx))] <- 1
        PK[, idx] <- P %*% K_blk
    }
    G <- tcrossprod(PK, P)
    g <- diag(G)
    # Every component kernel is PSD, so a negative squared distance is rounding.
    D <- stats::as.dist(sqrt(pmax(outer(g, g, "+") - 2 * G, 0)))
    if (as_table) D <- as.matrix(D)
    attr(D, "sigma") <- sigma
    D
}
