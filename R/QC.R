utils::globalVariables(c(
    "similarity", "protein", "partner", "tsne1", "tsne2",
    "PCo1", "PCo2", "label", "shape_var", "nn_sim", "group_var",
    "x", "y", "xend", "yend"
))

# Rotate an hclust merge tree so leaf `anchor` sits at position 1 and sibling
# subtrees with higher mean `score` come first.
.order_hclust_from <- function(hc, anchor, score) {
    leaves <- function(node) {
        if (node < 0L) return(-node)
        a <- leaves(hc$merge[node, 1L])
        b <- leaves(hc$merge[node, 2L])
        if (anchor %in% a) return(c(a, b))
        if (anchor %in% b) return(c(b, a))
        if (mean(score[a]) >= mean(score[b])) c(a, b) else c(b, a)
    }
    leaves(nrow(hc$merge))
}

# Orthogonal line segments for an hclust dendrogram over reordered leaves `ord`
# at x = 1..n above `y_base`.
.dendrogram_segments <- function(hc, ord, y_base, tree_h) {
    m <- nrow(hc$merge)
    h <- cummax(pmax(hc$height, 0))
    raw_y <- if (max(h) > 0) h / max(h) else rep(0.5, m)
    yh <- numeric(m)
    nx <- numeric(m)
    segs <- vector("list", m)
    pos_of <- function(idx) {
        if (idx < 0L) c(match(-idx, ord), 0) else c(nx[idx], yh[idx])
    }
    for (k in seq_len(m)) {
        L <- pos_of(hc$merge[k, 1L])
        R <- pos_of(hc$merge[k, 2L])
        yh[k] <- max(raw_y[k], L[2L] + 0.08, R[2L] + 0.08)
        nx[k] <- 0.5 * (L[1L] + R[1L])
    }
    scale_f <- tree_h / max(yh)
    for (k in seq_len(m)) {
        L <- pos_of(hc$merge[k, 1L])
        R <- pos_of(hc$merge[k, 2L])
        xL <- L[1L]
        xR <- R[1L]
        yL <- y_base + L[2L] * scale_f
        yR <- y_base + R[2L] * scale_f
        yk <- y_base + yh[k] * scale_f
        segs[[k]] <- data.frame(
            x = c(xL, xR, xL), y = c(yL, yR, yk),
            xend = c(xL, xR, xR), yend = c(yk, yk, yk)
        )
    }
    do.call(rbind, segs)
}

.resolve_tsne_labels <- function(color, ids) {
    lbl <- as.character(color[ids])
    top <- as.character(utils::head(
        names(sort(table(lbl), decreasing = TRUE)), 12L
    ))
    overflow <- !is.na(lbl) & !lbl %in% top
    other_label <- NULL
    if (any(overflow)) {
        other_label <- if ("other" %in% top) "(other)" else "other"
        while (other_label %in% top) {
            other_label <- paste0(other_label, "*")
        }
        lbl[overflow] <- other_label
    }
    fac <- factor(lbl, c(top, other_label))
    is_other <- if (is.null(other_label)) {
        rep(FALSE, length(fac))
    } else {
        !is.na(fac) & fac == other_label
    }
    list(label = fac, ord = order(!is.na(fac), !is_other))
}

#' Plot protein embeddings with t-SNE
#'
#' Two-dimensional t-SNE of the unit-norm protein embeddings, one point per
#' protein. On unit-norm rows squared Euclidean distance equals twice one minus
#' cosine similarity, so t-SNE's Gaussian affinities reflect cosine distance
#' (one minus the predicted TM-score for TM-Vec) while scaling in `O(n log n)`
#' time and linear memory via a vantage-point tree. Read it for
#' neighbourhoods: proteins that sit together are close in embedding space, but
#' t-SNE does not preserve the distances between clusters or their sizes. The
#' layout is stochastic; call [set.seed()] first to reproduce it.
#'
#' @param x Proteins with embeddings, from [embed_proteins()].
#' @param perplexity t-SNE perplexity. Defaults to 30, or the largest value
#'   t-SNE accepts when there are fewer than 91 proteins.
#' @param color Optional labels to colour by, such as a functional class: a
#'   vector named by protein. The 12 most frequent labels get colours, the
#'   rest are drawn as `"other"`, and proteins without a label are grey.
#' @return A ggplot object whose `data` holds the t-SNE coordinates (and
#'   the `label` used for colour). Needs the `ggplot2` and `Rtsne`
#'   packages.
#' @examples
#' data(simulate_cog, package = "embedome")
#' x <- simulate_cog$proteins
#' if (requireNamespace("ggplot2", quietly = TRUE) &&
#'     requireNamespace("Rtsne", quietly = TRUE)) {
#'     set.seed(1)
#'     plot_tsne(x)
#' }
#' @export
plot_tsne <- function(x, perplexity = NULL, color = NULL) {
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("Package `ggplot2` is required for plot_tsne().", call. = FALSE)
    }
    if (!requireNamespace("Rtsne", quietly = TRUE)) {
        stop("Package `Rtsne` is required for plot_tsne().", call. = FALSE)
    }
    Z <- .embeddings(x)
    n <- nrow(Z)
    if (!is.null(color)) {
        if (is.null(names(color))) {
            stop("`color` must be named by protein.", call. = FALSE)
        }
        if (anyDuplicated(names(color))) {
            stop("`color` must not have duplicate names.", call. = FALSE)
        }
    }
    if (n < 4L) {
        stop("t-SNE needs at least 4 proteins.", call. = FALSE)
    }
    max_perp <- (n - 1) / 3
    if (is.null(perplexity)) {
        perplexity <- min(30, floor(max_perp))
    } else if (!is.numeric(perplexity) || length(perplexity) != 1L ||
        !is.finite(perplexity) || perplexity <= 0 || perplexity > max_perp) {
        stop(
            "`perplexity` must be a single positive number at most ",
            sprintf("%.2f", max_perp), " for ", n, " proteins.", call. = FALSE
        )
    }
    fit <- Rtsne::Rtsne(
        Z, pca = FALSE, check_duplicates = FALSE, perplexity = perplexity
    )
    df <- data.frame(
        protein = rownames(Z), tsne1 = fit$Y[, 1], tsne2 = fit$Y[, 2]
    )
    size <- if (n > 2000L) 0.4 else 1.5
    p <- ggplot2::ggplot(df, ggplot2::aes(tsne1, tsne2)) +
        ggplot2::labs(x = "t-SNE 1", y = "t-SNE 2") +
        ggplot2::theme_minimal() +
        ggplot2::theme(
            axis.text = ggplot2::element_blank(),
            axis.ticks = ggplot2::element_blank()
        )
    if (is.null(color)) {
        return(p + ggplot2::geom_point(alpha = 0.6, size = size))
    }
    res <- .resolve_tsne_labels(color, df$protein)
    df$label <- res$label
    p$data <- df[res$ord, ]
    p + ggplot2::geom_point(
        ggplot2::aes(colour = label), alpha = 0.7, size = size
    ) +
        ggplot2::scale_colour_discrete(
            na.value = "grey75", drop = FALSE,
            labels = function(l) ifelse(is.na(l), "unlabelled", l)
        ) +
        ggplot2::guides(colour = ggplot2::guide_legend(
            override.aes = list(size = 2.5, alpha = 1)
        )) +
        ggplot2::labs(colour = NULL)
}

.prepare_bin_plot <- function(bins, bin, S) {
    S <- .check_sim(S)
    if (!is.list(bins) || !is.list(bins$clusters) ||
        is.null(bins$representatives) || is.null(bins$membership) ||
        is.null(bins$graph)) {
        stop("`bins` must be a bin_proteins() result.", call. = FALSE)
    }
    if (length(bin) != 1L || !bin %in% names(bins$clusters)) {
        stop("`bin` must name one bin, e.g. \"bin1\".", call. = FALSE)
    }
    if (!identical(rownames(S), names(bins$membership))) {
        stop(
            "`S` does not hold the proteins of `bins` in the same order; ",
            "pass the matrix given to bin_proteins().", call. = FALSE
        )
    }
    n_edges <- nrow(.similarity_edges(S))
    if (n_edges != bins$graph[["edges"]]) {
        stop(
            "`S` has ", n_edges, " edges but `bins` was built from ",
            bins$graph[["edges"]],
            "; pass the matrix given to bin_proteins().", call. = FALSE
        )
    }
    members <- bins$clusters[[bin]]
    if (length(members) < 2L) {
        stop("`", bin, "` holds one protein; no pair to plot.", call. = FALSE)
    }
    medoid <- bins$representatives[[bin]]
    M <- as.matrix(S[members, members])
    hc <- stats::hclust(stats::as.dist(pmax(1 - M, 0)), method = "average")
    ord <- if (length(members) == 2L) {
        order(members != medoid)
    } else {
        .order_hclust_from(hc, match(medoid, members), M[medoid, ])
    }
    members <- members[ord]
    R <- M[ord, ord]
    R[R == 0] <- NA
    n <- length(members)
    p_fac <- factor(rep(members, times = n), members)
    q_fac <- factor(rep(members, each = n), rev(members))
    df <- data.frame(
        protein = p_fac, partner = q_fac,
        x = as.integer(p_fac), y = as.integer(q_fac),
        similarity = as.numeric(R)
    )
    list(df = df, members = members, hc = hc, ord = ord)
}

.elide_names <- function(v, name_max) {
    left <- (name_max - 1L) %/% 2L
    right <- name_max - 1L - left
    ifelse(
        nchar(v) <= name_max, v,
        paste0(
            substr(v, 1L, left), "\u2026",
            substring(v, nchar(v) - right + 1L)
        )
    )
}

#' Plot the similarity matrix and dendrogram inside one bin
#'
#' Heatmap of every pairwise similarity among one bin's members, anchored at
#' the bin representative and ordered by average-linkage clustering, with an
#' optional dendrogram above the matrix. Colour is the pair's edge weight in
#' `S`; a light-grey cell is not a direct edge. A single outlier bridged into
#' the bin shows a mostly grey row/column and an outer dendrogram branch; two
#' merged subfamilies show two diagonal blocks split at the root of the
#' dendrogram with grey cells between them.
#'
#' @param bins Result of [bin_proteins()].
#' @param bin Bin name, e.g. `"bin1"`.
#' @param S The similarity matrix given to [bin_proteins()].
#' @param label_max Above this many members, accessions and numeric labels are
#'   dropped.
#' @param name_max Accessions longer than this are elided in the middle.
#' @param show_tree Draw the average-linkage dendrogram above the heatmap
#'   (default `TRUE`).
#' @return A ggplot object whose `data` holds each pair's `similarity` (`NA`
#'   where not an edge). Needs the `ggplot2` package.
#' @examples
#' data(simulate_cog, package = "embedome")
#' S <- protein_similarity(simulate_cog$proteins)
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'     plot_bin_similarity(bin_proteins(S), "bin1", S)
#' }
#' @export
plot_bin_similarity <- function(
    bins, bin, S, label_max = 20L, name_max = 25L, show_tree = TRUE
) {
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("Package `ggplot2` is required.", call. = FALSE)
    }
    .check_whole_number(label_max, "label_max", min = 0L)
    .check_whole_number(name_max, "name_max", min = 3L)
    stopifnot(isTRUE(show_tree) || isFALSE(show_tree))
    prep <- .prepare_bin_plot(bins, bin, S)
    df <- prep$df
    n <- length(prep$members)
    p <- ggplot2::ggplot(df, ggplot2::aes(x, y)) +
        ggplot2::geom_tile(ggplot2::aes(fill = similarity)) +
        ggplot2::scale_fill_viridis_c(limits = c(0, 1), na.value = "grey85")
    if (n <= label_max) {
        txt_aes <- ggplot2::aes(
            label = sprintf("%.2f", similarity), color = similarity > 0.5
        )
        cols <- c(`FALSE` = "white", `TRUE` = "black")
        p <- p + ggplot2::geom_text(
            data = df[!is.na(df$similarity), ], mapping = txt_aes,
            size = 2.6, show.legend = FALSE
        ) + ggplot2::scale_color_manual(values = cols)
    }
    if (show_tree) {
        th <- max(1.1, 0.18 * n)
        segs <- .dendrogram_segments(prep$hc, prep$ord, n + 0.58, th)
        p <- p + ggplot2::geom_segment(
            data = segs, ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
            inherit.aes = FALSE, colour = "grey30", linewidth = 0.45
        )
    }
    ylabs <- .elide_names(rev(prep$members), name_max)
    p <- p +
        ggplot2::scale_x_continuous(
            breaks = NULL, expand = ggplot2::expansion(mult = c(0.02, 0.03))
        ) +
        ggplot2::scale_y_continuous(
            breaks = seq_len(n), labels = ylabs,
            expand = ggplot2::expansion(mult = c(0.02, 0.04))
        ) +
        ggplot2::coord_fixed(clip = "off") +
        ggplot2::labs(x = NULL, y = NULL, title = sprintf("%s: %d proteins",
            bin, n)) +
        ggplot2::theme_minimal() +
        ggplot2::theme(panel.grid = ggplot2::element_blank())
    no_txt <- ggplot2::theme(axis.text.y = ggplot2::element_blank())
    if (n > label_max) p + no_txt else p
}

.align_aes_vec <- function(v, ids, arg, what = "sample") {
    if (is.null(v)) return(NULL)
    if (!is.null(names(v))) {
        if (anyDuplicated(names(v))) {
            stop("`", arg, "` must not have duplicate names.", call. = FALSE)
        }
        return(v[ids])
    }
    if (length(v) != length(ids)) {
        stop(
            "`", arg, "` must be named by ", what, " or have length ",
            length(ids), ".", call. = FALSE
        )
    }
    v
}

.compute_pcoa_df <- function(D) {
    if (inherits(D, "dist")) {
        ids <- attr(D, "Labels")
        M <- as.matrix(D)
    } else if ((is.matrix(D) && is.numeric(D)) || inherits(D, "dMatrix")) {
        M <- as.matrix(D)
        ids <- rownames(M)
    } else {
        stop(
            "`D` must be a `dist` object or symmetric numeric matrix.",
            call. = FALSE
        )
    }
    .check_ids(ids, "Sample")
    if (nrow(M) < 3L || !isSymmetric(M) || any(!is.finite(M)) || any(M < 0) ||
        any(abs(diag(M)) > 1e-12)) {
        stop(
            "`D` must be a finite, non-negative symmetric distance with zero ",
            "diagonal over at least 3 samples.", call. = FALSE
        )
    }
    diag(M) <- 0
    if (all(M == 0)) {
        pts <- matrix(0, nrow(M), 2L)
        pct <- c(0, 0)
    } else {
        fit <- stats::cmdscale(stats::as.dist(M), k = 2L, eig = TRUE)
        pts <- fit$points
        if (ncol(pts) < 2L) {
            pts <- cbind(pts, matrix(0, nrow(M), 2L - ncol(pts)))
        }
        pos <- pmax(fit$eig, 0)
        pct <- if (sum(pos) > 0) 100 * pos[seq_len(2L)] / sum(pos) else c(0, 0)
    }
    df <- data.frame(
        sample = ids, PCo1 = pts[, 1], PCo2 = pts[, 2], row.names = NULL
    )
    list(df = df, pct = pct, ids = ids)
}

#' Principal coordinates plot of sample distances
#'
#' Two-dimensional principal coordinates analysis ([stats::cmdscale()]) of a
#' sample-by-sample distance matrix or `dist` object such as [sample_mmd()] or
#' `vegan::vegdist()`, reporting the percentage of positive eigenvalue variance
#' on each axis and optionally outlining groups by their convex hulls.
#'
#' @param D A `dist` object or symmetric non-negative numeric distance matrix
#'   over at least 3 named samples.
#' @param color Optional sample grouping or numeric covariate for point colour,
#'   either named by sample or in the sample order of `D`.
#' @param shape Optional discrete sample variable for point shape, named by
#'   sample or in the sample order of `D`.
#' @param hull Logical (default `TRUE`). When `color` is discrete, outline each
#'   group of at least 3 samples by its convex hull.
#' @return A ggplot object whose `data` holds `sample`, `PCo1`, `PCo2` (and
#'   `label` / `shape_var` when supplied). Needs the `ggplot2` package.
#' @examples
#' data(simulate_cog, package = "embedome")
#' D <- sample_mmd(simulate_cog$counts, simulate_cog$proteins)
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'     plot_pcoa(D, color = simulate_cog$samples$group)
#' }
#' @export
plot_pcoa <- function(D, color = NULL, shape = NULL, hull = TRUE) {
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("Package `ggplot2` is required for plot_pcoa().", call. = FALSE)
    }
    stopifnot(isTRUE(hull) || isFALSE(hull))
    res <- .compute_pcoa_df(D)
    df <- res$df
    col_v <- .align_aes_vec(color, res$ids, "color", "sample")
    shp_v <- .align_aes_vec(shape, res$ids, "shape", "sample")
    if (!is.null(col_v)) df$label <- col_v
    if (!is.null(shp_v)) df$shape_var <- as.factor(shp_v)

    p <- ggplot2::ggplot(df, ggplot2::aes(PCo1, PCo2))
    has_groups <- !is.null(col_v) && !is.numeric(col_v) && any(!is.na(df$label))
    if (hull && has_groups) {
        keep <- !is.na(df$label)
        spl <- split(df[keep, , drop = FALSE], df$label[keep], drop = TRUE)
        spl <- Filter(function(g) nrow(g) >= 3L, spl)
        if (length(spl)) {
            hulls <- do.call(rbind, lapply(spl, function(g) {
                g[grDevices::chull(g$PCo1, g$PCo2), , drop = FALSE]
            }))
            p <- p + ggplot2::geom_polygon(
                data = hulls, ggplot2::aes(colour = label, group = label),
                fill = NA, show.legend = FALSE
            )
        }
    }
    mapping <- if (!is.null(col_v) && !is.null(shp_v)) {
        ggplot2::aes(colour = label, shape = shape_var)
    } else if (!is.null(col_v)) {
        ggplot2::aes(colour = label)
    } else if (!is.null(shp_v)) {
        ggplot2::aes(shape = shape_var)
    }
    p + ggplot2::geom_point(mapping = mapping, size = 2) +
        ggplot2::labs(
            x = sprintf("PCo1 (%.1f%%)", res$pct[1]),
            y = sprintf("PCo2 (%.1f%%)", res$pct[2]),
            colour = NULL, shape = NULL
        ) +
        ggplot2::theme_minimal()
}

#' Inspect nearest-neighbour similarities across a protein catalog
#'
#' Computes each protein's highest cosine similarity to another protein in `x`
#' in memory-bounded blocks (up to 2,048 proteins) and plots a stacked histogram
#' alongside the fold-similarity threshold `min_sim`. Proteins to the left of
#' `min_sim` have no same-fold candidate in the catalog and remain singletons in
#' [bin_proteins()].
#'
#' @param x Proteins with embeddings from [embed_proteins()], at least 2.
#' @param min_sim Reference similarity line (default `0.5`, the conventional
#'   TM-score fold boundary used by [protein_similarity()]).
#' @param group Optional discrete label per protein (named by protein, or in
#'   the order of `x`) to compare stacked distributions across subsets such as
#'   annotated vs unannotated proteins.
#' @return A ggplot object whose `data` holds `protein`, `length`, `nn_sim`
#'   (and `group_var` when supplied). Needs the `ggplot2` package.
#' @examples
#' data(simulate_cog, package = "embedome")
#' role <- simulate_cog$annotation$role
#' grp <- ifelse(role == "background", "background", "enriched COG")
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'     plot_embedding_qc(simulate_cog$proteins, min_sim = 0.5, group = grp)
#' }
#' @export
plot_embedding_qc <- function(x, min_sim = 0.5, group = NULL) {
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop(
            "Package `ggplot2` is required for plot_embedding_qc().",
            call. = FALSE
        )
    }
    if (!is.numeric(min_sim) || length(min_sim) != 1L || !is.finite(min_sim) ||
        min_sim < -1 || min_sim > 1) {
        stop("`min_sim` must be a single number in [-1, 1].", call. = FALSE)
    }
    Z <- .embeddings(x)
    if (identical(S4Vectors::metadata(x)$head, "esm2")) {
        warning(
            "`x` holds uncalibrated ESM-2 embeddings (`model = \"",
            S4Vectors::metadata(x)$model, "\"`), where `min_sim = 0.5` does ",
            "not mark a structural fold boundary.", call. = FALSE
        )
    }
    n <- nrow(Z)
    if (n < 2L) {
        stop("plot_embedding_qc() needs at least 2 proteins.", call. = FALSE)
    }
    nn <- rep(-Inf, n)
    block <- .block_width(n)
    for (start in seq(1L, n, by = block)) {
        idx <- start:min(n, start + block - 1L)
        S_blk <- tcrossprod(Z[idx, , drop = FALSE], Z)
        S_blk[cbind(seq_along(idx), idx)] <- -Inf
        nn[idx] <- apply(S_blk, 1L, max)
    }
    df <- data.frame(
        protein = rownames(Z), length = as.integer(Biostrings::width(x)),
        nn_sim = pmin(pmax(nn, -1), 1), row.names = NULL
    )
    grp <- .align_aes_vec(group, rownames(Z), "group", "protein")
    if (!is.null(grp)) df$group_var <- as.factor(grp)

    p <- if (is.null(grp)) {
        ggplot2::ggplot(df, ggplot2::aes(nn_sim)) +
            ggplot2::geom_histogram(bins = 30L, colour = "white")
    } else {
        ggplot2::ggplot(df, ggplot2::aes(nn_sim, fill = group_var)) +
            ggplot2::geom_histogram(bins = 30L, colour = "white") +
            ggplot2::labs(fill = NULL)
    }
    p + ggplot2::geom_vline(
        xintercept = min_sim, linetype = "dashed", colour = "blue"
    ) +
        ggplot2::labs(
            x = "Nearest-neighbour cosine similarity", y = "Count"
        ) +
        ggplot2::theme_minimal()
}
