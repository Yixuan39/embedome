.k_min_fold_length <- 30L
.k_max_hauser_cell <- 12.75 # Exact supremum of BLOSUM62 + Hauser bias (102/8)

.check_whole_number <- function(x, arg, min = 1L) {
    if (!BiocBaseUtils::isScalarNumber(x) ||
        x < min || x != floor(x) || x > .Machine$integer.max) {
        stop(
            "`", arg, "` must be a whole number greater than or equal to ",
            min, ".", call. = FALSE
        )
    }
}

.check_unit_interval <- function(x, arg) {
    if (!BiocBaseUtils::isScalarNumber(x) || x < 0 || x > 1) {
        stop("`", arg, "` must be a single number in [0, 1].", call. = FALSE)
    }
}

.bits_to_raw_score <- function(bits) {
    (bits * log(2) + log(0.041)) / 0.267
}

.raw_score_to_bits <- function(score) {
    (0.267 * score - log(0.041)) / log(2)
}

# Exact, lossless sequence-length feasibility pre-filter derived strictly from
# `(min_bitscore, min_coverage)`:
# - When `do_align` (`min_bitscore > 0`): bounds the maximum achievable
#   Hauser-adjusted score over `l_short` residue pairs (`<= 12.75` per cell)
#   minus any mandatory affine deletion `11 + (s_min - l_short)` required on the
#   longer sequence to reach `span / l_long >= min_coverage`.
# - When `!do_align` (`min_bitscore <= 0`): enforces `l_short / l_long >=
#   min_coverage` when `min_coverage > 0`.
.length_compatible <- function(lp, lq, do_align, min_raw, min_coverage) {
    l_short <- pmin(lp, lq)
    l_long <- pmax(lp, lq)
    if (!do_align) {
        if (min_coverage <= 0) return(rep(TRUE, length(l_short)))
        return(l_short / l_long >= min_coverage)
    }
    s_min <- if (min_coverage > 0) {
        sm <- floor(min_coverage * l_long)
        sm + (sm / l_long < min_coverage)
    } else {
        0
    }
    gap_pen <- ifelse(s_min > l_short, 11 + s_min - l_short, 0)
    (.k_max_hauser_cell * l_short - gap_pen + 1e-9) >= min_raw
}

.refine_near_one <- function(Z, r_glob, c_glob, min_sim) {
    sq_diff <- -2 * .exact_half_sqdist(Z, Z, r_glob, c_glob)
    s_val <- ifelse(sq_diff == 0, 1, pmin(pmax(1 - 0.5 * sq_diff, 0), 1))
    ok <- if (min_sim >= 1) sq_diff == 0 else s_val >= min_sim
    list(i = r_glob[ok], j = c_glob[ok], s = s_val[ok])
}

.scan_upper_block <- function(
    Z, lens, rows, cols, floor_sim, near_one, min_sim, do_align, min_raw,
    min_coverage
) {
    S_blk <- pmin(pmax(
        tcrossprod(Z[rows, , drop = FALSE], Z[cols, , drop = FALSE]), 0
    ), 1)
    rc <- which(S_blk > 0 & S_blk >= floor_sim, arr.ind = TRUE)
    if (!nrow(rc)) return(NULL)
    r_g <- rows[rc[, 1L]]
    c_g <- cols[rc[, 2L]]
    up <- r_g < c_g
    if (!any(up)) return(NULL)
    r_g <- r_g[up]
    c_g <- c_g[up]
    s_v <- S_blk[cbind(rc[up, 1L], rc[up, 2L])]
    if (near_one) {
        ref <- .refine_near_one(Z, r_g, c_g, min_sim)
        r_g <- ref$i; c_g <- ref$j; s_v <- ref$s
        if (!length(r_g)) return(NULL)
    }
    ok <- .length_compatible(
        lens[r_g], lens[c_g], do_align, min_raw, min_coverage
    )
    if (!any(ok)) return(NULL)
    list(i = r_g[ok], j = c_g[ok], s = s_v[ok])
}

# Scans upper-triangular blocks for pairs (i < j) passing `min_sim` (with
# strictly positive cosine) and `.length_compatible()`, streaming bounded
# 1,000,000-pair batches through `align_fn` when supplied so unverified O(n^2)
# candidate lists never accumulate in memory.
.candidate_pairs <- function(
    Z, lens, min_sim, do_align = FALSE, min_raw = -1, min_coverage = 0.5,
    align_fn = NULL
) {
    n <- nrow(Z)
    if (n < 2L) return(list(i = integer(), j = integer(), s = numeric()))
    buf_i <- buf_j <- buf_s <- out_i <- out_j <- out_s <- list()
    buf_n <- out_k <- 0L
    flush_buf <- function() {
        if (!buf_n) return()
        ci <- unlist(buf_i, use.names = FALSE)
        cj <- unlist(buf_j, use.names = FALSE)
        cs <- unlist(buf_s, use.names = FALSE)
        buf_i <<- buf_j <<- buf_s <<- list()
        buf_n <<- 0L
        kp <- if (is.null(align_fn)) rep(TRUE, length(ci)) else align_fn(ci, cj)
        if (any(kp)) {
            out_k <<- out_k + 1L
            out_i[[out_k]] <<- ci[kp]
            out_j[[out_k]] <<- cj[kp]
            out_s[[out_k]] <<- cs[kp]
        }
    }
    block <- .block_width(n)
    near_one <- min_sim > 1 - 1e-12
    floor_sim <- if (near_one) min_sim - 1e-12 else min_sim
    for (start in seq(1L, n - 1L, by = block)) {
        hit <- .scan_upper_block(
            Z, lens, start:min(n - 1L, start + block - 1L), (start + 1L):n,
            floor_sim, near_one, min_sim, do_align, min_raw, min_coverage
        )
        if (!is.null(hit)) {
            slot <- length(buf_i) + 1L
            buf_i[[slot]] <- hit$i
            buf_j[[slot]] <- hit$j
            buf_s[[slot]] <- hit$s
            buf_n <- buf_n + length(hit$i)
            if (!is.null(align_fn) && buf_n >= 1000000L) flush_buf()
        }
    }
    flush_buf()
    if (!out_k) return(list(i = integer(), j = integer(), s = numeric()))
    list(
        i = unlist(out_i, use.names = FALSE),
        j = unlist(out_j, use.names = FALSE),
        s = unlist(out_s, use.names = FALSE)
    )
}

# Reweights verified edges (i < j, cosine `s`) by full-neighbourhood
# Szymkiewicz-Simpson topological overlap (self included):
#   W_ij = s_ij * |N(i) \cap N(j)| / min(|N(i)|, |N(j)|).
.tom_graph <- function(i, j, s, n, ids) {
    if (!length(i)) {
        return(Matrix::sparseMatrix(
            i = seq_len(n), j = seq_len(n), x = rep(1, n),
            dims = c(n, n), dimnames = list(ids, ids), symmetric = TRUE
        ))
    }
    N_mat <- Matrix::sparseMatrix(
        i = c(i, j, seq_len(n)), j = c(j, i, seq_len(n)),
        x = 1, dims = c(n, n)
    )
    deg <- Matrix::rowSums(N_mat)
    inter <- numeric(length(i))
    block <- .block_width(n)
    for (start in seq(1L, n, by = block)) {
        hi <- min(n, start + block - 1L)
        e <- which(i >= start & i <= hi)
        if (!length(e)) next
        blk <- Matrix::tcrossprod(N_mat[start:hi, , drop = FALSE], N_mat)
        inter[e] <- blk[cbind(i[e] - start + 1L, j[e])]
    }
    tom <- inter / pmax(pmin(deg[i], deg[j]), 1)
    w <- pmin(tom * s, 1)
    ok <- w > 0
    S <- Matrix::sparseMatrix(
        i = i[ok], j = j[ok], x = w[ok], dims = c(n, n),
        dimnames = list(ids, ids), symmetric = TRUE
    )
    diag(S) <- 1
    S
}

# Single-call convenience wrapper over the production HauserCatalog path.
cpp_sw_hauser <- function(
    seqs, ii, jj, min_score, use_comp, compute_coverage = TRUE
) {
    cat_xp <- cpp_make_hauser_catalog(seqs, use_comp, 1L)
    cpp_sw_hauser_catalog(cat_xp, ii, jj, min_score, compute_coverage, 1L)
}

.align_pairs_hauser <- function(
    ij, seqs, min_bitscore, BPPARAM, progress = FALSE, use_comp = TRUE,
    catalog = NULL, compute_coverage = TRUE
) {
    if (!nrow(ij)) return(list(bits = numeric(), coverage = numeric()))
    if (progress) {
        message("Aligning ", nrow(ij), " candidate protein pairs.")
    }
    min_sc <- if (is.finite(min_bitscore) && min_bitscore > 0) {
        .bits_to_raw_score(min_bitscore)
    } else {
        -1
    }
    n_threads <- max(1L, as.integer(BiocParallel::bpnworkers(BPPARAM)))
    if (is.null(catalog)) {
        catalog <- cpp_make_hauser_catalog(seqs, use_comp, n_threads)
    }
    out <- cpp_sw_hauser_catalog(
        catalog, ij[, 1L], ij[, 2L], min_sc, isTRUE(compute_coverage),
        n_threads
    )
    list(bits = .raw_score_to_bits(out$score), coverage = out$coverage)
}

.alignment_pass <- function(
    ij, seqs, min_bitscore, min_coverage, BPPARAM, progress = FALSE,
    catalog = NULL
) {
    if (!nrow(ij)) return(logical())
    need_cov <- min_coverage > 0
    aln <- .align_pairs_hauser(
        ij, seqs, min_bitscore, BPPARAM, progress = progress, use_comp = TRUE,
        catalog = catalog, compute_coverage = need_cov
    )
    if (!need_cov) {
        aln$bits >= min_bitscore
    } else {
        (aln$bits >= min_bitscore) & (aln$coverage >= min_coverage)
    }
}

.validate_sim_args <- function(
    min_sim, min_bitscore, min_coverage, BPPARAM, progress
) {
    .check_unit_interval(min_sim, "min_sim")
    .check_unit_interval(min_coverage, "min_coverage")
    if (!is.numeric(min_bitscore) || length(min_bitscore) != 1L ||
        is.na(min_bitscore) || identical(min_bitscore, Inf)) {
        stop(
            "`min_bitscore` must be a single finite number or <= 0 / -Inf ",
            "to skip sequence alignment.", call. = FALSE
        )
    }
    if (!methods::is(BPPARAM, "BiocParallelParam")) {
        stop(
            "`BPPARAM` must be a BiocParallelParam object (e.g. ",
            "BiocParallel::SerialParam() or BiocParallel::MulticoreParam(4)).",
            call. = FALSE
        )
    }
    if (!BiocBaseUtils::isTRUEorFALSE(progress)) {
        stop("`progress` must be TRUE or FALSE.", call. = FALSE)
    }
}

#' Protein similarity graph from embeddings
#'
#' Builds the sparse symmetric similarity graph that [bin_proteins()] clusters,
#' governed by three orthogonal biological gates — structural fold similarity
#' (`min_sim`), composition-adjusted local-alignment homology (`min_bitscore`),
#' and bidirectional domain coverage (`min_coverage`) — followed by
#' full-neighbourhood topological overlap weighting.
#'
#' Sequences shorter than `30` residues are always retained as isolated
#' singletons (diagonal `1`), even when sequence alignment or similarity gates
#' are disabled: TM-Vec 2 structural fold calibration is trained on structural
#' domains of at least `30` residues, so shorter peptides lack calibrated
#' fold-similarity predictions. Among proteins of length `>= 30`, candidate
#' pairs must have positive embedding cosine similarity (for TM-Vec 2
#' embeddings, the predicted TM-score) of at least `min_sim` (default `0.5`, the
#' conventional same-fold boundary) and pass an exact, lossless affine-gap
#' length feasibility bound derived from `(min_bitscore, min_coverage)`.
#'
#' When `min_bitscore > 0` (default `26`), candidate pairs are aligned locally
#' in streaming batches by 16-lane SIMD-accelerated Gotoh Smith-Waterman
#' (BLOSUM62, gap opening `11`, extension `1`) with symmetric Hauser-inspired
#' 41-residue sliding-window local amino-acid compositional bias correction
#' against Robinson-Robinson background frequencies, suppressing spurious
#' coiled-coil, transmembrane, and low-complexity bridges without hard sequence
#' masking. Adjusted alignment scores are mapped onto the conventional BLOSUM62
#' 11/1 bit scale (`(0.267 * score - log(0.041)) / log(2)`), providing a
#' catalog-size-invariant homology score gate rather than a formal
#' Karlin-Altschul E-value or graph-wide FDR guarantee. Pairs must reach
#' `min_bitscore` and bidirectional alignment-span coverage
#' `min(span_i / len_i, span_j / len_j) >= min_coverage` (default `0.5`). Set
#' `min_bitscore <= 0` (e.g. `-Inf`) to skip sequence alignment and build an
#' alignment-free structural graph (where `min_coverage > 0` bounds the
#' shorter-to-longer sequence length ratio `len_short / len_long >=
#' min_coverage`).
#'
#' Surviving edges are weighted by Szymkiewicz-Simpson topological overlap times
#' cosine similarity over each protein's full verified neighbourhood
#' \eqn{N(i)} (self included):
#' \deqn{W_{ij} = \mathrm{TOM}(i, j)\, s_{ij}, \qquad
#'   \mathrm{TOM}(i, j) = \frac{|N(i) \cap N(j)|}{\min(|N(i)|, |N(j)|)}}
#' so large conserved families remain intact under [bin_proteins()]'s Constant
#' Potts Model (CPM) while sparse bridges between paralogous subfamilies are
#' down-weighted.
#'
#' @param x Proteins with embeddings from [embed_proteins()]: either an
#'   `AAStringSet` (`mcols(x)$embedding`) or a `SummarizedExperiment`
#'   (`rowData(x)$embedding` plus amino-acid sequences in `rowData(x)`).
#' @param min_sim Minimum cosine similarity in `[0, 1]` for a candidate edge
#'   (default `0.5`, TM-score's same-fold threshold).
#' @param min_bitscore Minimum composition-adjusted local alignment score on the
#'   BLOSUM62 11/1 bit scale (default `26`); values `<= 0` (such as `0` or
#'   `-Inf`) skip sequence alignment and build an alignment-free graph.
#' @param min_coverage Minimum bidirectional alignment-span coverage
#'   `min(span_i / len_i, span_j / len_j)` in `[0, 1]` (default `0.5`; `0`
#'   disables coverage filtering). When `min_bitscore <= 0`, enforces
#'   `min(len_i, len_j) / max(len_i, len_j) >= min_coverage`.
#' @param BPPARAM A `BiocParallelParam` instance controlling C++ alignment
#'   worker threads via `BiocParallel::bpnworkers(BPPARAM)` (default
#'   `BiocParallel::SerialParam()`). Pass e.g. `BiocParallel::MulticoreParam(4)`
#'   or `BiocParallel::SnowParam(4)` for multi-threaded shared-memory alignment.
#' @param progress Show progress messages over alignment batches (default: in
#'   interactive sessions only, so knitr output stays clean).
#' @return Sparse symmetric numeric matrix (`dsCMatrix`) of similarities in
#'   `[0, 1]`, with 1 on the diagonal and 0 for pairs without an edge.
#' @references Hauser M, Steinegger M, Soding J (2016). MMseqs software suite
#'   for fast and deep clustering and searching of large protein sequence sets.
#'   Bioinformatics 32(9), 1323-1330. \doi{10.1093/bioinformatics/btw006}.
#'
#'   Karlin S, Altschul SF (1990). Methods for assessing the statistical
#'   significance of molecular sequence features by using general scoring
#'   schemes. PNAS 87, 2264-2268. \doi{10.1073/pnas.87.6.2264}.
#'
#'   Ravasz E, Somera AL, Mongru DA, Oltvai ZN, Barabasi AL (2002).
#'   Hierarchical organization of modularity in metabolic networks. Science
#'   297, 1551-1555. \doi{10.1126/science.1073374}.
#'
#'   Smith TF, Waterman MS (1981). Identification of common molecular
#'   subsequences. Journal of Molecular Biology 147(1), 195-197.
#'   \doi{10.1016/0022-2836(81)90087-5}.
#' @examples
#' x <- Biostrings::AAStringSet(c(
#'     p1 = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ",
#'     p2 = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVE",
#'     p3 = "MKVLAA"
#' ))
#' S4Vectors::mcols(x)$embedding <- rbind(c(1, 0), c(0.9, 0.1), c(0, 1))
#' protein_similarity(x, min_bitscore = -Inf)
#' protein_similarity(x)
#' @export
protein_similarity <- function(
    x, min_sim = 0.5, min_bitscore = 26, min_coverage = 0.5,
    BPPARAM = BiocParallel::SerialParam(), progress = interactive()
) {
    .validate_sim_args(min_sim, min_bitscore, min_coverage, BPPARAM, progress)
    Z <- .embeddings(x)
    n_all <- nrow(Z)
    ids_all <- rownames(Z)
    meta <- .embed_metadata(x)
    if (!is.null(meta$head) && !identical(meta$head, "tmvec2")) {
        warning(
            "`x` holds uncalibrated sequence language model embeddings ",
            "(`model = \"", meta$model, "\"`), where `min_sim = 0.5` does ",
            "not screen protein folds. Use `model = \"tmvec2\"` for ",
            "protein_similarity() and bin_proteins().",
            call. = FALSE
        )
    }
    seqs <- if (inherits(x, "SummarizedExperiment")) {
        .extract_se_sequences(x)[ids_all]
    } else {
        .check_sequences(x)[ids_all]
    }
    lens <- nchar(seqs)
    elig <- which(lens >= .k_min_fold_length)
    if (length(elig) < 2L) {
        return(.tom_graph(integer(), integer(), numeric(), n_all, ids_all))
    }
    do_align <- min_bitscore > 0
    min_raw <- if (do_align) .bits_to_raw_score(min_bitscore) else -1
    n_threads <- max(1L, as.integer(BiocParallel::bpnworkers(BPPARAM)))
    raw_e <- if (do_align) unname(seqs[elig])
    cat_e <- if (do_align) cpp_make_hauser_catalog(raw_e, TRUE, n_threads)
    align_cb <- if (do_align) {
        function(ci, cj) {
            .alignment_pass(
                cbind(ci, cj), raw_e, min_bitscore, min_coverage, BPPARAM,
                progress = progress, catalog = cat_e
            )
        }
    }
    cand <- .candidate_pairs(
        Z[elig, , drop = FALSE], lens[elig], min_sim,
        do_align = do_align, min_raw = min_raw, min_coverage = min_coverage,
        align_fn = align_cb
    )
    .tom_graph(elig[cand$i], elig[cand$j], cand$s, n_all, ids_all)
}

# A protein_similarity() result, or any symmetric named similarity matrix in
# [0, 1]: nonzero off-diagonal entries are the graph's edges.
.check_sim <- function(S) {
    if (inherits(S, "sparseMatrix")) {
        if (!inherits(S, "diagonalMatrix")) {
            S <- methods::as(S, "CsparseMatrix")
        }
        valid <- inherits(S, "dMatrix") && Matrix::isSymmetric(S) &&
            all(is.finite(S@x)) && all(S@x >= 0 & S@x <= 1)
    } else {
        S <- as.matrix(S)
        valid <- is.numeric(S) && !anyNA(S) && isSymmetric(S) &&
            all(S >= 0 & S <= 1)
    }
    if (!valid) {
        stop(
            "`S` must be a symmetric similarity matrix in [0, 1], as ",
            "returned by protein_similarity().", call. = FALSE
        )
    }
    .check_ids(rownames(S), "Protein")
    if (!identical(rownames(S), colnames(S))) {
        stop(
            "`S` must have identical row and column protein names.",
            call. = FALSE
        )
    }
    S
}

.similarity_edges <- function(S) {
    if (inherits(S, "diagonalMatrix")) {
        return(data.frame(i = integer(), j = integer(), x = numeric()))
    }
    if (inherits(S, "sparseMatrix")) {
        edges <- Matrix::summary(Matrix::triu(S, k = 1L))
        return(edges[edges$x > 0, , drop = FALSE])
    }
    ij <- which(upper.tri(S) & S > 0, arr.ind = TRUE)
    data.frame(i = ij[, 1L], j = ij[, 2L], x = S[ij])
}

.within_bin_medoids <- function(idx_by_c, leiden, edges, labels) {
    within_sum <- numeric(length(labels))
    intra <- leiden[edges$i] == leiden[edges$j]
    if (any(intra)) {
        add_i <- rowsum(edges$x[intra], edges$i[intra], reorder = FALSE)
        within_sum[as.integer(rownames(add_i))] <-
            within_sum[as.integer(rownames(add_i))] + as.numeric(add_i)
        add_j <- rowsum(edges$x[intra], edges$j[intra], reorder = FALSE)
        within_sum[as.integer(rownames(add_j))] <-
            within_sum[as.integer(rownames(add_j))] + as.numeric(add_j)
    }
    vapply(idx_by_c, function(idx) {
        labels[[idx[[which.max(within_sum[idx])]]]]
    }, character(1))
}

#' Cluster proteins into structural bins
#'
#' Partitions the similarity graph from [protein_similarity()] with the Leiden
#' algorithm, optimising the Constant Potts Model (CPM). Every nonzero pair is
#' an edge weighted by its similarity. Bins are named `bin1`, `bin2`, ... from
#' largest to smallest; proteins with no edge are singleton bins.
#'
#' Under CPM with resolution \eqn{\gamma = \mathrm{resolution}}, Leiden
#' heuristically maximises over partitions \eqn{\{C_k\}}:
#' \deqn{\mathcal{H}_{\mathrm{CPM}} = \sum_{k} \left(
#'   \sum_{i < j \in C_k} S_{ij} - \gamma \binom{|C_k|}{2} \right)}
#' Merging two groups increases \eqn{\mathcal{H}_{\mathrm{CPM}}} only when the
#' mean similarity between them in `S`, counting pairs without an edge as `0`,
#' exceeds `resolution`. Leiden guarantees connected communities, but the gate
#' applies to edges rather than all member pairs: a bin can hold pairs joined
#' only through shared neighbours (see [plot_bin_similarity()]), and bin
#' membership alone does not establish pairwise verification, shared function,
#' or orthology. Leiden is randomised, so call [set.seed()] first to reproduce
#' bins exactly. Collapse a counts table to bins with [bin_glom()].
#'
#' @param S Protein similarity matrix from [protein_similarity()].
#' @param resolution CPM resolution, greater than 0 (default 0.05). Higher
#'   values give more, finer bins.
#' @return A list of class `"embedome_bins"` (with a compact console `print()`
#'   method):
#'   \describe{
#'     \item{`clusters`}{Named list of member accessions per bin.}
#'     \item{`membership`}{Bin of each protein, in the order of `S`.}
#'     \item{`representatives`}{Medoid of each bin: the member with the
#'       highest total similarity to the others.}
#'     \item{`resolution`}{The resolution used.}
#'     \item{`graph`}{Counts of `proteins`, `edges`, `isolated`
#'       proteins, connected `components` and the `largest_component`
#'       size.}
#'   }
#' @references Traag VA, Waltman L, van Eck NJ (2019). From Louvain to
#'   Leiden: guaranteeing well-connected communities. Scientific Reports 9,
#'   5233.
#' @examples
#' data(simulate_cog, package = "embedome")
#' x <- simulate_cog$proteins
#' set.seed(1)
#' b <- bin_proteins(protein_similarity(x))
#' b
#' head(lengths(b$clusters))
#' @export
bin_proteins <- function(S, resolution = 0.05) {
    S <- .check_sim(S)
    if (!BiocBaseUtils::isScalarNumber(resolution) || resolution <= 0) {
        stop(
            "`resolution` must be a single positive finite number.",
            call. = FALSE
        )
    }
    labels <- rownames(S)
    n <- length(labels)
    edges <- .similarity_edges(S)
    g <- igraph::make_graph(
        as.vector(rbind(edges$i, edges$j)), n = n, directed = FALSE
    )
    size <- igraph::components(g)$csize

    # n_iterations = -1 repeats Leiden until the partition stops changing
    leiden <- igraph::cluster_leiden(
        g, "CPM", weights = edges$x, resolution = resolution,
        n_iterations = -1
    )$membership
    idx_by_c <- unname(split(seq_len(n), leiden))
    idx_by_c <- idx_by_c[order(-lengths(idx_by_c))]
    clusters <- lapply(idx_by_c, function(idx) labels[idx])
    names(clusters) <- paste0("bin", seq_along(clusters))
    membership <- stats::setNames(
        rep(names(clusters), lengths(clusters)), unlist(clusters)
    )[labels]
    reps <- stats::setNames(
        .within_bin_medoids(idx_by_c, leiden, edges, labels), names(clusters)
    )
    structure(
        list(
            clusters = clusters,
            membership = membership,
            representatives = reps,
            resolution = resolution,
            graph = c(
                proteins = as.integer(n),
                edges = as.integer(nrow(edges)),
                isolated = as.integer(sum(size == 1L)),
                components = as.integer(length(size)),
                largest_component = as.integer(max(size))
            )
        ),
        class = "embedome_bins"
    )
}

#' @rdname bin_proteins
#' @param x An `"embedome_bins"` object returned by [bin_proteins()].
#' @param ... Unused; included for S3 [base::print()] compatibility.
#' @export
print.embedome_bins <- function(x, ...) {
    n_bins <- length(x$clusters)
    sz <- lengths(x$clusters)
    n_multi <- sum(sz > 1L)
    g <- x$graph
    cat(
        sprintf(
            "embedome_bins: %d bin%s (%d multi-protein, %d singleton)\n",
            n_bins, if (n_bins == 1L) "" else "s", n_multi, n_bins - n_multi
        ),
        sprintf(
            "  Catalog : %d protein%s, %d edge%s, %d component%s\n",
            g[["proteins"]], if (g[["proteins"]] == 1L) "" else "s",
            g[["edges"]], if (g[["edges"]] == 1L) "" else "s",
            g[["components"]], if (g[["components"]] == 1L) "" else "s"
        ),
        sprintf("  Leiden  : CPM resolution = %g\n", x$resolution),
        sep = ""
    )
    if (n_bins > 0L) {
        top_k <- seq_len(min(5L, n_bins))
        top_str <- paste(
            sprintf("%s (%d)", names(sz)[top_k], sz[top_k]),
            collapse = ", "
        )
        if (n_bins > 5L) top_str <- paste0(top_str, ", ...")
        cat("  Top bins: ", top_str, "\n", sep = "")
    }
    invisible(x)
}

.validate_glom_counts <- function(counts, bins) {
    is_sp <- inherits(counts, "sparseMatrix")
    if (is_sp) {
        counts <- .as_dgc_matrix(counts)
        vals <- counts@x
    } else {
        counts <- as.matrix(counts)
        if (!is.numeric(counts)) {
            stop("`counts` must be numeric.", call. = FALSE)
        }
        vals <- counts
    }
    if (any(is.infinite(vals) | is.nan(vals))) {
        stop("`counts` must not contain Inf or NaN.", call. = FALSE)
    }
    if (any(vals < 0, na.rm = TRUE)) {
        stop(
            "`counts` must be non-negative (pass raw counts or linear ",
            "intensities, not log-transformed values).", call. = FALSE
        )
    }
    ids <- colnames(counts)
    .check_ids(ids, "Protein")
    missing <- setdiff(ids, names(bins$membership))
    if (length(missing)) {
        stop(
            length(missing), " protein(s) in `counts` are in no bin, e.g. ",
            missing[[1]], ".", call. = FALSE
        )
    }
    list(counts = counts, vals = vals, is_sp = is_sp, ids = ids)
}

.bin_glom_se <- function(se, bins, assay.type = 1L) {
    .need_pkg("SummarizedExperiment", "a SummarizedExperiment input")
    if (!is.character(bins$representatives)) {
        stop("`bins` must be a bin_proteins() result.", call. = FALSE)
    }
    mat <- SummarizedExperiment::assay(se, i = assay.type)
    agg <- Matrix::t(bin_glom(Matrix::t(mat), bins))
    nm <- SummarizedExperiment::assayNames(se)
    assay_nm <- if (is.character(assay.type)) {
        assay.type
    } else if (length(nm) >= assay.type && nzchar(nm[assay.type])) {
        nm[assay.type]
    } else {
        ""
    }
    assays <- if (nzchar(assay_nm)) {
        stats::setNames(list(agg), assay_nm)
    } else {
        list(agg)
    }
    b_ids <- rownames(agg)
    n_present <- as.integer(table(factor(
        bins$membership[rownames(mat)], levels = b_ids
    )))
    rd <- S4Vectors::DataFrame(
        representative = unname(bins$representatives[b_ids]),
        n_proteins = n_present,
        bin_size = as.integer(lengths(bins$clusters[b_ids])),
        row.names = b_ids
    )
    SummarizedExperiment::SummarizedExperiment(
        assays = assays, rowData = rd,
        colData = SummarizedExperiment::colData(se),
        metadata = S4Vectors::metadata(se)
    )
}

#' Aggregate protein abundances within bins
#'
#' Collapses a sample-by-protein table (or a protein-by-sample
#' `SummarizedExperiment`) to bin level by summing each bin's members on the
#' linear scale, as `tax_glom()` in phyloseq does for taxa, so observed sample
#' totals are unchanged. Pass either unique/razor spectral or PSM counts (for
#' count-based `limma::voom()`, avoiding double-counting peptides shared across
#' bin members) or linear precursor/LFQ intensities (before sample-scale
#' normalisation, setting undetected `0`s to `NA`, and `log2` transformation
#' for `limma::eBayes(..., trend = TRUE)`). Never pass already log-transformed
#' values; note that summing linear intensities across distinct homologs
#' aggregates observed instrument signal under comparable response scales.
#' Missing entries (`NA`) are ignored when summing detected members of a bin
#' (implicitly treating undetected members as zero within a partially detected
#' bin), while sample-bin cells with no non-`NA` member remain `NA`.
#'
#' @param counts Non-negative numeric matrix or sparse `Matrix` (samples in
#'   rows, proteins in columns named as in `bins`), or a `SummarizedExperiment`
#'   (proteins in rows, samples in columns), holding raw counts or linear
#'   intensities.
#' @param bins Result of [bin_proteins()].
#' @param assay.type Assay name or index to aggregate when `counts` is a
#'   `SummarizedExperiment` (default `1L`). Only the selected assay is
#'   aggregated; `colData` and `metadata` are preserved.
#' @return Samples-by-bins matrix (sparse if `counts` is sparse, including when
#'   `counts` carries explicit `NA` entries), or a bin-by-sample
#'   `SummarizedExperiment` preserving `colData` and `metadata`, with `rowData`
#'   storing `representative`, `n_proteins` (members present in `counts`), and
#'   `bin_size` (total members in `bins`), ordered as in `bins`.
#' @examples
#' x <- Biostrings::AAStringSet(c(
#'     p1 = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ",
#'     p2 = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVE",
#'     p3 = "WWPPGGCCWWPPGGCCWWPPGGCCWWPPGGCCW"
#' ))
#' S4Vectors::mcols(x)$embedding <- rbind(c(1, 0), c(0.95, 0.05), c(0, 1))
#' b <- bin_proteins(protein_similarity(x, min_bitscore = -Inf))
#' counts <- rbind(s1 = c(p1 = 5, p2 = 3, p3 = 1), s2 = c(0, 2, 7))
#' bin_glom(counts, b)
#' @export
bin_glom <- function(counts, bins, assay.type = 1L) {
    if (!is.list(bins) || !is.character(bins$membership) ||
        is.null(names(bins$membership)) || !is.list(bins$clusters)) {
        stop("`bins` must be a bin_proteins() result.", call. = FALSE)
    }
    if (inherits(counts, "SummarizedExperiment")) {
        return(.bin_glom_se(counts, bins, assay.type = assay.type))
    }
    v <- .validate_glom_counts(counts, bins)
    bin <- droplevels(factor(bins$membership[v$ids], names(bins$clusters)))
    A <- Matrix::sparseMatrix(
        i = seq_along(v$ids), j = as.integer(bin), x = 1,
        dims = c(length(v$ids), nlevels(bin)),
        dimnames = list(v$ids, levels(bin))
    )
    if (anyNA(v$vals)) {
        if (v$is_sp) {
            C0 <- v$counts
            na_pos <- is.na(C0@x)
            j_all <- rep.int(seq_len(ncol(C0)), diff(C0@p))
            C_na <- Matrix::sparseMatrix(
                i = C0@i[na_pos] + 1L, j = j_all[na_pos], x = 1,
                dims = dim(C0)
            )
            C0@x[na_pos] <- 0
            out <- C0 %*% A
            n_na <- C_na %*% A
            bin_n <- tabulate(as.integer(bin), nbins = nlevels(bin))
            na_trip <- Matrix::summary(n_na)
            all_na <- na_trip$x == bin_n[na_trip$j]
            if (any(all_na)) {
                out[cbind(na_trip$i[all_na], na_trip$j[all_na])] <- NA_real_
            }
            return(out)
        }
        dense <- as.matrix(v$counts)
        obs <- !is.na(dense)
        dense[!obs] <- 0
        out <- as.matrix(dense %*% A)
        n_obs <- as.matrix((obs * 1) %*% A)
        out[n_obs == 0] <- NA_real_
        return(out)
    }
    out <- v$counts %*% A
    if (v$is_sp) out else as.matrix(out)
}
