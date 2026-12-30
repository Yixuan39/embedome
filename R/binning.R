.check_whole_number <- function(x, arg, min = 1L) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
        x < min || x != floor(x) || x > .Machine$integer.max) {
        stop(
            "`", arg, "` must be a whole number greater than or equal to ",
            min, ".", call. = FALSE
        )
    }
}

.check_unit_interval <- function(x, arg) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
        x < 0 || x > 1) {
        stop("`", arg, "` must be a single number in [0, 1].", call. = FALSE)
    }
}

# Candidate upper-triangular pairs (i < j) passing `min_sim` (and strictly
# positive cosine) and `min_length_ratio`, scanned in upper-triangular blocks.
.candidate_pairs <- function(Z, lens, min_sim, min_length_ratio) {
    n <- nrow(Z)
    if (n < 2L) {
        return(list(i = integer(), j = integer(), s = numeric()))
    }
    ii <- jj <- ss <- list()
    block <- .block_width(n)
    starts <- seq(1L, n - 1L, by = block)
    near_one <- min_sim > 1 - 1e-12
    floor_sim <- if (near_one) min_sim - 1e-12 else min_sim
    for (b in seq_along(starts)) {
        start <- starts[[b]]
        rows <- start:min(n - 1L, start + block - 1L)
        cols <- (start + 1L):n
        S_blk <- pmin(pmax(
            tcrossprod(Z[rows, , drop = FALSE], Z[cols, , drop = FALSE]), 0
        ), 1)
        rc <- which(S_blk > 0 & S_blk >= floor_sim, arr.ind = TRUE)
        if (!nrow(rc)) next
        r_glob <- rows[rc[, 1L]]
        c_glob <- cols[rc[, 2L]]
        up <- r_glob < c_glob
        if (!any(up)) next
        r_glob <- r_glob[up]
        c_glob <- c_glob[up]
        s_val <- S_blk[cbind(rc[up, 1L], rc[up, 2L])]
        if (near_one) {
            sq_diff <- rowSums(
                (Z[r_glob, , drop = FALSE] - Z[c_glob, , drop = FALSE])^2
            )
            s_val <- ifelse(
                sq_diff == 0, 1, pmin(pmax(1 - 0.5 * sq_diff, 0), 1)
            )
            ok_sim <- if (min_sim >= 1) sq_diff == 0 else s_val >= min_sim
            r_glob <- r_glob[ok_sim]
            c_glob <- c_glob[ok_sim]
            s_val <- s_val[ok_sim]
            if (!length(r_glob)) next
        }
        if (min_length_ratio > 0) {
            lr <- pmin(lens[r_glob], lens[c_glob]) /
                pmax(lens[r_glob], lens[c_glob])
            ok <- lr >= min_length_ratio
            r_glob <- r_glob[ok]
            c_glob <- c_glob[ok]
            s_val <- s_val[ok]
        }
        if (length(r_glob)) {
            ii[[b]] <- r_glob
            jj[[b]] <- c_glob
            ss[[b]] <- s_val
        }
    }
    if (!length(ii)) {
        return(list(i = integer(), j = integer(), s = numeric()))
    }
    list(
        i = unlist(ii, use.names = FALSE),
        j = unlist(jj, use.names = FALSE),
        s = unlist(ss, use.names = FALSE)
    )
}

# Reweights candidate edges (i < j, cosine `s`) by topological overlap
# (Szymkiewicz-Simpson overlap of graph neighbourhoods, self included), over
# all passing edges when `k_snn = Inf` or restricted to each protein's top
# `k_snn` neighbours when `k_snn` is finite; `k_snn = NULL` keeps raw `s`.
.snn_graph <- function(i, j, s, n, ids, k_snn) {
    if (!length(i)) {
        return(Matrix::sparseMatrix(
            i = seq_len(n), j = seq_len(n), x = rep(1, n),
            dims = c(n, n), dimnames = list(ids, ids), symmetric = TRUE
        ))
    }
    if (is.null(k_snn)) {
        S <- Matrix::sparseMatrix(
            i = i, j = j, x = s, dims = c(n, n),
            dimnames = list(ids, ids), symmetric = TRUE
        )
        diag(S) <- 1
        return(S)
    }
    u <- c(i, j)
    v <- c(j, i)
    if (is.finite(k_snn)) {
        w_uv <- c(s, s)
        by_u <- split(seq_along(u), u)
        keep <- unlist(lapply(by_u, function(idx) {
            if (length(idx) <= k_snn) return(idx)
            ord <- order(-w_uv[idx], ids[v[idx]], method = "radix")
            idx[ord[seq_len(k_snn)]]
        }), use.names = FALSE)
        N_mat <- Matrix::sparseMatrix(
            i = c(u[keep], seq_len(n)), j = c(v[keep], seq_len(n)),
            x = 1, dims = c(n, n)
        )
        in_union <- (N_mat[cbind(i, j)] + N_mat[cbind(j, i)]) > 0
    } else {
        N_mat <- Matrix::sparseMatrix(
            i = c(u, seq_len(n)), j = c(v, seq_len(n)),
            x = 1, dims = c(n, n)
        )
        in_union <- 1
    }
    deg <- Matrix::rowSums(N_mat)
    # Blocked two-hop intersection so large hubs never materialise an n x n
    # intermediate matrix.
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
    w <- pmin(tom * s * in_union, 1)
    ok <- w > 0
    S <- Matrix::sparseMatrix(
        i = i[ok], j = j[ok], x = w[ok], dims = c(n, n),
        dimnames = list(ids, ids), symmetric = TRUE
    )
    diag(S) <- 1
    S
}

# Exact local-alignment filtering (`max_evalue` and `min_coverage`) for `cand`.
# When `k_snn` is finite, `.snn_graph()` depends only on each protein's first
# `k_snn` passing edges in descending cosine order, so candidates are aligned
# progressively in doubling per-protein windows until every protein finds
# `k_snn` verified neighbours or exhausts its candidates -- giving the
# identical graph without aligning lower-ranked superfamily pairs.
.filter_candidates_evalue <- function(
    cand, seqs, max_evalue, min_coverage, k_snn, BPPARAM, progress = FALSE
) {
    m <- length(cand$i)
    aa <- Biostrings::AAStringSet(chartr("UO", "XX", seqs))
    if (is.null(k_snn) || !is.finite(k_snn)) {
        keep <- .alignment_pass(
            cbind(cand$i, cand$j), aa, max_evalue, min_coverage, BPPARAM,
            progress = progress
        )
        return(list(i = cand$i[keep], j = cand$j[keep], s = cand$s[keep]))
    }
    k_snn <- min(k_snn, length(seqs) - 1L)
    u <- c(cand$i, cand$j)
    v <- c(cand$j, cand$i)
    ids <- names(seqs)
    w_uv <- c(cand$s, cand$s)
    by_u <- lapply(split(seq_along(u), u), function(idx) {
        edges <- idx[order(-w_uv[idx], ids[v[idx]], method = "radix")]
        ((edges - 1L) %% m) + 1L
    })
    tested <- passed <- rep(FALSE, m)
    cursor <- integer(length(by_u))
    step <- as.integer(min(max(2 * as.numeric(k_snn), 16), m))
    repeat {
        need <- vapply(seq_along(by_u), function(p) {
            edges <- by_u[[p]]
            if (cursor[p] >= length(edges)) return(FALSE)
            sum(passed[edges[seq_len(cursor[p])]]) < k_snn
        }, logical(1))
        if (!any(need)) break
        hi <- pmin(lengths(by_u)[need], cursor[need] + step)
        batch_e <- unlist(Map(function(edges, lo, h) {
            sub <- edges[(lo + 1L):h]
            sub[!tested[sub]]
        }, by_u[need], cursor[need], hi), use.names = FALSE)
        cursor[need] <- hi
        batch_e <- sort(unique(batch_e))
        if (length(batch_e)) {
            tested[batch_e] <- TRUE
            passed[batch_e] <- .alignment_pass(
                cbind(cand$i[batch_e], cand$j[batch_e]), aa,
                max_evalue, min_coverage, BPPARAM, progress = progress
            )
        }
        step <- as.integer(min(2 * as.numeric(step), m))
    }
    list(i = cand$i[passed], j = cand$j[passed], s = cand$s[passed])
}

#' Protein similarity graph from embeddings
#'
#' Builds the sparse symmetric similarity graph that [bin_proteins()] clusters,
#' combining representation-space fold screening, sequence length compatibility,
#' optional local-alignment E-value and coverage verification, and topological
#' overlap weighting.
#'
#' Candidate protein pairs must have positive embedding cosine similarity (for
#' TM-Vec embeddings, the predicted TM-score) of at least `min_sim` (default
#' `0.5`, the conventional same-fold boundary) and a shorter-to-longer sequence
#' length ratio of at least `min_length_ratio` (default `0.5`). On typical
#' metaproteomes `min_sim = 0.5` eliminates ~95% of all pairs in a fast blocked
#' matrix product before any sequence alignment runs.
#'
#' When `max_evalue` is finite (default `0.01`), surviving candidate pairs are
#' aligned locally (BLOSUM62, gap opening 11, extension 1, via
#' [pwalign::pairwiseAlignment()]) and dropped unless the alignment E-value is
#' at most `max_evalue` and the bidirectional sequence coverage (the smaller of
#' the two aligned residue spans divided by their full protein lengths) is at
#' least `min_coverage` (default `0.25`). The E-value uses BLAST's search space
#' for the shorter protein searched against all of `x`, from the
#' Karlin-Altschul statistics of BLOSUM62 with these gaps (lambda 0.267, K
#' 0.041) without length correction, composition-based statistics, or
#' low-complexity masking. The threshold uses an approximate per-query E-value
#' scaled by catalog size; it does not control the error rate across the graph.
#' Requiring `min_coverage = 0.25` reduces the risk of short promiscuous modules
#' (such as cell-wall anchoring or repeat domains shared between otherwise
#' unrelated multi-domain proteins) bridging distinct protein families, while
#' accommodating local alignment end-clipping in remote homologs. Set
#' `max_evalue = Inf` (for example with `min_sim = 0.65` and `k_snn = 20L`) for
#' an alignment-free structural graph.
#'
#' Passing edges are weighted by topological overlap times embedding cosine
#' similarity \eqn{s_{ij} = \langle z_i, z_j \rangle}:
#' \deqn{W_{ij} = \mathrm{TOM}(i, j)\, s_{ij}, \qquad \mathrm{TOM}(i, j) = \frac{|N(i) \cap N(j)|}{\min(|N(i)|, |N(j)|)}}
#' where \eqn{N(i)} is the verified graph neighbourhood of protein \eqn{i}
#' (with \eqn{i \in N(i)}). By default (`k_snn = Inf`), \eqn{N(i)} spans all
#' surviving edges of protein \eqn{i}, so large families retain full
#' intra-family connectivity under [bin_proteins()]'s Constant Potts Model
#' (CPM) while sparse bridges between paralogous subfamilies are down-weighted.
#' Finite `k_snn` (e.g. `20L`) restricts \eqn{N(i)} to each protein's top
#' `k_snn` verified cosine neighbours (aligning candidates progressively in
#' decreasing cosine order) and keeps the symmetric union of directed
#' top-`k_snn` edges, so undirected node degrees may exceed `k_snn`; note that
#' capping node degrees splits families larger than `~k_snn / resolution` under
#' CPM, so keep `k_snn = Inf` on large catalogs with conserved families.
#' `k_snn = NULL` keeps unmodulated cosine weights \eqn{s_{ij}}.
#'
#' @param x Proteins with embeddings from [embed_proteins()].
#' @param min_sim Minimum cosine similarity in `[0, 1]` for a candidate edge
#'   (default `0.5`, TM-score's same-fold threshold).
#' @param min_length_ratio Minimum shorter-to-longer sequence length ratio in
#'   `[0, 1]` for a candidate edge (default `0.5`).
#' @param max_evalue Largest alignment E-value kept (default `0.01`); `Inf`
#'   skips sequence alignment and builds an alignment-free graph.
#' @param min_coverage Minimum bidirectional local-alignment coverage
#'   `min(span_i / len_i, span_j / len_j)` in `[0, 1]` for a verified edge
#'   (default `0.25`; `0` disables coverage filtering). Ignored when
#'   `max_evalue = Inf`.
#' @param k_snn Neighbourhood cap for topological-overlap weighting: `Inf`
#'   (default) uses all surviving edges of each protein, a positive integer
#'   (e.g. `20L`) restricts to top `k_snn` cosine neighbours, and `NULL` keeps
#'   unmodulated cosine weights.
#' @param BPPARAM A `BiocParallelParam` instance for parallelising sequence
#'   alignments (default `BiocParallel::SerialParam()`). For multi-core runs,
#'   pass `BiocParallel::MulticoreParam(4)` on macOS/Linux or
#'   `BiocParallel::SnowParam(4)` on Windows.
#' @param progress Show a progress bar over the alignments (default: in
#'   interactive sessions only, so knitr output stays clean). Overrides
#'   `BPPARAM`'s progressbar setting when supplied or when using the default
#'   `BPPARAM`.
#' @return Sparse symmetric numeric matrix (`dsCMatrix`) of similarities in
#'   `[0, 1]`, with 1 on the diagonal and 0 for pairs without an edge.
#' @references Karlin S, Altschul SF (1990). Methods for assessing the
#'   statistical significance of molecular sequence features by using general
#'   scoring schemes. PNAS 87, 2264-2268. \doi{10.1073/pnas.87.6.2264}.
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
#'     p1 = "MKTAYIAKQRQISFVKSHFSRQ", p2 = "MKTAYIAKQRQISFVKSHFSRA",
#'     p3 = "MKVLAA"
#' ))
#' S4Vectors::mcols(x)$embedding <- rbind(c(1, 0), c(0.9, 0.1), c(0, 1))
#' protein_similarity(x, max_evalue = Inf)
#' protein_similarity(x)
#' @export
protein_similarity <- function(
    x, min_sim = 0.5, min_length_ratio = 0.5, max_evalue = 0.01,
    min_coverage = 0.25, k_snn = Inf, BPPARAM = BiocParallel::SerialParam(),
    progress = interactive()
) {
    .check_unit_interval(min_sim, "min_sim")
    .check_unit_interval(min_length_ratio, "min_length_ratio")
    .check_unit_interval(min_coverage, "min_coverage")
    if (!methods::is(BPPARAM, "BiocParallelParam")) {
        stop(
            "`BPPARAM` must be a BiocParallelParam object (e.g. ",
            "BiocParallel::SerialParam() or BiocParallel::MulticoreParam(4)).",
            call. = FALSE
        )
    }
    if (!is.null(k_snn) && !(is.numeric(k_snn) && length(k_snn) == 1L &&
        is.infinite(k_snn) && k_snn > 0)) {
        .check_whole_number(k_snn, "k_snn")
        k_snn <- as.integer(k_snn)
    }
    stopifnot(
        is.numeric(max_evalue), length(max_evalue) == 1L,
        !is.na(max_evalue), max_evalue > 0,
        isTRUE(progress) || isFALSE(progress)
    )
    if (missing(BPPARAM) || !missing(progress)) {
        old_bp_pb <- BiocParallel::bpprogressbar(BPPARAM)
        on.exit(BiocParallel::bpprogressbar(BPPARAM) <- old_bp_pb, add = TRUE)
        BiocParallel::bpprogressbar(BPPARAM) <- progress
    }
    Z <- .embeddings(x)
    if (identical(S4Vectors::metadata(x)$head, "esm2")) {
        warning(
            "`x` holds uncalibrated ESM-2 embeddings (`model = \"",
            S4Vectors::metadata(x)$model, "\"`), where `min_sim = 0.5` does ",
            "not screen protein folds. Use `model = \"tmvec2\"` or ",
            "`\"tmvec\"` for protein_similarity() and bin_proteins().",
            call. = FALSE
        )
    }
    seqs <- .check_sequences(x)[rownames(Z)]
    cand <- .candidate_pairs(Z, nchar(seqs), min_sim, min_length_ratio)
    if (length(cand$i) && is.finite(max_evalue)) {
        cand <- .filter_candidates_evalue(
            cand, seqs, max_evalue, min_coverage, k_snn, BPPARAM,
            progress = progress
        )
    }
    .snn_graph(cand$i, cand$j, cand$s, nrow(Z), rownames(Z), k_snn)
}

.pair_chunks <- function(ij, BPPARAM) {
    m <- nrow(ij)
    nw <- max(1, as.numeric(BiocParallel::bpnworkers(BPPARAM)))
    n_chunks <- as.integer(min(m, max(100, 4 * nw, ceiling(m / 50000))))
    cuts <- as.integer(floor(seq(0, m, length.out = n_chunks + 1L)))
    lapply(seq_len(n_chunks), function(b) {
        ij[(cuts[b] + 1L):cuts[b + 1L], , drop = FALSE]
    })
}

.alignment_pass <- function(
    ij, seqs, max_evalue, min_coverage, BPPARAM, progress = FALSE
) {
    if (!nrow(ij)) return(logical())
    if (progress) {
        message("Aligning ", nrow(ij), " protein pairs for their E-values.")
    }
    pairs <- .pair_chunks(ij, BPPARAM)
    unlist(
        BiocParallel::bplapply(
            pairs, .verify_pair_chunk, seqs = seqs,
            max_evalue = max_evalue, min_coverage = min_coverage,
            BPPARAM = BPPARAM
        ),
        use.names = FALSE
    )
}

# BLAST E-values from raw BLOSUM62 gap 11/1 local alignment scores (lambda
# 0.267, K 0.041) for the shorter protein searched against all of `seqs`.
.scores_to_evalues <- function(score, p, s, total_res) {
    bits <- (0.267 * score - log(0.041)) / log(2)
    # as.numeric: in integers, length x total residues overflows past 2^31
    # (about 4,500 proteins of 1,000 residues) and gives NA, which the gate
    # would let through as an edge
    as.numeric(pmin(Biostrings::width(p), Biostrings::width(s))) *
        total_res * 2^-bits
}

# Single-pass local BLOSUM62 verification when `min_coverage > 0` (deriving both
# E-value and bidirectional residue coverage from one alignment), or score-only
# verification when `min_coverage == 0`.
.verify_pair_chunk <- function(ij, seqs, max_evalue, min_coverage) {
    if (min_coverage <= 0) {
        return(.evalue(ij, seqs) <= max_evalue)
    }
    p <- seqs[ij[, 1L]]
    s <- seqs[ij[, 2L]]
    aln <- pwalign::pairwiseAlignment(
        p, s, substitutionMatrix = "BLOSUM62", type = "local",
        gapOpening = 11, gapExtension = 1
    )
    total_res <- sum(as.numeric(Biostrings::width(seqs)))
    e_ok <- .scores_to_evalues(pwalign::score(aln), p, s, total_res) <=
        max_evalue
    cov <- pmin(
        Biostrings::width(pwalign::pattern(aln)) / Biostrings::width(p),
        Biostrings::width(pwalign::subject(aln)) / Biostrings::width(s)
    )
    e_ok & (cov >= min_coverage)
}

# E-values of the local alignments of the protein pairs in `ij`, a two-column
# matrix of indices into `seqs`: BLAST's E for the shorter protein searched
# against all of `seqs`, from the BLOSUM62 gap 11/1 Karlin-Altschul lambda and
# K of NCBI BLAST. Top level so workers are not sent the similarity matrix.
.evalue <- function(ij, seqs) {
    p <- seqs[ij[, 1L]]
    s <- seqs[ij[, 2L]]
    score <- pwalign::pairwiseAlignment(
        p, s, substitutionMatrix = "BLOSUM62", type = "local",
        gapOpening = 11, gapExtension = 1, scoreOnly = TRUE
    )
    .scores_to_evalues(score, p, s, sum(as.numeric(Biostrings::width(seqs))))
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

#' Cluster proteins into structural bins
#'
#' Partitions the similarity graph from [protein_similarity()] with the Leiden
#' algorithm, optimising the Constant Potts Model (CPM). Every nonzero pair is
#' an edge weighted by its similarity. Bins are named `bin1`, `bin2`, ... from
#' largest to smallest; proteins with no edge are singleton bins.
#'
#' Under CPM with resolution \eqn{\gamma = \mathrm{resolution}}, Leiden
#' heuristically maximises over partitions \eqn{\{C_k\}}:
#' \deqn{\mathcal{H}_{\mathrm{CPM}} = \sum_{k} \left( \sum_{i < j \in C_k} S_{ij} - \gamma \binom{|C_k|}{2} \right)}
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
#' @return A list:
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
#' head(lengths(b$clusters))
#' @export
bin_proteins <- function(S, resolution = 0.05) {
    S <- .check_sim(S)
    stopifnot(
        is.numeric(resolution), length(resolution) == 1L,
        is.finite(resolution), resolution > 0
    )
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
    within_sum <- numeric(n)
    intra <- leiden[edges$i] == leiden[edges$j]
    if (any(intra)) {
        add_i <- rowsum(edges$x[intra], edges$i[intra], reorder = FALSE)
        within_sum[as.integer(rownames(add_i))] <-
            within_sum[as.integer(rownames(add_i))] + as.numeric(add_i)
        add_j <- rowsum(edges$x[intra], edges$j[intra], reorder = FALSE)
        within_sum[as.integer(rownames(add_j))] <-
            within_sum[as.integer(rownames(add_j))] + as.numeric(add_j)
    }
    reps <- stats::setNames(vapply(idx_by_c, function(idx) {
        labels[[idx[[which.max(within_sum[idx])]]]]
    }, character(1)), names(clusters))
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
    )
}

.validate_glom_counts <- function(counts, bins) {
    is_sp <- inherits(counts, "sparseMatrix")
    if (is_sp) {
        if (!inherits(counts, "dMatrix")) {
            stop("`counts` must be numeric.", call. = FALSE)
        }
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
    if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
        stop(
            "Package `SummarizedExperiment` is required to pass a ",
            "SummarizedExperiment object.", call. = FALSE
        )
    }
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
#' x <- Biostrings::AAStringSet(c(p1 = "MKVLAA", p2 = "MKVLAG", p3 = "WWPPGG"))
#' S4Vectors::mcols(x)$embedding <- rbind(c(1, 0), c(0.95, 0.05), c(0, 1))
#' b <- bin_proteins(protein_similarity(x, max_evalue = Inf))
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
            C0 <- methods::as(v$counts, "CsparseMatrix")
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
