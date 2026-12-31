set.seed(0)

base <- rbind(c(1, 0, 0), c(0, 1, 0), c(0, 0, 1))
Z <- do.call(rbind, lapply(1:3, function(k) {
    matrix(base[k, ], 5, 3, byrow = TRUE) + matrix(rnorm(15, 0, 0.03), 5, 3)
}))
Z <- Z / sqrt(rowSums(Z^2))
rownames(Z) <- paste0("p", 1:15)
family <- rep(1:3, each = 5)
S <- cosine_graph(Z, 0.5)

test_that("bin_proteins returns embedome_bins list with compact print summary", {
    out <- bin_proteins(S)
    expect_s3_class(out, "embedome_bins")
    expect_true(is.list(out))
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

    txt <- capture.output(ret <- print(out))
    expect_identical(ret, out)
    expect_match(txt[1], "^embedome_bins: 3 bins \\(3 multi-protein, 0 singleton\\)")
    expect_match(paste(txt, collapse = "\n"), "Top bins: bin1 \\(5\\)")

    # >5 bins prints ellipsis without flooding console
    S_six <- Matrix::Diagonal(6L)
    dimnames(S_six) <- list(paste0("s", 1:6), paste0("s", 1:6))
    txt6 <- paste(capture.output(print(bin_proteins(S_six))), collapse = "\n")
    expect_match(txt6, "\\.\\.\\.")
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
    S1 <- protein_similarity(x, min_bitscore = -Inf)
    expect_s4_class(S1, "dsCMatrix")
    expect_equal(S1[1, 1], 1)
    expect_equal(protein_similarity(x), S1)
    expect_equal(unname(bin_proteins(S1)$graph["edges"]), 0)

    # Multi-protein catalog with zero pairs passing min_sim
    x_orth <- as_proteins(rbind(a = c(1, 0, 0), b = c(0, 1, 0), c = c(0, 0, 1)))
    S0 <- protein_similarity(x_orth, min_bitscore = -Inf)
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

test_that("3-parameter protein_similarity applies min_sim, coverage, and TOM", {
    # Exact signature exposes only the 3 biological gates + BPPARAM + progress
    expect_identical(
        names(formals(protein_similarity)),
        c("x", "min_sim", "min_bitscore", "min_coverage", "BPPARAM", "progress")
    )
    expect_equal(formals(protein_similarity)$min_coverage, 0.5)

    # On an all-positive clique, TOM = 1 so TOM * cosine equals raw cosine
    W_pos <- unit(matrix(abs(rnorm(20 * 4)) + 0.2, 20, 4,
        dimnames = list(paste0("p", 1:20), NULL)))
    cosine <- tcrossprod(W_pos)
    off <- upper.tri(cosine)
    G_clique <- protein_similarity(
        as_proteins(W_pos), min_sim = 0, min_bitscore = -Inf, progress = FALSE
    )
    expect_s4_class(G_clique, "dsCMatrix")
    expect_true(Matrix::isSymmetric(G_clique))
    expect_identical(dimnames(G_clique), list(rownames(W_pos), rownames(W_pos)))
    expect_equal(unname(Matrix::diag(G_clique)), rep(1, 20))
    expect_equal(as.matrix(G_clique)[off], cosine[off], tolerance = 1e-12)

    # In alignment-free mode (min_bitscore <= 0), min_coverage = 0.5 cuts
    # pairs with shorter-to-longer length ratio < 0.5 (30 / 80 = 0.375)
    seqs_lr <- c(
        a = strrep("MKTAY", 16),
        b = strrep("MKTAY", 14),
        c = strrep("MKTAY", 6)
    )
    W_lr <- rbind(a = c(1, 0), b = c(0.98, 0.2), c = c(0.98, -0.2))
    G_lr <- protein_similarity(as_proteins(W_lr, seqs_lr), min_bitscore = -Inf)
    expect_gt(G_lr["a", "b"], 0)
    expect_equal(G_lr["a", "c"], 0)
    G_lr0 <- protein_similarity(
        as_proteins(W_lr, seqs_lr), min_bitscore = -Inf, min_coverage = 0
    )
    expect_gt(G_lr0["a", "c"], 0)

    # Full-neighbourhood TOM preserves intra-clique cosine while damping
    # sparse cross-cluster bridges (u8 <-> u9 has TOM = 2/8 = 0.25 < 1)
    W_two <- unit(rbind(
        matrix(rep(c(1, 0, 0), 8), 8, byrow = TRUE) +
            matrix(rnorm(24, 0, 0.01), 8, 3),
        matrix(rep(c(0, 1, 0), 8), 8, byrow = TRUE) +
            matrix(rnorm(24, 0, 0.01), 8, 3)
    ))
    W_two[8:9, ] <- unit(rbind(c(0.75, 0.65, 0), c(0.65, 0.75, 0)))
    rownames(W_two) <- paste0("u", 1:16)
    cos_two <- tcrossprod(W_two)
    G_tom <- protein_similarity(
        as_proteins(W_two), min_sim = 0.7, min_bitscore = -Inf
    )
    expect_lt(G_tom["u8", "u9"], cos_two["u8", "u9"])
    expect_equal(G_tom["u1", "u2"], cos_two["u1", "u2"])
    expect_equal(sum(G_tom[1:7, 1:7] > 0), 49L)

    # Full-neighbourhood TOM keeps a 120-member homologous family as one CPM bin
    set.seed(15)
    W_fam <- unit(
        matrix(rep(c(1, 0, 0), 120), 120, byrow = TRUE) +
            matrix(rnorm(360, 0, 0.04), 120, 3)
    )
    rownames(W_fam) <- paste0("f", seq_len(120))
    S_fam <- protein_similarity(
        as_proteins(W_fam), min_sim = 0.5, min_bitscore = -Inf
    )
    set.seed(1)
    b_fam <- bin_proteins(S_fam, resolution = 0.05)
    expect_length(b_fam$clusters, 1L)
    expect_equal(length(b_fam$clusters[[1]]), 120L)

    # Rows are normalised, with similarity clipped at 1
    rounded <- rbind(a = c(1 + 1e-7, 0), b = c(3, 0), c = c(-1, 0))
    G_rounded <- suppressMessages(
        protein_similarity(as_proteins(rounded), progress = FALSE)
    )
    expect_equal(
        unname(as.matrix(G_rounded)),
        rbind(c(1, 1, 0), c(1, 1, 0), c(0, 0, 1))
    )

    expect_error(protein_similarity(W_pos), "AAStringSet")
    expect_error(protein_similarity(as_proteins(unname(W_pos))), "names")
    expect_error(
        protein_similarity(as_proteins(rbind(W_pos[1:3, ], dead = 0))),
        "zero or non-finite norm, e.g. dead"
    )
    for (bad in list(1L, "serial", NULL, NA)) {
        expect_error(
            protein_similarity(as_proteins(W_pos), BPPARAM = bad), "BPPARAM"
        )
    }
    for (bad in list(-0.1, 1.1, Inf, NaN, NA, c(0.3, 0.5), "0.5")) {
        expect_error(
            protein_similarity(as_proteins(W_pos), min_sim = bad), "min_sim"
        )
        expect_error(
            protein_similarity(as_proteins(W_pos), min_coverage = bad),
            "min_coverage"
        )
    }
    for (bad in list(Inf, NA, NaN, c(10, 26), "26")) {
        expect_error(
            protein_similarity(as_proteins(W_pos), min_bitscore = bad),
            "min_bitscore"
        )
    }
    expect_error(
        protein_similarity(as_proteins(W_pos), progress = NA), "progress"
    )
})

test_that("lossless affine-gap length pre-filter never drops a passing alignment", {
    set.seed(88)
    # Include extreme W-flanked-by-D composition-biased sequences achieving
    # near-maximal Hauser cell scores (> 12 unscaled) alongside homologous
    # truncations across lengths 30..240
    core_w <- paste0(strrep("D", 14L), strrep("W", 12L), strrep("D", 14L))
    seqs_chk <- c(
        w_short = core_w,
        w_med = paste0(core_w, strrep("E", 20L)),
        w_long = paste0(strrep("E", 50L), core_w, strrep("E", 60L)),
        h1 = substr(strrep("MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ", 6L), 1L, 36L),
        h2 = substr(strrep("MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ", 6L), 1L, 72L),
        h3 = substr(strrep("MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ", 6L), 1L, 120L),
        h4 = substr(strrep("MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ", 6L), 1L, 180L)
    )
    lens <- nchar(seqs_chk)
    ij <- which(upper.tri(diag(length(seqs_chk))), arr.ind = TRUE)
    cat_xp <- embedome:::cpp_make_hauser_catalog(unname(seqs_chk), TRUE, 1L)
    for (bits in c(15, 26, 60)) {
        min_raw <- embedome:::.bits_to_raw_score(bits)
        aln <- embedome:::cpp_sw_hauser_catalog(
            cat_xp, ij[, 1L], ij[, 2L], -1, TRUE, 1L
        )
        aln_bits <- embedome:::.raw_score_to_bits(aln$score)
        for (cov in c(0, 0.14, 0.3, 0.5, 0.8)) {
            true_pass <- (aln_bits >= bits) & (cov <= 0 | aln$coverage >= cov)
            pre_keep <- embedome:::.length_compatible(
                lens[ij[, 1L]], lens[ij[, 2L]], TRUE, min_raw, cov
            )
            # Every truly passing alignment MUST survive `.length_compatible()`
            expect_true(all(pre_keep[true_pass]))
        }
    }
    # And mathematically impossible pairs (e.g. 36 aa vs 900 aa at
    # min_coverage = 0.5, 26 bits) are pruned before Smith-Waterman runs
    expect_false(embedome:::.length_compatible(
        36L, 900L, TRUE, embedome:::.bits_to_raw_score(26), 0.5
    ))
})

test_that("C++17 Hauser alignment kernel matches BLAST raw score and suppresses composition bias", {
    s <- c(
        long = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKAL",
        short = "GGKTAYIAKQRQISFVKAHFSRQLEERLGLIEVQAPWLSRVGDGTQ"
    )
    raw_res <- embedome:::cpp_sw_hauser(unname(s), 1L, 2L, -1, FALSE)
    bits_raw <- embedome:::.raw_score_to_bits(raw_res$score)
    # blastp -comp_based_stats 0 on this pair: raw score 205, 83.6 bits
    expect_equal(raw_res$score, 205)
    expect_equal(bits_raw, 83.6, tolerance = 0.05 / 83.6)

    # Exact symmetry under operand reversal and 2-pass equivalence
    h_fwd <- embedome:::cpp_sw_hauser(unname(s), 1L, 2L, -1, TRUE)
    h_rev <- embedome:::cpp_sw_hauser(unname(rev(s)), 1L, 2L, -1, TRUE)
    h_2p <- embedome:::cpp_sw_hauser(unname(s), 1L, 2L, 40, TRUE)
    expect_identical(h_fwd, h_rev)
    expect_identical(h_fwd, h_2p)

    # Unrelated low-complexity A/L-biased sequences inflate raw BLOSUM62 above
    # 35 bits while Hauser local composition correction suppresses them < 20 bits
    set.seed(101)
    biased_a <- paste(
        sample(c("A", "L"), 160L, replace = TRUE, prob = c(0.7, 0.3)),
        collapse = ""
    )
    biased_b <- paste(
        sample(c("A", "L"), 160L, replace = TRUE, prob = c(0.7, 0.3)),
        collapse = ""
    )
    raw_b <- embedome:::cpp_sw_hauser(c(biased_a, biased_b), 1L, 2L, -1, FALSE)
    adj_b <- embedome:::cpp_sw_hauser(c(biased_a, biased_b), 1L, 2L, -1, TRUE)
    expect_gt(embedome:::.raw_score_to_bits(raw_b$score), 35)
    expect_lt(embedome:::.raw_score_to_bits(adj_b$score), 20)

    # Dynamic buffers handle 1,023 / 1,024 / 1,025 aa boundary lengths cleanly
    motif <- "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKAL"
    for (L in c(1023L, 1024L, 1025L)) {
        seq_L <- substr(strrep(motif, 20L), 1L, L)
        res_L <- embedome:::cpp_sw_hauser(c(seq_L, seq_L), 1L, 2L, 10, TRUE)
        expect_true(is.finite(res_L$score) && res_L$score > 500)
        expect_equal(res_L$coverage, 1)
    }

    # Defensive input validation in native kernel
    expect_error(embedome:::cpp_sw_hauser(c("MKV", "MAL"), 1L, 1:2, -1, TRUE),
        "equal length")
    expect_error(embedome:::cpp_sw_hauser(c("MKV", "MAL"), 0L, 2L, -1, TRUE),
        "out of bounds")
    expect_error(embedome:::cpp_sw_hauser(c("MKV", "MAL"), 1L, 3L, -1, TRUE),
        "out of bounds")
    expect_error(
        embedome:::cpp_sw_hauser(c("MKV", NA_character_), 1L, 2L, -1, TRUE),
        "NA"
    )
    expect_error(embedome:::cpp_sw_hauser(c("MKV", ""), 1L, 2L, -1, TRUE),
        "length")
    expect_error(embedome:::cpp_sw_hauser(c("MKV", "MAL"), 1L, 2L, NaN, TRUE),
        "NaN")
})

test_that("the bitscore gate cuts similar embeddings of unrelated sequences", {
    W <- rbind(a = c(1, 0), b = c(0.95, 0.05), c = c(0.9, 0.1), d = c(0, 1))
    seqs <- c(
        a = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ",
        b = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVE",
        c = "WWGGPPCCWWGGPPCCWWGGPPCCWWGGPPCCW",
        d = "WWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWW"
    )
    x <- as_proteins(W, seqs)
    plain <- protein_similarity(x, min_bitscore = -Inf)
    gated <- suppressMessages(protein_similarity(x, progress = FALSE))
    ab <- c("a", "b")
    expect_equal(as.matrix(gated[ab, ab]), as.matrix(plain[ab, ab]))
    expect_gt(plain["a", "c"], 0)
    expect_equal(gated[ab, "c"], c(a = 0, b = 0))
    lenient <- suppressMessages(
        protein_similarity(x, min_bitscore = 1, min_coverage = 0, progress = FALSE)
    )
    expect_gt(lenient["a", "c"], 0)
    expect_true(Matrix::isSymmetric(gated))

    # Only pairs passing min_sim and `.length_compatible()` enter alignment
    aligned <- 0L
    testthat::local_mocked_bindings(.align_pairs_hauser = function(ij, ...) {
        aligned <<- aligned + nrow(ij)
        list(bits = rep(100, nrow(ij)), coverage = rep(1, nrow(ij)))
    })
    expect_equal(
        suppressMessages(protein_similarity(x, min_coverage = 0, progress = FALSE)),
        plain
    )
    expect_equal(aligned, sum(Matrix::triu(plain, k = 1L) > 0))
})

test_that("default min_coverage = 0.5 cuts short-domain bridges while keeping truncations", {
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
        subdom_b = paste0(substr(body_a, 1L, 70L), substr(body_b, 1L, 132L)), # ~35%
        trunc_a = substr(body_a, 1L, 140L)  # 140 aa (~69%) 5'-truncated body A
    )
    W <- unit(rbind(
        nterm_slh = c(1, 0), cterm_slh = c(0.95, 0.05),
        subdom_b = c(0.95, 0.02), trunc_a = c(0.95, -0.05)
    ))
    x <- as_proteins(W, seqs)

    # Without coverage gate, the 32-aa (~16%) shared anchor bridges A and B
    S_nocov <- suppressMessages(
        protein_similarity(x, min_coverage = 0, progress = FALSE)
    )
    expect_gt(S_nocov["nterm_slh", "cterm_slh"], 0)
    expect_gt(S_nocov["nterm_slh", "subdom_b"], 0)
    expect_gt(S_nocov["nterm_slh", "trunc_a"], 0)

    # Default min_coverage = 0.5 cuts BOTH the ~16% anchor bridge AND the ~35%
    # shared-subdomain bridge while keeping the ~69% 5'-truncated homolog
    bp_custom <- BiocParallel::SerialParam(progressbar = TRUE)
    expect_silent(
        S_def <- protein_similarity(x, BPPARAM = bp_custom, progress = FALSE)
    )
    expect_true(BiocParallel::bpprogressbar(bp_custom))
    expect_equal(S_def["nterm_slh", "cterm_slh"], 0)
    expect_equal(S_def["nterm_slh", "subdom_b"], 0)
    expect_gt(S_def["nterm_slh", "trunc_a"], 0)
    expect_message(protein_similarity(x, progress = TRUE), "Aligning ")
})

test_that("parallel and serial bitscore gates agree and multi-pair matches single", {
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
        suppressMessages(
            protein_similarity(x, min_bitscore = 15, BPPARAM = bp, progress = FALSE)
        ),
        suppressMessages(
            protein_similarity(x, min_bitscore = 15, progress = FALSE)
        )
    )

    clean_s <- unname(seqs)
    m_all <- embedome:::cpp_sw_hauser(clean_s, c(1L, 3L), c(2L, 4L), -1, TRUE)
    m_12 <- embedome:::cpp_sw_hauser(clean_s, 1L, 2L, -1, TRUE)
    m_34 <- embedome:::cpp_sw_hauser(clean_s, 3L, 4L, -1, TRUE)
    expect_identical(m_all$score, c(m_12$score, m_34$score))
    expect_identical(m_all$coverage, c(m_12$coverage, m_34$coverage))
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

    # Symmetric dsCMatrix and unit-triangular dtCMatrix with NAs match dense
    bins2 <- bin_proteins(Matrix::Matrix(
        1, 2L, 2L, dimnames = list(c("p1", "p2"), c("p1", "p2"))
    ))
    na_sym <- Matrix::forceSymmetric(
        Matrix::Matrix(
            NA_real_, 2L, 2L,
            dimnames = list(c("p1", "p2"), c("p1", "p2")), sparse = TRUE
        ),
        uplo = "U"
    )
    expect_equal(as.matrix(bin_glom(na_sym, bins2)), bin_glom(as.matrix(na_sym), bins2))
    na_utri <- methods::as(
        Matrix::Matrix(
            c(0, 0, NA_real_, 0), 2L, 2L,
            dimnames = list(c("s1", "s2"), c("p1", "p2")), sparse = TRUE
        ),
        "dtCMatrix"
    )
    na_utri@diag <- "U"
    expect_equal(as.matrix(bin_glom(na_utri, bins2)), bin_glom(as.matrix(na_utri), bins2))

    if (requireNamespace("SummarizedExperiment", quietly = TRUE)) {
        se <- SummarizedExperiment::SummarizedExperiment(
            assays = list(log_dummy = t(counts) - 5, counts = t(counts)),
            colData = S4Vectors::DataFrame(
                group = c("A", "A", "B", "B"), row.names = rownames(counts)
            ),
            metadata = list(study = "demo")
        )
        se_bin <- bin_glom(se, out, assay.type = "counts")
        expect_s4_class(se_bin, "SummarizedExperiment")
        expect_equal(SummarizedExperiment::assay(se_bin, "counts"), t(agg))
        expect_identical(
            SummarizedExperiment::colData(se_bin)$group, c("A", "A", "B", "B")
        )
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

        se_sub <- se[out$clusters$bin1[1:2], ]
        se_sub_bin <- bin_glom(se_sub, out, assay.type = "counts")
        expect_identical(
            SummarizedExperiment::rowData(se_sub_bin)$n_proteins, 2L
        )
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

    G_nullcol <- methods::as(
        Matrix::Matrix(diag(2), sparse = TRUE), "generalMatrix"
    )
    dimnames(G_nullcol) <- list(c("p1", "p2"), NULL)
    expect_error(bin_proteins(G_nullcol), "identical row and column")
})

test_that("protein_similarity aligns U and O as X and rejects a gapped x", {
    seqs <- c(
        a = "MKTAYIAKQRQISFVKSHFSRQULEERLGL",
        b = "MKTAYIAKQRQISFVKSHFSRQOLEERLGL",
        c = "MKTAYIAKQRQISFVKSHFSRQXLEERLGL"
    )
    x <- as_proteins(
        unit(rbind(a = c(1, 0), b = c(0.9, 0.1), c = c(0.8, 0.2))), seqs
    )
    S_uo <- suppressMessages(protein_similarity(x, progress = FALSE))
    expect_true(all(as.matrix(S_uo) > 0))
    gapped <- as_proteins(
        unit(rbind(a = c(1, 0), b = c(0.9, 0.1))),
        c(a = "MKTAY-IAKQ", b = "MKTAYIAKQ")
    )
    expect_error(
        suppressMessages(protein_similarity(gapped)), "model-incompatible"
    )

    lob_x <- as_proteins(unit(rbind(a = c(1, 0), b = c(0.9, 0.1))))
    S4Vectors::metadata(lob_x) <- list(model = "lobster-24m", head = "lobster")
    expect_warning(
        protein_similarity(lob_x, min_bitscore = -Inf), "lobster-24m"
    )
})

test_that("min_sim = 1, permutation invariance, and non-unit diagonal medoids are exact", {
    W_one <- rbind(
        a = c(1, 1),
        b = c(1, 1),
        c = c(1, 0),
        d = c(1, 1e-8)
    )
    S_one <- protein_similarity(
        as_proteins(W_one), min_sim = 1, min_bitscore = -Inf
    )
    expect_equal(S_one["a", "b"], 1)
    expect_equal(S_one["c", "d"], 0)

    W_tie <- rbind(a = c(1, 0), b = c(1, 0), c = c(1, 0), d = c(1, 0))
    seqs_tie <- stats::setNames(
        rep("MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ", 4L), rownames(W_tie)
    )
    x_tie <- as_proteins(W_tie, seqs_tie)
    S_orig <- suppressMessages(protein_similarity(x_tie, progress = FALSE))
    perm <- c(1L, 3L, 2L, 4L)
    S_perm <- suppressMessages(protein_similarity(x_tie[perm], progress = FALSE))
    expect_equal(
        as.matrix(S_perm[rownames(W_tie), rownames(W_tie)]), as.matrix(S_orig)
    )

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

test_that("30-aa physical fold domain and 16-lane SIMD/multithreaded catalog kernel are exact", {
    # < 30-aa peptides remain diagonal-1 singletons across all gate settings
    seqs_29_31 <- c(
        s29a = substr(strrep("MKTAYIAKQR", 4L), 1L, 29L),
        s29b = substr(strrep("MKTAYIAKQR", 4L), 1L, 29L),
        s30 = substr(strrep("MKTAYIAKQR", 4L), 1L, 30L),
        s31 = substr(strrep("MKTAYIAKQR", 4L), 1L, 31L)
    )
    W_29_31 <- unit(rbind(
        s29a = c(1, 0), s29b = c(1, 0), s30 = c(1, 0.01), s31 = c(1, -0.01)
    ))
    S_b30 <- protein_similarity(
        as_proteins(W_29_31, seqs_29_31), progress = FALSE
    )
    expect_equal(S_b30["s29a", "s29b"], 0)
    expect_equal(S_b30["s29a", "s30"], 0)
    expect_equal(S_b30["s29a", "s31"], 0)
    expect_equal(S_b30["s29a", "s29a"], 1)
    expect_gt(S_b30["s30", "s31"], 0)
    S_b30_open <- protein_similarity(
        as_proteins(W_29_31, seqs_29_31),
        min_sim = 0, min_bitscore = -Inf, min_coverage = 0, progress = FALSE
    )
    expect_equal(S_b30_open["s29a", "s29b"], 0)
    expect_gt(S_b30_open["s30", "s31"], 0)

    # Catalog where fewer than 2 proteins reach 30 aa returns diagonal-1 graph
    S_only_short <- protein_similarity(
        as_proteins(W_29_31[1:2, ], seqs_29_31[1:2]), progress = FALSE
    )
    expect_equal(as.matrix(S_only_short), diag(2), ignore_attr = TRUE)

    # 16-lane SIMD batching (fanout 1..35 per query) and multi-threading
    # match 1-pair scalar calls bit-for-bit with and without composition bias
    set.seed(37)
    n_simd <- 36L
    seqs_simd <- vapply(seq_len(n_simd), function(k) {
        paste0(
            "MKTAYIAKQRQISFVKSHFS",
            paste(sample(Biostrings::AA_STANDARD, 20L + (k %% 15L), TRUE),
                collapse = "")
        )
    }, "")
    ij_simd <- which(upper.tri(diag(n_simd)), arr.ind = TRUE)
    for (comp in c(TRUE, FALSE)) {
        cat_xp <- embedome:::cpp_make_hauser_catalog(seqs_simd, comp, 2L)
        r_t1 <- embedome:::cpp_sw_hauser_catalog(
            cat_xp, ij_simd[, 1L], ij_simd[, 2L], -1, TRUE, 1L
        )
        r_t4 <- embedome:::cpp_sw_hauser_catalog(
            cat_xp, ij_simd[, 1L], ij_simd[, 2L], -1, TRUE, 4L
        )
        r_dir <- embedome:::cpp_sw_hauser(
            seqs_simd, ij_simd[, 1L], ij_simd[, 2L], -1, comp
        )
        expect_identical(r_t1, r_t4)
        expect_identical(r_t1, r_dir)

        chk <- seq(1L, nrow(ij_simd), length.out = 40L)
        sc_1 <- vapply(chk, function(idx) {
            embedome:::cpp_sw_hauser_catalog(
                cat_xp, ij_simd[idx, 1L], ij_simd[idx, 2L], -1, TRUE, 1L
            )$score
        }, numeric(1))
        cv_1 <- vapply(chk, function(idx) {
            embedome:::cpp_sw_hauser_catalog(
                cat_xp, ij_simd[idx, 1L], ij_simd[idx, 2L], -1, TRUE, 1L
            )$coverage
        }, numeric(1))
        expect_identical(r_t1$score[chk], sc_1)
        expect_identical(r_t1$coverage[chk], cv_1)
    }

    # Ultra-high-scoring >1,200-aa pair exceeding int16 saturation gate
    # (>= 30,000 scaled) transparently falls back to exact 32-bit DP
    motif_hi <- "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQWWHYCFPMKTAYIAKQRQISFVKSHFW"
    long_hi <- strrep(motif_hi, 22L)
    seqs_sat <- c(long_hi, long_hi, substr(long_hi, 1L, 1200L))
    cat_sat <- embedome:::cpp_make_hauser_catalog(seqs_sat, FALSE, 2L)
    r_sat_batch <- embedome:::cpp_sw_hauser_catalog(
        cat_sat, c(1L, 1L), c(2L, 3L), 10, TRUE, 1L
    )
    r_sat_1 <- embedome:::cpp_sw_hauser_catalog(cat_sat, 1L, 2L, 10, TRUE, 1L)
    r_sat_2 <- embedome:::cpp_sw_hauser_catalog(cat_sat, 1L, 3L, 10, TRUE, 1L)
    expect_gt(r_sat_batch$score[1L], 5000)
    expect_identical(r_sat_batch$score, c(r_sat_1$score, r_sat_2$score))
    expect_identical(r_sat_batch$coverage, c(1, 1200 / 1320))

    expect_error(embedome:::cpp_make_hauser_catalog(c("MKV"), TRUE, 0L),
        "n_threads")
    expect_error(
        embedome:::cpp_sw_hauser_catalog(cat_sat, 1L, 2L, 10, TRUE, 0L),
        "n_threads"
    )
    expect_error(
        embedome:::cpp_sw_hauser_catalog(cat_sat, 1L, 1:2, 10, TRUE, 1L),
        "equal length"
    )
    expect_error(
        embedome:::cpp_sw_hauser_catalog(cat_sat, 1L, 9L, 10, TRUE, 1L),
        "out of bounds"
    )
    expect_error(
        embedome:::cpp_sw_hauser_catalog(cat_sat, 1L, 2L, NaN, TRUE, 1L),
        "NaN"
    )

    arch <- tolower(Sys.info()[["machine"]])
    backend <- embedome:::cpp_simd_backend()
    if (arch %in% c("arm64", "aarch64")) {
        expect_identical(backend, "neon")
    } else if (arch %in% c("x86_64", "x86-64", "amd64")) {
        expect_true(backend %in% c("ssse3", "scalar"))
    } else {
        expect_true(backend %in% c("neon", "ssse3", "scalar"))
    }

    r_nocov <- embedome:::cpp_sw_hauser(
        seqs_simd[1:2], 1L, 2L, -1, TRUE, compute_coverage = FALSE
    )
    r_withcov <- embedome:::cpp_sw_hauser(
        seqs_simd[1:2], 1L, 2L, -1, TRUE, compute_coverage = TRUE
    )
    expect_identical(r_nocov$score, r_withcov$score)
    expect_identical(r_nocov$coverage, 0)
    expect_gt(r_withcov$coverage, 0)

    # Independent pure-R floating-point Hauser Smith-Waterman reference matches
    # the fixed-point C++17 kernel within kScale = 8 quantization (<= 0.125/cell)
    r_float_hauser_sw <- function(p_str, q_str) {
        data("BLOSUM62", package = "Biostrings", envir = environment())
        aa20 <- c(
            "A", "R", "N", "D", "C", "Q", "E", "G", "H", "I",
            "L", "K", "M", "F", "P", "S", "T", "W", "Y", "V"
        )
        pi_rr <- c(
            0.07805, 0.05129, 0.04487, 0.05364, 0.01925, 0.04264, 0.06295,
            0.07377, 0.02199, 0.05142, 0.09019, 0.05744, 0.02243, 0.03856,
            0.05203, 0.07120, 0.05841, 0.01330, 0.03216, 0.06441
        )
        pi_rr <- pi_rr / sum(pi_rr)
        B20 <- BLOSUM62[aa20, aa20]
        bg <- as.numeric(crossprod(pi_rr, B20))
        names(bg) <- aa20
        bias_mat <- function(ch) {
            L <- length(ch)
            out <- matrix(0, L, 20L, dimnames = list(NULL, aa20))
            for (i in seq_len(L)) {
                if (!(ch[i] %in% aa20)) next
                win <- ch[max(1L, i - 20L):min(L, i + 20L)]
                n_win <- length(win)
                freq <- tabulate(match(win[win %in% aa20], aa20), 20L) / n_win
                out[i, ] <- bg - as.numeric(crossprod(freq, B20))
            }
            out
        }
        cp <- strsplit(p_str, "", fixed = TRUE)[[1L]]
        cq <- strsplit(q_str, "", fixed = TRUE)[[1L]]
        bp <- bias_mat(cp); bq <- bias_mat(cq)
        lp <- length(cp); lq <- length(cq)
        H <- matrix(0, lp + 1L, lq + 1L)
        E <- F <- matrix(-1e9, lp + 1L, lq + 1L)
        best <- 0
        for (i in seq_len(lp)) {
            for (j in seq_len(lq)) {
                sub <- BLOSUM62[cp[i], cq[j]]
                corr <- 0.5 * (
                    (if (cq[j] %in% aa20) bp[i, cq[j]] else 0) +
                    (if (cp[i] %in% aa20) bq[j, cp[i]] else 0)
                )
                E[i + 1L, j + 1L] <- max(H[i + 1L, j] - 12, E[i + 1L, j] - 1)
                F[i + 1L, j + 1L] <- max(H[i, j + 1L] - 12, F[i, j + 1L] - 1)
                m <- (if (H[i, j] > 0) H[i, j] else 0) + sub + corr
                h <- max(0, m, E[i + 1L, j + 1L], F[i + 1L, j + 1L])
                H[i + 1L, j + 1L] <- h
                if (h > best) best <- h
            }
        }
        best
    }
    ref_sc <- r_float_hauser_sw(seqs_simd[1L], seqs_simd[2L])
    cpp_sc <- embedome:::cpp_sw_hauser(seqs_simd[1:2], 1L, 2L, -1, TRUE)$score
    expect_gt(ref_sc, 40)
    expect_lte(abs(cpp_sc - ref_sc), 1.5)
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

test_that("SIGINT promptly interrupts multithreaded and single-long-pair C++ alignments", {
    skip_on_os("windows")
    so_candidates <- c(
        file.path(getwd(), "..", "..", "src", paste0("embedome", .Platform$dynlib.ext)),
        file.path(getwd(), "src", paste0("embedome", .Platform$dynlib.ext)),
        system.file("libs", paste0("embedome", .Platform$dynlib.ext), package = "embedome")
    )
    so_path <- so_candidates[file.exists(so_candidates)][1L]
    skip_if(is.na(so_path) || !nzchar(so_path), "Compiled shared library not found")

    r_bin <- file.path(R.home("bin"), "R")
    for (mode in c("parallel", "single_long")) {
        sub_script <- tempfile(fileext = ".R")
        on.exit(unlink(sub_script), add = TRUE)
        writeLines(c(
            sprintf("dll <- dyn.load(%s)", shQuote(normalizePath(so_path))),
            "sym_mk <- getNativeSymbolInfo('_embedome_cpp_make_hauser_catalog', dll)$address",
            "sym_sw <- getNativeSymbolInfo('_embedome_cpp_sw_hauser_catalog', dll)$address",
            "mk <- function(s, n) .Call(sym_mk, s, TRUE, as.integer(n))",
            "sw <- function(xp, ii, jj, n) .Call(sym_sw, xp, as.integer(ii), as.integer(jj), -1, TRUE, as.integer(n))",
            sprintf("if (%s == 'parallel') {", shQuote(mode)),
            "  s <- rep(strrep('MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ', 120L), 40L)",
            "  xp <- mk(s, 2L)",
            "  ij <- cbind(rep(1:20, each = 1000L), rep(21:40, times = 1000L))",
            "  cat('READY\\n'); flush(stdout())",
            "  caught <- tryCatch({ sw(xp, ij[, 1L], ij[, 2L], 2L); FALSE }, interrupt = function(e) TRUE)",
            "} else {",
            "  s <- rep(strrep('MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ', 1800L), 2L)",
            "  xp <- mk(s, 1L)",
            "  cat('READY\\n'); flush(stdout())",
            "  caught <- tryCatch({ sw(xp, 1L, 2L, 1L); FALSE }, interrupt = function(e) TRUE)",
            "}",
            "cat(if (caught) 'CAUGHT_INTERRUPT\\n' else 'NOT_CAUGHT\\n')",
            "q(save = 'no', status = if (caught) 0L else 2L)"
        ), sub_script)
        px <- processx::process$new(
            r_bin, c("--vanilla", "--slave", "--interactive"),
            stdin = "|", stdout = "|", stderr = "|", cleanup_tree = TRUE
        )
        on.exit(if (px$is_alive()) px$kill_tree(), add = TRUE)
        px$write_input(paste0("source(", shQuote(sub_script), ")\n"))
        t0 <- proc.time()[["elapsed"]]
        out_acc <- ""
        while (!grepl("READY", out_acc, fixed = TRUE) &&
            (proc.time()[["elapsed"]] - t0) < 5) {
            px$poll_io(50)
            out_acc <- paste0(out_acc, px$read_output())
        }
        expect_match(out_acc, "READY")
        Sys.sleep(0.08)
        tools::pskill(px$get_pid(), signal = tools::SIGINT)
        px$wait(timeout = 3000)
        expect_false(px$is_alive())
        out_acc <- paste0(out_acc, px$read_all_output())
        expect_identical(px$get_exit_status(), 0L)
        expect_match(out_acc, "CAUGHT_INTERRUPT")
    }
})
