# Build curated/simulation_ec.rds: UniProtKB/Swiss-Prot reviewed bacterial
# enzyme sequences deduplicated below 35% MMseqs2 sequence identity across
# 20 target EC4 families (>= 10 members each, capped at 12) and 120 singleton
# background EC4 families, embedded with tmvec, tmvec2, and esm2-650m for
# beta_benchmark.Rmd.
#
# Run from the root of the gh-pages branch with embedome installed:
#   Rscript data-raw/simulation_ec.R
# Needs network access to rest.uniprot.org (cached in data/clustering_benchmark/)
# and `mmseqs` on PATH.
library(embedome)

out <- file.path("curated", "simulation_ec.rds")
ec_dir <- file.path("data", "clustering_benchmark")
dir.create(ec_dir, recursive = TRUE, showWarnings = FALSE)
dir.create("curated", recursive = TRUE, showWarnings = FALSE)

length_range <- c(50L, 1000L)
n_target_cand <- 65L
n_target_keep <- 20L
max_per_target <- 12L
n_bg_keep <- 120L
seed <- 20261129L

pool_tsv <- file.path(ec_dir, "bacterial_enzyme_pool.tsv")
if (!file.exists(pool_tsv)) {
    q_url <- paste0(
        "https://rest.uniprot.org/uniprotkb/stream?compressed=false&format=tsv",
        "&fields=accession,ec,length&query=",
        utils::URLencode("(reviewed:true) AND (taxonomy_id:2) AND (ec:*)",
            reserved = TRUE)
    )
    curl::curl_download(q_url, pool_tsv)
}

pool <- utils::read.delim(pool_tsv, stringsAsFactors = FALSE)
names(pool)[1:3] <- c("accession", "ec", "length")
pool <- pool[!grepl("[;-]", pool$ec) & nzchar(trimws(pool$ec)), ]
pool$ec <- trimws(pool$ec)
pool <- pool[pool$length >= length_range[1] & pool$length <= length_range[2], ]

ec_tab <- table(pool$ec)
big_ec <- names(ec_tab)[ec_tab >= 30L]
ec_sd <- tapply(pool$length[pool$ec %in% big_ec],
    pool$ec[pool$ec %in% big_ec], stats::sd)
cand_target <- head(names(sort(ec_sd, decreasing = TRUE)), n_target_cand)
set.seed(seed)
cand_bg <- sample(setdiff(names(ec_tab)[ec_tab >= 5L], cand_target), 200L)

sample_ec <- function(df_src, fams, n_max) {
    do.call(rbind, lapply(fams, function(f) {
        m <- df_src[df_src$ec == f, , drop = FALSE]
        m[sample.int(nrow(m), min(nrow(m), n_max)), , drop = FALSE]
    }))
}

set.seed(seed)
cand_rows <- rbind(
    transform(sample_ec(pool, cand_target, 160L), role = "target"),
    transform(sample_ec(pool, cand_bg, 3L), role = "background")
)

# 1. Fetch and cache reviewed Swiss-Prot FASTA sequences -----------------------
cache_fa <- file.path(ec_dir, "simulation_ec_candidates.faa")
seqs_known <- character()
for (local_fa in c(cache_fa, file.path(ec_dir, "candidates.faa"),
    file.path("data", "foldseek_bench", "easy_default_all_seqs.fasta"))) {
    if (file.exists(local_fa)) {
        s <- Biostrings::readAAStringSet(local_fa)
        nms <- sub(" .*", "", names(s))
        nms <- sub("^sp\\|([^|]+)\\|.*", "\\1", nms)
        keep <- !(nms %in% names(seqs_known))
        if (any(keep)) {
            seqs_known <- c(seqs_known, stats::setNames(as.character(s[keep]), nms[keep]))
        }
    }
}

need_acc <- setdiff(unique(cand_rows$accession), names(seqs_known))
if (length(need_acc)) {
    chunks <- split(need_acc, ceiling(seq_along(need_acc) / 400L))
    for (ch in chunks) {
        u <- paste0("https://rest.uniprot.org/uniprotkb/accessions?accessions=",
            paste(ch, collapse = ","), "&format=fasta")
        tf <- tempfile(fileext = ".fa")
        curl::curl_download(u, tf)
        s <- Biostrings::readAAStringSet(tf)
        unlink(tf)
        if (length(s)) {
            nms <- sub("^sp\\|([^|]+)\\|.*", "\\1", sub(" .*", "", names(s)))
            seqs_known[nms] <- as.character(s)
        }
        Sys.sleep(0.3)
    }
}
present <- intersect(unique(cand_rows$accession), names(seqs_known))
Biostrings::writeXStringSet(Biostrings::AAStringSet(seqs_known[present]), cache_fa)

cand_rows$sequence <- seqs_known[cand_rows$accession]
cand_rows <- cand_rows[!is.na(cand_rows$sequence) &
    grepl("^[ACDEFGHIKLMNPQRSTVWY]+$", cand_rows$sequence), ]
cand_rows <- cand_rows[order(cand_rows$accession), ]
cand_rows <- cand_rows[!duplicated(cand_rows$sequence), ]

# 2. Deduplicate globally below 35% MMseqs2 sequence identity ------------------
tmp <- tempfile("mmec_sim")
dir.create(tmp)
fa_all <- file.path(tmp, "cand.fa")
Biostrings::writeXStringSet(Biostrings::AAStringSet(stats::setNames(
    cand_rows$sequence, cand_rows$accession)), fa_all)
mm35_args <- c("easy-cluster", fa_all, file.path(tmp, "c35"),
    file.path(tmp, "w1"), "--min-seq-id", 0.35, "-c", 0.8, "--cov-mode", 0,
    "--cluster-mode", 0, "-s", 7.5)
stopifnot(system2("mmseqs", mm35_args, stdout = FALSE, stderr = FALSE) == 0L)
mc35 <- utils::read.delim(file.path(tmp, "c35_cluster.tsv"), header = FALSE)
cand_rows$c35 <- stats::setNames(mc35$V1, mc35$V2)[cand_rows$accession]
mixed <- tapply(cand_rows$ec, cand_rows$c35, function(v) length(unique(v)) > 1L)
cand35 <- cand_rows[!mixed[cand_rows$c35], ]
cand35 <- cand35[!duplicated(cand35$c35), ]

tgt_pool <- cand35[cand35$role == "target", ]
tgt_cnt <- table(tgt_pool$ec)
sel_tgt <- head(cand_target[cand_target %in% names(tgt_cnt)[tgt_cnt >= 10L]],
    n_target_keep)
stopifnot(length(sel_tgt) >= 12L)

bg_pool <- cand35[cand35$role == "background", ]
sel_bg <- head(cand_bg[cand_bg %in% unique(bg_pool$ec)], n_bg_keep)
stopifnot(length(sel_bg) == n_bg_keep)

set.seed(seed)
picked <- rbind(
    do.call(rbind, lapply(sel_tgt, function(f) {
        m <- tgt_pool[tgt_pool$ec == f, , drop = FALSE]
        m[sort(sample.int(nrow(m), min(nrow(m), max_per_target))), , drop = FALSE]
    })),
    do.call(rbind, lapply(sel_bg, function(f) {
        m <- bg_pool[bg_pool$ec == f, , drop = FALSE]
        m[1L, , drop = FALSE]
    }))
)
seqs <- stats::setNames(picked$sequence, picked$accession)

# 3. MMseqs2 30% clusters on final catalog -------------------------------------
fa_out <- file.path(tmp, "proteins.fa")
Biostrings::writeXStringSet(Biostrings::AAStringSet(seqs), fa_out)
stopifnot(system2("mmseqs", c("easy-cluster", fa_out, file.path(tmp, "mm30"),
    file.path(tmp, "w2"), "--min-seq-id", 0.3, "-c", 0.8, "--cov-mode", 0,
    "--cluster-mode", 0), stdout = FALSE, stderr = FALSE) == 0L)
m30 <- utils::read.delim(file.path(tmp, "mm30_cluster.tsv"), header = FALSE,
    col.names = c("representative", "member"))
unlink(tmp, recursive = TRUE)

annotation <- data.frame(
    protein = picked$accession,
    ec4 = picked$ec,
    family = picked$ec,
    role = picked$role,
    length = nchar(picked$sequence),
    mmseqs30 = m30$representative[match(picked$accession, m30$member)],
    row.names = NULL
)

# 4. Embed with tmvec, tmvec2, and esm2-650m -----------------------------------
Z <- matrix(NA_real_, length(seqs), 512L,
    dimnames = list(names(seqs), paste0("d", 1:512)))
for (cache_rds in c(out, file.path("curated", "clustering_ec.rds"))) {
    if (file.exists(cache_rds)) {
        prev <- readRDS(cache_rds)$proteins
        hit <- is.na(Z[, 1L]) & (names(seqs) %in% names(prev))
        if (any(hit)) {
            Z[names(seqs)[hit], ] <- S4Vectors::mcols(
                prev[names(seqs)[hit]])$embedding
        }
    }
}
be_file <- file.path(ec_dir, "benchmark_embeddings.rds")
if (file.exists(be_file)) {
    be <- readRDS(be_file)
    hit <- is.na(Z[, 1L]) & (names(seqs) %in% rownames(be))
    if (any(hit)) {
        Z[names(seqs)[hit], ] <- round(be[names(seqs)[hit], , drop = FALSE], 6)
    }
}
miss <- is.na(Z[, 1L])
if (any(miss)) {
    sm <- seqs[miss]
    o <- order(nchar(sm))
    em <- S4Vectors::mcols(embed_proteins(sm[o], model = "tmvec",
        progress = FALSE))$embedding
    Z[names(sm)[o], ] <- round(em, 6)
}
x <- Biostrings::AAStringSet(seqs)
S4Vectors::mcols(x)$embedding <- Z
S4Vectors::metadata(x) <- list(model = "tmvec", head = "tmvec1-large")

x_tmvec2 <- embed_proteins(seqs, model = "tmvec2", progress = FALSE)
S4Vectors::mcols(x_tmvec2)$embedding <- round(
    S4Vectors::mcols(x_tmvec2)$embedding, 6)

x_esm <- embed_proteins(seqs, model = "esm2-650m", progress = FALSE)
S4Vectors::mcols(x_esm)$embedding <- round(
    S4Vectors::mcols(x_esm)$embedding, 6)

saveRDS(list(
    proteins = x,
    proteins_tmvec2 = x_tmvec2,
    proteins_esm2_650m = x_esm,
    annotation = annotation,
    provenance = list(
        source = "UniProtKB/Swiss-Prot reviewed bacterial enzymes (CC BY 4.0)",
        accessed = format(Sys.Date()),
        design = "<35% MMseqs2 identity: multi-member EC4 families (>=10 enzymes, capped at 12) + 120 singleton background EC4 families",
        seed = seed,
        models = c("tmvec", "tmvec2", "esm2-650m"),
        mmseqs_version = system2("mmseqs", "version", stdout = TRUE),
        embedome = as.character(utils::packageVersion("embedome")),
        session = utils::capture.output(utils::sessionInfo())
    )
), out, compress = "xz")
cat("Saved", out, "with", nrow(annotation), "proteins across",
    length(unique(annotation$family)), "EC4 families (",
    sum(table(annotation$family) >= 10L), "target EC4s >= 10).\n")
