# Build curated/simulation_cog.rds: prokaryotic NCBI COG 2024 single-COG
# protein sequences deduplicated below 35% MMseqs2 sequence identity across
# 20 target COGs (>= 10 members each, capped at 12) and 120 singleton
# background COGs, embedded with tmvec, tmvec2, and esm2-650m for
# beta_benchmark.Rmd.
#
# Run from the root of the gh-pages branch with embedome installed:
#   Rscript data-raw/simulation_cog.R
# Needs `mmseqs` on PATH and curl (downloads NCBI COG 2024 once into data/cog/).
library(embedome)

out <- file.path("curated", "simulation_cog.rds")
cog_dir <- file.path("data", "cog")
dir.create(cog_dir, recursive = TRUE, showWarnings = FALSE)
dir.create("curated", recursive = TRUE, showWarnings = FALSE)

length_range <- c(60L, 1000L)
n_target_cand <- 40L
n_target_keep <- 20L
max_per_target <- 12L
n_bg_keep <- 120L
seed <- 20261129L

base <- "https://ftp.ncbi.nih.gov/pub/COG/COG2024/data/"
files <- c("checksums.md5", "cog-24.def.tab", "cog-24.cog.csv", "COGorg24.faa.gz")
for (f in files) {
    p <- file.path(cog_dir, f)
    if (!file.exists(p)) curl::curl_download(paste0(base, f), p)
}

def <- utils::read.delim(file.path(cog_dir, "cog-24.def.tab"), header = FALSE,
    quote = "", fileEncoding = "latin1", col.names = c("cog", "category",
        "name", "gene", "pathway", "pubmed", "pdb"))
def_name <- stats::setNames(def$name, def$cog)

# 1. Single-COG microbial proteins ---------------------------------------------
a <- utils::read.csv(file.path(cog_dir, "cog-24.cog.csv"), header = FALSE,
    colClasses = c("NULL", "NULL", "character", "integer", "NULL", "NULL",
        "character", "NULL", "integer", rep("NULL", 4)))
names(a) <- c("protein", "length", "cog", "class")
a <- a[a$length >= length_range[1] & a$length <= length_range[2], ]

ord <- order(a$protein, a$cog)
a_u <- unique(a[ord, c("protein", "length", "cog", "class")])
unique_p <- unique(a_u$protein)
cnt_p <- tabulate(match(a_u$protein, unique_p))
single_p <- unique_p[cnt_p == 1L]
single_df <- a_u[match(single_p, a_u$protein), ]
single_df <- single_df[single_df$class == 0L, c("protein", "length", "cog")]
rm(a, a_u, unique_p, cnt_p, single_p)

s_tab <- table(single_df$cog)
set.seed(seed)
cand_target <- sample(names(s_tab)[s_tab >= 300L], n_target_cand)
cand_bg <- sample(setdiff(names(s_tab)[s_tab >= 10L], cand_target), 200L)

sample_pool <- function(df_src, fams, n_max) {
    do.call(rbind, lapply(fams, function(f) {
        m <- df_src[df_src$cog == f, , drop = FALSE]
        m[sample.int(nrow(m), min(nrow(m), n_max)), , drop = FALSE]
    }))
}

set.seed(seed)
cand_rows <- rbind(
    transform(sample_pool(single_df, cand_target, 220L), role = "target"),
    transform(sample_pool(single_df, cand_bg, 3L), role = "background")
)

# 2. Extract sequences from COGorg24.faa.gz ------------------------------------
ids_f <- tempfile(fileext = ".txt")
fa_f <- tempfile(fileext = ".fa")
writeLines(unique(cand_rows$protein), ids_f)
stopifnot(system(sprintf(paste("gzip -dc %s | awk 'NR==FNR {k[$1]; next}",
    "/^>/ {p = (substr($1, 2) in k)} p' %s - > %s"),
    shQuote(file.path(cog_dir, "COGorg24.faa.gz")), shQuote(ids_f),
    shQuote(fa_f))) == 0L)
s <- Biostrings::readAAStringSet(fa_f)
unlink(c(ids_f, fa_f))
s <- s[!duplicated(sub(" .*", "", names(s)))]
hdr <- names(s)
names(s) <- sub(" .*", "", hdr)
cand_rows$sequence <- as.character(s)[cand_rows$protein]
cand_rows$organism <- sub(".*\\[(.*)\\]$", "\\1",
    hdr[match(cand_rows$protein, names(s))])
cand_rows <- cand_rows[!is.na(cand_rows$sequence) &
    grepl("^[ACDEFGHIKLMNPQRSTVWY]+$", cand_rows$sequence), ]
cand_rows <- cand_rows[order(cand_rows$protein), ]
cand_rows <- cand_rows[!duplicated(cand_rows$sequence), ]

# 3. Deduplicate globally below 35% MMseqs2 sequence identity ------------------
tmp <- tempfile("mmcog_sim")
dir.create(tmp)
fa_all <- file.path(tmp, "cand.fa")
Biostrings::writeXStringSet(Biostrings::AAStringSet(stats::setNames(
    cand_rows$sequence, cand_rows$protein)), fa_all)
mm35_args <- c("easy-cluster", fa_all, file.path(tmp, "c35"),
    file.path(tmp, "w1"), "--min-seq-id", 0.35, "-c", 0.8, "--cov-mode", 0,
    "--cluster-mode", 0, "-s", 7.5)
stopifnot(system2("mmseqs", mm35_args, stdout = FALSE, stderr = FALSE) == 0L)
mc35 <- utils::read.delim(file.path(tmp, "c35_cluster.tsv"), header = FALSE)
cand_rows$c35 <- stats::setNames(mc35$V1, mc35$V2)[cand_rows$protein]
mixed <- tapply(cand_rows$cog, cand_rows$c35, function(v) length(unique(v)) > 1L)
cand35 <- cand_rows[!mixed[cand_rows$c35], ]
cand35 <- cand35[!duplicated(cand35$c35), ]

tgt_pool <- cand35[cand35$role == "target", ]
tgt_cnt <- table(tgt_pool$cog)
sel_tgt <- head(cand_target[cand_target %in% names(tgt_cnt)[tgt_cnt >= 10L]],
    n_target_keep)
stopifnot(length(sel_tgt) == n_target_keep)

bg_pool <- cand35[cand35$role == "background", ]
sel_bg <- head(cand_bg[cand_bg %in% unique(bg_pool$cog)], n_bg_keep)
stopifnot(length(sel_bg) == n_bg_keep)

set.seed(seed)
annotation <- rbind(
    do.call(rbind, lapply(sel_tgt, function(f) {
        m <- tgt_pool[tgt_pool$cog == f, , drop = FALSE]
        m[sort(sample.int(nrow(m), min(nrow(m), max_per_target))), , drop = FALSE]
    })),
    do.call(rbind, lapply(sel_bg, function(f) {
        m <- bg_pool[bg_pool$cog == f, , drop = FALSE]
        m[1L, , drop = FALSE]
    }))
)
annotation$family <- annotation$cog
annotation$label <- unname(def_name[annotation$cog])
rownames(annotation) <- NULL
seqs <- stats::setNames(annotation$sequence, annotation$protein)
annotation$sequence <- NULL
annotation$c35 <- NULL

# 4. MMseqs2 30% clusters on final catalog -------------------------------------
fa_out <- file.path(tmp, "proteins.fa")
Biostrings::writeXStringSet(Biostrings::AAStringSet(seqs), fa_out)
stopifnot(system2("mmseqs", c("easy-cluster", fa_out, file.path(tmp, "mm30"),
    file.path(tmp, "w2"), "--min-seq-id", 0.3, "-c", 0.8, "--cov-mode", 0,
    "--cluster-mode", 0), stdout = FALSE, stderr = FALSE) == 0L)
m30 <- utils::read.delim(file.path(tmp, "mm30_cluster.tsv"), header = FALSE,
    col.names = c("representative", "member"))
annotation$mmseqs30 <- m30$representative[match(annotation$protein, m30$member)]
unlink(tmp, recursive = TRUE)

# 5. Embed with tmvec, tmvec2, and esm2-650m -----------------------------------
Z <- matrix(NA_real_, length(seqs), 512L,
    dimnames = list(names(seqs), paste0("d", 1:512)))
for (cache_rds in c(out, file.path("curated", "clustering_cog.rds"))) {
    if (file.exists(cache_rds)) {
        prev <- readRDS(cache_rds)$proteins
        hit <- is.na(Z[, 1L]) & (names(seqs) %in% names(prev))
        if (any(hit)) {
            Z[names(seqs)[hit], ] <- S4Vectors::mcols(
                prev[names(seqs)[hit]])$embedding
        }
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
        source = paste("NCBI COG 2024,", base),
        accessed = format(Sys.Date()),
        design = "<35% MMseqs2 identity: 20 multi-member COGs (>=10 orthologs, capped at 12) + 120 singleton background COGs",
        seed = seed,
        models = c("tmvec", "tmvec2", "esm2-650m"),
        mmseqs_version = system2("mmseqs", "version", stdout = TRUE),
        embedome = as.character(utils::packageVersion("embedome")),
        session = utils::capture.output(utils::sessionInfo())
    )
), out, compress = "xz")
cat("Saved", out, "with", nrow(annotation), "proteins across",
    length(unique(annotation$family)), "COGs (",
    sum(table(annotation$family) >= 10L), "target COGs >= 10).\n")
