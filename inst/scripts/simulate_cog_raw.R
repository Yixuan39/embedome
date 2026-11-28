# Build data_simulation/: the symmetric two-COG remote-homology simulated
# dataset read by main's inst/scripts/make_simulate_cog.R to produce
# data(simulate_cog) and inst/extdata/simulate_cog.fasta.
#
# Design: 20 samples (10 Group A, 10 Group B) over 120 NCBI COG 2024 proteins:
# - 100 shared background proteins from other COGs, present in every sample;
# - 10 GrpE (COG0576) proteins from 10 distinct MMseqs2 30%-identity clusters,
#   one spiked into each Group-A sample at rho = 5% abundance;
# - 10 TpiA (COG0149, triosephosphate isomerase) proteins from 10 distinct
#   MMseqs2 30%-identity clusters, one spiked into each Group-B sample at
#   rho = 5% abundance.
#
# Run from the root of the gh-pages branch:
#   Rscript data-raw/simulate_cog.R
# Needs `mmseqs` on PATH and curl (downloads NCBI COG 2024 once into data/cog/).

cog_a <- "COG0576" # GrpE (Group A)
cog_b <- "COG0149" # TpiA (Group B)
n_per_group <- 10L
n_background <- 100L
rho <- 0.05
depth <- 2e4
length_range <- c(50L, 1000L)
cog_dir <- file.path("data", "cog")
out_dir <- "data_simulation"
dir.create(cog_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, showWarnings = FALSE)

# 1. Source: NCBI COG 2024 ---------------------------------------------------------
base <- "https://ftp.ncbi.nih.gov/pub/COG/COG2024/data/"
files <- c("checksums.md5", "cog-24.def.tab", "cog-24.fun.tab",
    "cog-24.cog.csv", "COGorg24.faa.gz")
for (f in files) {
    p <- file.path(cog_dir, f)
    if (!file.exists(p)) curl::curl_download(paste0(base, f), p)
}
md5 <- utils::read.table(file.path(cog_dir, "checksums.md5"),
    col.names = c("md5", "file"))
md5 <- md5[md5$file %in% files, ]
stopifnot(identical(unname(tools::md5sum(file.path(cog_dir, md5$file))),
    md5$md5))

# 2. One-label pool ----------------------------------------------------------------
a <- utils::read.csv(file.path(cog_dir, "cog-24.cog.csv"), header = FALSE,
    colClasses = c("NULL", "NULL", "character", "integer", "NULL", "NULL",
        "character", "NULL", "integer", rep("NULL", 4)))
names(a) <- c("protein", "length", "cog", "class")
pc <- unique(a[c("protein", "cog")])
multi <- unique(pc$protein[duplicated(pc$protein)])
pool <- unique(a[!a$protein %in% c(multi, a$protein[a$class != 0L]),
    c("protein", "length", "cog")])
pool <- pool[pool$length >= length_range[1] &
    pool$length <= length_range[2], ]
rm(a, pc)

# 3. Extract sequences -------------------------------------------------------------
set.seed(20261112L)
bg_cand <- pool[!pool$cog %in% c(cog_a, cog_b), ]
bg_cand <- bg_cand[sample.int(nrow(bg_cand), 3L * n_background), ]
cand <- rbind(pool[pool$cog %in% c(cog_a, cog_b), ], bg_cand)
ids <- tempfile(fileext = ".txt")
fa <- tempfile(fileext = ".fa")
writeLines(cand$protein, ids)
stopifnot(system(sprintf(paste("gzip -dc %s | awk 'NR==FNR {k[$1]; next}",
    "/^>/ {p = (substr($1, 2) in k)} p' %s - > %s"),
    shQuote(file.path(cog_dir, "COGorg24.faa.gz")), shQuote(ids),
    shQuote(fa))) == 0L)
s <- Biostrings::readAAStringSet(fa)
s <- s[!duplicated(sub(" .*", "", names(s)))]
hdr <- names(s)
names(s) <- sub(" .*", "", hdr)
cand$sequence <- as.character(s)[cand$protein]
cand$organism <- sub(".*\\[(.*)\\]$", "\\1", hdr[match(cand$protein, names(s))])
cand <- cand[!is.na(cand$sequence) &
    grepl("^[ACDEFGHIKLMNPQRSTVWY]+$", cand$sequence), ]
cand <- cand[order(cand$protein), ]
cand <- cand[!duplicated(cand$sequence), ]

# 4. MMseqs2 helpers & 10 sequence-disjoint representatives per treatment COG ------
mmseqs_cluster <- function(seqs) {
    tmp <- tempfile("mm")
    dir.create(tmp)
    on.exit(unlink(tmp, recursive = TRUE))
    f <- file.path(tmp, "x.fasta")
    Biostrings::writeXStringSet(Biostrings::AAStringSet(seqs), f)
    stopifnot(system2("mmseqs", c("easy-cluster", f, file.path(tmp, "c"),
        file.path(tmp, "w"), "--min-seq-id", 0.3, "-c", 0.8, "--cov-mode", 0,
        "--cluster-mode", 0, "-s", 7.5), stdout = FALSE, stderr = FALSE) == 0L)
    m <- utils::read.delim(file.path(tmp, "c_cluster.tsv"), header = FALSE)
    setNames(m$V1, m$V2)[names(seqs)]
}

mmseqs_search <- function(seqs) {
    tmp <- tempfile("mm")
    dir.create(tmp)
    on.exit(unlink(tmp, recursive = TRUE))
    f <- file.path(tmp, "x.fasta")
    Biostrings::writeXStringSet(Biostrings::AAStringSet(seqs), f)
    stopifnot(system2("mmseqs", c("easy-search", f, f, file.path(tmp, "h.m8"),
        file.path(tmp, "w"), "-s", 7.5, "-e", "1e-3", "--max-seqs", 10000,
        "--format-output", "query,target,fident,qcov,tcov,evalue"),
        stdout = FALSE, stderr = FALSE) == 0L)
    h <- utils::read.delim(file.path(tmp, "h.m8"), header = FALSE,
        col.names = c("query", "target", "fident", "qcov", "tcov", "evalue"))
    h[h$query != h$target, ]
}

pick_disjoint <- function(df, n_pick, seed) {
    df$c30 <- mmseqs_cluster(setNames(df$sequence, df$protein))
    hits <- mmseqs_search(setNames(df$sequence, df$protein))
    hits <- hits[hits$fident >= 0.3 & hits$qcov >= 0.7 & hits$tcov >= 0.7, ]
    close_pairs <- c(paste(hits$query, hits$target),
        paste(hits$target, hits$query))
    set.seed(seed)
    taken <- character()
    for (cl in sample(unique(df$c30))) {
        m <- df$protein[df$c30 == cl]
        p <- m[sample.int(length(m), 1L)]
        if (!any(paste(p, taken) %in% close_pairs)) taken <- c(taken, p)
        if (length(taken) == n_pick) break
    }
    stopifnot(length(taken) == n_pick)
    out <- df[match(taken, df$protein), ]
    out$c30 <- NULL
    out
}

treat_a <- pick_disjoint(cand[cand$cog == cog_a, ], n_per_group, 20261112L)
treat_b <- pick_disjoint(cand[cand$cog == cog_b, ], n_per_group, 20261113L)

# 5. Background: 100 random proteins without hits to either treatment COG ----------
treat_all <- rbind(treat_a, treat_b)
bg <- cand[!cand$cog %in% c(cog_a, cog_b), ]
bg <- bg[match(bg_cand$protein, bg$protein, nomatch = 0L), ]
h_bg <- mmseqs_search(setNames(c(treat_all$sequence, bg$sequence),
    c(treat_all$protein, bg$protein)))
h_bg <- h_bg[h_bg$qcov >= 0.8 & h_bg$tcov >= 0.8, ]
leak <- unique(c(h_bg$query[h_bg$target %in% treat_all$protein],
    h_bg$target[h_bg$query %in% treat_all$protein]))
bg <- head(bg[!bg$protein %in% leak, ], n_background)
stopifnot(nrow(bg) == n_background)

# 6. Verify 30%-identity disjointness across all 120 proteins ----------------------
treat_a$role <- "GrpE"
treat_a$enriched_in <- sprintf("A%02d", seq_len(n_per_group))
treat_b$role <- "TpiA"
treat_b$enriched_in <- sprintf("B%02d", seq_len(n_per_group))
bg$role <- "background"
bg$enriched_in <- NA_character_

u <- rbind(treat_a, treat_b, bg)
u$mmseqs30 <- unname(mmseqs_cluster(setNames(u$sequence, u$protein)))
stopifnot(
    !anyDuplicated(u$mmseqs30[u$role == "GrpE"]),
    !anyDuplicated(u$mmseqs30[u$role == "TpiA"]),
    !length(intersect(u$mmseqs30[u$role == "GrpE"], u$mmseqs30[u$role == "TpiA"]))
)

# 7. Write functional labels and FASTA ---------------------------------------------
def <- utils::read.delim(file.path(cog_dir, "cog-24.def.tab"), header = FALSE,
    quote = "", fileEncoding = "latin1", col.names = c("cog", "category",
        "name", "gene", "pathway", "pubmed", "pdb"))
fun <- utils::read.delim(file.path(cog_dir, "cog-24.fun.tab"), header = FALSE,
    quote = "", col.names = c("category", "group", "color", "description"))
d <- def[match(u$cog, def$cog), ]
labels <- data.frame(
    protein = u$protein,
    role = u$role,
    enriched_in = u$enriched_in,
    cog = u$cog,
    cog_name = d$name,
    gene = d$gene,
    category = d$category,
    category_name = fun$description[match(substr(d$category, 1, 1), fun$category)],
    length = nchar(u$sequence),
    organism = u$organism,
    mmseqs30 = u$mmseqs30
)
utils::write.table(labels, file.path(out_dir, "labels.tsv"), sep = "\t",
    quote = FALSE, row.names = FALSE, na = "")
Biostrings::writeXStringSet(Biostrings::AAStringSet(setNames(u$sequence,
    u$protein)), file.path(out_dir, "proteins.fasta"))

# 8. Symmetric negative-binomial counts --------------------------------------------
samples <- data.frame(
    sample = c(sprintf("A%02d", seq_len(n_per_group)),
               sprintf("B%02d", seq_len(n_per_group))),
    group = rep(c("A", "B"), each = n_per_group),
    spiked_role = rep(c("GrpE", "TpiA"), each = n_per_group),
    spiked_protein = c(treat_a$protein, treat_b$protein)
)
utils::write.table(samples, file.path(out_dir, "samples.tsv"), sep = "\t",
    quote = FALSE, row.names = FALSE, na = "")

set.seed(20261112L)
pi <- setNames(stats::rlnorm(nrow(bg)), bg$protein)
pi <- pi / sum(pi)
s_fac <- stats::rlnorm(nrow(samples), 0, 0.25)
e_bg <- stats::rlnorm(nrow(bg), 0, 0.5)
e_tr <- stats::rlnorm(n_per_group, 0, 0.5)
e <- setNames(c(e_tr, e_tr, e_bg), c(treat_a$protein, treat_b$protein, bg$protein))[u$protein]

p <- matrix(0, nrow(samples), nrow(u), dimnames = list(samples$sample, u$protein))
p[, bg$protein] <- matrix((1 - rho) * pi, nrow(samples), nrow(bg), byrow = TRUE)
p[cbind(seq_len(nrow(samples)), match(samples$spiked_protein, u$protein))] <- rho

mu <- s_fac * depth * p
phi <- (0.1 + 1 / mu) * rep(e, each = nrow(samples))
set.seed(1L)
counts <- matrix(stats::rnbinom(length(mu), mu = mu, size = 1 / phi), nrow(mu),
    dimnames = dimnames(mu))
counts[mu == 0] <- 0L
storage.mode(counts) <- "integer"
utils::write.table(data.frame(sample = rownames(counts), counts,
    check.names = FALSE), file.path(out_dir, "counts.tsv"), sep = "\t",
    quote = FALSE, row.names = FALSE)

cat("Built symmetric data_simulation/:", nrow(u), "proteins,",
    nrow(samples), "samples.\n")
