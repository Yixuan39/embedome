# Build curated/clustering_cog.rds: NCBI COG 2024 bacterial/archaeal benchmark
# testing three realistic metaproteome challenges simultaneously:
#   1. Multi-domain chaining ("chaining"): 5 canonical bacterial domain-fusion
#      trios (COG_A, COG_B, and full-length fusion COG_A+COG_B), deduplicated
#      at <35% identity;
#   2. Intra-superfamily sister paralogs ("paralog"): 9 ABC transporter ATPase
#      COGs and 5 two-component response-regulator COGs (<35% identity);
#   3. Remote <30%-identity small ortholog families ("remote", 3 members per
#      COG, no dense stepping stones) plus 50 singleton COG decoys ("decoy").
#
# Run from the root of the gh-pages branch with embedome installed:
#   Rscript data-raw/clustering_cog.R
library(embedome)

out <- file.path("curated", "clustering_cog.rds")
cog_dir <- file.path("data", "cog")
dir.create(cog_dir, recursive = TRUE, showWarnings = FALSE)

base <- "https://ftp.ncbi.nih.gov/pub/COG/COG2024/data/"
files <- c("checksums.md5", "cog-24.def.tab", "cog-24.cog.csv",
    "COGorg24.faa.gz")
for (f in files) {
    p <- file.path(cog_dir, f)
    if (!file.exists(p)) curl::curl_download(paste0(base, f), p)
}

def <- utils::read.delim(file.path(cog_dir, "cog-24.def.tab"), header = FALSE,
    quote = "", fileEncoding = "latin1", col.names = c("cog", "category",
        "name", "gene", "pathway", "pubmed", "pdb"))
def_name <- setNames(def$name, def$cog)

# 1. Parse COG assignments and build protein-level COG architecture labels ------
a <- utils::read.csv(file.path(cog_dir, "cog-24.cog.csv"), header = FALSE,
    colClasses = c("NULL", "NULL", "character", "integer", "NULL", "NULL",
        "character", "NULL", "integer", rep("NULL", 4)))
names(a) <- c("protein", "length", "cog", "class")
a <- a[a$length >= 60L & a$length <= 1000L, ]

# Group COG footprints per protein into canonical sorted architecture IDs
ord <- order(a$protein, a$cog)
a_u <- unique(a[ord, c("protein", "length", "cog", "class")])
cnt_p <- tabulate( factor_p <- match(a_u$protein, unique_p <- unique(a_u$protein)) )

single_idx <- which(cnt_p == 1L)
single_p <- unique_p[single_idx]
single_df <- a_u[match(single_p, a_u$protein), ]
single_df <- single_df[single_df$class == 0L, c("protein", "length", "cog")]

two_p <- unique_p[cnt_p == 2L]
two_sub <- a_u[a_u$protein %in% two_p, ]
two_split <- split(two_sub$cog, two_sub$protein)
two_arch <- vapply(two_split, paste, "", collapse = "+")
two_len <- two_sub$length[match(names(two_arch), two_sub$protein)]
two_df <- data.frame(protein = names(two_arch), length = two_len,
    cog = unname(two_arch), stringsAsFactors = FALSE)
rm(a, a_u, two_sub, two_split)

# 2. Define the four biological strata ------------------------------------------
fusion_trios <- list(
    c("COG1024", "COG1250", "COG1024+COG1250"), # FadB hydratase + dehydrogenase
    c("COG2199", "COG2200", "COG2199+COG2200"), # GGDEF + EAL signaling enzymes
    c("COG0642", "COG0784", "COG0642+COG0784"), # HisK + CheY hybrid sensor
    c("COG0518", "COG0519", "COG0518+COG0519"), # GuaA amidotransferase + ATPase
    c("COG0258", "COG0749", "COG0258+COG0749")  # PolA exonuclease + polymerase
)
chain_fams <- unlist(fusion_trios)

mt_cogs <- c("COG0030", "COG0500", "COG0565", "COG1565", "COG1798", "COG1903")
rs_cogs <- c("COG0535", "COG0641", "COG1032", "COG1242")
pm_cogs <- c("COG0390", "COG0395", "COG0600", "COG1172")
paralog_fams <- c(mt_cogs, rs_cogs, pm_cogs)

s_tab <- table(single_df$cog)
other_big <- setdiff(names(s_tab)[s_tab >= 100L], c(chain_fams, paralog_fams))
set.seed(20261126L)
cand_remote <- sample(other_big, 30L)
cand_decoy <- sample(setdiff(names(s_tab)[s_tab >= 10L],
    c(chain_fams, paralog_fams, cand_remote)), 80L)

sample_pool <- function(df_src, fams, n_max) {
    do.call(rbind, lapply(fams, function(f) {
        m <- df_src[df_src$cog == f, , drop = FALSE]
        if (!nrow(m)) return(NULL)
        m[sample.int(nrow(m), min(nrow(m), n_max)), , drop = FALSE]
    }))
}

set.seed(20261126L)
cand_rows <- rbind(
    transform(sample_pool(single_df, grep("\\+", chain_fams, invert = TRUE,
        value = TRUE), 160L), stratum = "chaining"),
    transform(sample_pool(two_df, grep("\\+", chain_fams, value = TRUE),
        160L), stratum = "chaining"),
    transform(sample_pool(single_df, paralog_fams, 160L), stratum = "paralog"),
    transform(sample_pool(single_df, cand_remote, 160L), stratum = "remote"),
    transform(sample_pool(single_df, cand_decoy, 3L), stratum = "decoy")
)

# 3. Extract sequences from COGorg24.faa.gz -------------------------------------
ids_f <- tempfile(fileext = ".txt")
fa_f <- tempfile(fileext = ".fa")
writeLines(unique(cand_rows$protein), ids_f)
stopifnot(system(sprintf(paste("gzip -dc %s | awk 'NR==FNR {k[$1]; next}",
    "/^>/ {p = (substr($1, 2) in k)} p' %s - > %s"),
    shQuote(file.path(cog_dir, "COGorg24.faa.gz")), shQuote(ids_f),
    shQuote(fa_f))) == 0L)
s <- Biostrings::readAAStringSet(fa_f)
s <- s[!duplicated(sub(" .*", "", names(s)))]
hdr <- names(s)
names(s) <- sub(" .*", "", hdr)
cand_rows$sequence <- as.character(s)[cand_rows$protein]
cand_rows$organism <- sub(".*\\[(.*)\\]$", "\\1",
    hdr[match(cand_rows$protein, names(s))])
cand_rows <- cand_rows[!is.na(cand_rows$sequence) &
    grepl("^[ACDEFGHIKLMNPQRSTVWY]+$", cand_rows$sequence), ]
cand_rows <- cand_rows[!duplicated(cand_rows$sequence), ]

# For single-domain components of fusion trios, enforce clean single-domain lengths
for (tr in fusion_trios) {
    med_fus <- stats::median(cand_rows$length[cand_rows$cog == tr[3]])
    for (sc in tr[1:2]) {
        keep_sc <- cand_rows$cog != sc | cand_rows$length <= 0.48 * med_fus
        cand_rows <- cand_rows[keep_sc, ]
    }
}

# 4. Deduplicate globally at 35% (and 30% for remote stratum) -------------------
tmp <- tempfile("mmcog")
dir.create(tmp)
fa_all <- file.path(tmp, "cand.fa")
Biostrings::writeXStringSet(Biostrings::AAStringSet(setNames(
    cand_rows$sequence, cand_rows$protein)), fa_all)
stopifnot(system2("mmseqs", c("easy-cluster", fa_all, file.path(tmp, "c35"),
    file.path(tmp, "w1"), "--min-seq-id", 0.35, "-c", 0.8, "--cov-mode", 0,
    "--cluster-mode", 0, "-s", 7.5), stdout = FALSE, stderr = FALSE) == 0L)
mc35 <- utils::read.delim(file.path(tmp, "c35_cluster.tsv"), header = FALSE)
cand_rows$c35 <- setNames(mc35$V1, mc35$V2)[cand_rows$protein]
cand35 <- cand_rows[!duplicated(cand_rows$c35), ]

stopifnot(system2("mmseqs", c("easy-cluster", fa_all, file.path(tmp, "c30"),
    file.path(tmp, "w0"), "--min-seq-id", 0.30, "-c", 0.8, "--cov-mode", 0,
    "--cluster-mode", 0, "-s", 7.5), stdout = FALSE, stderr = FALSE) == 0L)
mc30_all <- utils::read.delim(file.path(tmp, "c30_cluster.tsv"), header = FALSE)
cand35$c30 <- setNames(mc30_all$V1, mc30_all$V2)[cand35$protein]

set.seed(20261126L)
pick_n <- function(df_in, fams, k) {
    do.call(rbind, lapply(fams, function(f) {
        m <- df_in[df_in$cog == f, , drop = FALSE]
        if (nrow(m) < 2L) return(NULL)
        m[sample.int(nrow(m), min(nrow(m), k)), , drop = FALSE]
    }))
}

rem_pool <- cand35[cand35$stratum == "remote" & !duplicated(cand35$c30), ]
rem_cnt <- table(rem_pool$cog)
sel_rem <- head(cand_remote[cand_remote %in% names(rem_cnt)[rem_cnt >= 3L]], 15L)
dec_pool <- cand35[cand35$stratum == "decoy" & !duplicated(cand35$c30), ]
sel_dec <- head(cand_decoy[cand_decoy %in% dec_pool$cog], 50L)

annotation <- rbind(
    pick_n(cand35[cand35$stratum == "chaining", ], chain_fams, 5L),
    pick_n(cand35[cand35$stratum == "paralog", ], paralog_fams, 5L),
    pick_n(rem_pool, sel_rem, 3L),
    pick_n(dec_pool, sel_dec, 1L)
)
annotation$name <- ifelse(grepl("\\+", annotation$cog),
    vapply(strsplit(annotation$cog, "\\+"), function(cs) {
        paste(def_name[cs], collapse = " / ")
    }, ""),
    unname(def_name[annotation$cog]))
rownames(annotation) <- NULL
seqs <- setNames(annotation$sequence, annotation$protein)
annotation$sequence <- NULL
annotation$c35 <- NULL
annotation$c30 <- NULL

# 5. Embed with default tmvec (reusing cached embeddings if present) ------------
Z <- matrix(NA_real_, length(seqs), 512L,
    dimnames = list(names(seqs), paste0("d", 1:512)))
if (file.exists(out)) {
    prev <- readRDS(out)$proteins
    hit <- names(seqs) %in% names(prev)
    if (any(hit)) {
        Z[names(seqs)[hit], ] <- S4Vectors::mcols(prev[names(seqs)[hit]])$embedding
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

# 6. MMseqs2 30% clusters and default all-vs-all MMseqs2 hits at E <= 0.01 ------
fa_out <- file.path(tmp, "proteins.fa")
s_raw <- x
S4Vectors::mcols(s_raw) <- NULL
Biostrings::writeXStringSet(s_raw, fa_out)
stopifnot(system2("mmseqs", c("easy-cluster", fa_out, file.path(tmp, "mm30"),
    file.path(tmp, "w2"), "--min-seq-id", 0.3, "-c", 0.8, "--cov-mode", 0,
    "--cluster-mode", 0), stdout = FALSE, stderr = FALSE) == 0L)
m30 <- utils::read.delim(file.path(tmp, "mm30_cluster.tsv"), header = FALSE,
    col.names = c("representative", "member"))
annotation$mmseqs30 <- m30$representative[match(annotation$protein, m30$member)]

m8 <- file.path(tmp, "hits.m8")
stopifnot(system2("mmseqs", c("easy-search", fa_out, fa_out, m8,
    file.path(tmp, "w3"), "-e", 0.01, "--max-seqs", 10000,
    "--format-output", "query,target,fident,qcov,tcov,evalue"),
    stdout = FALSE, stderr = FALSE) == 0L)
hits <- utils::read.delim(m8, header = FALSE, col.names = c("query", "target",
    "fident", "qcov", "tcov", "evalue"))
hits <- hits[hits$query != hits$target, ]
hits <- hits[!duplicated(hits[c("query", "target")]), ]
rownames(hits) <- NULL
unlink(tmp, recursive = TRUE)

saveRDS(list(
    proteins = x,
    proteins_tmvec2 = x_tmvec2,
    annotation = annotation,
    hits = hits,
    provenance = list(
        source = paste("NCBI COG 2024,", base),
        accessed = format(Sys.Date()),
        design = "Multi-domain fusion trios (chaining) + ABC/RR sister paralogs (paralog) + <30%-id remote triplets (remote) + 50 singleton decoys",
        seed = 20261126L,
        model = c(key = "tmvec", known_models()[["tmvec"]]),
        mmseqs_version = system2("mmseqs", "version", stdout = TRUE),
        embedome = as.character(utils::packageVersion("embedome")),
        session = utils::capture.output(utils::sessionInfo())
    )
), out, compress = "xz")
cat("Saved", out, "with", nrow(annotation), "proteins across",
    length(unique(annotation$cog)), "architectures.\n")
print(table(annotation$stratum))
