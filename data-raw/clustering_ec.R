# Build curated/clustering_ec.rds: UniProtKB/Swiss-Prot reviewed bacterial
# enzymes deduplicated below 35% MMseqs2 sequence identity across 19 diverse
# EC4 families ("easy"), 20 paralogous SAM-dependent methyltransferase
# EC 2.1.1.* families ("hard"), and singleton EC4 decoys ("decoy"), with
# TM-Vec embeddings, MMseqs2 30% clusters and default all-vs-all MMseqs2 hits
# at E <= 0.01.
#
# Run from the root of the gh-pages branch with embedome installed:
#   Rscript data-raw/clustering_ec.R
library(embedome)

out <- file.path("curated", "clustering_ec.rds")
bp <- readRDS(file.path("data", "clustering_benchmark",
    "benchmark_proteins.rds"))
bp <- bp[nchar(bp$sequence) >= 50L & nchar(bp$sequence) <= 1000L &
    grepl("^[ACDEFGHIKLMNPQRSTVWY]+$", bp$sequence), ]

tmp <- tempfile("ec35")
dir.create(tmp)
fa <- file.path(tmp, "ec.fa")
Biostrings::writeXStringSet(Biostrings::AAStringSet(setNames(bp$sequence,
    bp$accession)), fa)
stopifnot(system2("mmseqs", c("easy-cluster", fa, file.path(tmp, "c35"),
    file.path(tmp, "w"), "--min-seq-id", 0.35, "-c", 0.8, "--cov-mode", 0,
    "--cluster-mode", 0, "-s", 7.5), stdout = FALSE, stderr = FALSE) == 0L)
mc35 <- utils::read.delim(file.path(tmp, "c35_cluster.tsv"), header = FALSE)
bp$c35 <- setNames(mc35$V1, mc35$V2)[bp$accession]
bp35 <- bp[!duplicated(bp$c35), ]
ec_cnt <- table(bp35$ec[bp35$stratum != "decoy"])
bp35 <- bp35[bp35$stratum == "decoy" |
    bp35$ec %in% names(ec_cnt)[ec_cnt >= 3L], ]

seqs <- setNames(bp35$sequence, bp35$accession)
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

fa_out <- file.path(tmp, "proteins.fa")
s_raw <- x
S4Vectors::mcols(s_raw) <- NULL
Biostrings::writeXStringSet(s_raw, fa_out)
stopifnot(system2("mmseqs", c("easy-cluster", fa_out, file.path(tmp, "c30"),
    file.path(tmp, "w2"), "--min-seq-id", 0.3, "-c", 0.8, "--cov-mode", 0,
    "--cluster-mode", 0), stdout = FALSE, stderr = FALSE) == 0L)
m30 <- utils::read.delim(file.path(tmp, "c30_cluster.tsv"), header = FALSE,
    col.names = c("representative", "member"))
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

annotation <- data.frame(
    protein = bp35$accession,
    ec4 = bp35$ec,
    stratum = bp35$stratum,
    length = nchar(bp35$sequence),
    mmseqs30 = m30$representative[match(bp35$accession, m30$member)],
    row.names = NULL
)

saveRDS(list(
    proteins = x,
    proteins_tmvec2 = x_tmvec2,
    annotation = annotation,
    hits = hits,
    provenance = list(
        source = "UniProtKB/Swiss-Prot reviewed bacterial enzymes (CC BY 4.0)",
        accessed = format(Sys.Date()),
        design = "<35% MMseqs2 identity across diverse EC4s (easy), paralogous SAM-methyltransferase EC 2.1.1.* families (hard), and singleton EC4 decoys",
        model = c(key = "tmvec", known_models()[["tmvec"]]),
        mmseqs_version = system2("mmseqs", "version", stdout = TRUE),
        embedome = as.character(utils::packageVersion("embedome")),
        session = utils::capture.output(utils::sessionInfo())
    )
), out, compress = "xz")
cat("Saved", out, "with", nrow(annotation), "proteins across",
    length(unique(annotation$ec4)), "EC4 families.\n")
print(table(annotation$stratum))
