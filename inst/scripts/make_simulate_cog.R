# Writes data/simulate_cog.rda and inst/extdata/simulate_cog.fasta: the
# symmetric two-COG test dataset (built by inst/scripts/simulate_cog_raw.R)
# with TM-Vec 2 embeddings. 20 samples, 120 proteins: 100 shared background
# proteins, 10 GrpE (COG0576) proteins from 10 distinct MMseqs2 30% clusters
# spiked one per Group-A sample at 5% abundance, and 10 TpiA (COG0149) proteins
# from 10 distinct MMseqs2 30% clusters spiked one per Group-B sample at 5%
# abundance. See DATA_PROVENANCE.md.
#
# Usage: Rscript inst/scripts/make_simulate_cog.R [path/to/data_simulation]

library(embedome)
src <- commandArgs(TRUE)[1]
files <- c("proteins.fasta", "labels.tsv", "samples.tsv", "counts.tsv")
gh_sha <- "97c1cc35b18574a894c2a5edc4ce2b26f273d318"
path <- if (is.na(src)) {
    bfc <- BiocFileCache::BiocFileCache(
        tools::R_user_dir("embedome", "cache"), ask = FALSE
    )
    vapply(files, function(f) BiocFileCache::bfcrpath(bfc, paste0(
        "https://github.com/Yixuan39/embedome/raw/", gh_sha,
        "/data_simulation/", f
    )), "")
} else {
    stats::setNames(file.path(src, files), files)
}

proteins <- Biostrings::readAAStringSet(path[["proteins.fasta"]])
ids <- names(proteins)
annotation <- utils::read.delim(path[["labels.tsv"]], na.strings = "")
samples <- utils::read.delim(path[["samples.tsv"]], na.strings = "")
stopifnot(identical(annotation$protein, ids))
rownames(annotation) <- ids
rownames(samples) <- samples$sample
counts <- as.matrix(utils::read.delim(
    path[["counts.tsv"]], row.names = 1, check.names = FALSE
))
storage.mode(counts) <- "integer"
stopifnot(
    identical(colnames(counts), ids),
    identical(rownames(counts), samples$sample)
)

# Default TM-Vec 2 embeddings, rounded to 4 decimals for compact storage
model_name <- "tmvec2"
emb <- embed_proteins(proteins, model = model_name, progress = FALSE)
Z <- S4Vectors::mcols(emb)$embedding
S4Vectors::mcols(proteins)$embedding <- round(Z[ids, , drop = FALSE], 4)
S4Vectors::metadata(proteins) <- S4Vectors::metadata(emb)

# Symmetric linear LFQ intensities (~1e7 scale): positive background counts
# scaled by protein-specific instrument response factors + log-normal noise
# (undetected entries remain 0), each sample carrying its own <30%-id homolog of
# the enriched COG (~6% of sample signal) and 4 of 10 opposite-group samples
# carrying a distinct homolog at 12x lower baseline intensity.
set.seed(20261114L)
bg_ids <- annotation$protein[annotation$role == "background"]
grpe_ids <- samples$spiked_protein[samples$group == "A"]
tpia_ids <- samples$spiked_protein[samples$group == "B"]
resp <- stats::setNames(
    exp(stats::rnorm(ncol(counts), 0, 0.35)), colnames(counts)
)
lfq <- matrix(0, nrow(counts), ncol(counts), dimnames = dimnames(counts))
pos_bg <- counts[, bg_ids] > 0
lfq_bg <- sweep(counts[, bg_ids], 2L, 5e5 * resp[bg_ids], "*")
lfq_bg[pos_bg] <- lfq_bg[pos_bg] * exp(stats::rnorm(sum(pos_bg), 0, 0.25))
lfq[, bg_ids] <- lfq_bg
bg_tot <- rowSums(lfq[, bg_ids])
for (k in seq_len(10L)) {
    ia <- which(samples$group == "A")[k]
    ib <- which(samples$group == "B")[k]
    g_a <- grpe_ids[k]
    g_b <- grpe_ids[(k %% 10L) + 1L]
    t_b <- tpia_ids[k]
    t_a <- tpia_ids[(k %% 10L) + 1L]
    lfq[ia, g_a] <- 0.06 * bg_tot[ia] * exp(stats::rnorm(1, 0, 0.30))
    if (k <= 4L) {
        lfq[ib, g_b] <- (0.06 / 12) * bg_tot[ib] * exp(stats::rnorm(1, 0, 0.30))
    }
    lfq[ib, t_b] <- 0.06 * bg_tot[ib] * exp(stats::rnorm(1, 0, 0.30))
    if (k <= 4L) {
        lfq[ia, t_a] <- (0.06 / 12) * bg_tot[ia] * exp(stats::rnorm(1, 0, 0.30))
    }
}
lfq <- signif(lfq, 5)

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_md5 <- if (length(script_arg)) {
    unname(tools::md5sum(sub("^--file=", "", script_arg[[1L]])))
} else {
    NA_character_
}

simulate_cog <- list(
    proteins = proteins,
    counts = counts,
    lfq = lfq,
    samples = samples,
    annotation = annotation,
    provenance = list(
        source = "NCBI COG 2024 release, https://ftp.ncbi.nih.gov/pub/COG/COG2024/data/",
        license = paste(
            "NCBI places no restrictions on the use or distribution",
            "of its data: https://www.ncbi.nlm.nih.gov/home/about/policies/"
        ),
        simulation = "inst/scripts/simulate_cog_raw.R",
        model = sprintf("embed_proteins(model = '%s')", model_name),
        model_metadata = S4Vectors::metadata(emb),
        design = list(
            cog_a = "COG0576", cog_b = "COG0149", n_per_group = 10L,
            n_background = 100L, rho = 0.05, depth = 2e4,
            seeds = c(
                proteins_a = 20261112, proteins_b = 20261113,
                counts = 1, lfq = 20261114
            )
        ),
        script_md5 = script_md5,
        embedome = as.character(utils::packageVersion("embedome")),
        built = format(Sys.Date()),
        session = utils::capture.output(utils::sessionInfo())
    )
)
dir.create("data", showWarnings = FALSE)
save(simulate_cog, file = file.path("data", "simulate_cog.rda"), compress = "xz")
fasta <- proteins
S4Vectors::mcols(fasta) <- NULL
S4Vectors::metadata(fasta) <- list()
Biostrings::writeXStringSet(
    fasta, file.path("inst", "extdata", "simulate_cog.fasta")
)
