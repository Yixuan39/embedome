# Build curated/simulation_cath.rds: prokaryotic CATH v4.3 domain sequences
# deduplicated below 35% MMseqs2 sequence identity across CATH superfamilies
# (up to 20 target superfamilies with >= 10 domains each, capped at 12, plus
# 120 singleton background superfamilies), embedded with tmvec, tmvec2, and
# esm2-650m for beta_benchmark.Rmd.
#
# Run from the root of the gh-pages branch with embedome installed:
#   Rscript data-raw/simulation_cath.R
# Needs network access to www.cathdb.info and download.cathdb.info (reuses
# cached files in data/cath_v4_3/) and `mmseqs` on PATH.
library(embedome)

out <- file.path("curated", "simulation_cath.rds")
dl <- file.path("data", "cath_v4_3")
dir.create(dl, recursive = TRUE, showWarnings = FALSE)
dir.create("curated", recursive = TRUE, showWarnings = FALSE)

cath <- "https://www.cathdb.info/version/v4_3_0"
sf_list_url <- paste0("https://download.cathdb.info/cath/releases/all-releases/",
    "v4_3_0/cath-classification-data/cath-superfamily-list-v4_3_0.txt")

n_superfamilies <- 300L
min_dops <- 70
kingdoms <- c("Bacteria", "Archaea")
length_range <- c(50L, 1000L)
n_target_cand <- 26L
n_target_keep <- 18L
funfams_per_target <- 22L
max_per_target <- 12L
n_bg_keep <- 120L
seed <- 20261129L

fetch <- function(url, file) {
    if (!file.exists(file)) {
        for (attempt in 1:10) {
            Sys.sleep(0.35)
            h <- curl::new_handle(http_version = 2L, timeout = 120L)
            r <- tryCatch(
                curl::curl_fetch_disk(url, paste0(file, ".part"), handle = h),
                error = function(e) list(status_code = 599L, err = conditionMessage(e))
            )
            if (identical(r$status_code, 200L)) break
            if (r$status_code != 429L && r$status_code < 500L) break
            Sys.sleep(15)
        }
        if (!identical(r$status_code, 200L)) {
            stop("Download failed (HTTP ", r$status_code, "): ", url,
                call. = FALSE)
        }
        file.rename(paste0(file, ".part"), file)
    }
    file
}

read_funfam <- function(file) {
    l <- readLines(file)
    gs <- grep("^#=GS \\S+ +DR ORG;", l, value = TRUE)
    if (!length(gs)) return(NULL)
    org <- data.frame(domain = sub("^#=GS (\\S+) .*", "\\1", gs),
        kingdom = sub(".*DR ORG; ([^;]+);.*", "\\1", gs),
        organism = sub(".*; ([^;]+); *$", "\\1", gs))
    ac <- grep("^#=GS \\S+ +AC ", l, value = TRUE)
    ac <- stats::setNames(sub(".* AC +", "", ac), sub("^#=GS (\\S+) .*", "\\1", ac))
    rows <- l[!grepl("^(#|//)", l) & nzchar(trimws(l))]
    id <- sub(" .*", "", rows)
    aln <- tapply(sub("^\\S+ +", "", rows), factor(id, unique(id)), paste,
        collapse = "")
    seq <- toupper(gsub("[-.]", "", aln))
    data.frame(domain = names(seq), accession = unname(ac[names(seq)]),
        sequence = unname(seq))[, c("domain", "accession", "sequence")] |>
        merge(org, by = "domain")
}

# 1. Rank superfamilies and select FunFams to inspect --------------------------
sf <- utils::read.delim(fetch(sf_list_url, file.path(dl, basename(sf_list_url))),
    comment.char = "#", header = FALSE, quote = "",
    col.names = c("superfamily", "s35_reps", "domains", "name"))
sf <- head(sf[order(-sf$s35_reps, sf$superfamily), ], n_superfamilies)
sf_name <- stats::setNames(sf$name, sf$superfamily)

ff_tables <- lapply(sf$superfamily, function(s) {
    f <- fetch(sprintf("%s/api/rest/superfamily/%s/funfam", cath, s),
        file.path(dl, paste0(s, "_funfams.json")))
    j <- jsonlite::fromJSON(f)$data
    if (!length(j)) return(NULL)
    j <- data.frame(superfamily = s, funfam = as.integer(j$funfam_number),
        name = j$name, members = as.integer(j$num_members_in_funfam),
        dops = as.numeric(j$seed_dops_score))
    j <- j[!is.na(j$dops) & j$dops >= min_dops & j$members >= 5L, ]
    if (!nrow(j)) return(NULL)
    j[order(-j$members, j$funfam), ]
})
names(ff_tables) <- sf$superfamily
ff_counts <- vapply(ff_tables, function(x) if (is.null(x)) 0L else nrow(x), integer(1))

# Prioritise prokaryotic-populated superfamilies (probe first FunFam for prokaryotic kingdoms)
has_prok <- vapply(sf$superfamily, function(s) {
    j <- ff_tables[[s]]
    if (is.null(j) || ff_counts[[s]] < 12L) return(FALSE)
    f0 <- fetch(sprintf("%s/superfamily/%s/funfam/%d/files/stockholm", cath,
        s, j$funfam[1L]), file.path(dl, sprintf("%s_FF%06d.sto", s, j$funfam[1L])))
    d0 <- read_funfam(f0)
    !is.null(d0) && any(d0$kingdom %in% kingdoms)
}, logical(1))

cand_target <- head(sf$superfamily[has_prok], n_target_cand)
cand_bg <- setdiff(sf$superfamily[ff_counts >= 1L], cand_target)

families <- do.call(rbind, lapply(c(cand_target, cand_bg), function(s) {
    j <- ff_tables[[s]]
    if (s %in% cand_target) {
        head(j, min(funfams_per_target, nrow(j)))
    } else {
        cached <- file.exists(file.path(dl, sprintf("%s_FF%06d.sto", s, j$funfam)))
        if (any(cached)) j[which(cached)[1L], ] else j[1L, ]
    }
}))
families$funfam_id <- sprintf("%s/FF/%06d", families$superfamily, families$funfam)

# 2. Extract prokaryotic domain sequences --------------------------------------
dom <- do.call(rbind, lapply(seq_len(nrow(families)), function(i) {
    f <- families[i, ]
    file <- fetch(sprintf("%s/superfamily/%s/funfam/%d/files/stockholm", cath,
        f$superfamily, f$funfam), file.path(dl, sprintf("%s_FF%06d.sto",
        f$superfamily, f$funfam)))
    d <- read_funfam(file)
    if (is.null(d) || !nrow(d)) return(NULL)
    cbind(superfamily = f$superfamily, funfam = f$funfam_id, d)
}))
dom <- dom[dom$kingdom %in% kingdoms, ]
dom$length <- nchar(dom$sequence)
dom <- dom[dom$length >= length_range[1] & dom$length <= length_range[2], ]
dom <- dom[!grepl("[^ACDEFGHIKLMNPQRSTVWY]", dom$sequence), ]
dom <- dom[order(dom$domain), ]
dom <- dom[!duplicated(dom$sequence), ]
dom <- dom[!duplicated(dom$accession), ]

# 3. Deduplicate globally below 35% MMseqs2 sequence identity ------------------
tmp <- tempfile("mmcath_sim")
dir.create(tmp)
fa_all <- file.path(tmp, "domains.fa")
Biostrings::writeXStringSet(Biostrings::AAStringSet(stats::setNames(
    dom$sequence, dom$domain)), fa_all)
mm35_args <- c("easy-cluster", fa_all, file.path(tmp, "c35"),
    file.path(tmp, "w1"), "--min-seq-id", 0.35, "-c", 0.8, "--cov-mode", 0,
    "--cluster-mode", 0, "-s", 7.5)
stopifnot(system2("mmseqs", mm35_args, stdout = FALSE, stderr = FALSE) == 0L)
mc35 <- utils::read.delim(file.path(tmp, "c35_cluster.tsv"), header = FALSE)
dom$c35 <- stats::setNames(mc35$V1, mc35$V2)[dom$domain]
mixed <- tapply(dom$superfamily, dom$c35, function(v) length(unique(v)) > 1L)
dom35 <- dom[!mixed[dom$c35], ]
dom35 <- dom35[!duplicated(dom35$c35), ]

sf_cnt <- table(dom35$superfamily)
sel_tgt <- head(cand_target[cand_target %in% names(sf_cnt)[sf_cnt >= 10L]],
    n_target_keep)
stopifnot(length(sel_tgt) >= 12L)

set.seed(seed)
bg_avail <- intersect(cand_bg, names(sf_cnt)[sf_cnt >= 1L])
sel_bg <- head(sample(bg_avail), min(n_bg_keep, length(bg_avail)))

set.seed(seed)
annotation <- rbind(
    do.call(rbind, lapply(sel_tgt, function(s) {
        m <- dom35[dom35$superfamily == s, , drop = FALSE]
        transform(m[sort(sample.int(nrow(m), min(nrow(m), max_per_target))), ,
            drop = FALSE], role = "target")
    })),
    do.call(rbind, lapply(sel_bg, function(s) {
        m <- dom35[dom35$superfamily == s, , drop = FALSE]
        transform(m[1L, , drop = FALSE], role = "background")
    }))
)
annotation$family <- annotation$superfamily
annotation$label <- unname(sf_name[annotation$superfamily])
rownames(annotation) <- NULL
seqs <- stats::setNames(annotation$sequence, annotation$domain)
annotation$sequence <- NULL
annotation$c35 <- NULL

# 4. MMseqs2 30% clusters on final catalog -------------------------------------
fa_out <- file.path(tmp, "final_domains.fa")
Biostrings::writeXStringSet(Biostrings::AAStringSet(seqs), fa_out)
stopifnot(system2("mmseqs", c("easy-cluster", fa_out, file.path(tmp, "mm30"),
    file.path(tmp, "w2"), "--min-seq-id", 0.3, "-c", 0.8, "--cov-mode", 0,
    "--cluster-mode", 0), stdout = FALSE, stderr = FALSE) == 0L)
m30 <- utils::read.delim(file.path(tmp, "mm30_cluster.tsv"), header = FALSE,
    col.names = c("representative", "member"))
annotation$mmseqs30 <- m30$representative[match(annotation$domain, m30$member)]
unlink(tmp, recursive = TRUE)

# 5. Embed with tmvec, tmvec2, and esm2-650m -----------------------------------
Z <- matrix(NA_real_, length(seqs), 512L,
    dimnames = list(names(seqs), paste0("d", 1:512)))
for (cache_rds in c(out, file.path("curated", "clustering_cath.rds"))) {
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
        source = "CATH v4.3 FunFam seed alignments, https://www.cathdb.info (CC BY 4.0)",
        accessed = format(Sys.Date()),
        design = "<35% MMseqs2 identity grouped by CATH superfamily: multi-member superfamilies (>=10 domains, capped at 12) + singleton background superfamilies",
        seed = seed,
        models = c("tmvec", "tmvec2", "esm2-650m"),
        mmseqs_version = system2("mmseqs", "version", stdout = TRUE),
        embedome = as.character(utils::packageVersion("embedome")),
        session = utils::capture.output(utils::sessionInfo())
    )
), out, compress = "xz")
cat("Saved", out, "with", nrow(annotation), "domains across",
    length(unique(annotation$family)), "superfamilies (",
    sum(table(annotation$family) >= 10L), "target superfamilies >= 10).\n")
