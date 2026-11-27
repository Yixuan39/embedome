# Build curated/clustering_cath.rds: prokaryotic CATH v4.3 FunFam <30%-identity
# benchmark combining 17 multi-FunFam superfamilies (sister paralogous FunFams
# sharing Rossmann, P-loop NTPase, TIM-barrel, winged-helix and response
# regulator folds), 15 remote <30%-identity FunFam triplets, and 50 singleton
# FunFam decoys, with TM-Vec embeddings, MMseqs2 30% clusters and default
# MMseqs2 hits at E <= 0.01.
#
# Run from the root of the gh-pages branch with embedome installed:
#   Rscript data-raw/clustering_cath.R
library(embedome)

out <- file.path("curated", "clustering_cath.rds")
dl <- file.path("data", "cath_v4_3")
dir.create(dl, recursive = TRUE, showWarnings = FALSE)
cath <- "https://www.cathdb.info/version/v4_3_0"
sf_list_url <- paste0("https://download.cathdb.info/cath/releases/all-releases/",
    "v4_3_0/cath-classification-data/cath-superfamily-list-v4_3_0.txt")

min_dops <- 70
kingdoms <- c("Bacteria", "Archaea")
length_range <- c(50L, 1000L)
per_paralog <- 5L
per_remote <- 3L
n_decoys <- 50L
seed <- 20261126L

fetch <- function(url, file) {
    if (!file.exists(file)) {
        for (attempt in 1:10) {
            Sys.sleep(2)
            r <- curl::curl_fetch_disk(url, paste0(file, ".part"))
            if (r$status_code == 200L) break
            if (r$status_code != 429L && r$status_code < 500L) break
            Sys.sleep(30)
        }
        if (r$status_code != 200L) {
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
    ac <- setNames(sub(".* AC +", "", ac), sub("^#=GS (\\S+) .*", "\\1", ac))
    rows <- l[!grepl("^(#|//)", l) & nzchar(trimws(l))]
    id <- sub(" .*", "", rows)
    aln <- tapply(sub("^\\S+ +", "", rows), factor(id, unique(id)), paste,
        collapse = "")
    seq <- toupper(gsub("[-.]", "", aln))
    data.frame(domain = names(seq), accession = unname(ac[names(seq)]),
        sequence = unname(seq))[, c("domain", "accession", "sequence")] |>
        merge(org, by = "domain")
}

sf <- utils::read.delim(fetch(sf_list_url, file.path(dl, basename(sf_list_url))),
    comment.char = "#", header = FALSE, quote = "",
    col.names = c("superfamily", "s35_reps", "domains", "name"))
sf <- head(sf[order(-sf$s35_reps, sf$superfamily), ], 300L)

# 17 prokaryotic-rich superfamilies with multiple high-DOPS sister FunFams
multi_sfs <- c(
    "1.10.10.10", "1.10.287.130", "1.10.600.10", "1.20.1090.10",
    "1.20.140.10", "2.40.50.140", "3.10.105.10", "3.20.20.70",
    "3.20.20.80", "3.40.1190.20", "3.40.190.10", "3.40.30.10",
    "3.40.50.1860", "3.40.50.2300", "3.40.50.300", "3.40.50.720",
    "3.40.50.800"
)
other_sfs <- setdiff(sf$superfamily, multi_sfs)

families <- do.call(rbind, lapply(sf$superfamily, function(s) {
    f <- fetch(sprintf("%s/api/rest/superfamily/%s/funfam", cath, s),
        file.path(dl, paste0(s, "_funfams.json")))
    j <- jsonlite::fromJSON(f)$data
    j <- data.frame(superfamily = s, funfam = as.integer(j$funfam_number),
        name = j$name, members = as.integer(j$num_members_in_funfam),
        dops = as.numeric(j$seed_dops_score))
    j <- j[!is.na(j$dops) & j$dops >= min_dops & j$members >= 20L, ]
    if (!nrow(j)) return(NULL)
    j <- j[order(-j$members, j$funfam), ]
    if (s %in% multi_sfs) {
        cached <- file.exists(file.path(dl, sprintf("%s_FF%06d.sto", s, j$funfam)))
        if (sum(cached) >= 2L) j[cached, ] else head(j, min(4L, nrow(j)))
    } else {
        head(j, 1L)
    }
}))
families$family <- sprintf("%s/FF/%06d", families$superfamily, families$funfam)

dom <- do.call(rbind, lapply(seq_len(nrow(families)), function(i) {
    f <- families[i, ]
    file <- fetch(sprintf("%s/superfamily/%s/funfam/%d/files/stockholm", cath,
        f$superfamily, f$funfam), file.path(dl, sprintf("%s_FF%06d.sto",
        f$superfamily, f$funfam)))
    d <- read_funfam(file)
    if (is.null(d) || !nrow(d)) return(NULL)
    cbind(family = f$family, superfamily = f$superfamily, d)
}))
dom <- dom[dom$kingdom %in% kingdoms, ]
dom$length <- nchar(dom$sequence)
dom <- dom[dom$length >= length_range[1] & dom$length <= length_range[2], ]
dom <- dom[!grepl("[^ACDEFGHIKLMNPQRSTVWY]", dom$sequence), ]
dom <- dom[order(dom$domain), ]
dom <- dom[!duplicated(dom$sequence), ]
dom <- dom[!duplicated(dom$accession), ]

# Deduplicate globally at 35% MMseqs2 sequence identity
tmp <- tempfile("mmcath")
dir.create(tmp)
fa30 <- file.path(tmp, "dom.fa")
Biostrings::writeXStringSet(Biostrings::AAStringSet(setNames(dom$sequence,
    dom$domain)), fa30)
stopifnot(system2("mmseqs", c("easy-cluster", fa30, file.path(tmp, "c35all"),
    file.path(tmp, "w"), "--min-seq-id", 0.35, "-c", 0.8, "--cov-mode", 0,
    "--cluster-mode", 0, "-s", 7.5), stdout = FALSE, stderr = FALSE) == 0L)
mc30 <- utils::read.delim(file.path(tmp, "c35all_cluster.tsv"), header = FALSE)
dom$c30 <- setNames(mc30$V1, mc30$V2)[dom$domain]
dom30 <- dom[!duplicated(dom$c30), ]

f_cnt <- table(dom30$family)
par_fams <- families$family[families$superfamily %in% multi_sfs &
    families$family %in% names(f_cnt)[f_cnt >= 2L]]
sf_n <- table(families$superfamily[match(par_fams, families$family)])
par_fams <- par_fams[families$superfamily[match(par_fams, families$family)] %in%
    names(sf_n)[sf_n >= 2L]]

other_fams <- families$family[families$superfamily %in% other_sfs &
    families$family %in% names(f_cnt)]
set.seed(seed)
rem_fams <- head(sample(intersect(other_fams, names(f_cnt)[f_cnt >= 2L])), 18L)
dec_fams <- head(sample(setdiff(other_fams, rem_fams)), n_decoys)

set.seed(seed)
annotation <- rbind(
    do.call(rbind, lapply(par_fams, function(f) {
        m <- dom30[dom30$family == f, ]
        transform(m[sample.int(nrow(m), min(nrow(m), per_paralog)), ],
            stratum = "paralog")
    })),
    do.call(rbind, lapply(rem_fams, function(f) {
        m <- dom30[dom30$family == f, ]
        transform(m[sample.int(nrow(m), min(nrow(m), per_remote)), ],
            stratum = "remote")
    })),
    do.call(rbind, lapply(dec_fams, function(f) {
        m <- dom30[dom30$family == f, ]
        transform(m[1L, ], stratum = "decoy")
    }))
)
annotation$label <- families$name[match(annotation$family, families$family)]
rownames(annotation) <- NULL
seqs <- setNames(annotation$sequence, annotation$domain)
annotation$sequence <- NULL
annotation$c30 <- NULL

# Reuse cached tmvec embeddings from simulation_cath.rds / clustering_cath.rds
Z <- matrix(NA_real_, length(seqs), 512L,
    dimnames = list(names(seqs), paste0("d", 1:512)))
for (cache_rds in c(file.path("curated", "simulation_cath.rds"), out)) {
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

fa_out <- file.path(tmp, "domains.fa")
s_raw <- x
S4Vectors::mcols(s_raw) <- NULL
Biostrings::writeXStringSet(s_raw, fa_out)
stopifnot(system2("mmseqs", c("easy-cluster", fa_out, file.path(tmp, "c30"),
    file.path(tmp, "w2"), "--min-seq-id", 0.3, "-c", 0.8, "--cov-mode", 0,
    "--cluster-mode", 0), stdout = FALSE, stderr = FALSE) == 0L)
m30 <- utils::read.delim(file.path(tmp, "c30_cluster.tsv"), header = FALSE,
    col.names = c("representative", "member"))
annotation$mmseqs30 <- m30$representative[match(annotation$domain, m30$member)]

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
    families = families[families$family %in% unique(annotation$family), ],
    hits = hits,
    provenance = list(
        source = "CATH v4.3 FunFam seed alignments, https://www.cathdb.info (CC BY 4.0)",
        accessed = format(Sys.Date()),
        design = "<30% MMseqs2 identity: 17 multi-FunFam sister superfamilies (paralog) + 15 remote FunFam triplets + 50 singleton decoys",
        seed = seed,
        model = c(key = "tmvec", known_models()[["tmvec"]]),
        mmseqs_version = system2("mmseqs", "version", stdout = TRUE),
        embedome = as.character(utils::packageVersion("embedome")),
        session = utils::capture.output(utils::sessionInfo())
    )
), out, compress = "xz")
cat("Saved", out, "with", nrow(annotation), "domains across",
    length(unique(annotation$family)), "FunFams.\n")
print(table(annotation$stratum))
