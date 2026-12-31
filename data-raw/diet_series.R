# Build curated/diet_series.rds: longitudinal mouse dietary-protein
# metaproteome series of Blakeley-Ruiz et al. (2025), ISME J 19(1), wraf048
# (doi:10.1093/ismejo/wraf048; PRIDE PXD041586; PMC12066410), packaged as a
# Bioconductor SummarizedExperiment with 6-decimal TM-Vec 2 embeddings.
#
# Run from the root of the gh-pages branch with embedome installed:
#   Rscript data-raw/diet_series.R
# The two supplementary tables (CC BY 4.0) are downloaded from Europe PMC into
# data/wraf048/ (not committed) and checked against their MD5 checksums.

library(embedome)
library(Biostrings)
library(SummarizedExperiment)
library(S4Vectors)

out <- file.path("curated", "diet_series.rds")
src <- file.path("data", "wraf048")
MIN_AA <- 30L
MAX_AA <- 1500L

files <- c(
    table1 = "data_set_1_wraf048.txt",
    table6 = "data_set_6_wraf048.txt"
)
expected_md5 <- c(
    table1 = "028c39efa8ec944484c093bf48c4365b",
    table6 = "e571367e516a1139ae002b883a27e1f0"
)
dir.create(src, showWarnings = FALSE, recursive = TRUE)
for (k in names(files)) {
    f <- file.path(src, files[[k]])
    if (!file.exists(f)) {
        curl::curl_download(paste0(
            "https://europepmc.org/api/fulltextRepo?pprId=PMC12066410",
            "&type=FILE&mimeType=text/plain&fileName=", files[[k]]
        ), f)
    }
    stopifnot(identical(unname(tools::md5sum(f)), expected_md5[[k]]))
}

read_wraf048_table <- function(fname) {
    utils::read.delim(
        file.path(src, fname), skip = 2L, quote = "\"",
        check.names = FALSE, colClasses = "character", comment.char = "",
        fileEncoding = "latin1"
    )
}

# 1. Microbial PSM counts and sequences (Data Set 1) ---------------------------
t1 <- read_wraf048_table(files[["table1"]])
names(t1)[1:5] <- c("code", "protein", "aa_length", "prokka", "sequence")
t1 <- t1[t1$code == "Microbiome", , drop = FALSE]
t1$sequence <- toupper(trimws(t1$sequence))

counts_ps <- vapply(t1[, -(1:5), drop = FALSE], function(v) {
    blank <- !nzchar(trimws(v))
    n <- suppressWarnings(as.numeric(v))
    stopifnot(!anyNA(n[!blank]), all(n[!blank] >= 0), all(n[!blank] %% 1 == 0))
    n[blank] <- 0
    as.integer(n)
}, integer(nrow(t1)))
rownames(counts_ps) <- t1$protein

# 2. Sample metadata (12 mice across 4 cages, sequential dietary phases) -------
samp_ids <- colnames(counts_ps)
parts <- regmatches(
    samp_ids, regexec("^(C[1-4])_([1-3])_([0-9A-Z]+)_?$", samp_ids)
)
stopifnot(all(lengths(parts) == 4L))

feeding_order <- c(
    "T0", "20SOY", "20CAS", "20RIC", "40SOY",
    "20YST", "40CAS", "20PEA", "20EGG", "CTL"
)
tokens <- vapply(parts, `[`, "", 4L)
stopifnot(all(tokens %in% feeding_order))

cages <- vapply(parts, `[`, "", 2L)
subjects <- vapply(parts, function(p) paste(p[2L], p[3L], sep = "_"), "")
psrc_map <- c(
    SOY = "Soy", CAS = "Casein", RIC = "Rice",
    YST = "Yeast", PEA = "Pea", EGG = "Egg"
)
psrc <- unname(psrc_map[sub("^[0-9]+", "", tokens)])
is_ctl <- tokens == "CTL"
psrc[is_ctl] <- ifelse(cages[is_ctl] %in% c("C1", "C2"), "Soy", "Casein")

period <- match(tokens, feeding_order) - 1L
week <- ifelse(tokens == "T0", 0L, ifelse(is_ctl, 10L, period))
dose <- ifelse(
    tokens == "T0", NA_character_, ifelse(startsWith(tokens, "40"), "40", "20")
)

samples <- data.frame(
    sample = samp_ids,
    mouse_id = subjects,
    subject = subjects,
    cage = cages,
    diet_token = factor(tokens, levels = feeding_order),
    protein_source = factor(
        psrc, levels = c("Soy", "Casein", "Rice", "Yeast", "Pea", "Egg")
    ),
    diet = psrc,
    dose = factor(dose, levels = c("20", "40")),
    period = as.integer(period),
    week = as.integer(week),
    sex = factor(ifelse(cages %in% c("C1", "C3"), "male", "female")),
    stringsAsFactors = FALSE
)
ord <- order(samples$diet_token, samples$subject)
samples <- samples[ord, , drop = FALSE]
rownames(samples) <- samples$sample
counts_ps <- counts_ps[, samples$sample, drop = FALSE]

in_20yc <- samples$diet_token %in% c("20CAS", "20YST")
paired_mice <- names(which(table(samples$mouse_id[in_20yc]) == 2L))
samples$is_paired_20yc <- in_20yc & (samples$mouse_id %in% paired_mice)

# 3. Filter microbial protein universe ([30, 1500] canonical AA, >= 1 PSM) -----
len <- nchar(t1$sequence)
seen <- rowSums(counts_ps) > 0L
valid_aa <- grepl("^[ACDEFGHIKLMNPQRSTVWY]+$", t1$sequence)
steps <- c(
    detected = sum(seen),
    longer_than_max = sum(seen & len > MAX_AA),
    shorter_than_min = sum(seen & len < MIN_AA),
    non_canonical_aa = sum(seen & !valid_aa)
)
keep <- seen & len >= MIN_AA & len <= MAX_AA & valid_aa
long_share <- sum(counts_ps[seen & len > MAX_AA, , drop = FALSE]) /
    sum(counts_ps[seen, , drop = FALSE])
counts_ps <- counts_ps[keep, , drop = FALSE]
t1 <- t1[keep, , drop = FALSE]
len <- nchar(t1$sequence)
steps[["proteins"]] <- nrow(counts_ps)

# 4. Functional, CAZy, KEGG KO, and GTDB annotations (Data Set 6) --------------
t6 <- read_wraf048_table(files[["table6"]])[, 1:19, drop = FALSE]
agrees <- function(r) !is.na(r) & suppressWarnings(as.integer(t6$AA[r])) == len
r_id <- match(t1$protein, t6[["Protein Identifier"]])
r_code <- match(t1$protein, t6[["Protein Identifier with Species Code"]])
row_idx <- ifelse(agrees(r_id), r_id, ifelse(agrees(r_code), r_code, NA_integer_))

field <- function(k) {
    v <- trimws(t6[[k]][row_idx])
    v[is.na(v) | !nzchar(v) | v == "Unknown" | v == "-"] <- NA_character_
    v
}

species_code <- sub("_.*$", "", t1$protein)
code_lineage <- tapply(
    t6[["Taxa Lineage"]],
    sub("_.*$", "", t6[["Protein Identifier with Species Code"]]),
    function(v) unique(c(stats::na.omit(v), NA_character_))[1L]
)
lineage <- unname(code_lineage[species_code])
lineage[species_code == "BT"] <- paste0(
    "d__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Bacteroidales;",
    "f__Bacteroidaceae;g__Bacteroides;s__Bacteroides thetaiotaomicron"
)
taxon <- vapply(seq_along(lineage), function(i) {
    if (is.na(lineage[i]) || !nzchar(lineage[i])) return(NA_character_)
    ranks <- sub("^[a-z]__", "", strsplit(lineage[i], ";", fixed = TRUE)[[1L]])
    named <- which(nzchar(ranks))
    if (!length(named)) return(NA_character_)
    last <- max(named)
    if (last == 7L) return(ranks[7L])
    paste(ranks[last], if (last == 6L) "sp." else "bacterium", species_code[i])
}, character(1L))

cazy <- vapply(
    strsplit(ifelse(is.na(row_idx), "", t6$CAZy[row_idx]), ";", fixed = TRUE),
    function(v) {
        v <- unique(trimws(v[!is.na(v) & nzchar(trimws(v)) & trimws(v) != "-"]))
        if (length(v)) paste(v, collapse = ";") else NA_character_
    },
    character(1L)
)

ko_mantis <- field("MantisKO")
ko_microbe <- field("MicrobeKO")
ko_merged <- ifelse(!is.na(ko_mantis), ko_mantis, ko_microbe)

rd <- S4Vectors::DataFrame(
    protein = t1$protein,
    sequence = t1$sequence,
    length = as.integer(len),
    species_code = species_code,
    taxon = taxon,
    lineage = lineage,
    prokka = t1$prokka,
    table6_match = ifelse(
        is.na(row_idx), NA_character_,
        ifelse(agrees(r_id), "Protein Identifier", "species-code identifier")
    ),
    broad_function = field("Broad Function"),
    detailed_function = field("Detailed Function"),
    consensus_annotation = field("Consensus annotation"),
    ko_mantis = ko_mantis,
    ko_microbeannotator = ko_microbe,
    ko = ko_merged,
    cazy = cazy,
    has_gh92 = !is.na(cazy) & grepl("(^|;)GH92(;|$)", cazy),
    row.names = t1$protein
)
steps[["with_table6_row"]] <- sum(!is.na(row_idx))
steps[["with_ko"]] <- sum(!is.na(rd$ko))

se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = counts_ps),
    rowData = rd,
    colData = S4Vectors::DataFrame(samples, row.names = samples$sample),
    metadata = list(
        study = paste(
            "Blakeley-Ruiz JA et al. (2025) Dietary protein source alters gut",
            "microbiota composition and function. ISME J 19(1): wraf048.",
            "doi:10.1093/ismejo/wraf048"
        ),
        pride = "PXD041586",
        pmcid = "PMC12066410",
        license = "CC BY 4.0",
        source_md5 = expected_md5,
        diets = feeding_order,
        min_aa = MIN_AA,
        max_aa = MAX_AA,
        long_protein_psm_share = long_share,
        steps = steps,
        ko_rule = "MantisKO, falling back to MicrobeKO (MicrobeAnnotator)"
    )
)

# 5. Compute default TM-Vec 2 embeddings and round to 6 decimals ---------------
se <- embed_proteins(se, model = "tmvec2")
SummarizedExperiment::rowData(se)$embedding <- round(
    as.matrix(SummarizedExperiment::rowData(se)$embedding), 6L
)
md <- S4Vectors::metadata(se)
md$embedome_version <- as.character(utils::packageVersion("embedome"))
md$built <- format(Sys.Date())
S4Vectors::metadata(se) <- md

dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
saveRDS(se, out, compress = "xz")
