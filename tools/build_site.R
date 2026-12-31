#!/usr/bin/env Rscript
# Build the complete embedome pkgdown site by staging main's package sources
# together with the real-data case-study article and curated RDS dataset stored
# on the gh-pages branch (keeping large curated binaries off main for
# Bioconductor compliance).
#
# Usage:
#   Rscript tools/build_site.R [--pkg-dir=.] [--gh-pages-dir=<dir>]
#                              [--out-dir=docs] [--sync-gh-pages=<dir>]

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
    hit <- grep(paste0("^", flag, "="), args, value = TRUE)
    if (length(hit)) sub(paste0("^", flag, "="), "", hit[[1L]]) else default
}

pkg_dir <- normalizePath(get_arg("--pkg-dir", "."), mustWork = TRUE)
gh_dir <- get_arg("--gh-pages-dir", NULL)
sync_dir <- get_arg("--sync-gh-pages", NULL)
out_arg <- get_arg("--out-dir", "docs")
out_dir <- if (grepl("^(/|[A-Za-z]:)", out_arg)) {
    out_arg
} else {
    file.path(getwd(), out_arg)
}

work_root <- tempfile("embedome-pkgdown-")
dir.create(work_root, recursive = TRUE)
on.exit(unlink(work_root, recursive = TRUE, force = TRUE), add = TRUE)

# 1. Stage git-tracked package files from main (plus pkgdown config/assets) so
#    untracked local scratch files in pkg_dir are never published by build_home().
stage_pkg <- file.path(work_root, "pkg")
dir.create(stage_pkg, recursive = TRUE)

tracked <- system2(
    "git", c("-C", shQuote(pkg_dir), "ls-files"), stdout = TRUE
)
extra_main <- c("_pkgdown.yml", "pkgdown/extra.css")
copy_rel <- unique(c(tracked, extra_main))
copy_rel <- copy_rel[file.exists(file.path(pkg_dir, copy_rel))]

for (rel in copy_rel) {
    dst <- file.path(stage_pkg, rel)
    dir.create(dirname(dst), recursive = TRUE, showWarnings = FALSE)
    file.copy(file.path(pkg_dir, rel), dst, overwrite = TRUE)
}

# 2. Obtain case_study.Rmd, references.bib, and curated/ from --gh-pages-dir or
#    from the local gh-pages git branch.
article_files <- c("case_study.Rmd", "references.bib")
if (is.null(gh_dir)) {
    gh_stage <- file.path(work_root, "gh-pages")
    dir.create(gh_stage, recursive = TRUE)
    tar_path <- file.path(work_root, "gh-pages.tar")
    status <- system2(
        "git",
        c("-C", shQuote(pkg_dir), "archive", "--format=tar",
          "-o", shQuote(tar_path), "gh-pages",
          article_files, "curated")
    )
    if (!identical(status, 0L)) {
        stop("Failed to extract articles and curated/ from gh-pages branch.",
             call. = FALSE)
    }
    utils::untar(tar_path, exdir = gh_stage)
    gh_src <- gh_stage
} else {
    gh_src <- normalizePath(gh_dir, mustWork = TRUE)
}

for (f in article_files) {
    src <- file.path(gh_src, f)
    if (!file.exists(src)) {
        stop("Missing required article file on gh-pages: ", src, call. = FALSE)
    }
    file.copy(src, file.path(stage_pkg, "vignettes", f), overwrite = TRUE)
}

curated_src <- normalizePath(file.path(gh_src, "curated"), mustWork = TRUE)
curated_dst <- file.path(stage_pkg, "vignettes", "curated")
if (!suppressWarnings(file.symlink(curated_src, curated_dst))) {
    dir.create(curated_dst, recursive = TRUE, showWarnings = FALSE)
    rds_files <- list.files(curated_src, full.names = TRUE)
    file.copy(rds_files, curated_dst, overwrite = TRUE)
}

# 3. Build full pkgdown site into a clean output folder (seeding pkgdown/favicon
#    so pkgdown never depends on external realfavicongenerator.net API calls).
fav_dir <- file.path(stage_pkg, "pkgdown", "favicon")
dir.create(fav_dir, recursive = TRUE, showWarnings = FALSE)
if (file.exists(file.path(gh_src, "favicon.png"))) {
    file.copy(
        file.path(gh_src, "favicon.png"),
        file.path(fav_dir, "favicon.png"),
        overwrite = TRUE
    )
}
built_dir <- file.path(work_root, "site_out")
pkgdown::build_site(
    pkg = stage_pkg,
    override = list(destination = built_dir),
    preview = FALSE,
    devel = FALSE,
    new_process = TRUE,
    install = TRUE,
    quiet = FALSE
)

# Ensure curated RDS files were never copied into built articles output.
if (dir.exists(file.path(built_dir, "articles", "curated"))) {
    unlink(file.path(built_dir, "articles", "curated"), recursive = TRUE)
}

# 4. Write to --out-dir (unless --sync-gh-pages is the sole target and equals it)
sync_norm <- if (!is.null(sync_dir)) {
    normalizePath(sync_dir, mustWork = TRUE)
} else {
    NULL
}

has_explicit_out <- any(grepl("^--out-dir=", args))
if (is.null(sync_norm) || has_explicit_out) {
    if (dir.exists(out_dir)) unlink(out_dir, recursive = TRUE)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    items <- list.files(built_dir, all.files = TRUE, no.. = TRUE)
    file.copy(file.path(built_dir, items), out_dir, recursive = TRUE)
    message("Built pkgdown site in: ", out_dir)
}
if (!is.null(sync_norm)) {
    # Clean previous rendered site files in gh-pages checkout while preserving
    # curated data, raw data scripts, simulation tables, and article sources.
    preserve <- c(
        ".git", ".gitignore", ".nojekyll", "README.md", "favicon.png",
        "curated", "data-raw", "data_simulation", "data",
        article_files
    )
    existing <- list.files(sync_norm, all.files = TRUE, no.. = TRUE)
    to_remove <- setdiff(existing, preserve)
    if (length(to_remove)) {
        unlink(file.path(sync_norm, to_remove), recursive = TRUE, force = TRUE)
    }
    items <- list.files(built_dir, all.files = TRUE, no.. = TRUE)
    for (it in items) {
        src_it <- file.path(built_dir, it)
        dst_it <- file.path(sync_norm, it)
        if (dir.exists(src_it)) {
            dir.create(dst_it, recursive = TRUE, showWarnings = FALSE)
            sub_items <- list.files(src_it, all.files = TRUE, no.. = TRUE)
            file.copy(file.path(src_it, sub_items), dst_it,
                      recursive = TRUE, overwrite = TRUE)
        } else {
            file.copy(src_it, dst_it, overwrite = TRUE)
        }
    }
    file.create(file.path(sync_norm, ".nojekyll"))
    message("Synced pkgdown site into gh-pages directory: ", sync_norm)
}
