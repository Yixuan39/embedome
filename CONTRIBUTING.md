# Contributing to embedome

Standard R package development: `devtools::load_all()`, `devtools::test()`,
`devtools::check()`. `BiocCheck::BiocCheck()` runs the Bioconductor-specific
checks.

## Tests

`devtools::test()` runs everything in `tests/testthat/` with the fabricated
`AAStringSet`/embedding fixtures in `helper-embedome.R` -- no network, no
model download. The one exception is `test-embed-model.R`, which calls
`embed_proteins()` against a real registered model through `basilisk`. It is
skipped unless the `EMBEDOME_CHECK_MODEL` environment variable names a model
(see the comment at the top of that file), since that is the only test that
downloads model weights.

## Continuous integration and pkgdown site

`.github/workflows/R-CMD-check.yaml` runs `R CMD check` on every push and pull
request to `main`. A passing push to `main` also uploads coverage to Codecov
and builds the `pkgdown` documentation and benchmark site onto `gh-pages` (the
`site` job, which can also be triggered via `workflow_dispatch`). To keep large
binary benchmark inputs (`curated/*.rds`) off `main` for Bioconductor
compliance, `_pkgdown.yml` lives on `main` while `curated/`, `data-raw/`, and
the three benchmark/case-study `.Rmd` articles live on `gh-pages`. Build the
full site locally into `docs/` from `main` with `Rscript tools/build_site.R`.

## Vignette

`tools::buildVignettes()` or `devtools::build_vignettes()`.
`vignettes/embedome.Rmd` runs on `data(simulate_cog)` (120 proteins) and
builds in seconds, `protein_similarity()` included. `inst/scripts` has the
scripts that build the shipped data.

The README figure is the vignette's `pcoa` chunk; after changing it, from
the package root with the package loaded:

```r
code <- readLines(knitr::purl("vignettes/embedome.Rmd", output = tempfile()))
end <- grep("^## ----da", code)[1] - 1L
source(textConnection(code[seq_len(end)]))
ggplot2::ggsave("man/figures/README-simulation-pcoa.png", width = 9,
    height = 3.4, dpi = 150)
```
