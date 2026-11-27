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

## Continuous integration

`.github/workflows/R-CMD-check.yaml` runs `R CMD check` on every push and pull
request to `main`. A passing push to `main` also uploads coverage to Codecov.
A passing push to `main` also re-renders the site's `embedome.html` from
`vignettes/embedome.Rmd` on the `gh-pages` branch (the `site` job), inside a
`gh-pages` checkout so that the page keeps the site's navbar and theme.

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
