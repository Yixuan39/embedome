# Contributing to embedome

Standard R package development:
[`devtools::load_all()`](https://devtools.r-lib.org/reference/load_all.html),
[`devtools::test()`](https://devtools.r-lib.org/reference/test.html),
[`devtools::check()`](https://devtools.r-lib.org/reference/check.html).
[`BiocCheck::BiocCheck()`](https://rdrr.io/pkg/BiocCheck/man/BiocCheck.html)
runs the Bioconductor-specific checks.

## Tests

[`devtools::test()`](https://devtools.r-lib.org/reference/test.html)
runs everything in `tests/testthat/` with the fabricated
`AAStringSet`/embedding fixtures in `helper-embedome.R` – no network, no
model download. The one exception is `test-embed-model.R`, which calls
[`embed_proteins()`](https://yixuan39.github.io/embedome/reference/embed_proteins.md)
against a real registered model through `basilisk`. It is skipped unless
the `EMBEDOME_CHECK_MODEL` environment variable names a model (see the
comment at the top of that file), since that is the only test that
downloads model weights.

## Continuous integration and pkgdown site

`.github/workflows/R-CMD-check.yaml` runs `R CMD check` on every push
and pull request to `main`. A passing push to `main` also uploads
coverage to Codecov and builds the `pkgdown` documentation and benchmark
site onto `gh-pages` (the `site` job, which can also be triggered via
`workflow_dispatch`). To keep large binary benchmark inputs
(`curated/*.rds`) off `main` for Bioconductor compliance, `_pkgdown.yml`
lives on `main` while `curated/`, `data-raw/`, and the three
benchmark/case-study `.Rmd` articles live on `gh-pages`. Build the full
site locally into `docs/` from `main` with `Rscript tools/build_site.R`.

## Vignette

[`tools::buildVignettes()`](https://rdrr.io/r/tools/buildVignettes.html)
or
[`devtools::build_vignettes()`](https://devtools.r-lib.org/reference/build_vignettes.html).
`vignettes/embedome.Rmd` runs on `data(simulate_cog)` (120 proteins) and
builds in seconds,
[`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md)
included. `inst/scripts` has the scripts that build the shipped data.

The README figure is the vignette’s `pcoa` chunk; after changing it,
from the package root with the package loaded:

\
`code`` ``<-`` `[`readLines`](https://rdrr.io/r/base/readLines.html)`(``knitr``::`[`purl`](https://rdrr.io/pkg/knitr/man/knit.html)`(``"vignettes/embedome.Rmd"``, output ``=`` `[`tempfile`](https://rdrr.io/r/base/tempfile.html)`(``)``)``)`\
`end`` ``<-`` `[`grep`](https://rdrr.io/r/base/grep.html)`(``"^## ----da"``, ``code``)``[``1``]`` ``-`` ``1L`\
[`source`](https://rdrr.io/r/base/source.html)`(`[`textConnection`](https://rdrr.io/r/base/textconnections.html)`(``code``[`[`seq_len`](https://rdrr.io/r/base/seq.html)`(``end``)``]``)``)`\
`ggplot2``::`[`ggsave`](https://ggplot2.tidyverse.org/reference/ggsave.html)`(``"man/figures/README-simulation-pcoa.png"``, width ``=`` ``9``,`\
`    height ``=`` ``3.4``, dpi ``=`` ``150``)`
