# embedome site <img src="logo.png" align="right" height="120" alt="embedome hex logo" />

The `gh-pages` branch holds the [embedome](https://github.com/Yixuan39/embedome)
documentation and benchmark site, served at <https://yixuan39.github.io/embedome/>.
The package itself, its vignette and its tests are on `main`.

Navbar: Get started | Install | Reference | Beta diversity | Clustering | Case study | GitHub.

| Page | Source | Reads |
| --- | --- | --- |
| Home and Install | `index.Rmd` | |
| Get started | `embedome.html`, rendered from `main`'s `vignettes/embedome.Rmd` | `data(simulate_cog)` |
| Reference | `reference.Rmd` | `data(simulate_cog)` |
| Beta diversity | `beta_benchmark.Rmd` | `curated/simulation_{cog,cath,ec}.rds` |
| Clustering | `clustering.Rmd` | `curated/clustering_{cog,cath,ec}.rds` |
| Case study | `case_study.Rmd` | `curated/diet_series.rds` |

Each page renders standalone with no knitr cache.

```
data-raw/        scripts that build curated/ and data_simulation/ from public releases
curated/         curated RDS inputs read by the benchmark and case-study pages
data_simulation/ symmetric two-COG simulation tables read by main's make_simulate_cog.R
data/            downloaded raw release files (not committed)
```

`embedome.html` is rendered from `main`'s `vignettes/embedome.Rmd` by the `site`
job of `main`'s `R-CMD-check` workflow on every passing push to `main`. Rebuild
all pages from the branch root with the current `embedome` installed:

```sh
Rscript -e 'rmarkdown::render_site()'
git show main:vignettes/embedome.Rmd > embedome.Rmd
Rscript -e 'rmarkdown::render_site("embedome.Rmd")' && rm embedome.Rmd
```
