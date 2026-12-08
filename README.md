# embedome site <img src="logo.svg" align="right" height="120" alt="embedome hex logo" />

The `gh-pages` branch holds the `pkgdown`-generated
[embedome](https://github.com/Yixuan39/embedome) documentation and benchmark
site, served at <https://yixuan39.github.io/embedome/>, together with the
curated benchmark datasets and article `.Rmd` sources (kept off `main` so the
Bioconductor package branch stays compact).

Navbar: Get started | Reference | Articles (`Case study`, `Sample-level distance benchmark`, `Clustering benchmark`) | Changelog | GitHub.

| Section | Source | Reads |
| --- | --- | --- |
| Home | `main:README.md` | |
| Get started (`articles/embedome.html`) | `main:vignettes/embedome.Rmd` | `data(simulate_cog)` |
| Reference (`reference/`) | `main:man/*.Rd` & `_pkgdown.yml` | |
| Case study (`articles/case_study.html`) | `case_study.Rmd` | `curated/diet_series.rds` |
| Sample-level distance benchmark (`articles/beta_benchmark.html`) | `beta_benchmark.Rmd` | `curated/simulation_{cog,cath,ec}.rds` |
| Clustering benchmark (`articles/clustering.html`) | `clustering.Rmd` | `curated/clustering_{cog,cath,ec}.rds` |
| Changelog (`news/index.html`) | `main:NEWS.md` | |

```
data-raw/        scripts that build curated/ and data_simulation/ from public releases
curated/         curated RDS inputs read by the benchmark and case-study articles
data_simulation/ symmetric two-COG simulation tables read by main's make_simulate_cog.R
data/            downloaded raw release files (not committed)
```

The site is rebuilt automatically by the `site` job of `main`'s `R-CMD-check`
workflow on every passing push to `main` (or via `workflow_dispatch`). To build
and sync locally from a `main` checkout:

```sh
Rscript tools/build_site.R
```
