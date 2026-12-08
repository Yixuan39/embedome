# Sample-level comparison and protein bins with embedome

## Setup and data

Standard proteomics workflows compare proteins by exact accession ID,
treating distinct accessions as unrelated even when they share fold and
function across organisms or strains. `embedome` pairs sample abundances
with pretrained protein embeddings for two tasks:

- **Sample-level comparison**
  ([`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)):
  compares samples directly as power-weighted distributions in embedding
  space (e.g. beta diversity in metaproteomics), requiring neither
  sequence alignments nor clustering.
- **Protein bins**
  ([`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md),
  [`bin_proteins()`](https://yixuan39.github.io/embedome/reference/bin_proteins.md),
  [`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md)):
  groups structurally homologous proteins by Leiden clustering and
  aggregates linear abundances within bins for differential abundance
  testing.

`data(simulate_cog)` simulates 20 samples (`10` Group A, `10` Group B)
over 120 prokaryotic proteins from NCBI COG 2024: 100 shared background
proteins, 10 **GrpE** homologs (`COG0576`, enriched in Group A), and 10
**TpiA** homologs (`COG0149`, enriched in Group B). Every homolog is
drawn from a distinct `<30%` sequence-identity MMseqs2 cluster, and each
sample carries its own enriched accession (`~6%` of linear LFQ signal; 4
of 10 opposite-group samples detect a distinct homolog at 12-fold lower
baseline intensity), leaving accession-level comparisons without
cross-sample replication.

\
`if`` ``(``!`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"BiocManager"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`    `[`install.packages`](https://rdrr.io/r/utils/install.packages.html)`(``"BiocManager"``)`\
`}`\
`BiocManager``::`[`install`](https://rdrr.io/pkg/BiocManager/man/install.html)`(``"embedome"``, dependencies ``=`` ``TRUE``)`

On real data, validate and embed a FASTA catalog with
[`embed_proteins()`](https://yixuan39.github.io/embedome/reference/embed_proteins.md)
(default structure-calibrated `"tmvec2"` model, ~210 MB; see
[`?known_models`](https://yixuan39.github.io/embedome/reference/known_models.md)
and
[`?read_fasta`](https://yixuan39.github.io/embedome/reference/read_fasta.md)).
Here we load the precomputed embeddings and linear LFQ matrix from
`simulate_cog`
([`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)
and
[`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md)
also accept a `SummarizedExperiment`):

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`embedome`](https://yixuan39.github.io/embedome/)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`vegan`](https://vegandevs.github.io/vegan/)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`ggplot2`](https://ggplot2.tidyverse.org)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`limma`](https://bioinf.wehi.edu.au/limma/)`)`\
\
`# From FASTA: proteins <- embed_proteins("proteins.fasta")`\
[`data`](https://rdrr.io/r/utils/data.html)`(``simulate_cog``, package ``=`` ``"embedome"``)`\
`proteins``   ``<-`` ``simulate_cog``$``proteins`\
`lfq``        ``<-`` ``simulate_cog``$``lfq`\
`samples``    ``<-`` ``simulate_cog``$``samples`\
`annotation`` ``<-`` ``simulate_cog``$``annotation`\
[`c`](https://rdrr.io/r/base/c.html)`(``samples ``=`` `[`nrow`](https://rdrr.io/r/base/nrow.html)`(``lfq``)``, proteins ``=`` `[`ncol`](https://rdrr.io/r/base/nrow.html)`(``lfq``)``)`\
`#>  samples proteins `\
`#>       20      120`

## Sample-level comparison

[`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)
represents each sample as a power-weighted distribution over unit-norm
embeddings (default `alpha = 0.5` square-root weighting) under a
three-scale Gaussian kernel
([`?sample_mmd`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)).
We compare it directly against protein-level Bray-Curtis on relative
intensities:

\
`D`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
`    MMD ``=`` `[`sample_mmd`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)`(``lfq``, ``proteins``)``,`\
``     `Bray-Curtis (protein)`  ```=`` `[`vegdist`](https://rdrr.io/pkg/vegan/man/vegdist.html)`(``lfq`` ``/`` `[`rowSums`](https://rdrr.io/r/base/colSums.html)`(``lfq``)``, ``"bray"``)`\
`)`\
\
`dist_stats`` ``<-`` `[`t`](https://rdrr.io/r/base/t.html)`(`[`vapply`](https://rdrr.io/r/base/lapply.html)`(``D``, ``function``(``d``)`` ``{`\
`    `[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`\
`    ``ad`` ``<-`` `[`adonis2`](https://rdrr.io/pkg/vegan/man/adonis.html)`(``d`` ``~`` ``group``, data ``=`` ``samples``)`\
`    `[`c`](https://rdrr.io/r/base/c.html)`(``R2 ``=`` ``ad``$``R2``[``1``]``, p ``=`` ``ad``$``` `Pr(>F)` ```[``1``]``)`\
`}``, `[`numeric`](https://rdrr.io/r/base/numeric.html)`(``2``)``)``)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(``dist_stats``, digits ``=`` ``3``)`

|                       |    R2 |     p |
|:----------------------|------:|------:|
| MMD                   | 0.153 | 0.001 |
| Bray-Curtis (protein) | 0.044 | 0.704 |

Protein-level Bray-Curtis misses the group shift (R^2 = 0.044, p =
0.704) because each sample carries a different homolog accession,
whereas
[`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)
separates Group A and Group B without alignments or binning (R^2 =
0.153, p = 0.001):

\
[`plot_pcoa`](https://yixuan39.github.io/embedome/reference/plot_pcoa.md)`(``D``$``MMD``, color ``=`` ``samples``$``group``)`` ``+`` `[`ggtitle`](https://rdrr.io/pkg/ggplot2/man/labs.html)`(``"MMD"``)`\
[`plot_pcoa`](https://yixuan39.github.io/embedome/reference/plot_pcoa.md)`(``D``[[``"Bray-Curtis (protein)"``]``]``, color ``=`` ``samples``$``group``)`` ``+`\
`    `[`ggtitle`](https://rdrr.io/pkg/ggplot2/man/labs.html)`(``"Bray-Curtis (protein)"``)`

![](embedome_files/figure-html/pcoa-1.png)![](embedome_files/figure-html/pcoa-2.png)

## Protein bins

To identify which protein families drive the sample-level difference,
[`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md)
screens candidate pairs for shared fold (`min_sim = 0.5`) and compatible
length (`min_length_ratio = 0.5`), verifies local alignment significance
and bidirectional sequence coverage (`max_evalue = 0.01`,
`min_coverage = 0.25`; parallelisable via `BPPARAM`), and weights
surviving edges by topological overlap times similarity.
[`bin_proteins()`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)
partitions the sparse graph with Leiden (`resolution = 0.05`; set a seed
for exact reproducibility):

\
`S`` ``<-`` `[`protein_similarity`](https://yixuan39.github.io/embedome/reference/protein_similarity.md)`(``proteins``, progress ``=`` ``FALSE``)`\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`\
`bins`` ``<-`` `[`bin_proteins`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)`(``S``)`\
`bins``$``graph`\
`#>          proteins             edges          isolated        components `\
`#>               120                53                91                97 `\
`#> largest_component `\
`#>                10`\
[`table`](https://rdrr.io/r/base/table.html)`(``size ``=`` `[`lengths`](https://rdrr.io/r/base/lengths.html)`(``bins``$``clusters``)``)`\
`#> size`\
`#>  1  2  4  9 10 `\
`#> 91  3  1  1  1`

## Differential abundance with `limma-trend`

In label-free intensity (LFQ / DIA) experiments,
[`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md)
sums linear intensities within each bin first (never sum `log2` values).
After normalising sample totals, undetected zeros (`0`) are set to `NA`
— avoiding artificial `+1` bimodal gaps — and
[`limma::lmFit()`](https://rdrr.io/pkg/limma/man/lmFit.html) +
`limma::eBayes(..., trend = TRUE)` test `log2` intensities across bins
detected in at least 3 samples per group (for discrete spectral counts,
use [`limma::voom()`](https://rdrr.io/pkg/limma/man/voom.html) on
`bin_glom(counts, bins)` instead):

\
`run_lfq_limma`` ``<-`` ``function``(``m``)`` ``{`\
`    ``rel`` ``<-`` ``m`` ``/`` `[`rowSums`](https://rdrr.io/r/base/colSums.html)`(``m``, na.rm ``=`` ``TRUE``)`\
`    ``rel``[``rel`` ``==`` ``0``]`` ``<-`` ``NA_real_`\
`    ``grp`` ``<-`` `[`factor`](https://rdrr.io/r/base/factor.html)`(``samples``$``group``, `[`c`](https://rdrr.io/r/base/c.html)`(``"B"``, ``"A"``)``)`\
`    ``keep`` ``<-`` `[`colSums`](https://rdrr.io/r/base/colSums.html)`(``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``rel``[``grp`` ``==`` ``"A"``, , drop ``=`` ``FALSE``]``)``)`` ``>=`` ``3L`` ``&`\
`        `[`colSums`](https://rdrr.io/r/base/colSums.html)`(``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``rel``[``grp`` ``==`` ``"B"``, , drop ``=`` ``FALSE``]``)``)`` ``>=`` ``3L`\
`    ``y`` ``<-`` `[`log2`](https://rdrr.io/r/base/Log.html)`(`[`t`](https://rdrr.io/r/base/t.html)`(``rel``[``, ``keep``, drop ``=`` ``FALSE``]``)``)`\
`    ``des`` ``<-`` `[`model.matrix`](https://rdrr.io/r/stats/model.matrix.html)`(``~`` ``grp``)`\
`    ``tt`` ``<-`` `[`topTable`](https://rdrr.io/pkg/limma/man/toptable.html)`(`\
`        `[`eBayes`](https://rdrr.io/pkg/limma/man/ebayes.html)`(`[`lmFit`](https://rdrr.io/pkg/limma/man/lmFit.html)`(``y``, ``des``)``, trend ``=`` ``TRUE``)``,`\
`        coef ``=`` ``"grpA"``, number ``=`` ``Inf``, sort.by ``=`` ``"P"`\
`    ``)`\
`    `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`\
`        feature ``=`` `[`rownames`](https://rdrr.io/r/base/colnames.html)`(``tt``)``, LFC ``=`` ``tt``$``logFC``, p ``=`` ``tt``$``P.Value``, q ``=`` ``tt``$``adj.P.Val`\
`    ``)`\
`}`\
\
`res_bins`` ``<-`` ``run_lfq_limma``(`[`bin_glom`](https://yixuan39.github.io/embedome/reference/bin_glom.md)`(``lfq``, ``bins``)``)`\
`res_prot`` ``<-`` ``run_lfq_limma``(``lfq``)`\
\
`hits`` ``<-`` `[`subset`](https://rdrr.io/r/base/subset.html)`(``res_bins``, ``q`` ``<`` ``0.05``)`\
`hits``$``proteins`` ``<-`` `[`lengths`](https://rdrr.io/r/base/lengths.html)`(``bins``$``clusters``[``hits``$``feature``]``)`\
`hits``$``content`` ``<-`` `[`vapply`](https://rdrr.io/r/base/lapply.html)`(``bins``$``clusters``[``hits``$``feature``]``, ``function``(``m``)`` ``{`\
`    `[`paste`](https://rdrr.io/r/base/paste.html)`(`[`unique`](https://rdrr.io/r/base/unique.html)`(``annotation``[``m``, ``"role"``]``)``, collapse ``=`` ``"/"``)`\
`}``, ``""``)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(`\
`    `[`transform`](https://rdrr.io/r/base/transform.html)`(`\
`        ``hits``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"feature"``, ``"proteins"``, ``"content"``, ``"LFC"``, ``"p"``, ``"q"``)``]``,`\
`        LFC ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(``LFC``, ``2``)``,`\
`        p ``=`` `[`formatC`](https://rdrr.io/r/base/formatc.html)`(``p``, format ``=`` ``"e"``, digits ``=`` ``2``)``,`\
`        q ``=`` `[`formatC`](https://rdrr.io/r/base/formatc.html)`(``q``, format ``=`` ``"e"``, digits ``=`` ``2``)`\
`    ``)``,`\
`    row.names ``=`` ``FALSE`\
`)`

| feature | proteins | content |   LFC | p        | q        |
|:--------|---------:|:--------|------:|:---------|:---------|
| bin1    |       10 | TpiA    | -3.32 | 3.66e-12 | 3.51e-10 |
| bin2    |        9 | GrpE    |  3.45 | 9.20e-12 | 4.42e-10 |

\
[`c`](https://rdrr.io/r/base/c.html)`(``protein_level_hits ``=`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``res_prot``$``q`` ``<`` ``0.05``)``)`\
`#> protein_level_hits `\
`#>                  0`

Per-accession `limma-trend` recovers `0` hits because no individual
remote homolog has replication within a group, whereas bin-level
`limma-trend` recovers both pure 10-member families (`GrpE` enriched in
Group A, `TpiA` enriched in Group B) at `q < 0.05` with zero false
positives.

## Inspecting differential bins

After identifying differential bins,
[`plot_bin_similarity()`](https://yixuan39.github.io/embedome/reference/plot_bin_similarity.md)
displays the verified pairwise similarities inside a hit bin alongside
its average-linkage dendrogram (marking pairs without a direct edge in
light grey so weakly attached outliers or merged sub-clades are easy to
spot):

\
`grpe_bin`` ``<-`` ``hits``$``feature``[``hits``$``content`` ``==`` ``"GrpE"``]`\
[`plot_bin_similarity`](https://yixuan39.github.io/embedome/reference/plot_bin_similarity.md)`(``bins``, ``grpe_bin``, ``S``)`

![](embedome_files/figure-html/bin-plot-1.png)

## Session information

\
[`sessionInfo`](https://rdrr.io/r/utils/sessionInfo.html)`(``)`\
`#> R version 4.5.2 (2025-10-31)`\
`#> Platform: aarch64-apple-darwin20`\
`#> Running under: macOS 27.2.1`\
`#> `\
`#> Matrix products: default`\
`#> BLAS:   /System/Library/Frameworks/Accelerate.framework/Versions/A/Frameworks/vecLib.framework/Versions/A/libBLAS.dylib `\
`#> LAPACK: /Library/Frameworks/R.framework/Versions/4.5-arm64/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1`\
`#> `\
`#> locale:`\
`#> [1] C.UTF-8/C.UTF-8/C.UTF-8/C/C.UTF-8/C.UTF-8`\
`#> `\
`#> time zone: America/New_York`\
`#> tzcode source: internal`\
`#> `\
`#> attached base packages:`\
`#> [1] stats     graphics  grDevices utils     datasets  methods   base     `\
`#> `\
`#> other attached packages:`\
`#> [1] limma_3.66.0     ggplot2_4.0.3    vegan_2.7-5      permute_0.9-10  `\
`#> [5] embedome_0.99.0  BiocStyle_2.38.0`\
`#> `\
`#> loaded via a namespace (and not attached):`\
`#>  [1] gtable_0.3.6        xfun_0.58           bslib_0.11.0       `\
`#>  [4] htmlwidgets_1.6.4   lattice_0.22-9      vctrs_0.7.3        `\
`#>  [7] tools_4.5.2         generics_0.1.4      stats4_4.5.2       `\
`#> [10] parallel_4.5.2      tibble_3.3.1        cluster_2.1.8.2    `\
`#> [13] pkgconfig_2.0.3     Matrix_1.7-5        RColorBrewer_1.1-3 `\
`#> [16] S7_0.2.2            desc_1.4.3          S4Vectors_0.48.1   `\
`#> [19] lifecycle_1.0.5     compiler_4.5.2      farver_2.1.2       `\
`#> [22] textshaping_1.0.5   Biostrings_2.78.0   statmod_1.5.2      `\
`#> [25] Seqinfo_1.0.0       codetools_0.2-20    htmltools_0.5.9    `\
`#> [28] sass_0.4.10         yaml_2.3.12         pkgdown_2.2.0      `\
`#> [31] pillar_1.11.1       crayon_1.5.3        jquerylib_0.1.4    `\
`#> [34] MASS_7.3-65         BiocParallel_1.44.0 cachem_1.1.0       `\
`#> [37] nlme_3.1-169        tidyselect_1.2.1    digest_0.6.39      `\
`#> [40] dplyr_1.2.1         bookdown_0.47       labeling_0.4.3     `\
`#> [43] splines_4.5.2       fastmap_1.2.0       grid_4.5.2         `\
`#> [46] cli_3.6.6           magrittr_2.0.5      withr_3.0.3        `\
`#> [49] scales_1.4.0        pwalign_1.6.0       rmarkdown_2.31     `\
`#> [52] XVector_0.50.0      igraph_2.3.1        otel_0.2.0         `\
`#> [55] ragg_1.5.2          evaluate_1.0.5      knitr_1.51         `\
`#> [58] IRanges_2.44.0      viridisLite_0.4.3   mgcv_1.9-4         `\
`#> [61] rlang_1.3.0         glue_1.8.1          BiocManager_1.30.27`\
`#> [64] BiocGenerics_0.56.0 jsonlite_2.0.0      R6_2.6.1           `\
`#> [67] systemfonts_1.3.2   fs_2.1.0`
