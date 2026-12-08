# Case study

This page runs the `embedome` workflow on a published metaproteome: beta
diversity with
[`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md),
catalog quality control, homology-verified protein bins, and bin-level
differential abundance with `limma` (`limma-voom` for spectral counts)
([Law et al. 2014](#ref-law2014voom); [Ritchie et al.
2015](#ref-ritchie2015limma)).

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`embedome`](https://yixuan39.github.io/embedome/)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`ggplot2`](https://ggplot2.tidyverse.org)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`patchwork`](https://patchwork.data-imaginist.com)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`vegan`](https://vegandevs.github.io/vegan/)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`limma`](https://bioinf.wehi.edu.au/limma/)`)`

## Study and data

Blakeley-Ruiz *et al.* ([Blakeley-Ruiz et al.
2025](#ref-blakeleyruiz2025diet)) fed twelve mice (four cages of three;
males in C1/C3 and females in C2/C4 from two rooms with distinct
starting microbiomes) a series of defined diets for one week each and
measured faecal metaproteomes by spectral counting (PRIDE PXD041586).
Microbial genes were dereplicated at 90% identity and every reported
protein carries at least one unique peptide, so relatedness beyond
accession identity is largely remote homology.

- **Beta diversity** compares the six dietary protein sources (soy,
  casein, rice, yeast, pea and egg) across all post-baseline samples.
- **Protein bins and differential abundance** compare **20% yeast
  (Yeast) against 20% casein (Casein)** in the 11 mice sampled on both.

**Data.**
[`curated/diet_series.rds`](https://github.com/Yixuan39/embedome/raw/gh-pages/curated/diet_series.rds)
(built by `data-raw/diet_series.R` from Supplementary Data Sets 1 and 6
with
[`embed_proteins()`](https://yixuan39.github.io/embedome/reference/embed_proteins.md)).

\
`d`` ``<-`` `[`readRDS`](https://rdrr.io/r/base/readRDS.html)`(`[`file.path`](https://rdrr.io/r/base/file.path.html)`(``"curated"``, ``"diet_series.rds"``)``)`\
`proteins`` ``<-`` ``d``$``proteins`\
`counts``   ``<-`` ``d``$``counts`\
`samples``  ``<-`` ``d``$``samples`\
`ann``      ``<-`` ``d``$``annotation`\
[`c`](https://rdrr.io/r/base/c.html)`(``samples ``=`` `[`nrow`](https://rdrr.io/r/base/nrow.html)`(``counts``)``, proteins ``=`` `[`ncol`](https://rdrr.io/r/base/nrow.html)`(``counts``)``)`\
`#>  samples proteins `\
`#>      111    29679`

## Beta diversity across protein sources

Excluding the `T0` chow baseline leaves 99 samples across six dietary
protein sources (soy, casein, rice, yeast, pea, egg) at 20% or 40%
dietary protein:

\
`md`` ``<-`` `[`droplevels`](https://rdrr.io/r/base/droplevels.html)`(`[`subset`](https://rdrr.io/r/base/subset.html)`(``samples``, ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``protein_source``)``)``)`\
`cts_beta`` ``<-`` ``counts``[`[`rownames`](https://rdrr.io/r/base/colnames.html)`(``md``)``, ``]`\
`cts_beta`` ``<-`` ``cts_beta``[``, `[`colSums`](https://rdrr.io/r/base/colSums.html)`(``cts_beta``)`` ``>`` ``0``]`\
\
`D`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
``     `Bray-Curtis (protein)`  ```=`` `[`vegdist`](https://vegandevs.github.io/vegan/reference/vegdist.html)`(``cts_beta`` ``/`` `[`rowSums`](https://rdrr.io/r/base/colSums.html)`(``cts_beta``)``, ``"bray"``)``,`\
`    MMD ``=`` `[`sample_mmd`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)`(``cts_beta``, ``proteins``)`\
`)`

PERMANOVA ([Anderson 2001](#ref-anderson2001permanova)) tests dietary
protein source (`protein_source`) after dose, starting-microbiome cage
and feeding week, and PERMDISP ([Anderson
2006](#ref-anderson2006permdisp)) checks dispersion homogeneity across
diets (999 within-mouse permutations):

\
`perm`` ``<-`` ``permute``::`[`how`](https://rdrr.io/pkg/permute/man/how.html)`(``blocks ``=`` ``md``$``subject``, nperm ``=`` ``999``)`\
`beta_tab`` ``<-`` `[`t`](https://rdrr.io/r/base/t.html)`(`[`vapply`](https://rdrr.io/r/base/lapply.html)`(``D``, ``function``(``Dk``)`` ``{`\
`    `[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`\
`    ``ad`` ``<-`` `[`as.data.frame`](https://rdrr.io/r/base/as.data.frame.html)`(`[`adonis2`](https://vegandevs.github.io/vegan/reference/adonis.html)`(``Dk`` ``~`` ``dose`` ``+`` ``cage`` ``+`` ``week`` ``+`` ``protein_source``,`\
`        data ``=`` ``md``, by ``=`` ``"terms"``, permutations ``=`` ``perm``)``)`\
`    `[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`\
`    ``pd`` ``<-`` `[`permutest`](https://vegandevs.github.io/vegan/reference/anova.cca.html)`(`[`betadisper`](https://vegandevs.github.io/vegan/reference/betadisper.html)`(``Dk``, ``md``$``protein_source``)``,`\
`        permutations ``=`` ``perm``)``$``tab``[``1``, ``"Pr(>F)"``]`\
`    `[`c`](https://rdrr.io/r/base/c.html)`(``` `Diet R2`  ```=`` ``ad``[``"protein_source"``, ``"R2"``]``,`\
``       `Diet F`   ```=`` ``ad``[``"protein_source"``, ``"F"``]``,`\
``       `Diet p`   ```=`` ``ad``[``"protein_source"``, ``"Pr(>F)"``]``,`\
``       `Cage R2`  ```=`` ``ad``[``"cage"``, ``"R2"``]``,`\
``       `PERMDISP p`  ```=`` ``pd``)`\
`}``, `[`numeric`](https://rdrr.io/r/base/numeric.html)`(``5``)``)``)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(``beta_tab``, digits ``=`` ``3``)`

|                       | Diet R2 | Diet F | Diet p | Cage R2 | PERMDISP p |
|:----------------------|--------:|-------:|-------:|--------:|-----------:|
| Bray-Curtis (protein) |   0.267 |  9.885 |  0.001 |   0.203 |      0.001 |
| MMD                   |   0.374 | 14.543 |  0.001 |   0.101 |      0.347 |

\
`(`[`plot_pcoa`](https://yixuan39.github.io/embedome/reference/plot_pcoa.md)`(``D``[[``"Bray-Curtis (protein)"``]``]``, color ``=`` ``md``$``protein_source``, shape ``=`` ``md``$``cage``)`` ``+`\
`    `[`ggtitle`](https://ggplot2.tidyverse.org/reference/labs.html)`(``"Bray-Curtis (protein)"``)``)`` ``+`\
`(`[`plot_pcoa`](https://yixuan39.github.io/embedome/reference/plot_pcoa.md)`(``D``$``MMD``, color ``=`` ``md``$``protein_source``, shape ``=`` ``md``$``cage``)`` ``+`\
`    `[`ggtitle`](https://ggplot2.tidyverse.org/reference/labs.html)`(``"MMD"``)``)`` ``+`\
`    `[`plot_layout`](https://patchwork.data-imaginist.com/reference/plot_layout.html)`(``guides ``=`` ``"collect"``)`

![PCoA under protein-level Bray-Curtis and MMD, coloured by diet and
shaped by cage](case_study_files/figure-html/pcoa-1.png)

MMD assigns substantially more variation to dietary protein source
(`Diet R² =` 0.374 vs 0.267), cuts starting-microbiome `Cage R²` from
0.203 to 0.101, and maintains homogeneous within-diet spread
(`PERMDISP p =` 0.347 vs 0.001): starting microbiomes carry distinct
strain/species homologs of the same functional families, which
Bray-Curtis treats as unrelated and MMD recognises as close. Note that
MMD’s PCoA coordinates (`~ ±0.03`) are numerically smaller than
Bray-Curtis (`~ ±0.4`) because MMD measures Euclidean distances between
kernel mean embeddings \lVert \mu_P - \mu_Q \rVert\_{\mathcal{H}}
averaged over thousands of proteins sharing the core bacterial fold
repertoire, whereas PCoA variance shares and PERMANOVA R^2, F, and p are
invariant to distance scale.

## Yeast vs Casein: catalog QC and protein bins

Subsetting to the 11 mice sampled on both 20% casein and 20% yeast:

\
`yc`` ``<-`` ``samples``$``diet`` `[`%in%`](https://rdrr.io/r/base/match.html)` `[`c`](https://rdrr.io/r/base/c.html)`(``"20CAS"``, ``"20YST"``)`\
`yc`` ``<-`` ``yc`` ``&`` ``samples``$``subject`` `[`%in%`](https://rdrr.io/r/base/match.html)` `[`names`](https://rdrr.io/r/base/names.html)`(`[`which`](https://rdrr.io/r/base/which.html)`(`[`table`](https://rdrr.io/r/base/table.html)`(``samples``$``subject``[``yc``]``)`` ``==`` ``2``)``)`\
`samples_yc`` ``<-`` `[`droplevels`](https://rdrr.io/r/base/droplevels.html)`(``samples``[``yc``, ``]``)`\
`samples_yc``$``diet`` ``<-`` `[`factor`](https://rdrr.io/r/base/factor.html)`(`[`ifelse`](https://rdrr.io/r/base/ifelse.html)`(``samples_yc``$``diet`` ``==`` ``"20YST"``, ``"Yeast"``, ``"Casein"``)``,`\
`    `[`c`](https://rdrr.io/r/base/c.html)`(``"Casein"``, ``"Yeast"``)``)`\
\
`counts_yc`` ``<-`` ``counts``[``yc``, ``]`\
`counts_yc`` ``<-`` ``counts_yc``[``, `[`colSums`](https://rdrr.io/r/base/colSums.html)`(``counts_yc``)`` ``>`` ``0``]`\
`proteins_yc`` ``<-`` ``proteins``[`[`colnames`](https://rdrr.io/r/base/colnames.html)`(``counts_yc``)``]`\
`ann_yc`` ``<-`` ``ann``[`[`colnames`](https://rdrr.io/r/base/colnames.html)`(``counts_yc``)``, ``]`\
[`c`](https://rdrr.io/r/base/c.html)`(``samples ``=`` `[`nrow`](https://rdrr.io/r/base/nrow.html)`(``counts_yc``)``, proteins ``=`` `[`ncol`](https://rdrr.io/r/base/nrow.html)`(``counts_yc``)``)`\
`#>  samples proteins `\
`#>       22    11043`

[`plot_tsne()`](https://yixuan39.github.io/embedome/reference/plot_tsne.md)
maps the protein representations coloured by broad function, and
[`plot_embedding_qc()`](https://yixuan39.github.io/embedome/reference/plot_embedding_qc.md)
checks each protein’s nearest-neighbour similarity against the
`min_sim = 0.5` fold boundary by KO status:

\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`\
[`plot_tsne`](https://yixuan39.github.io/embedome/reference/plot_tsne.md)`(``proteins_yc``, color ``=`` `[`setNames`](https://rdrr.io/r/stats/setNames.html)`(``ann_yc``$``broad_function``, ``ann_yc``$``protein``)``)`

![t-SNE and nearest-neighbour QC of Yeast-Casein
metaproteome](case_study_files/figure-html/qc-plots-1.png)

\
\
`ko_status`` ``<-`` `[`setNames`](https://rdrr.io/r/stats/setNames.html)`(`[`ifelse`](https://rdrr.io/r/base/ifelse.html)`(`[`is.na`](https://rdrr.io/r/base/NA.html)`(``ann_yc``$``ko``)``, ``"no KO"``, ``"KO assigned"``)``,`\
`    ``ann_yc``$``protein``)`\
[`plot_embedding_qc`](https://yixuan39.github.io/embedome/reference/plot_embedding_qc.md)`(``proteins_yc``, min_sim ``=`` ``0.5``, group ``=`` ``ko_status``)`

![t-SNE and nearest-neighbour QC of Yeast-Casein
metaproteome](case_study_files/figure-html/qc-plots-2.png)

[`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md)
builds the sparse alignment-verified SNN graph (`k_snn = 20L` caps
topological-overlap neighbourhoods at each protein’s top-20 verified
neighbours so large superfamilies on this 11,043-protein catalog split
into orthologous subfamilies rather than multi-KO mega-bins, while
progressively aligning candidates in descending cosine order) and
[`bin_proteins()`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)
partitions it with Leiden:

\
`S`` ``<-`` `[`protein_similarity`](https://yixuan39.github.io/embedome/reference/protein_similarity.md)`(`\
`    ``proteins_yc``, k_snn ``=`` ``20L``,`\
`    BPPARAM ``=`` ``BiocParallel``::`[`MulticoreParam`](https://rdrr.io/pkg/BiocParallel/man/MulticoreParam-class.html)`(``BiocParallel``::`[`multicoreWorkers`](https://rdrr.io/pkg/BiocParallel/man/MulticoreParam-class.html)`(``)``)``,`\
`    progress ``=`` ``FALSE`\
`)`\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`\
`bins`` ``<-`` `[`bin_proteins`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)`(``S``)`\
`bins``$``graph`\
`#>          proteins             edges          isolated        components `\
`#>             11043             65345              1807              2629 `\
`#> largest_component `\
`#>              2425`\
`sizes`` ``<-`` `[`lengths`](https://rdrr.io/r/base/lengths.html)`(``bins``$``clusters``)`\
[`table`](https://rdrr.io/r/base/table.html)`(`[`cut`](https://rdrr.io/r/base/cut.html)`(``sizes``, `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``1``, ``2``, ``5``, ``10``, ``50``, ``Inf``)``,`\
`    labels ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"1"``, ``"2"``, ``"3-5"``, ``"6-10"``, ``"11-50"``, ``">50"``)``)``)`\
`#> `\
`#>     1     2   3-5  6-10 11-50   >50 `\
`#>  1877   334   338   208   236    10`

## Differential abundance with `limma` (`limma-voom`)

Because this study quantifies proteins by discrete spectral counting,
[`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md)
sums raw PSM counts within each bin and
[`limma::voom()`](https://rdrr.io/pkg/limma/man/voom.html) +
[`limma::eBayes()`](https://rdrr.io/pkg/limma/man/ebayes.html) ([Law et
al. 2014](#ref-law2014voom); [Ritchie et al.
2015](#ref-ritchie2015limma)) retain zeros with count-based precision
weights (for continuous LFQ or DIA precursor intensities, sum linear
intensities with
[`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md),
normalise sample scales, set `0` to `NA`, and apply
`limma::eBayes(..., trend = TRUE)` on `log2` intensities; see [Get
started](https://yixuan39.github.io/embedome/articles/embedome.md)).
Using full-table library sizes (`rowSums(bin_counts)`), we test bins
present in \ge 10\\ of samples with a paired model (`~ subject + diet`):

\
`bin_counts`` ``<-`` `[`bin_glom`](https://yixuan39.github.io/embedome/reference/bin_glom.md)`(``counts_yc``, ``bins``)`\
`lib_sizes`` ``<-`` `[`rowSums`](https://rdrr.io/r/base/colSums.html)`(``bin_counts``)`\
`seen`` ``<-`` `[`colMeans`](https://rdrr.io/r/base/colSums.html)`(``bin_counts`` ``>`` ``0``)`` ``>=`` ``0.1`\
`design`` ``<-`` `[`model.matrix`](https://rdrr.io/r/stats/model.matrix.html)`(``~`` ``subject`` ``+`` ``diet``, data ``=`` ``samples_yc``)`\
\
`v`` ``<-`` `[`voom`](https://rdrr.io/pkg/limma/man/voom.html)`(`[`t`](https://rdrr.io/r/base/t.html)`(``bin_counts``[``, ``seen``]``)``, ``design``, lib.size ``=`` ``lib_sizes``, plot ``=`` ``FALSE``)`\
`tt`` ``<-`` `[`topTable`](https://rdrr.io/pkg/limma/man/toptable.html)`(`[`eBayes`](https://rdrr.io/pkg/limma/man/ebayes.html)`(`[`lmFit`](https://rdrr.io/pkg/limma/man/lmFit.html)`(``v``, ``design``)``)``, coef ``=`` ``"dietYeast"``,`\
`    number ``=`` ``Inf``, sort.by ``=`` ``"none"``)`\
`res`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``LFC ``=`` ``tt``$``logFC``, AveExpr ``=`` ``tt``$``AveExpr``,`\
`    p ``=`` ``tt``$``P.Value``, q ``=`` ``tt``$``adj.P.Val``, row.names ``=`` `[`rownames`](https://rdrr.io/r/base/colnames.html)`(``tt``)``)`\
[`c`](https://rdrr.io/r/base/c.html)`(``tested ``=`` `[`nrow`](https://rdrr.io/r/base/nrow.html)`(``res``)``,`\
`  up_yeast ``=`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``res``$``q`` ``<`` ``0.05`` ``&`` ``res``$``LFC`` ``>`` ``0``)``,`\
`  up_casein ``=`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``res``$``q`` ``<`` ``0.05`` ``&`` ``res``$``LFC`` ``<`` ``0``)``)`\
`#>    tested  up_yeast up_casein `\
`#>      1412       272       691`

\
[`ggplot`](https://ggplot2.tidyverse.org/reference/ggplot.html)`(``res``[`[`order`](https://rdrr.io/r/base/order.html)`(``res``$``q`` ``<`` ``0.05``)``, ``]``, `[`aes`](https://ggplot2.tidyverse.org/reference/aes.html)`(``AveExpr``, ``LFC``, colour ``=`` ``q`` ``<`` ``0.05``)``)`` ``+`\
`    `[`geom_point`](https://ggplot2.tidyverse.org/reference/geom_point.html)`(``size ``=`` ``0.8``)`` ``+`\
`    `[`scale_colour_manual`](https://ggplot2.tidyverse.org/reference/scale_manual.html)`(``values ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``` `FALSE`  ```=`` ``"grey75"``` , `TRUE`  ```=`` ``"black"``)``)`` ``+`\
`    `[`labs`](https://ggplot2.tidyverse.org/reference/labs.html)`(``x ``=`` ``"Average log2-CPM"``, y ``=`` ``"log2 fold change (Yeast vs Casein)"``,`\
`        colour ``=`` ``"q < 0.05"``)`` ``+`\
`    `[`theme_minimal`](https://ggplot2.tidyverse.org/reference/ggtheme.html)`(``)`

![MA plot of bin-level differential abundance, Yeast vs
Casein](case_study_files/figure-html/ma-plot-1.png)

Show code

\
`summarise_labels`` ``<-`` ``function``(``v``)`` ``{`\
`    ``n`` ``<-`` `[`length`](https://rdrr.io/r/base/length.html)`(``v``)`\
`    ``v`` ``<-`` ``v``[``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``v``)``]`\
`    ``if`` ``(``!`[`length`](https://rdrr.io/r/base/length.html)`(``v``)``)`` `[`return`](https://rdrr.io/r/base/function.html)`(``"-"``)`\
`    ``tab`` ``<-`` `[`sort`](https://rdrr.io/r/base/sort.html)`(`[`table`](https://rdrr.io/r/base/table.html)`(``v``)``, decreasing ``=`` ``TRUE``)`\
`    ``top`` ``<-`` `[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"%s (%d/%d)"``, `[`strtrim`](https://rdrr.io/r/base/strtrim.html)`(`[`names`](https://rdrr.io/r/base/names.html)`(``tab``)``[``1``]``, ``40``)``, ``tab``[[``1``]``]``, ``n``)`\
`    ``if`` ``(`[`length`](https://rdrr.io/r/base/length.html)`(``tab``)`` ``==`` ``1L``)`` ``top`` ``else`` `[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"mixed, %d: %s"``, `[`length`](https://rdrr.io/r/base/length.html)`(``tab``)``, ``top``)`\
`}`\
`bin_table`` ``<-`` ``function``(``ids``)`` ``{`\
`    `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`\
`        bin ``=`` ``ids``, proteins ``=`` ``sizes``[``ids``]``,`\
`        taxon ``=`` `[`vapply`](https://rdrr.io/r/base/lapply.html)`(``bins``$``clusters``[``ids``]``,`\
`            ``function``(``m``)`` ``summarise_labels``(``ann_yc``[``m``, ``"taxon"``]``)``, ``""``)``,`\
``         `function`  ```=`` `[`vapply`](https://rdrr.io/r/base/lapply.html)`(``bins``$``clusters``[``ids``]``,`\
`            ``function``(``m``)`` ``summarise_labels``(``ann_yc``[``m``, ``"consensus_annotation"``]``)``, ``""``)``,`\
`        KO ``=`` `[`vapply`](https://rdrr.io/r/base/lapply.html)`(``bins``$``clusters``[``ids``]``,`\
`            ``function``(``m``)`` ``summarise_labels``(``ann_yc``[``m``, ``"ko"``]``)``, ``""``)``,`\
`        LFC ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(``res``[``ids``, ``"LFC"``]``, ``2``)``,`\
`        q ``=`` `[`formatC`](https://rdrr.io/r/base/formatc.html)`(``res``[``ids``, ``"q"``]``, format ``=`` ``"e"``, digits ``=`` ``1``)``,`\
`        check.names ``=`` ``FALSE``, row.names ``=`` ``NULL`\
`    ``)`\
`}`\
`sig`` ``<-`` `[`rownames`](https://rdrr.io/r/base/colnames.html)`(``res``)``[``res``$``q`` ``<`` ``0.05``]`\
`sig`` ``<-`` ``sig``[`[`order`](https://rdrr.io/r/base/order.html)`(``res``[``sig``, ``"p"``]``)``]`\
`up_yeast`` ``<-`` ``sig``[``res``[``sig``, ``"LFC"``]`` ``>`` ``0``]`\
`up_casein`` ``<-`` ``sig``[``res``[``sig``, ``"LFC"``]`` ``<`` ``0``]`\
`gh92`` ``<-`` `[`names`](https://rdrr.io/r/base/names.html)`(`[`which.max`](https://rdrr.io/r/base/which.min.html)`(`[`table`](https://rdrr.io/r/base/table.html)`(``bins``$``membership``[`[`grepl`](https://rdrr.io/r/base/grep.html)`(``"GH92"``, ``ann_yc``$``cazy``)``]``)``)``)`

Top bins enriched on **yeast** and on **casein**:

Show code

\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(``bin_table``(`[`head`](https://rdrr.io/r/utils/head.html)`(``up_yeast``, ``8``)``)``, caption ``=`` ``"Higher on Yeast"``)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(``bin_table``(`[`head`](https://rdrr.io/r/utils/head.html)`(``up_casein``, ``8``)``)``, caption ``=`` ``"Higher on Casein"``)`

| bin | proteins | taxon | function | KO | LFC | q |
|:---|---:|:---|:---|:---|---:|:---|
| bin222 | 12 | mixed, 2: Bacteroides thetaiotaomicron (11/12) | GH92 family glycosyl hydrolase (12/12) | \- | 8.37 | 7.4e-19 |
| bin2259 | 1 | Bacteroides thetaiotaomicron (1/1) | glucosylceramidase 1 (1/1) | K01201 (1/1) | 5.85 | 4.8e-15 |
| bin786 | 3 | Bacteroides thetaiotaomicron (3/3) | \- | K12035 (2/3) | 6.39 | 5.6e-15 |
| bin2236 | 1 | Bacteroides thetaiotaomicron (1/1) | \- | \- | 6.37 | 6.4e-15 |
| bin2256 | 1 | Bacteroides thetaiotaomicron (1/1) | \- | \- | 5.53 | 2.8e-14 |
| bin2257 | 1 | Bacteroides thetaiotaomicron (1/1) | Catalyzes the attachment of valine to tR (1/1) | \- | 5.66 | 3.3e-14 |
| bin2292 | 1 | Bacteroides thetaiotaomicron (1/1) | \- | \- | 4.91 | 2.5e-13 |
| bin2260 | 1 | Bacteroides thetaiotaomicron (1/1) | \- | \- | 5.19 | 5.5e-13 |

Higher on Yeast {.table}

| bin | proteins | taxon | function | KO | LFC | q |
|:---|---:|:---|:---|:---|---:|:---|
| bin8 | 56 | mixed, 18: Acetatifactor sp. AB79-3 (6/56) | mixed, 4: Carbohydrate ABC transporter substrate-b (29/56) | mixed, 4: K17318 (42/56) | -7.17 | 1.6e-14 |
| bin281 | 10 | mixed, 5: Acetatifactor sp. AB82-1 (2/10) | \- | K19630 (1/10) | -6.58 | 1.9e-14 |
| bin1884 | 1 | Romboutsia ilealis (1/1) | \- | \- | -6.59 | 1.1e-13 |
| bin349 | 7 | mixed, 5: UBA866 sp. AB38-1 (2/7) | Glycosyl hydrolase GH43 (1/7) | mixed, 2: K11244 (1/7) | -5.94 | 5.5e-13 |
| bin1863 | 1 | Romboutsia ilealis (1/1) | \- | \- | -6.37 | 1.2e-12 |
| bin434 | 6 | mixed, 4: Alistipes sp002428825 (2/6) | Glycoside hydrolase GH76 (1/6) | K21571 (6/6) | -4.88 | 7.6e-11 |
| bin42 | 33 | mixed, 27: 1XD8-76 sp. AB75-1 (2/33) | mixed, 5: Diacetylchitobiose binding protein NgcE (17/33) | mixed, 6: K10200 (16/33) | -6.73 | 1.1e-10 |
| bin289 | 9 | mixed, 4: Dorea sp. AB105-1 (1/9) | mixed, 3: D-proline reductase (5/9) | mixed, 2: K10793 (5/9) | -5.49 | 2.3e-10 |

Higher on Casein {.table}

bin222 (ranked \#1 on Yeast) groups 12 GH92 \alpha-mannosidases
responding to yeast cell-wall mannan ([Blakeley-Ruiz et al.
2025](#ref-blakeleyruiz2025diet)), none carrying a KO assignment.
Because `proteins_yc` is an `AAStringSet` named by protein ID, a bin’s
medoid representative sequence or full member sequences can be extracted
directly from `bins$representatives` and `bins$clusters` (for example,
to export to FASTA with
[`Biostrings::writeXStringSet()`](https://rdrr.io/pkg/Biostrings/man/XStringSet-io.html)):

\
`proteins_yc``[``bins``$``representatives``[``gh92``]``]`\
`#> AAStringSet object of length 1:`\
`#>     width seq                                               names               `\
`#> [1]   763 ``M``KK``LALLA``F``T``L``F``S``A``W``N``M``D``A``K``T``I``T``...``N``E``Q``R``G``T``K``E``T``D``F``P``Y``S``F``SN``E``F``KKKK`` BT_AB5-1_Cage1_bi...`

## Inspecting bin structure

[`plot_bin_similarity()`](https://yixuan39.github.io/embedome/reference/plot_bin_similarity.md)
combines the pairwise edge heatmap with the average-linkage dendrogram
above it (marking missing edges in light grey) so tightly connected
families, peripheral outliers, or merged sub-clades are immediately
visible:

\
`pick`` ``<-`` ``function``(``ids``)`` ``ids``[``sizes``[``ids``]`` ``>=`` ``4`` ``&`` ``sizes``[``ids``]`` ``<=`` ``20``]``[``1``]`\
`shown`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``Yeast ``=`` ``pick``(``up_yeast``)``, Casein ``=`` ``pick``(``up_casein``)``)`\
[`plot_bin_similarity`](https://yixuan39.github.io/embedome/reference/plot_bin_similarity.md)`(``bins``, ``shown``[[``"Yeast"``]``]``, ``S``)`

![Pairwise similarity and dendrogram in top Yeast and Casein
bins](case_study_files/figure-html/bin-plots-1.png)

\
[`plot_bin_similarity`](https://yixuan39.github.io/embedome/reference/plot_bin_similarity.md)`(``bins``, ``shown``[[``"Casein"``]``]``, ``S``)`

![Pairwise similarity and dendrogram in top Yeast and Casein
bins](case_study_files/figure-html/bin-plots-2.png)

Show code

\
[`sessionInfo`](https://rdrr.io/r/utils/sessionInfo.html)`(``)`

    #> R version 4.5.2 (2025-10-31)
    #> Platform: aarch64-apple-darwin20
    #> Running under: macOS 27.2.1
    #> 
    #> Matrix products: default
    #> BLAS:   /System/Library/Frameworks/Accelerate.framework/Versions/A/Frameworks/vecLib.framework/Versions/A/libBLAS.dylib 
    #> LAPACK: /Library/Frameworks/R.framework/Versions/4.5-arm64/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1
    #> 
    #> locale:
    #> [1] C.UTF-8/C.UTF-8/C.UTF-8/C/C.UTF-8/C.UTF-8
    #> 
    #> time zone: America/New_York
    #> tzcode source: internal
    #> 
    #> attached base packages:
    #> [1] stats     graphics  grDevices utils     datasets  methods   base     
    #> 
    #> other attached packages:
    #> [1] limma_3.66.0    vegan_2.7-5     permute_0.9-10  patchwork_1.3.2
    #> [5] ggplot2_4.0.3   embedome_0.99.0
    #> 
    #> loaded via a namespace (and not attached):
    #>  [1] sass_0.4.10         generics_0.1.4      lattice_0.22-9     
    #>  [4] digest_0.6.39       magrittr_2.0.5      evaluate_1.0.5     
    #>  [7] grid_4.5.2          RColorBrewer_1.1-3  fastmap_1.2.0      
    #> [10] jsonlite_2.0.0      Matrix_1.7-5        mgcv_1.9-4         
    #> [13] viridisLite_0.4.3   scales_1.4.0        Biostrings_2.78.0  
    #> [16] codetools_0.2-20    textshaping_1.0.5   jquerylib_0.1.4    
    #> [19] cli_3.6.6           rlang_1.3.0         crayon_1.5.3       
    #> [22] XVector_0.50.0      splines_4.5.2       withr_3.0.3        
    #> [25] cachem_1.1.0        yaml_2.3.12         otel_0.2.0         
    #> [28] Rtsne_0.17          parallel_4.5.2      tools_4.5.2        
    #> [31] BiocParallel_1.44.0 dplyr_1.2.1         BiocGenerics_0.56.0
    #> [34] vctrs_0.7.3         R6_2.6.1            stats4_4.5.2       
    #> [37] lifecycle_1.0.5     Seqinfo_1.0.0       S4Vectors_0.48.1   
    #> [40] fs_2.1.0            htmlwidgets_1.6.4   IRanges_2.44.0     
    #> [43] MASS_7.3-65         cluster_2.1.8.2     ragg_1.5.2         
    #> [46] pkgconfig_2.0.3     desc_1.4.3          pkgdown_2.2.0      
    #> [49] bslib_0.11.0        pillar_1.11.1       gtable_0.3.6       
    #> [52] Rcpp_1.1.2          glue_1.8.1          statmod_1.5.2      
    #> [55] systemfonts_1.3.2   xfun_0.58           tibble_3.3.1       
    #> [58] tidyselect_1.2.1    knitr_1.51          farver_2.1.2       
    #> [61] igraph_2.3.1        nlme_3.1-169        htmltools_0.5.9    
    #> [64] labeling_0.4.3      rmarkdown_2.31      compiler_4.5.2     
    #> [67] S7_0.2.2

## References

Anderson, Marti J. 2001. “A New Method for Non-Parametric Multivariate
Analysis of Variance.” *Austral Ecology* 26 (1): 32–46.
<https://doi.org/10.1111/j.1442-9993.2001.01070.pp.x>.

Anderson, Marti J. 2006. “Distance-Based Tests for Homogeneity of
Multivariate Dispersions.” *Biometrics* 62 (1): 245–53.
<https://doi.org/10.1111/j.1541-0420.2005.00440.x>.

Blakeley-Ruiz, J. Alfredo, Alexandria Bartlett, Arthur S. McMillan, et
al. 2025. “Dietary Protein Source Alters Gut Microbiota Composition and
Function.” *The ISME Journal* 19 (1): wraf048.
<https://doi.org/10.1093/ismejo/wraf048>.

Law, Charity W., Yunshun Chen, Wei Shi, and Gordon K. Smyth. 2014.
“Voom: Precision Weights Unlock Linear Model Analysis Tools for RNA-seq
Read Counts.” *Genome Biology* 15 (2): R29.
<https://doi.org/10.1186/gb-2014-15-2-r29>.

Ritchie, Matthew E., Belinda Phipson, Di Wu, et al. 2015. “limma Powers
Differential Expression Analyses for RNA-sequencing and Microarray
Studies.” *Nucleic Acids Research* 43 (7): e47.
<https://doi.org/10.1093/nar/gkv007>.
