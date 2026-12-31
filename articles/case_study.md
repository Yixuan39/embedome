# Case study

This page runs the `embedome` workflow end-to-end on a published
longitudinal metaproteome stored as a Bioconductor
`SummarizedExperiment`: sample-level comparison (beta diversity) with
[`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md),
catalog quality control with
[`plot_tsne()`](https://yixuan39.github.io/embedome/reference/plot_tsne.md)
and
[`plot_embedding_qc()`](https://yixuan39.github.io/embedome/reference/plot_embedding_qc.md),
three-gate homology-verified protein bins with
[`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md)
and
[`bin_proteins()`](https://yixuan39.github.io/embedome/reference/bin_proteins.md),
and bin-level differential abundance with
[`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md)
and `limma` (`limma-voom` for spectral counts) ([Law et al.
2014](#ref-law2014voom); [Ritchie et al. 2015](#ref-ritchie2015limma)).

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`embedome`](https://yixuan39.github.io/embedome/)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`SummarizedExperiment`](https://bioconductor.org/packages/SummarizedExperiment)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`Biostrings`](https://bioconductor.org/packages/Biostrings)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`ggplot2`](https://ggplot2.tidyverse.org)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`patchwork`](https://patchwork.data-imaginist.com)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`vegan`](https://vegandevs.github.io/vegan/)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`limma`](https://bioinf.wehi.edu.au/limma/)`)`

## Study and data

Blakeley-Ruiz *et al.* ([Blakeley-Ruiz et al.
2025](#ref-blakeleyruiz2025diet)) fed twelve mice (four cages of three;
males in C1/C3 and females in C2/C4 from two rooms with distinct
starting microbiomes) a sequential series of defined diets for one week
each and measured faecal metaproteomes by MS2 spectral counting (PRIDE
`PXD041586`). Microbial genes were dereplicated at 90% identity and
every reported protein carries at least one unique peptide, so
relatedness beyond accession identity is largely remote homology.

- **Sample-level comparison** compares the six dietary protein sources
  (soy, casein, rice, yeast, pea, and egg) across all 99 post-baseline
  samples.
- **Protein bins and differential abundance** compare **20% yeast
  (`20YST`) against 20% casein (`20CAS`)** in the 11 mice sampled on
  both dose-matched diets.

**Data.**
[`curated/diet_series.rds`](https://github.com/Yixuan39/embedome/raw/gh-pages/curated/diet_series.rds)
(built by `data-raw/diet_series.R` from Supplementary Data Sets 1 and 6
with `embed_proteins(se, model = "tmvec2")` ([Keluskar et al.
2026](#ref-keluskar2026tmvec2))).

\
`se`` ``<-`` `[`readRDS`](https://rdrr.io/r/base/readRDS.html)`(`[`file.path`](https://rdrr.io/r/base/file.path.html)`(``"curated"``, ``"diet_series.rds"``)``)`\
`se`\
`#> class: SummarizedExperiment `\
`#> dim: 29678 111 `\
`#> metadata(15): study pride ... embedome_version built`\
`#> assays(1): counts`\
`#> rownames(29678): AB100-1_Cage2_bin.96_00026 AB100-1_Cage2_bin.96_00051`\
`#>   ... Unbin_Cage4_ELBOCLKF_99893 Unbin_Cage4_ELBOCLKF_99948`\
`#> rowData names(17): protein sequence ... has_gh92 embedding`\
`#> colnames(111): C1_1_T0 C1_2_T0 ... C4_2_CTL C4_3_CTL`\
`#> colData names(12): sample mouse_id ... sex is_paired_20yc`\
[`c`](https://rdrr.io/r/base/c.html)`(`\
`    samples ``=`` `[`ncol`](https://rdrr.io/pkg/BiocGenerics/man/nrow.html)`(``se``)``,`\
`    proteins ``=`` `[`nrow`](https://rdrr.io/pkg/BiocGenerics/man/nrow.html)`(``se``)``,`\
`    pct_without_ko ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(``100`` ``*`` `[`mean`](https://rdrr.io/pkg/BiocGenerics/man/mean.html)`(`[`is.na`](https://rdrr.io/r/base/NA.html)`(`[`rowData`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)`(``se``)``$``ko``)``)``, ``1``)`\
`)`\
`#>        samples       proteins pct_without_ko `\
`#>          111.0        29678.0           23.5`

## Sample-level comparison across protein sources

Excluding the `T0` chow baseline leaves 99 post-baseline samples across
six dietary protein sources (soy, casein, rice, yeast, pea, egg) at 20%
or 40% dietary protein:

\
`se_post`` ``<-`` ``se``[``, ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``se``$``protein_source``)``]`\
`se_post`` ``<-`` ``se_post``[`[`rowSums`](https://rdrr.io/pkg/MatrixGenerics/man/rowSums.html)`(`[`assay`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)`(``se_post``, ``"counts"``)``)`` ``>`` ``0``, ``]`\
`md`` ``<-`` `[`droplevels`](https://rdrr.io/r/base/droplevels.html)`(`[`as.data.frame`](https://rdrr.io/pkg/BiocGenerics/man/as.data.frame.html)`(`[`colData`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)`(``se_post``)``)``)`\
`cts_beta`` ``<-`` `[`t`](https://rdrr.io/pkg/BiocGenerics/man/t.html)`(`[`assay`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)`(``se_post``, ``"counts"``)``)`\
\
`D`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
``     `Bray-Curtis (protein)`  ```=`` `[`vegdist`](https://rdrr.io/pkg/vegan/man/vegdist.html)`(``cts_beta`` ``/`` `[`rowSums`](https://rdrr.io/pkg/MatrixGenerics/man/rowSums.html)`(``cts_beta``)``, ``"bray"``)``,`\
`    MMD ``=`` `[`sample_mmd`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)`(``se_post``, assay.type ``=`` ``"counts"``)`\
`)`

Because all four cages traversed the one-week dietary phases
sequentially without crossover washout, dietary phase and sampling week
follow a sequential schedule; PERMANOVA ([Anderson
2001](#ref-anderson2001permanova)) therefore tests dietary protein
source (`protein_source`) after `dose`, starting-microbiome `cage`, and
linear `week` using 999 within-mouse permutations
(`blocks = md$subject`), while PERMDISP ([Anderson
2006](#ref-anderson2006permdisp)) checks dispersion homogeneity across
diets:

\
`perm`` ``<-`` ``permute``::`[`how`](https://rdrr.io/pkg/permute/man/how.html)`(``blocks ``=`` ``md``$``subject``, nperm ``=`` ``999``)`\
`beta_tab`` ``<-`` `[`t`](https://rdrr.io/pkg/BiocGenerics/man/t.html)`(`[`vapply`](https://rdrr.io/r/base/lapply.html)`(``D``, ``function``(``Dk``)`` ``{`\
`    `[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`\
`    ``ad`` ``<-`` `[`as.data.frame`](https://rdrr.io/pkg/BiocGenerics/man/as.data.frame.html)`(`[`adonis2`](https://rdrr.io/pkg/vegan/man/adonis.html)`(``Dk`` ``~`` ``dose`` ``+`` ``cage`` ``+`` ``week`` ``+`` ``protein_source``,`\
`        data ``=`` ``md``, by ``=`` ``"terms"``, permutations ``=`` ``perm``)``)`\
`    `[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`\
`    ``pd`` ``<-`` `[`permutest`](https://rdrr.io/pkg/vegan/man/anova.cca.html)`(`[`betadisper`](https://rdrr.io/pkg/vegan/man/betadisper.html)`(``Dk``, ``md``$``protein_source``)``,`\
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
| MMD                   |   0.374 | 14.547 |  0.001 |   0.101 |      0.347 |

\
`(`[`plot_pcoa`](https://yixuan39.github.io/embedome/reference/plot_pcoa.md)`(``D``[[``"Bray-Curtis (protein)"``]``]``, color ``=`` ``md``$``protein_source``, shape ``=`` ``md``$``cage``)`` ``+`\
`    `[`ggtitle`](https://rdrr.io/pkg/ggplot2/man/labs.html)`(``"Bray-Curtis (protein)"``)``)`` ``+`\
`(`[`plot_pcoa`](https://yixuan39.github.io/embedome/reference/plot_pcoa.md)`(``D``$``MMD``, color ``=`` ``md``$``protein_source``, shape ``=`` ``md``$``cage``)`` ``+`\
`    `[`ggtitle`](https://rdrr.io/pkg/ggplot2/man/labs.html)`(``"MMD (tmvec2)"``)``)`` ``+`\
`    `[`plot_layout`](https://rdrr.io/pkg/patchwork/man/plot_layout.html)`(``guides ``=`` ``"collect"``)`

![PCoA under protein-level Bray-Curtis and MMD, coloured by diet and
shaped by cage](case_study_files/figure-html/pcoa-1.png)

MMD assigns substantially more variation to dietary protein source
(`Diet R² =` 0.374 vs 0.267), compresses starting-microbiome `Cage R²`
from 0.203 to 0.101, and maintains homogeneous within-diet spread
(`PERMDISP p =` 0.347 vs 0.001): starting microbiomes carry distinct
strain and species homologs of shared functional families, which
protein-accession Bray-Curtis treats as orthogonal and
[`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)
recognises as structurally close. Note that MMD’s PCoA coordinates
(`~ ±0.03`) are numerically smaller than Bray-Curtis (`~ ±0.4`) because
MMD measures Euclidean distances between kernel mean embeddings \lVert
\mu_P - \mu_Q \rVert\_{\mathcal{H}} ([Gretton et al.
2012](#ref-gretton2012mmd); [Muandet et al. 2017](#ref-muandet2017kme))
averaged over thousands of proteins sharing the core bacterial fold
repertoire, whereas PCoA variance shares and PERMANOVA R^2, F, and p are
invariant to distance scale.

## Yeast vs Casein: catalog QC and protein bins

Subsetting directly on the `SummarizedExperiment` to the 11 mice sampled
on both dose-matched 20% casein (`20CAS`) and 20% yeast (`20YST`):

\
`se_yc`` ``<-`` ``se``[``, ``se``$``is_paired_20yc``]`\
`se_yc`` ``<-`` ``se_yc``[`[`rowSums`](https://rdrr.io/pkg/MatrixGenerics/man/rowSums.html)`(`[`assay`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)`(``se_yc``, ``"counts"``)``)`` ``>`` ``0``, ``]`\
`se_yc``$``diet`` ``<-`` `[`factor`](https://rdrr.io/r/base/factor.html)`(`\
`    `[`ifelse`](https://rdrr.io/r/base/ifelse.html)`(``se_yc``$``diet_token`` ``==`` ``"20YST"``, ``"Yeast"``, ``"Casein"``)``,`\
`    `[`c`](https://rdrr.io/r/base/c.html)`(``"Casein"``, ``"Yeast"``)`\
`)`\
`rd_yc`` ``<-`` `[`rowData`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)`(``se_yc``)`\
[`c`](https://rdrr.io/r/base/c.html)`(``samples ``=`` `[`ncol`](https://rdrr.io/pkg/BiocGenerics/man/nrow.html)`(``se_yc``)``, proteins ``=`` `[`nrow`](https://rdrr.io/pkg/BiocGenerics/man/nrow.html)`(``se_yc``)``)`\
`#>  samples proteins `\
`#>       22    11042`

[`plot_tsne()`](https://yixuan39.github.io/embedome/reference/plot_tsne.md)
maps the protein embeddings coloured by broad function, and
[`plot_embedding_qc()`](https://yixuan39.github.io/embedome/reference/plot_embedding_qc.md)
checks each protein’s nearest-neighbour TM-Vec 2 cosine similarity
against the `min_sim = 0.5` same-fold threshold ([Zhang and Skolnick
2004](#ref-zhang2004tmscore)) stratified by KEGG KO assignment
([Kanehisa and Goto 2000](#ref-kanehisa2000kegg)):

\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`\
[`plot_tsne`](https://yixuan39.github.io/embedome/reference/plot_tsne.md)`(``se_yc``, color ``=`` `[`setNames`](https://rdrr.io/r/stats/setNames.html)`(``rd_yc``$``broad_function``, `[`rownames`](https://rdrr.io/pkg/BiocGenerics/man/row_colnames.html)`(``se_yc``)``)``)`

![t-SNE and nearest-neighbour QC of Yeast-Casein
metaproteome](case_study_files/figure-html/qc-plots-1.png)

\
\
`ko_status`` ``<-`` `[`setNames`](https://rdrr.io/r/stats/setNames.html)`(`\
`    `[`ifelse`](https://rdrr.io/r/base/ifelse.html)`(`[`is.na`](https://rdrr.io/r/base/NA.html)`(``rd_yc``$``ko``)``, ``"no KO"``, ``"KO assigned"``)``,`\
`    `[`rownames`](https://rdrr.io/pkg/BiocGenerics/man/row_colnames.html)`(``se_yc``)`\
`)`\
[`plot_embedding_qc`](https://yixuan39.github.io/embedome/reference/plot_embedding_qc.md)`(``se_yc``, min_sim ``=`` ``0.5``, group ``=`` ``ko_status``)`

![t-SNE and nearest-neighbour QC of Yeast-Casein
metaproteome](case_study_files/figure-html/qc-plots-2.png)

[`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md)
applies three orthogonal biological gates — fold similarity
(`min_sim = 0.5`), composition-adjusted local-alignment homology
(`min_bitscore = 26`, SIMD Gotoh Smith-Waterman ([Smith and Waterman
1981](#ref-smith1981local)) with symmetric 41-residue sliding-window
compositional bias correction), and bidirectional domain coverage
(`min_coverage = 0.5`) — weighted by Szymkiewicz-Simpson topological
overlap ([Ravasz et al. 2002](#ref-ravasz2002tom)), and
[`bin_proteins()`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)
partitions the graph with Leiden Constant Potts Model clustering ([Traag
et al. 2019](#ref-traag2019leiden)):

\
`n_cores`` ``<-`` `[`suppressWarnings`](https://rdrr.io/r/base/warning.html)`(``parallel``::`[`detectCores`](https://rdrr.io/r/parallel/detectCores.html)`(``logical ``=`` ``FALSE``)``)`\
`workers`` ``<-`` ``if`` ``(`[`is.na`](https://rdrr.io/r/base/NA.html)`(``n_cores``)``)`` ``1L`` ``else`` `[`max`](https://rdrr.io/r/base/Extremes.html)`(``1L``, `[`min`](https://rdrr.io/r/base/Extremes.html)`(``4L``, ``n_cores``)``)`\
`bpparam`` ``<-`` ``if`` ``(``.Platform``$``OS.type`` ``==`` ``"unix"`` ``&&`` ``workers`` ``>`` ``1L``)`` ``{`\
`    ``BiocParallel``::`[`MulticoreParam`](https://rdrr.io/pkg/BiocParallel/man/MulticoreParam-class.html)`(``workers``)`\
`}`` ``else`` ``{`\
`    ``BiocParallel``::`[`SerialParam`](https://rdrr.io/pkg/BiocParallel/man/SerialParam-class.html)`(``)`\
`}`\
\
`S`` ``<-`` `[`protein_similarity`](https://yixuan39.github.io/embedome/reference/protein_similarity.md)`(``se_yc``, BPPARAM ``=`` ``bpparam``, progress ``=`` ``FALSE``)`\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`\
`bins`` ``<-`` `[`bin_proteins`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)`(``S``)`\
`bins`\
`#> embedome_bins: 3496 bins (1198 multi-protein, 2298 singleton)`\
`#>   Catalog : 11042 proteins, 84800 edges, 3304 components`\
`#>   Leiden  : CPM resolution = 0.05`\
`#>   Top bins: bin1 (142), bin2 (108), bin3 (106), bin4 (84), bin5 (81), ...`\
`sizes`` ``<-`` `[`lengths`](https://rdrr.io/r/base/lengths.html)`(``bins``$``clusters``)`\
[`table`](https://rdrr.io/pkg/BiocGenerics/man/table.html)`(`[`cut`](https://rdrr.io/r/base/cut.html)`(``sizes``, `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``1``, ``2``, ``5``, ``10``, ``50``, ``Inf``)``,`\
`    labels ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"1"``, ``"2"``, ``"3-5"``, ``"6-10"``, ``"11-50"``, ``">50"``)``)``)`\
`#> `\
`#>     1     2   3-5  6-10 11-50   >50 `\
`#>  2298   418   369   208   187    16`

## Differential abundance with `limma` (`limma-voom`)

Because this study quantifies proteins by discrete spectral counting,
`bin_glom(se_yc, bins)` sums raw PSM counts within each bin into a
bin-by-sample `SummarizedExperiment` and
[`limma::voom()`](https://rdrr.io/pkg/limma/man/voom.html) +
[`limma::eBayes()`](https://rdrr.io/pkg/limma/man/ebayes.html) ([Law et
al. 2014](#ref-law2014voom); [Ritchie et al.
2015](#ref-ritchie2015limma)) retain zeros with count-based precision
weights (for continuous LFQ or DIA intensities, sum linear intensities
with
[`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md),
normalise sample scales, set `0` to `NA`, and apply
`limma::eBayes(..., trend = TRUE)` on `log2` intensities; see [Get
started](https://yixuan39.github.io/embedome/articles/embedome.md)).
Using full-table library sizes (`colSums(bin_counts)`), we test bins
present in \ge 10\\ of samples with a paired model (`~ subject + diet`):

\
`se_bins`` ``<-`` `[`bin_glom`](https://yixuan39.github.io/embedome/reference/bin_glom.md)`(``se_yc``, ``bins``, assay.type ``=`` ``"counts"``)`\
`bin_counts`` ``<-`` `[`assay`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)`(``se_bins``, ``"counts"``)`\
`lib_sizes`` ``<-`` `[`colSums`](https://rdrr.io/pkg/MatrixGenerics/man/rowSums.html)`(``bin_counts``)`\
`seen`` ``<-`` `[`rowMeans`](https://rdrr.io/pkg/MatrixGenerics/man/rowMeans.html)`(``bin_counts`` ``>`` ``0``)`` ``>=`` ``0.1`\
`design`` ``<-`` `[`model.matrix`](https://rdrr.io/r/stats/model.matrix.html)`(``~`` ``subject`` ``+`` ``diet``, data ``=`` `[`as.data.frame`](https://rdrr.io/pkg/BiocGenerics/man/as.data.frame.html)`(`[`colData`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)`(``se_bins``)``)``)`\
\
`v`` ``<-`` `[`voom`](https://rdrr.io/pkg/limma/man/voom.html)`(``bin_counts``[``seen``, ``]``, ``design``, lib.size ``=`` ``lib_sizes``, plot ``=`` ``FALSE``)`\
`tt`` ``<-`` `[`topTable`](https://rdrr.io/pkg/limma/man/toptable.html)`(`[`eBayes`](https://rdrr.io/pkg/limma/man/ebayes.html)`(`[`lmFit`](https://rdrr.io/pkg/limma/man/lmFit.html)`(``v``, ``design``)``)``, coef ``=`` ``"dietYeast"``,`\
`    number ``=`` ``Inf``, sort.by ``=`` ``"none"``)`\
`res`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``LFC ``=`` ``tt``$``logFC``, AveExpr ``=`` ``tt``$``AveExpr``,`\
`    p ``=`` ``tt``$``P.Value``, q ``=`` ``tt``$``adj.P.Val``, row.names ``=`` `[`rownames`](https://rdrr.io/pkg/BiocGenerics/man/row_colnames.html)`(``tt``)``)`\
[`c`](https://rdrr.io/r/base/c.html)`(``tested ``=`` `[`nrow`](https://rdrr.io/pkg/BiocGenerics/man/nrow.html)`(``res``)``,`\
`  up_yeast ``=`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``res``$``q`` ``<`` ``0.05`` ``&`` ``res``$``LFC`` ``>`` ``0``)``,`\
`  up_casein ``=`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``res``$``q`` ``<`` ``0.05`` ``&`` ``res``$``LFC`` ``<`` ``0``)``)`\
`#>    tested  up_yeast up_casein `\
`#>      1570       294       808`

\
[`ggplot`](https://rdrr.io/pkg/ggplot2/man/ggplot.html)`(``res``[`[`order`](https://rdrr.io/pkg/BiocGenerics/man/order.html)`(``res``$``q`` ``<`` ``0.05``)``, ``]``, `[`aes`](https://rdrr.io/pkg/ggplot2/man/aes.html)`(``AveExpr``, ``LFC``, colour ``=`` ``q`` ``<`` ``0.05``)``)`` ``+`\
`    `[`geom_point`](https://rdrr.io/pkg/ggplot2/man/geom_point.html)`(``size ``=`` ``0.8``)`` ``+`\
`    `[`scale_colour_manual`](https://rdrr.io/pkg/ggplot2/man/scale_manual.html)`(``values ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``` `FALSE`  ```=`` ``"grey75"``` , `TRUE`  ```=`` ``"black"``)``)`` ``+`\
`    `[`labs`](https://rdrr.io/pkg/ggplot2/man/labs.html)`(``x ``=`` ``"Average log2-CPM"``, y ``=`` ``"log2 fold change (Yeast vs Casein)"``,`\
`        colour ``=`` ``"q < 0.05"``)`` ``+`\
`    `[`theme_minimal`](https://rdrr.io/pkg/ggplot2/man/ggtheme.html)`(``)`

![MA plot of bin-level differential abundance, Yeast vs
Casein](case_study_files/figure-html/ma-plot-1.png)

Show code

\
`summarise_labels`` ``<-`` ``function``(``v``)`` ``{`\
`    ``n`` ``<-`` `[`length`](https://rdrr.io/r/base/length.html)`(``v``)`\
`    ``v`` ``<-`` ``v``[``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``v``)``]`\
`    ``if`` ``(``!`[`length`](https://rdrr.io/r/base/length.html)`(``v``)``)`` `[`return`](https://rdrr.io/r/base/function.html)`(``"-"``)`\
`    ``tab`` ``<-`` `[`sort`](https://rdrr.io/pkg/BiocGenerics/man/sort.html)`(`[`table`](https://rdrr.io/pkg/BiocGenerics/man/table.html)`(``v``)``, decreasing ``=`` ``TRUE``)`\
`    ``top`` ``<-`` `[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"%s (%d/%d)"``, `[`strtrim`](https://rdrr.io/r/base/strtrim.html)`(`[`names`](https://rdrr.io/r/base/names.html)`(``tab``)``[``1``]``, ``40``)``, ``tab``[[``1``]``]``, ``n``)`\
`    ``if`` ``(`[`length`](https://rdrr.io/r/base/length.html)`(``tab``)`` ``==`` ``1L``)`` ``top`` ``else`` `[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"mixed, %d: %s"``, `[`length`](https://rdrr.io/r/base/length.html)`(``tab``)``, ``top``)`\
`}`\
`bin_table`` ``<-`` ``function``(``ids``)`` ``{`\
`    `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`\
`        bin ``=`` ``ids``, proteins ``=`` ``sizes``[``ids``]``,`\
`        taxon ``=`` `[`vapply`](https://rdrr.io/r/base/lapply.html)`(``bins``$``clusters``[``ids``]``,`\
`            ``function``(``m``)`` ``summarise_labels``(``rd_yc``[``m``, ``"taxon"``]``)``, ``""``)``,`\
``         `function`  ```=`` `[`vapply`](https://rdrr.io/r/base/lapply.html)`(``bins``$``clusters``[``ids``]``,`\
`            ``function``(``m``)`` ``summarise_labels``(``rd_yc``[``m``, ``"consensus_annotation"``]``)``, ``""``)``,`\
`        KO ``=`` `[`vapply`](https://rdrr.io/r/base/lapply.html)`(``bins``$``clusters``[``ids``]``,`\
`            ``function``(``m``)`` ``summarise_labels``(``rd_yc``[``m``, ``"ko"``]``)``, ``""``)``,`\
`        LFC ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(``res``[``ids``, ``"LFC"``]``, ``2``)``,`\
`        q ``=`` `[`formatC`](https://rdrr.io/r/base/formatc.html)`(``res``[``ids``, ``"q"``]``, format ``=`` ``"e"``, digits ``=`` ``1``)``,`\
`        check.names ``=`` ``FALSE``, row.names ``=`` ``NULL`\
`    ``)`\
`}`\
`sig`` ``<-`` `[`rownames`](https://rdrr.io/pkg/BiocGenerics/man/row_colnames.html)`(``res``)``[``res``$``q`` ``<`` ``0.05``]`\
`sig`` ``<-`` ``sig``[`[`order`](https://rdrr.io/pkg/BiocGenerics/man/order.html)`(``res``[``sig``, ``"p"``]``)``]`\
`up_yeast`` ``<-`` ``sig``[``res``[``sig``, ``"LFC"``]`` ``>`` ``0``]`\
`up_casein`` ``<-`` ``sig``[``res``[``sig``, ``"LFC"``]`` ``<`` ``0``]`\
`gh92_bins`` ``<-`` `[`names`](https://rdrr.io/r/base/names.html)`(`[`sort`](https://rdrr.io/pkg/BiocGenerics/man/sort.html)`(`\
`    `[`table`](https://rdrr.io/pkg/BiocGenerics/man/table.html)`(``bins``$``membership``[``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``rd_yc``$``cazy``)`` ``&`` `[`grepl`](https://rdrr.io/pkg/BiocGenerics/man/grep.html)`(``"(^|;)GH92(;|$)"``, ``rd_yc``$``cazy``)``]``)``,`\
`    decreasing ``=`` ``TRUE`\
`)``)`\
`gh92`` ``<-`` `[`intersect`](https://rdrr.io/pkg/generics/man/setops.html)`(``gh92_bins``, ``up_yeast``)``[``1L``]`\
`if`` ``(`[`is.na`](https://rdrr.io/r/base/NA.html)`(``gh92``)``)`` ``gh92`` ``<-`` ``gh92_bins``[``1L``]`\
`gh92_members`` ``<-`` ``bins``$``clusters``[[``gh92``]``]`\
`gh92_n_noko`` ``<-`` `[`sum`](https://rdrr.io/r/base/sum.html)`(`[`is.na`](https://rdrr.io/r/base/NA.html)`(``rd_yc``[``gh92_members``, ``"ko"``]``)``)`

Top bins enriched on **yeast** and on **casein**:

Show code

\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(``bin_table``(`[`head`](https://rdrr.io/r/utils/head.html)`(``up_yeast``, ``8``)``)``, caption ``=`` ``"Higher on Yeast"``)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(``bin_table``(`[`head`](https://rdrr.io/r/utils/head.html)`(``up_casein``, ``8``)``)``, caption ``=`` ``"Higher on Casein"``)`

| bin | proteins | taxon | function | KO | LFC | q |
|:---|---:|:---|:---|:---|---:|:---|
| bin181 | 12 | mixed, 2: Bacteroides thetaiotaomicron (11/12) | GH92 family glycosyl hydrolase (12/12) | \- | 8.37 | 1.1e-18 |
| bin2643 | 1 | Bacteroides thetaiotaomicron (1/1) | glucosylceramidase 1 (1/1) | K01201 (1/1) | 5.85 | 5.9e-15 |
| bin775 | 3 | Bacteroides thetaiotaomicron (3/3) | \- | K12035 (2/3) | 6.39 | 8.1e-15 |
| bin2617 | 1 | Bacteroides thetaiotaomicron (1/1) | \- | \- | 6.37 | 8.5e-15 |
| bin2684 | 1 | Bacteroides thetaiotaomicron (1/1) | \- | \- | 6.26 | 1.8e-14 |
| bin774 | 3 | Bacteroides thetaiotaomicron (3/3) | \- | \- | 5.58 | 2.1e-14 |
| bin2640 | 1 | Bacteroides thetaiotaomicron (1/1) | \- | \- | 5.53 | 3.1e-14 |
| bin2641 | 1 | Bacteroides thetaiotaomicron (1/1) | Catalyzes the attachment of valine to tR (1/1) | \- | 5.66 | 3.9e-14 |

Higher on Yeast {.table}

| bin | proteins | taxon | function | KO | LFC | q |
|:---|---:|:---|:---|:---|---:|:---|
| bin2590 | 1 | \- | \- | \- | -6.31 | 8.5e-15 |
| bin2188 | 1 | Romboutsia ilealis (1/1) | \- | \- | -6.58 | 1.4e-13 |
| bin272 | 9 | mixed, 4: Acetatifactor sp. AB82-1 (2/9) | \- | K19630 (1/9) | -5.87 | 9.2e-13 |
| bin2155 | 1 | Romboutsia ilealis (1/1) | \- | \- | -6.36 | 1.5e-12 |
| bin343 | 7 | mixed, 6: Acetatifactor sp. AB80-1 (1/7) | \- | mixed, 2: K15553 (5/7) | -5.40 | 7.4e-12 |
| bin19 | 49 | mixed, 20: Acetatifactor sp. AB79-3 (6/49) | mixed, 4: Carbohydrate ABC transporter substrate-b (30/49) | mixed, 3: K17318 (44/49) | -5.98 | 2.4e-11 |
| bin271 | 9 | mixed, 7: Acetatifactor sp. AB80-1 (2/9) | \- | K02027 (9/9) | -6.31 | 7.3e-11 |
| bin233 | 9 | mixed, 9: 1XD42-69 sp. AB100-1 (1/9) | PTS system N-acetylglucosamine-specific (8/9) | mixed, 3: K02804 (7/9) | -4.17 | 1.9e-10 |

Higher on Casein {.table}

bin181 (ranked \#1 among Yeast-enriched bins; \log_2\text{FC} = 8.37, q
= 1.12e-18) groups 12 GH92 \alpha-mannosidases responding to yeast
cell-wall \alpha-mannan ([Blakeley-Ruiz et al.
2025](#ref-blakeleyruiz2025diet)), 12 of which lack a KEGG KO
assignment. A bin’s medoid representative sequence (stored in
`rowData(se_bins)$representative` and `bins$representatives`) can be
extracted directly from `rowData(se_yc)$sequence` as an `AAStringSet`
for downstream structural or sequence inspection:

\
`rep_id`` ``<-`` `[`rowData`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)`(``se_bins``)``[``gh92``, ``"representative"``]`\
[`AAStringSet`](https://rdrr.io/pkg/Biostrings/man/XStringSet-class.html)`(`[`setNames`](https://rdrr.io/r/stats/setNames.html)`(``rd_yc``[``rep_id``, ``"sequence"``]``, ``rep_id``)``)`\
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
    #> [1] stats4    stats     graphics  grDevices utils     datasets  methods  
    #> [8] base     
    #> 
    #> other attached packages:
    #>  [1] limma_3.66.0                vegan_2.7-5                
    #>  [3] permute_0.9-10              patchwork_1.3.2            
    #>  [5] ggplot2_4.0.3               Biostrings_2.78.0          
    #>  [7] XVector_0.50.0              SummarizedExperiment_1.40.0
    #>  [9] Biobase_2.70.0              GenomicRanges_1.62.1       
    #> [11] Seqinfo_1.0.0               IRanges_2.44.0             
    #> [13] S4Vectors_0.48.1            BiocGenerics_0.56.0        
    #> [15] generics_0.1.4              MatrixGenerics_1.22.0      
    #> [17] matrixStats_1.5.0           embedome_0.99.1            
    #> 
    #> loaded via a namespace (and not attached):
    #>  [1] gtable_0.3.6         xfun_0.58            bslib_0.11.0        
    #>  [4] htmlwidgets_1.6.4    lattice_0.22-9       vctrs_0.7.3         
    #>  [7] tools_4.5.2          parallel_4.5.2       tibble_3.3.1        
    #> [10] cluster_2.1.8.2      BiocBaseUtils_1.12.0 pkgconfig_2.0.3     
    #> [13] Matrix_1.7-5         RColorBrewer_1.1-3   S7_0.2.2            
    #> [16] desc_1.4.3           lifecycle_1.0.5      compiler_4.5.2      
    #> [19] farver_2.1.2         textshaping_1.0.5    statmod_1.5.2       
    #> [22] codetools_0.2-20     htmltools_0.5.9      sass_0.4.10         
    #> [25] yaml_2.3.12          pkgdown_2.2.0        pillar_1.11.1       
    #> [28] crayon_1.5.3         jquerylib_0.1.4      MASS_7.3-65         
    #> [31] BiocParallel_1.44.0  DelayedArray_0.36.1  cachem_1.1.0        
    #> [34] abind_1.4-8          nlme_3.1-169         tidyselect_1.2.1    
    #> [37] digest_0.6.39        Rtsne_0.17           dplyr_1.2.1         
    #> [40] labeling_0.4.3       splines_4.5.2        fastmap_1.2.0       
    #> [43] grid_4.5.2           cli_3.6.6            SparseArray_1.10.10 
    #> [46] magrittr_2.0.5       S4Arrays_1.10.1      withr_3.0.3         
    #> [49] scales_1.4.0         rmarkdown_2.31       igraph_2.3.1        
    #> [52] otel_0.2.0           ragg_1.5.2           evaluate_1.0.5      
    #> [55] knitr_1.51           viridisLite_0.4.3    mgcv_1.9-4          
    #> [58] ggdendro_0.2.0       rlang_1.3.0          Rcpp_1.1.2          
    #> [61] glue_1.8.1           jsonlite_2.0.0       R6_2.6.1            
    #> [64] systemfonts_1.3.2    fs_2.1.0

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

Gretton, Arthur, Karsten M. Borgwardt, Malte J. Rasch, Bernhard
Schölkopf, and Alexander Smola. 2012. “A Kernel Two-Sample Test.”
*Journal of Machine Learning Research* 13: 723–73.

Kanehisa, Minoru, and Susumu Goto. 2000. “KEGG: Kyoto Encyclopedia of
Genes and Genomes.” *Nucleic Acids Research* 28 (1): 27–30.
<https://doi.org/10.1093/nar/28.1.27>.

Keluskar, Aryan, Paarth Batra, Valentyn Bezshapkin, James T. Morton, and
Qiyun Zhu. 2026. “TM-Vec 2: Accelerated Protein Homology Detection for
Structural Similarity.” *bioRxiv*, ahead of print.
<https://doi.org/10.64898/2026.02.05.704073>.

Law, Charity W., Yunshun Chen, Wei Shi, and Gordon K. Smyth. 2014.
“Voom: Precision Weights Unlock Linear Model Analysis Tools for RNA-seq
Read Counts.” *Genome Biology* 15 (2): R29.
<https://doi.org/10.1186/gb-2014-15-2-r29>.

Muandet, Krikamol, Kenji Fukumizu, Bharath Sriperumbudur, and Bernhard
Schölkopf. 2017. “Kernel Mean Embedding of Distributions: A Review and
Beyond.” *Foundations and Trends in Machine Learning* 10 (1–2): 1–141.
<https://doi.org/10.1561/2200000060>.

Ravasz, Erzsébet, Anna Lisa Somera, Dale A. Mongru, Zoltán N. Oltvai,
and Albert-László Barabási. 2002. “Hierarchical Organization of
Modularity in Metabolic Networks.” *Science* 297 (5586): 1551–55.
<https://doi.org/10.1126/science.1073374>.

Ritchie, Matthew E., Belinda Phipson, Di Wu, et al. 2015. “limma Powers
Differential Expression Analyses for RNA-sequencing and Microarray
Studies.” *Nucleic Acids Research* 43 (7): e47.
<https://doi.org/10.1093/nar/gkv007>.

Smith, Temple F., and Michael S. Waterman. 1981. “Identification of
Common Molecular Subsequences.” *Journal of Molecular Biology* 147 (1):
195–97. <https://doi.org/10.1016/0022-2836(81)90087-5>.

Traag, Vincent A., Ludo Waltman, and Nees Jan van Eck. 2019. “From
Louvain to Leiden: Guaranteeing Well-Connected Communities.” *Scientific
Reports* 9: 5233. <https://doi.org/10.1038/s41598-019-41695-z>.

Zhang, Yang, and Jeffrey Skolnick. 2004. “Scoring Function for Automated
Assessment of Protein Structure Template Quality.” *Proteins: Structure,
Function, and Bioinformatics* 57 (4): 702–10.
<https://doi.org/10.1002/prot.20264>.
