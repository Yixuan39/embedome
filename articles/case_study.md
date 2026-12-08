# Case study

This page runs the `embedome` workflow on a published metaproteome:
sample-level comparison (beta diversity) with
[`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md),
catalog quality control, homology-verified protein bins, and bin-level
differential abundance with `limma` (`limma-voom` for spectral counts)
([Law et al. 2014](#ref-law2014voom); [Ritchie et al.
2015](#ref-ritchie2015limma)).

``` r

library(embedome)
library(ggplot2)
library(patchwork)
library(vegan)
library(limma)
```

## Study and data

Blakeley-Ruiz *et al.* ([Blakeley-Ruiz et al.
2025](#ref-blakeleyruiz2025diet)) fed twelve mice (four cages of three;
males in C1/C3 and females in C2/C4 from two rooms with distinct
starting microbiomes) a series of defined diets for one week each and
measured faecal metaproteomes by spectral counting (PRIDE PXD041586).
Microbial genes were dereplicated at 90% identity and every reported
protein carries at least one unique peptide, so relatedness beyond
accession identity is largely remote homology.

- **Sample-level comparison** compares the six dietary protein sources
  (soy, casein, rice, yeast, pea and egg) across all post-baseline
  samples.
- **Protein bins and differential abundance** compare **20% yeast
  (Yeast) against 20% casein (Casein)** in the 11 mice sampled on both.

**Data.**
[`curated/diet_series.rds`](https://github.com/Yixuan39/embedome/raw/gh-pages/curated/diet_series.rds)
(built by `data-raw/diet_series.R` from Supplementary Data Sets 1 and 6
with
[`embed_proteins()`](https://yixuan39.github.io/embedome/reference/embed_proteins.md)).

``` r

d <- readRDS(file.path("curated", "diet_series.rds"))
proteins <- d$proteins
counts   <- d$counts
samples  <- d$samples
ann      <- d$annotation
c(samples = nrow(counts), proteins = ncol(counts))
#>  samples proteins 
#>      111    29679
```

## Sample-level comparison across protein sources

Excluding the `T0` chow baseline leaves 99 samples across six dietary
protein sources (soy, casein, rice, yeast, pea, egg) at 20% or 40%
dietary protein:

``` r

md <- droplevels(subset(samples, !is.na(protein_source)))
cts_beta <- counts[rownames(md), ]
cts_beta <- cts_beta[, colSums(cts_beta) > 0]

D <- list(
    `Bray-Curtis (protein)` = vegdist(cts_beta / rowSums(cts_beta), "bray"),
    MMD = sample_mmd(cts_beta, proteins)
)
```

PERMANOVA ([Anderson 2001](#ref-anderson2001permanova)) tests dietary
protein source (`protein_source`) after dose, starting-microbiome cage
and feeding week, and PERMDISP ([Anderson
2006](#ref-anderson2006permdisp)) checks dispersion homogeneity across
diets (999 within-mouse permutations):

``` r

perm <- permute::how(blocks = md$subject, nperm = 999)
beta_tab <- t(vapply(D, function(Dk) {
    set.seed(1)
    ad <- as.data.frame(adonis2(Dk ~ dose + cage + week + protein_source,
        data = md, by = "terms", permutations = perm))
    set.seed(1)
    pd <- permutest(betadisper(Dk, md$protein_source),
        permutations = perm)$tab[1, "Pr(>F)"]
    c(`Diet R2` = ad["protein_source", "R2"],
      `Diet F`  = ad["protein_source", "F"],
      `Diet p`  = ad["protein_source", "Pr(>F)"],
      `Cage R2` = ad["cage", "R2"],
      `PERMDISP p` = pd)
}, numeric(5)))
knitr::kable(beta_tab, digits = 3)
```

|                       | Diet R2 | Diet F | Diet p | Cage R2 | PERMDISP p |
|:----------------------|--------:|-------:|-------:|--------:|-----------:|
| Bray-Curtis (protein) |   0.267 |  9.885 |  0.001 |   0.203 |      0.001 |
| MMD                   |   0.374 | 14.543 |  0.001 |   0.101 |      0.347 |

``` r

(plot_pcoa(D[["Bray-Curtis (protein)"]], color = md$protein_source, shape = md$cage) +
    ggtitle("Bray-Curtis (protein)")) +
(plot_pcoa(D$MMD, color = md$protein_source, shape = md$cage) +
    ggtitle("MMD")) +
    plot_layout(guides = "collect")
```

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

``` r

yc <- samples$diet %in% c("20CAS", "20YST")
yc <- yc & samples$subject %in% names(which(table(samples$subject[yc]) == 2))
samples_yc <- droplevels(samples[yc, ])
samples_yc$diet <- factor(ifelse(samples_yc$diet == "20YST", "Yeast", "Casein"),
    c("Casein", "Yeast"))

counts_yc <- counts[yc, ]
counts_yc <- counts_yc[, colSums(counts_yc) > 0]
proteins_yc <- proteins[colnames(counts_yc)]
ann_yc <- ann[colnames(counts_yc), ]
c(samples = nrow(counts_yc), proteins = ncol(counts_yc))
#>  samples proteins 
#>       22    11043
```

[`plot_tsne()`](https://yixuan39.github.io/embedome/reference/plot_tsne.md)
maps the protein representations coloured by broad function, and
[`plot_embedding_qc()`](https://yixuan39.github.io/embedome/reference/plot_embedding_qc.md)
checks each protein’s nearest-neighbour similarity against the
`min_sim = 0.5` fold boundary by KO status:

``` r

set.seed(1)
plot_tsne(proteins_yc, color = setNames(ann_yc$broad_function, ann_yc$protein))
```

![t-SNE and nearest-neighbour QC of Yeast-Casein
metaproteome](case_study_files/figure-html/qc-plots-1.png)

``` r


ko_status <- setNames(ifelse(is.na(ann_yc$ko), "no KO", "KO assigned"),
    ann_yc$protein)
plot_embedding_qc(proteins_yc, min_sim = 0.5, group = ko_status)
```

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

``` r

S <- protein_similarity(
    proteins_yc, k_snn = 20L,
    BPPARAM = BiocParallel::MulticoreParam(BiocParallel::multicoreWorkers()),
    progress = FALSE
)
set.seed(1)
bins <- bin_proteins(S)
bins$graph
#>          proteins             edges          isolated        components 
#>             11043             65345              1807              2629 
#> largest_component 
#>              2425
sizes <- lengths(bins$clusters)
table(cut(sizes, c(0, 1, 2, 5, 10, 50, Inf),
    labels = c("1", "2", "3-5", "6-10", "11-50", ">50")))
#> 
#>     1     2   3-5  6-10 11-50   >50 
#>  1877   334   338   208   236    10
```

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

``` r

bin_counts <- bin_glom(counts_yc, bins)
lib_sizes <- rowSums(bin_counts)
seen <- colMeans(bin_counts > 0) >= 0.1
design <- model.matrix(~ subject + diet, data = samples_yc)

v <- voom(t(bin_counts[, seen]), design, lib.size = lib_sizes, plot = FALSE)
tt <- topTable(eBayes(lmFit(v, design)), coef = "dietYeast",
    number = Inf, sort.by = "none")
res <- data.frame(LFC = tt$logFC, AveExpr = tt$AveExpr,
    p = tt$P.Value, q = tt$adj.P.Val, row.names = rownames(tt))
c(tested = nrow(res),
  up_yeast = sum(res$q < 0.05 & res$LFC > 0),
  up_casein = sum(res$q < 0.05 & res$LFC < 0))
#>    tested  up_yeast up_casein 
#>      1412       272       691
```

``` r

ggplot(res[order(res$q < 0.05), ], aes(AveExpr, LFC, colour = q < 0.05)) +
    geom_point(size = 0.8) +
    scale_colour_manual(values = c(`FALSE` = "grey75", `TRUE` = "black")) +
    labs(x = "Average log2-CPM", y = "log2 fold change (Yeast vs Casein)",
        colour = "q < 0.05") +
    theme_minimal()
```

![MA plot of bin-level differential abundance, Yeast vs
Casein](case_study_files/figure-html/ma-plot-1.png)

Show code

``` r

summarise_labels <- function(v) {
    n <- length(v)
    v <- v[!is.na(v)]
    if (!length(v)) return("-")
    tab <- sort(table(v), decreasing = TRUE)
    top <- sprintf("%s (%d/%d)", strtrim(names(tab)[1], 40), tab[[1]], n)
    if (length(tab) == 1L) top else sprintf("mixed, %d: %s", length(tab), top)
}
bin_table <- function(ids) {
    data.frame(
        bin = ids, proteins = sizes[ids],
        taxon = vapply(bins$clusters[ids],
            function(m) summarise_labels(ann_yc[m, "taxon"]), ""),
        `function` = vapply(bins$clusters[ids],
            function(m) summarise_labels(ann_yc[m, "consensus_annotation"]), ""),
        KO = vapply(bins$clusters[ids],
            function(m) summarise_labels(ann_yc[m, "ko"]), ""),
        LFC = round(res[ids, "LFC"], 2),
        q = formatC(res[ids, "q"], format = "e", digits = 1),
        check.names = FALSE, row.names = NULL
    )
}
sig <- rownames(res)[res$q < 0.05]
sig <- sig[order(res[sig, "p"])]
up_yeast <- sig[res[sig, "LFC"] > 0]
up_casein <- sig[res[sig, "LFC"] < 0]
gh92 <- names(which.max(table(bins$membership[grepl("GH92", ann_yc$cazy)])))
```

Top bins enriched on **yeast** and on **casein**:

Show code

``` r

knitr::kable(bin_table(head(up_yeast, 8)), caption = "Higher on Yeast")
knitr::kable(bin_table(head(up_casein, 8)), caption = "Higher on Casein")
```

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

``` r

proteins_yc[bins$representatives[gh92]]
#> AAStringSet object of length 1:
#>     width seq                                               names               
#> [1]   763 MKKLALLAFTLFSAWNMDAKTIT...NEQRGTKETDFPYSFSNEFKKKK BT_AB5-1_Cage1_bi...
```

## Inspecting bin structure

[`plot_bin_similarity()`](https://yixuan39.github.io/embedome/reference/plot_bin_similarity.md)
combines the pairwise edge heatmap with the average-linkage dendrogram
above it (marking missing edges in light grey) so tightly connected
families, peripheral outliers, or merged sub-clades are immediately
visible:

``` r

pick <- function(ids) ids[sizes[ids] >= 4 & sizes[ids] <= 20][1]
shown <- c(Yeast = pick(up_yeast), Casein = pick(up_casein))
plot_bin_similarity(bins, shown[["Yeast"]], S)
```

![Pairwise similarity and dendrogram in top Yeast and Casein
bins](case_study_files/figure-html/bin-plots-1.png)

``` r

plot_bin_similarity(bins, shown[["Casein"]], S)
```

![Pairwise similarity and dendrogram in top Yeast and Casein
bins](case_study_files/figure-html/bin-plots-2.png)

Show code

``` r

sessionInfo()
```

    #> R version 4.6.2 (2026-10-29)
    #> Platform: x86_64-pc-linux-gnu
    #> Running under: Ubuntu 26.04.1 LTS
    #> 
    #> Matrix products: default
    #> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
    #> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
    #> 
    #> locale:
    #>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
    #>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
    #>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
    #> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
    #> 
    #> time zone: UTC
    #> tzcode source: system (glibc)
    #> 
    #> attached base packages:
    #> [1] stats     graphics  grDevices utils     datasets  methods   base     
    #> 
    #> other attached packages:
    #> [1] limma_3.68.5    vegan_2.7-8     permute_0.10-1  patchwork_1.3.2
    #> [5] ggplot2_4.0.5   embedome_0.99.0
    #> 
    #> loaded via a namespace (and not attached):
    #>  [1] sass_0.5.0          generics_0.1.4      lattice_0.23-1     
    #>  [4] digest_0.6.39       magrittr_2.0.5      evaluate_1.0.5     
    #>  [7] grid_4.6.2          RColorBrewer_1.1-3  fastmap_1.2.0      
    #> [10] jsonlite_2.0.0      Matrix_1.7-6        mgcv_1.9-4         
    #> [13] viridisLite_0.4.3   scales_1.4.0        Biostrings_2.80.2  
    #> [16] codetools_0.2-20    textshaping_1.1.0   jquerylib_0.1.4    
    #> [19] cli_3.6.6           rlang_1.3.0         crayon_1.5.3       
    #> [22] XVector_0.52.0      splines_4.6.2       withr_3.0.3        
    #> [25] cachem_1.1.0        yaml_2.3.12         otel_0.3.0         
    #> [28] Rtsne_0.17          parallel_4.6.2      tools_4.6.2        
    #> [31] BiocParallel_1.46.0 dplyr_1.2.1         BiocGenerics_0.58.1
    #> [34] vctrs_0.7.3         R6_2.6.1            stats4_4.6.2       
    #> [37] lifecycle_1.0.5     Seqinfo_1.2.0       S4Vectors_0.50.3   
    #> [40] fs_2.1.0            htmlwidgets_1.6.4   IRanges_2.46.0     
    #> [43] MASS_7.3-66         cluster_2.1.8.3     ragg_1.5.2         
    #> [46] pkgconfig_2.0.3     desc_1.4.3          pkgdown_2.2.1      
    #> [49] bslib_0.12.0        pillar_1.11.1       gtable_0.3.6       
    #> [52] Rcpp_1.1.2          glue_1.8.1          statmod_1.5.2      
    #> [55] systemfonts_1.3.5   xfun_0.63           tibble_3.3.1       
    #> [58] tidyselect_1.2.1    knitr_1.52          farver_2.1.2       
    #> [61] igraph_2.3.4        nlme_3.1-171        htmltools_0.5.9    
    #> [64] labeling_0.4.3      rmarkdown_2.32      compiler_4.6.2     
    #> [67] S7_1.0.1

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
