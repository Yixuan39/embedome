# Pairing Protein Representations with Sample Abundances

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

``` r

if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
BiocManager::install("embedome", dependencies = TRUE)
```

On real data, validate and embed a FASTA catalog (or a
`SummarizedExperiment` carrying sequences in
[`rowData()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html))
with
[`embed_proteins()`](https://yixuan39.github.io/embedome/reference/embed_proteins.md)
(default structure-calibrated `"tmvec2"` model, ~210 MB; see
[`?known_models`](https://yixuan39.github.io/embedome/reference/known_models.md)
and
[`?read_fasta`](https://yixuan39.github.io/embedome/reference/read_fasta.md)).
Every core function —
[`embed_proteins()`](https://yixuan39.github.io/embedome/reference/embed_proteins.md),
[`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md),
[`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md),
[`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md),
[`plot_embedding_qc()`](https://yixuan39.github.io/embedome/reference/plot_embedding_qc.md),
and
[`plot_tsne()`](https://yixuan39.github.io/embedome/reference/plot_tsne.md)
— accepts a `SummarizedExperiment` directly alongside standalone
matrices and `AAStringSet` catalogs:

``` r

library(embedome)
library(vegan)
library(ggplot2)
library(limma)

# From FASTA: proteins <- embed_proteins("proteins.fasta")
data(simulate_cog, package = "embedome")
proteins   <- simulate_cog$proteins
lfq        <- simulate_cog$lfq
samples    <- simulate_cog$samples
annotation <- simulate_cog$annotation
c(samples = nrow(lfq), proteins = ncol(lfq))
#>  samples proteins 
#>       20      120
```

## Sample-level comparison

[`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)
represents each sample as a power-weighted distribution over unit-norm
embeddings (default `alpha = 0.5` square-root weighting) under a
three-scale Gaussian kernel
([`?sample_mmd`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)).
We compare it directly against protein-level Bray-Curtis on relative
intensities:

``` r

D <- list(
    MMD = sample_mmd(lfq, proteins),
    `Bray-Curtis (protein)` = vegdist(lfq / rowSums(lfq), "bray")
)

dist_stats <- t(vapply(D, function(d) {
    set.seed(1)
    ad <- adonis2(d ~ group, data = samples)
    c(R2 = ad$R2[1], p = ad$`Pr(>F)`[1])
}, numeric(2)))
knitr::kable(dist_stats, digits = 3)
```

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

``` r

plot_pcoa(D$MMD, color = samples$group) + ggtitle("MMD")
plot_pcoa(D[["Bray-Curtis (protein)"]], color = samples$group) +
    ggtitle("Bray-Curtis (protein)")
```

![](embedome_files/figure-html/pcoa-1.png)![](embedome_files/figure-html/pcoa-2.png)

## Protein bins

To identify which protein families drive the sample-level difference,
[`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md)
applies three orthogonal biological gates — shared structural fold
(`min_sim = 0.5`), composition-adjusted local-alignment homology
(`min_bitscore = 26` via SIMD Gotoh Smith-Waterman with Hauser local
bias correction; parallelisable via `BPPARAM`), and bidirectional domain
coverage (`min_coverage = 0.5`) — and weights surviving edges by
full-neighbourhood topological overlap times similarity.
[`bin_proteins()`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)
partitions the sparse graph with Leiden (`resolution = 0.05`; set a seed
for exact reproducibility):

``` r

S <- protein_similarity(proteins, progress = FALSE)
set.seed(1)
bins <- bin_proteins(S)
bins
#> embedome_bins: 100 bins (4 multi-protein, 96 singleton)
#>   Catalog : 120 proteins, 41 edges, 100 components
#>   Leiden  : CPM resolution = 0.05
#>   Top bins: bin1 (10), bin2 (9), bin3 (3), bin4 (2), bin5 (1), ...
table(size = lengths(bins$clusters))
#> size
#>  1  2  3  9 10 
#> 96  1  1  1  1
```

## Differential abundance with `limma-trend`

In label-free intensity (LFQ / DIA) experiments,
[`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md)
sums linear intensities within each bin first (never sum `log2` values).
Filtering to bins detected in at least 3 samples per group directly on
positive entries keeps large sparse catalogues compact before
normalising full sample totals and setting undetected zeros (`0`) to
`NA` — avoiding artificial `+1` bimodal gaps — after which
[`limma::lmFit()`](https://rdrr.io/pkg/limma/man/lmFit.html) +
`limma::eBayes(..., trend = TRUE)` test `log2` intensities (for discrete
spectral counts, use
[`limma::voom()`](https://rdrr.io/pkg/limma/man/voom.html) on
`bin_glom(counts, bins)` instead):

``` r

run_lfq_limma <- function(m) {
    grp <- factor(samples$group, c("B", "A"))
    keep <- Matrix::colSums(m[grp == "A", , drop = FALSE] > 0, na.rm = TRUE) >= 3L &
        Matrix::colSums(m[grp == "B", , drop = FALSE] > 0, na.rm = TRUE) >= 3L
    rel <- as.matrix(m[, keep, drop = FALSE]) / Matrix::rowSums(m, na.rm = TRUE)
    rel[rel == 0] <- NA_real_
    y <- log2(t(rel))
    des <- model.matrix(~ grp)
    tt <- topTable(
        eBayes(lmFit(y, des), trend = TRUE),
        coef = "grpA", number = Inf, sort.by = "P"
    )
    data.frame(
        feature = rownames(tt), LFC = tt$logFC, p = tt$P.Value, q = tt$adj.P.Val
    )
}

res_bins <- run_lfq_limma(bin_glom(lfq, bins))
res_prot <- run_lfq_limma(lfq)

hits <- subset(res_bins, q < 0.05)
hits$proteins <- lengths(bins$clusters[hits$feature])
hits$content <- vapply(bins$clusters[hits$feature], function(m) {
    paste(unique(annotation[m, "role"]), collapse = "/")
}, "")
knitr::kable(
    transform(
        hits[, c("feature", "proteins", "content", "LFC", "p", "q")],
        LFC = round(LFC, 2),
        p = formatC(p, format = "e", digits = 2),
        q = formatC(q, format = "e", digits = 2)
    ),
    row.names = FALSE
)
```

| feature | proteins | content |   LFC | p        | q        |
|:--------|---------:|:--------|------:|:---------|:---------|
| bin1    |       10 | TpiA    | -3.32 | 3.43e-12 | 3.40e-10 |
| bin2    |        9 | GrpE    |  3.45 | 8.40e-12 | 4.16e-10 |

``` r

c(protein_level_hits = sum(res_prot$q < 0.05))
#> protein_level_hits 
#>                  0
```

Per-accession `limma-trend` recovers `0` hits because no individual
remote homolog has replication within a group, whereas bin-level
`limma-trend` recovers both pure target families (`GrpE` enriched in
Group A, `TpiA` enriched in Group B) at `q < 0.05` with zero false
positives.

## Inspecting differential bins

After identifying differential bins,
[`plot_bin_similarity()`](https://yixuan39.github.io/embedome/reference/plot_bin_similarity.md)
displays the verified pairwise similarities inside a hit bin alongside
its average-linkage dendrogram (marking pairs without a direct edge in
light grey so weakly attached outliers or merged sub-clades are easy to
spot):

``` r

grpe_bin <- hits$feature[hits$content == "GrpE"]
plot_bin_similarity(bins, grpe_bin, S)
```

![](embedome_files/figure-html/bin-plot-1.png)

## `SummarizedExperiment` workflow

Every core function also operates directly on a Bioconductor
`SummarizedExperiment` (proteins in rows, samples in columns), storing
amino-acid sequences and embeddings in
[`rowData()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
(`embed_proteins(se)` writes `rowData(se)$embedding` in place) and
returning a bin-by-sample `SummarizedExperiment` from
[`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md)
with
[`colData()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
and
[`metadata()`](https://rdrr.io/pkg/S4Vectors/man/Annotated-class.html)
preserved:

``` r

library(SummarizedExperiment)

rd <- S4Vectors::DataFrame(
    annotation[names(proteins), ],
    sequence = as.character(proteins),
    row.names = names(proteins)
)
rd$embedding <- S4Vectors::mcols(proteins)$embedding

se <- SummarizedExperiment(
    assays = list(lfq = t(lfq[, names(proteins)])),
    rowData = rd,
    colData = samples
)

# On unembedded sequences: se <- embed_proteins(se)
D_se <- sample_mmd(se, assay.type = "lfq")
S_se <- protein_similarity(se, progress = FALSE)
set.seed(1)
bins_se <- bin_proteins(S_se)
se_bins <- bin_glom(se, bins_se, assay.type = "lfq")
se_bins
#> class: SummarizedExperiment 
#> dim: 100 20 
#> metadata(0):
#> assays(1): lfq
#> rownames(100): bin1 bin2 ... bin99 bin100
#> rowData names(3): representative n_proteins bin_size
#> colnames(20): A01 A02 ... B09 B10
#> colData names(4): sample group spiked_role spiked_protein
head(rowData(se_bins), 4)
#> DataFrame with 4 rows and 3 columns
#>      representative n_proteins  bin_size
#>         <character>  <integer> <integer>
#> bin1 WP_057889276.1         10        10
#> bin2     QXD24127.1          9         9
#> bin3 WP_010914333.1          3         3
#> bin4 WP_021434148.1          2         2
```

`plot_embedding_qc(se)` and `plot_tsne(se)` likewise accept `se`
directly.

## Session information

``` r

sessionInfo()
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
#> [1] stats4    stats     graphics  grDevices utils     datasets  methods  
#> [8] base     
#> 
#> other attached packages:
#>  [1] SummarizedExperiment_1.42.0 Biobase_2.72.0             
#>  [3] GenomicRanges_1.64.0        Seqinfo_1.2.0              
#>  [5] IRanges_2.46.0              S4Vectors_0.50.3           
#>  [7] BiocGenerics_0.58.1         generics_0.1.4             
#>  [9] MatrixGenerics_1.24.0       matrixStats_1.6.0          
#> [11] limma_3.68.5                ggplot2_4.0.5              
#> [13] vegan_2.7-8                 permute_0.10-1             
#> [15] embedome_0.99.1             BiocStyle_2.40.0           
#> 
#> loaded via a namespace (and not attached):
#>  [1] gtable_0.3.6         xfun_0.64            bslib_0.12.0        
#>  [4] htmlwidgets_1.6.4    lattice_0.23-1       vctrs_0.7.4         
#>  [7] tools_4.6.2          parallel_4.6.2       tibble_3.3.1        
#> [10] cluster_2.1.8.3      pkgconfig_2.0.3      BiocBaseUtils_1.14.2
#> [13] Matrix_1.7-6         RColorBrewer_1.1-3   S7_1.0.1            
#> [16] desc_1.4.3           lifecycle_1.0.5      compiler_4.6.2      
#> [19] farver_2.1.2         textshaping_1.1.0    Biostrings_2.80.2   
#> [22] statmod_1.5.3        codetools_0.2-20     htmltools_0.5.9     
#> [25] sass_0.5.0           yaml_2.3.12          pkgdown_2.2.1       
#> [28] pillar_1.11.1        crayon_1.5.3         jquerylib_0.1.4     
#> [31] MASS_7.3-66          BiocParallel_1.49.2  DelayedArray_0.38.2 
#> [34] cachem_1.1.0         abind_1.4-8          nlme_3.1-171        
#> [37] tidyselect_1.2.1     digest_0.6.39        dplyr_1.2.1         
#> [40] bookdown_0.48        labeling_0.4.3       splines_4.6.2       
#> [43] fastmap_1.2.0        grid_4.6.2           SparseArray_1.12.3  
#> [46] cli_3.6.6            magrittr_2.0.5       S4Arrays_1.12.1     
#> [49] withr_3.0.3          scales_1.4.0         rmarkdown_2.33      
#> [52] XVector_0.52.0       igraph_2.3.4         otel_0.3.0          
#> [55] ragg_1.6.0           evaluate_1.0.5       knitr_1.53          
#> [58] viridisLite_0.4.3    mgcv_1.9-4           ggdendro_0.2.0      
#> [61] rlang_1.3.0          glue_1.8.1           BiocManager_1.30.28 
#> [64] jsonlite_2.1.0       R6_2.6.1             systemfonts_1.3.6   
#> [67] fs_2.1.0
```
