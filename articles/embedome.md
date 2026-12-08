# Structure-aware beta diversity and protein bins with embedome

## Introduction

Metaproteomes are usually compared by accession: Bray-Curtis, or a test
per protein, treats two different proteins as unrelated even when they
share fold and function. Proteins of one function in different organisms
are often too far apart in sequence for sequence clustering to join
them. `embedome` compares proteins by their representations from TM-Vec
2 / TM-Vec: the TM-score measures structural similarity between two
proteins from 0 to 1 (above ~0.5 they generally share a fold), and
TM-Vec 2 is trained so that the cosine similarity of two embeddings
predicts their TM-score directly from sequence.

The embeddings serve two tasks that do not depend on each other:

- **protein bins**:
  [`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md)
  and
  [`bin_proteins()`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)
  group structurally homologous proteins by Leiden clustering. This
  needs only the proteins and their embeddings, not a count table or any
  sample;
- **beta diversity**:
  [`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)
  computes a sample-by-sample distance, the maximum mean
  discrepancy (MMD) between power-weighted distributions over the
  embeddings. This needs no alignments and no bins.

[`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md)
then aggregates a count or linear intensity table (or
`SummarizedExperiment`) within bins so `limma` can test functional bins
instead of single accessions (`limma-voom` for spectral counts;
`limma-trend` for LFQ intensities).

### Symmetric simulated data

`simulate_cog` is a symmetric two-group simulated metaproteome built
from the NCBI COG 2024 release (Galperin et al. 2025) so that ground
truth is known with symmetric expected richness and abundance structure.
Twenty samples — ten in group A and ten in group B — share the same 100
background proteins drawn at random from other COGs (`95%` of expected
abundance). What differs is which functional family makes up the
remaining `5%`:

- each **group-A** sample carries its own **GrpE** protein (`COG0576`,
  HSP-70 nucleotide exchange factor), drawn from ten *different*
  30%-identity MMseqs2 clusters;
- each **group-B** sample carries its own **TpiA** protein (`COG0149`,
  triosephosphate isomerase), also drawn from ten *different*
  30%-identity MMseqs2 clusters.

Both groups therefore share the same expected richness (100 shared
background proteins plus 1 sample-private homolog at 5% expected
abundance), and no protein or 30%-identity sequence cluster appears in
more than one treatment sample. Accession-level methods see 20 unrelated
singletons; structure-aware methods recognise two distinct 10-member
functional families.

| Design             | Value                                                  |
|--------------------|--------------------------------------------------------|
| Samples            | 20: 10 in group A, 10 in group B                       |
| Background         | 100 proteins from other COGs, shared (`95%` abundance) |
| Group A enrichment | 10 GrpE proteins (`COG0576`), one per sample (`5%`)    |
| Group B enrichment | 10 TpiA proteins (`COG0149`), one per sample (`5%`)    |
| Remote homology    | 20 distinct MMseqs2 30%-identity clusters              |
| Counts             | negative binomial around depth 20,000                  |

``` r

if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
BiocManager::install("embedome", dependencies = TRUE)
```

``` r

library(embedome)
library(vegan)
library(ggplot2)
library(limma)
data(simulate_cog, package = "embedome")
```

## Inputs

A real analysis starts from a protein FASTA file, an abundance matrix,
and sample metadata
([`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)
and
[`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md)
also accept a `SummarizedExperiment` directly).

### Proteins and their embeddings

[`read_fasta()`](https://yixuan39.github.io/embedome/reference/read_fasta.md)
validates an amino-acid FASTA file (taking IDs from the first
whitespace-delimited header token, uppercasing sequences, stripping
terminal stops, and rejecting gaps or model-incompatible letters), and
[`embed_proteins()`](https://yixuan39.github.io/embedome/reference/embed_proteins.md)
returns an `AAStringSet` with unit-norm embeddings in
`mcols(proteins)$embedding`.
[`known_models()`](https://yixuan39.github.io/embedome/reference/known_models.md)
lists two representation families:

- **Structure-calibrated models** (`"tmvec2"` default over Lobster-24M,
  ~210 MB; high-capacity `"tmvec"` over ProtT5-XL, ~10.9 GB), whose
  cosine similarity predicts structural TM-score for both
  [`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)
  and
  [`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md);
- **Sequence evolutionary models** (`"esm2-8m"`, `"esm2-150m"`,
  `"esm2-650m"`), mean-pooled ESM-2 protein language models that give
  [`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)
  a tree-free evolutionary beta-diversity metric across whole
  metaproteomes (analogous to Generalized/Weighted UniFrac without
  requiring a universal phylogenetic tree).

``` r

fasta <- system.file("extdata", "simulate_cog.fasta", package = "embedome")
seqs <- read_fasta(fasta)
length(seqs)
#> [1] 120
head(names(seqs), 3)
#> [1] "UXE58635.1"     "CDZ16608.1"     "WP_306719158.1"

# not run: downloads the Python environment and weights (~210 MB) on first use
# proteins <- embed_proteins(fasta) # default model = "tmvec2"
proteins <- simulate_cog$proteins
proteins
#> AAStringSet object of length 120:
#>       width seq                                             names               
#>   [1]   211 MNVDQVNSDCPPTEFPVDSDQI...GFRYGNRILRPEEVIIFKYHKA UXE58635.1
#>   [2]   218 MKTNNEVTDNSNKEVNESGEVT...LQKGYILNGRLIRPALVIVNKH CDZ16608.1
#>   [3]   219 MAEQKDINMEEAVKEDSINKED...ELLKGYMYRDTVVRHSMVAVVS WP_306719158.1
#>   [4]   186 MFFEQTVLFDDENHESAQQNSA...LRNGYMIGNRCLRTSLVIVNKL WP_231158789.1
#>   [5]   217 MDKTKNKDQVKNDQDNDYLLLD...VSKKIIKNIDNDNKEDTKGDEV WP_196817319.1
#>   ...   ... ...
#> [116]   251 MKQTIYNQLTEKKRTGRRSFTV...IEKDTSLIKEMSNAVHSVPVLI WP_147190948.1
#> [117]   243 MRFLGIDLGWSSGASGLCCLAW...QVLGNEQEGYIVVPHRRSALSA WAS06381.1
#> [118]   706 MTDTNTAPFDTSALGSTLIDGG...VVMQASPFGLTAPLRAKRTLGG WP_002517889.1
#> [119]   250 MLKRLIYSLLVLLALMLCTALL...QLLELEDLSTVPPLRNARASGH WP_130593660.1
#> [120]   251 MIIQNNEELDGLKEIGKICAII...AQIEHTIVVTKEGPLLLTKLED WP_048540673.1
dim(S4Vectors::mcols(proteins)$embedding)
#> [1] 120 512
S4Vectors::metadata(proteins)$model
#> [1] "tmvec2"
```

[`plot_embedding_qc()`](https://yixuan39.github.io/embedome/reference/plot_embedding_qc.md)
inspects each protein’s nearest-neighbour cosine similarity in blocks of
2,048 proteins relative to the `min_sim = 0.5` same-fold threshold:

``` r

annotation <- simulate_cog$annotation
grp_label <- ifelse(
    annotation$role == "background", "background", annotation$role
)
plot_embedding_qc(proteins, min_sim = 0.5, group = grp_label)
```

![](embedome_files/figure-html/qc-embed-1.png)

### Counts, sample metadata and ground-truth annotation

``` r

counts <- simulate_cog$counts
samples <- simulate_cog$samples
counts[1:3, 1:4]
#>     UXE58635.1 CDZ16608.1 WP_306719158.1 WP_231158789.1
#> A01        922          0              0              0
#> A02          0       1482              0              0
#> A03          0          0            298              0
head(samples, 3)
#>     sample group spiked_role spiked_protein
#> A01    A01     A        GrpE     UXE58635.1
#> A02    A02     A        GrpE     CDZ16608.1
#> A03    A03     A        GrpE WP_306719158.1
table(annotation$role)
#> 
#> background       GrpE       TpiA 
#>        100         10         10
```

## Protein bins

[`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md)
builds the sparse graph that
[`bin_proteins()`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)
clusters. It screens candidate pairs for shared fold (`min_sim = 0.5`)
and compatible length (`min_length_ratio = 0.5`), aligns only those
candidates locally (`max_evalue = 0.01`, bidirectional sequence coverage
`min_coverage = 0.25`), and weights passing edges by topological overlap
times predicted TM-score.
[`bin_proteins()`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)
partitions the graph with Leiden (set a seed for exact reproducibility):

``` r

S <- protein_similarity(proteins, progress = FALSE)
set.seed(1)
bins <- bin_proteins(S)
bins$graph
#>          proteins             edges          isolated        components 
#>               120                53                91                97 
#> largest_component 
#>                10
table(size = lengths(bins$clusters))
#> size
#>  1  2  4  9 10 
#> 91  3  1  1  1
```

Scoring the bins against the held-out `GrpE` and `TpiA` labels shows
whether each 10-protein `<30%`-identity family is recovered without
contamination from background proteins:

``` r

score_role <- function(r) {
    ids <- annotation$protein[annotation$role == r]
    b <- names(which.max(table(bins$membership[ids])))
    c(
        bin = b,
        coherence = round(mean(bins$membership[ids] == b), 3),
        purity = round(mean(bins$clusters[[b]] %in% ids), 3)
    )
}
rbind(GrpE = score_role("GrpE"), TpiA = score_role("TpiA"))
#>      bin    coherence purity
#> GrpE "bin2" "0.9"     "1"   
#> TpiA "bin1" "1"       "1"
```

Both remote-homolog families (`GrpE` and `TpiA`) are recovered as pure
bins.
[`plot_bin_similarity()`](https://yixuan39.github.io/embedome/reference/plot_bin_similarity.md)
combines the pairwise edge heatmap with the average-linkage dendrogram
above it (colouring missing edges in light grey) so weakly attached
outliers or merged sub-clades are immediately visible:

``` r

grpe_bin <- score_role("GrpE")[["bin"]]
tpia_bin <- score_role("TpiA")[["bin"]]
plot_bin_similarity(bins, grpe_bin, S)
```

![](embedome_files/figure-html/bin-plot-1.png)

## Beta diversity

Three sample distances are compared on the same count table:
[`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)
(default `alpha = 0.5` square-root power weighting, three-scale Gaussian
kernel), protein-level Bray-Curtis, and bin-level Bray-Curtis:

``` r

relative <- counts / rowSums(counts)
D <- list(
    MMD = sample_mmd(counts, proteins),
    `Bray-Curtis (protein)` = vegdist(relative, "bray"),
    `Bray-Curtis (bins)` = vegdist(bin_glom(relative, bins), "bray")
)
```

### PERMANOVA

``` r

beta_stats <- t(vapply(D, function(d) {
    set.seed(1)
    ad <- adonis2(d ~ group, data = samples)
    c(R2 = ad$R2[1], p = ad$`Pr(>F)`[1])
}, numeric(2)))
knitr::kable(beta_stats, digits = 3)
```

|                       |    R2 |     p |
|:----------------------|------:|------:|
| MMD                   | 0.257 | 0.001 |
| Bray-Curtis (protein) | 0.044 | 0.767 |
| Bray-Curtis (bins)    | 0.225 | 0.001 |

Protein-level Bray-Curtis misses the functional contrast completely (R^2
= 0.044, p = 0.767), treating all 20 spiked homologs as unrelated
singletons. Both
[`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)
(R^2 = 0.257, p = 0.001, without alignments or clustering) and
`Bray-Curtis (bins)` (R^2 = 0.225, p = 0.001) separate the two groups
cleanly.

### Principal coordinates

[`plot_pcoa()`](https://yixuan39.github.io/embedome/reference/plot_pcoa.md)
computes classical principal coordinates, reports the percentage of
positive eigenvalue variance on each axis, and outlines groups by their
convex hulls:

``` r

panels <- lapply(names(D), function(k) {
    p <- plot_pcoa(D[[k]], color = samples$group)
    lbl <- paste0(k, "\n", p$labels$x, ", ", p$labels$y)
    transform(p$data, distance = lbl)
})
pcoa_df <- do.call(rbind, panels)
pcoa_df$distance <- factor(pcoa_df$distance, unique(pcoa_df$distance))
hull <- do.call(rbind, lapply(split(pcoa_df, ~ distance + label), function(d) {
    d[chull(d$PCo1, d$PCo2), ]
}))
ggplot(pcoa_df, aes(PCo1, PCo2, colour = label)) +
    geom_point(size = 2) +
    geom_polygon(data = hull, fill = NA) +
    facet_wrap(~distance, scales = "free") +
    labs(x = "PCo1", y = "PCo2", colour = "Group") +
    theme_minimal()
```

![](embedome_files/figure-html/pcoa-1.png)

## Differential abundance with `limma`

[`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md)
sums non-negative abundances on the linear scale, supporting both
spectral-count and precursor/LFQ-intensity workflows in `limma` (Ritchie
et al. 2015) with modality-matched zero handling and empirical-Bayes
variance moderation:

- **Spectral / PSM counts (`limma-voom`)**: retain zeros (`0`), compute
  full-table library sizes (`rowSums(bin_counts)`) before prevalence
  filtering, and pass precision weights from
  [`limma::voom()`](https://rdrr.io/pkg/limma/man/voom.html) (Law et
  al. 2014) to [`lmFit()`](https://rdrr.io/pkg/limma/man/lmFit.html) and
  [`eBayes()`](https://rdrr.io/pkg/limma/man/ebayes.html).
- **LFQ / precursor intensities (`limma-trend`)**: sum linear
  intensities first with
  [`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md)
  (never sum `log2` values), normalise sample scales, set undetected
  zeros (`0`) to `NA` rather than adding pseudocounts or calling
  [`voom()`](https://rdrr.io/pkg/limma/man/voom.html), and fit
  [`lmFit()`](https://rdrr.io/pkg/limma/man/lmFit.html) +
  `eBayes(..., trend = TRUE)` on `log2` intensities.

### Spectral counts (`limma-voom`)

``` r

bin_counts <- bin_glom(counts, bins)

run_voom <- function(m) {
    lib <- rowSums(m)
    seen <- colMeans(m > 0) >= 0.1
    group <- factor(samples$group, c("B", "A"))
    design <- model.matrix(~ group)
    v <- voom(t(m[, seen, drop = FALSE]), design, lib.size = lib, plot = FALSE)
    tt <- topTable(
        eBayes(lmFit(v, design)), coef = "groupA", number = Inf, sort.by = "P"
    )
    data.frame(
        feature = rownames(tt), LFC = tt$logFC, p = tt$P.Value, q = tt$adj.P.Val
    )
}

res_bins <- run_voom(bin_counts)
sig_bins <- transform(
    res_bins[res_bins$q < 0.05, ],
    LFC = round(LFC, 2),
    p = formatC(p, format = "e", digits = 2),
    q = formatC(q, format = "e", digits = 2)
)
knitr::kable(sig_bins, row.names = FALSE)
```

| feature |    LFC | p        | q        |
|:--------|-------:|:---------|:---------|
| bin1    | -10.77 | 2.45e-23 | 2.35e-21 |
| bin2    |   9.71 | 2.35e-05 | 1.13e-03 |

Both ground-truth bins — bin2 (`GrpE`, positive LFC in group A) and bin1
(`TpiA`, negative LFC, enriched in group B) — are recovered at
`q < 0.05`, with zero false positives among the 100 background proteins.
At the single-protein level, every spiked homolog appears in one sample
only (`5%` prevalence), so per-protein testing recovers nothing:

``` r

design <- model.matrix(~ factor(samples$group, c("B", "A")))
v_prot <- voom(t(counts), design, lib.size = rowSums(counts), plot = FALSE)
tt_prot <- topTable(eBayes(lmFit(v_prot, design)), coef = 2, number = Inf)
c(
    proteins_q_below_0.05 = sum(tt_prot$adj.P.Val < 0.05),
    smallest_q = round(min(tt_prot$adj.P.Val), 3)
)
#> proteins_q_below_0.05            smallest_q 
#>                 0.000                 0.884
```

### LFQ intensities (`limma-trend`)

In label-free intensity (LFQ / DIA) experiments, detected features span
orders of magnitude (`1e6`–`1e9`) while undetected proteins are `0` or
`NA`. Adding `+1` creates an artificial bimodal gap, and
[`voom()`](https://rdrr.io/pkg/limma/man/voom.html)’s count-based
weights do not apply. Instead, aggregate linear intensities with
[`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md),
normalise sample totals, convert `0` to `NA` to test conditional fold
changes among detected samples (paired with presence/absence tests when
a bin is wholly absent from one arm), and enable `trend = TRUE` in
[`eBayes()`](https://rdrr.io/pkg/limma/man/ebayes.html):

``` r

set.seed(2)
grpe_ids <- annotation$protein[annotation$role == "GrpE"]
tpia_ids <- annotation$protein[annotation$role == "TpiA"]
bg_ids <- annotation$protein[annotation$role == "background"]

# Each sample carries its own <30%-id GrpE and TpiA homolog on a linear LFQ
# scale (~1e7); GrpE is 4x higher in Group A and TpiA is 4x higher in Group B
lfq <- matrix(0, nrow(counts), ncol(counts), dimnames = dimnames(counts))
lfq[, bg_ids] <- exp(rnorm(nrow(lfq) * length(bg_ids), log(1e7), 0.35))
for (i in seq_len(nrow(lfq))) {
    g_id <- grpe_ids[(i - 1L) %% length(grpe_ids) + 1L]
    t_id <- tpia_ids[(i - 1L) %% length(tpia_ids) + 1L]
    fc_a <- if (samples$group[i] == "A") 4 else 1
    fc_b <- if (samples$group[i] == "B") 4 else 1
    lfq[i, g_id] <- fc_a * exp(rnorm(1, log(1e7), 0.35))
    lfq[i, t_id] <- fc_b * exp(rnorm(1, log(1e7), 0.35))
}

run_lfq_limma <- function(m) {
    rel <- m / rowSums(m, na.rm = TRUE)
    rel[rel == 0] <- NA_real_
    grp <- factor(samples$group, c("B", "A"))
    keep <- colSums(!is.na(rel[grp == "A", , drop = FALSE])) >= 3L &
        colSums(!is.na(rel[grp == "B", , drop = FALSE])) >= 3L
    y <- log2(t(rel[, keep, drop = FALSE]))
    des <- model.matrix(~ grp)
    tt <- topTable(
        eBayes(lmFit(y, des), trend = TRUE),
        coef = "grpA", number = Inf, sort.by = "P"
    )
    data.frame(
        feature = rownames(tt), LFC = tt$logFC, p = tt$P.Value, q = tt$adj.P.Val
    )
}

res_lfq_bins <- run_lfq_limma(bin_glom(lfq, bins))
res_lfq_prot <- run_lfq_limma(lfq)
knitr::kable(
    transform(
        res_lfq_bins[res_lfq_bins$q < 0.05, ],
        LFC = round(LFC, 2),
        p = formatC(p, format = "e", digits = 2),
        q = formatC(q, format = "e", digits = 2)
    ),
    row.names = FALSE
)
```

| feature |   LFC | p        | q        |
|:--------|------:|:---------|:---------|
| bin1    | -2.09 | 3.48e-17 | 3.35e-15 |
| bin2    |  1.74 | 3.93e-12 | 1.89e-10 |

``` r

c(protein_lfq_hits = sum(res_lfq_prot$q < 0.05))
#> protein_lfq_hits 
#>                0
```

Each single homolog appears in only one Group-A and one Group-B sample,
leaving per-protein `limma-trend` untestable (`0` hits), whereas
bin-level `limma-trend` recovers both bin2 (`log2FC ~ +2`) and bin1
(`log2FC ~ -2`) at `q < 0.05` with zero false positives.

## Choosing parameters and cost

- **`min_sim`** (default 0.5), **`min_length_ratio`** (default 0.5),
  **`max_evalue`** (default 0.01), **`min_coverage`** (default 0.25),
  **`k_snn`** (default `Inf`), and **`BPPARAM`** (default
  [`BiocParallel::SerialParam()`](https://rdrr.io/pkg/BiocParallel/man/SerialParam-class.html))
  configure
  [`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md).
  `min_sim = 0.5` keeps candidate pairs at or above TM-score’s same-fold
  boundary, skipping ~95% of alignments on typical metaproteomes;
  `min_coverage = 0.25` requires the local alignment to span at least
  25% of both sequences so short promiscuous domains cannot bridge
  distinct multi-domain families while preserving remote homologs;
  default `k_snn = Inf` computes topological overlap across all verified
  edges so large homologous families stay intact under Leiden CPM
  (finite `k_snn` such as `20L` caps node degrees for small or
  alignment-free `max_evalue = Inf` graphs, which splits families larger
  than `~k_snn / resolution` under CPM). Pass
  `BPPARAM = BiocParallel::MulticoreParam(4)` (macOS/Linux) or
  `BPPARAM = BiocParallel::SnowParam(4)` (Windows) to parallelise
  alignments.
- **`resolution`** (default 0.05) of
  [`bin_proteins()`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)
  controls bin granularity under Leiden CPM: two groups share a bin only
  if their mean edge weight, counting non-edges as 0, exceeds
  `resolution`.
- **`alpha`** (default 0.5) and **`sigma`** of
  [`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)
  control sample weights and kernel bandwidths. `alpha = 0.5` uses
  square-root power weights, `1` raw relative abundances, and `0`
  presence/absence. `sigma = NULL` averages three Gaussian kernels at
  the 1%, 10% and 50% quantiles of positive pairwise Euclidean distances
  among unique embeddings, returned as `attr(, "sigma")`.
- **Cost.**
  [`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md),
  [`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md),
  and
  [`plot_embedding_qc()`](https://yixuan39.github.io/embedome/reference/plot_embedding_qc.md)
  operate in 2,048-protein blocks without materialising full
  protein-by-protein dense matrices. Always pass the proteins detected
  in your study rather than an unfiltered search database.

## References

- Anderson (2001). A new method for non-parametric multivariate analysis
  of variance. <https://doi.org/10.1111/j.1442-9993.2001.01070.pp.x>.
- Galperin et al. (2025). COG database update 2024.
  <https://doi.org/10.1093/nar/gkae983>.
- Gretton et al. (2012). A Kernel Two-Sample Test.
  <https://jmlr.org/papers/v13/gretton12a.html>.
- Hamamsy et al. (2024). Protein remote homology detection and
  structural alignment using deep learning.
  <https://doi.org/10.1038/s41587-023-01917-2>.
- Karlin and Altschul (1990). Methods for assessing the statistical
  significance of molecular sequence features by using general scoring
  schemes. <https://doi.org/10.1073/pnas.87.6.2264>.
- Keluskar et al. (2026). TM-Vec 2: Accelerated Protein Homology
  Detection for Structural Similarity.
  <https://doi.org/10.64898/2026.02.05.704073>.
- Law et al. (2014). voom: precision weights unlock linear model
  analysis tools for RNA-seq read counts.
  <https://doi.org/10.1186/gb-2014-15-2-r29>.
- Lin et al. (2023). Evolutionary-scale prediction of atomic-level
  protein structure with a language model.
  <https://doi.org/10.1126/science.ade2574>.
- Ritchie et al. (2015). limma powers differential expression analyses
  for RNA-sequencing and microarray studies.
  <https://doi.org/10.1093/nar/gkv007>.
- Steinegger and Söding (2017). MMseqs2 enables sensitive protein
  sequence searching for the analysis of massive data sets.
  <https://doi.org/10.1038/nbt.3988>.
- Traag, Waltman and van Eck (2019). From Louvain to Leiden:
  guaranteeing well-connected communities.
  <https://doi.org/10.1038/s41598-019-41695-z>.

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
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] limma_3.68.5     ggplot2_4.0.5    vegan_2.7-8      permute_0.10-1  
#> [5] embedome_0.99.0  BiocStyle_2.40.0
#> 
#> loaded via a namespace (and not attached):
#>  [1] gtable_0.3.6        xfun_0.63           bslib_0.12.0       
#>  [4] htmlwidgets_1.6.4   lattice_0.23-1      vctrs_0.7.3        
#>  [7] tools_4.6.2         generics_0.1.4      stats4_4.6.2       
#> [10] parallel_4.6.2      tibble_3.3.1        cluster_2.1.8.3    
#> [13] pkgconfig_2.0.3     Matrix_1.7-6        RColorBrewer_1.1-3 
#> [16] S7_1.0.1            desc_1.4.3          S4Vectors_0.50.3   
#> [19] lifecycle_1.0.5     compiler_4.6.2      farver_2.1.2       
#> [22] textshaping_1.1.0   Biostrings_2.80.2   statmod_1.5.2      
#> [25] Seqinfo_1.2.0       codetools_0.2-20    htmltools_0.5.9    
#> [28] sass_0.5.0          yaml_2.3.12         pkgdown_2.2.1      
#> [31] pillar_1.11.1       crayon_1.5.3        jquerylib_0.1.4    
#> [34] MASS_7.3-66         BiocParallel_1.46.0 cachem_1.1.0       
#> [37] nlme_3.1-171        tidyselect_1.2.1    digest_0.6.39      
#> [40] dplyr_1.2.1         bookdown_0.48       labeling_0.4.3     
#> [43] splines_4.6.2       fastmap_1.2.0       grid_4.6.2         
#> [46] cli_3.6.6           magrittr_2.0.5      withr_3.0.3        
#> [49] scales_1.4.0        pwalign_1.8.0       rmarkdown_2.32     
#> [52] XVector_0.52.0      igraph_2.3.4        otel_0.3.0         
#> [55] ragg_1.5.2          evaluate_1.0.5      knitr_1.52         
#> [58] IRanges_2.46.0      viridisLite_0.4.3   mgcv_1.9-4         
#> [61] rlang_1.3.0         glue_1.8.1          BiocManager_1.30.27
#> [64] BiocGenerics_0.58.1 jsonlite_2.0.0      R6_2.6.1           
#> [67] systemfonts_1.3.5   fs_2.1.0
```
