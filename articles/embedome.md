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

\
`if`` ``(``!`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"BiocManager"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`    `[`install.packages`](https://rdrr.io/r/utils/install.packages.html)`(``"BiocManager"``)`\
`}`\
`BiocManager``::`[`install`](https://bioconductor.github.io/BiocManager/reference/install.html)`(``"embedome"``, dependencies ``=`` ``TRUE``)`

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`embedome`](https://yixuan39.github.io/embedome/)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`vegan`](https://vegandevs.github.io/vegan/)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`ggplot2`](https://ggplot2.tidyverse.org)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`limma`](https://bioinf.wehi.edu.au/limma/)`)`\
[`data`](https://rdrr.io/r/utils/data.html)`(``simulate_cog``, package ``=`` ``"embedome"``)`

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

\
`fasta`` ``<-`` `[`system.file`](https://rdrr.io/r/base/system.file.html)`(``"extdata"``, ``"simulate_cog.fasta"``, package ``=`` ``"embedome"``)`\
`seqs`` ``<-`` `[`read_fasta`](https://yixuan39.github.io/embedome/reference/read_fasta.md)`(``fasta``)`\
[`length`](https://rdrr.io/r/base/length.html)`(``seqs``)`\
`#> [1] 120`\
[`head`](https://rdrr.io/r/utils/head.html)`(`[`names`](https://rdrr.io/r/base/names.html)`(``seqs``)``, ``3``)`\
`#> [1] "UXE58635.1"     "CDZ16608.1"     "WP_306719158.1"`\
\
`# not run: downloads the Python environment and weights (~210 MB) on first use`\
`# proteins <- embed_proteins(fasta) # default model = "tmvec2"`\
`proteins`` ``<-`` ``simulate_cog``$``proteins`\
`proteins`\
`#> AAStringSet object of length 120:`\
`#>       width seq                                             names               `\
`#>   [1]   211 ``M``N``V``D``Q``V``NS``D``C``PP``T``E``F``P``V``D``S``D``Q``I``...``G``F``R``Y``G``N``R``IL``R``P``EE``VII``F``K``Y``HK``A`` UXE58635.1`\
`#>   [2]   218 ``M``K``TNN``E``V``T``D``NSN``K``E``V``N``E``S``G``E``V``T``...``L``Q``K``G``Y``IL``N``G``R``LI``R``P``ALVIV``N``KH`` CDZ16608.1`\
`#>   [3]   219 ``MA``E``Q``K``D``I``N``M``EE``AV``K``ED``S``I``N``K``ED``...``E``LL``K``G``Y``M``Y``R``D``T``VV``RH``S``MVAVV``S`` WP_306719158.1`\
`#>   [4]   186 ``M``FF``E``QT``VL``F``DDE``N``H``E``S``A``QQNS``A``...``L``R``N``G``Y``MI``G``N``R``C``L``R``TS``LVIV``N``K``L`` WP_231158789.1`\
`#>   [5]   217 ``M``D``K``T``K``N``K``D``Q``V``K``N``D``Q``D``N``D``Y``LLL``D``...``V``S``KK``II``K``N``I``D``N``D``N``K``ED``T``K``G``DE``V`` WP_196817319.1`\
`#>   ...   ... ...`\
`#> [116]   251 ``M``K``QT``I``Y``NQ``L``T``E``KKR``T``G``RR``S``F``T``V``...``I``E``K``D``TS``LI``K``E``M``SN``AV``H``S``V``P``VLI`` WP_147190948.1`\
`#> [117]   243 ``M``R``F``L``G``I``D``L``G``W``SS``G``A``S``G``L``CC``LA``W``...``Q``VL``G``N``E``Q``E``G``Y``IVV``P``HRR``S``AL``S``A`` WAS06381.1`\
`#> [118]   706 ``M``T``D``TNT``A``P``F``D``TS``AL``G``ST``LI``D``GG``...``VVM``Q``A``S``P``F``G``L``T``A``P``L``R``A``KR``T``L``GG`` WP_002517889.1`\
`#> [119]   250 ``ML``KR``LI``Y``S``LLVLLALML``C``T``ALL``...``Q``LL``E``L``ED``L``ST``V``PP``L``R``N``A``R``A``S``G``H`` WP_130593660.1`\
`#> [120]   251 ``MII``QNN``EE``L``D``G``L``K``E``I``G``K``I``C``AII``...``A``Q``I``E``H``T``IVV``T``K``E``GP``LLL``T``K``L``ED`` WP_048540673.1`\
[`dim`](https://rdrr.io/r/base/dim.html)`(``S4Vectors``::`[`mcols`](https://rdrr.io/pkg/S4Vectors/man/Vector-class.html)`(``proteins``)``$``embedding``)`\
`#> [1] 120 512`\
`S4Vectors``::`[`metadata`](https://rdrr.io/pkg/S4Vectors/man/Annotated-class.html)`(``proteins``)``$``model`\
`#> [1] "tmvec2"`

[`plot_embedding_qc()`](https://yixuan39.github.io/embedome/reference/plot_embedding_qc.md)
inspects each protein’s nearest-neighbour cosine similarity in blocks of
2,048 proteins relative to the `min_sim = 0.5` same-fold threshold:

\
`annotation`` ``<-`` ``simulate_cog``$``annotation`\
`grp_label`` ``<-`` `[`ifelse`](https://rdrr.io/r/base/ifelse.html)`(`\
`    ``annotation``$``role`` ``==`` ``"background"``, ``"background"``, ``annotation``$``role`\
`)`\
[`plot_embedding_qc`](https://yixuan39.github.io/embedome/reference/plot_embedding_qc.md)`(``proteins``, min_sim ``=`` ``0.5``, group ``=`` ``grp_label``)`

![](embedome_files/figure-html/qc-embed-1.png)

### Counts, sample metadata and ground-truth annotation

\
`counts`` ``<-`` ``simulate_cog``$``counts`\
`samples`` ``<-`` ``simulate_cog``$``samples`\
`counts``[``1``:``3``, ``1``:``4``]`\
`#>     UXE58635.1 CDZ16608.1 WP_306719158.1 WP_231158789.1`\
`#> A01        922          0              0              0`\
`#> A02          0       1482              0              0`\
`#> A03          0          0            298              0`\
[`head`](https://rdrr.io/r/utils/head.html)`(``samples``, ``3``)`\
`#>     sample group spiked_role spiked_protein`\
`#> A01    A01     A        GrpE     UXE58635.1`\
`#> A02    A02     A        GrpE     CDZ16608.1`\
`#> A03    A03     A        GrpE WP_306719158.1`\
[`table`](https://rdrr.io/r/base/table.html)`(``annotation``$``role``)`\
`#> `\
`#> background       GrpE       TpiA `\
`#>        100         10         10`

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

Scoring the bins against the held-out `GrpE` and `TpiA` labels shows
whether each 10-protein `<30%`-identity family is recovered without
contamination from background proteins:

\
`score_role`` ``<-`` ``function``(``r``)`` ``{`\
`    ``ids`` ``<-`` ``annotation``$``protein``[``annotation``$``role`` ``==`` ``r``]`\
`    ``b`` ``<-`` `[`names`](https://rdrr.io/r/base/names.html)`(`[`which.max`](https://rdrr.io/r/base/which.min.html)`(`[`table`](https://rdrr.io/r/base/table.html)`(``bins``$``membership``[``ids``]``)``)``)`\
`    `[`c`](https://rdrr.io/r/base/c.html)`(`\
`        bin ``=`` ``b``,`\
`        coherence ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(`[`mean`](https://rdrr.io/r/base/mean.html)`(``bins``$``membership``[``ids``]`` ``==`` ``b``)``, ``3``)``,`\
`        purity ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(`[`mean`](https://rdrr.io/r/base/mean.html)`(``bins``$``clusters``[[``b``]``]`` `[`%in%`](https://rdrr.io/r/base/match.html)` ``ids``)``, ``3``)`\
`    ``)`\
`}`\
[`rbind`](https://rdrr.io/r/base/cbind.html)`(``GrpE ``=`` ``score_role``(``"GrpE"``)``, TpiA ``=`` ``score_role``(``"TpiA"``)``)`\
`#>      bin    coherence purity`\
`#> GrpE "bin2" "0.9"     "1"   `\
`#> TpiA "bin1" "1"       "1"`

Both remote-homolog families (`GrpE` and `TpiA`) are recovered as pure
bins.
[`plot_bin_similarity()`](https://yixuan39.github.io/embedome/reference/plot_bin_similarity.md)
combines the pairwise edge heatmap with the average-linkage dendrogram
above it (colouring missing edges in light grey) so weakly attached
outliers or merged sub-clades are immediately visible:

\
`grpe_bin`` ``<-`` ``score_role``(``"GrpE"``)``[[``"bin"``]``]`\
`tpia_bin`` ``<-`` ``score_role``(``"TpiA"``)``[[``"bin"``]``]`\
[`plot_bin_similarity`](https://yixuan39.github.io/embedome/reference/plot_bin_similarity.md)`(``bins``, ``grpe_bin``, ``S``)`

![](embedome_files/figure-html/bin-plot-1.png)

## Beta diversity

Three sample distances are compared on the same count table:
[`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)
(default `alpha = 0.5` square-root power weighting, three-scale Gaussian
kernel), protein-level Bray-Curtis, and bin-level Bray-Curtis:

\
`relative`` ``<-`` ``counts`` ``/`` `[`rowSums`](https://rdrr.io/r/base/colSums.html)`(``counts``)`\
`D`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
`    MMD ``=`` `[`sample_mmd`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)`(``counts``, ``proteins``)``,`\
``     `Bray-Curtis (protein)`  ```=`` `[`vegdist`](https://vegandevs.github.io/vegan/reference/vegdist.html)`(``relative``, ``"bray"``)``,`\
``     `Bray-Curtis (bins)`  ```=`` `[`vegdist`](https://vegandevs.github.io/vegan/reference/vegdist.html)`(`[`bin_glom`](https://yixuan39.github.io/embedome/reference/bin_glom.md)`(``relative``, ``bins``)``, ``"bray"``)`\
`)`

### PERMANOVA

\
`beta_stats`` ``<-`` `[`t`](https://rdrr.io/r/base/t.html)`(`[`vapply`](https://rdrr.io/r/base/lapply.html)`(``D``, ``function``(``d``)`` ``{`\
`    `[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`\
`    ``ad`` ``<-`` `[`adonis2`](https://vegandevs.github.io/vegan/reference/adonis.html)`(``d`` ``~`` ``group``, data ``=`` ``samples``)`\
`    `[`c`](https://rdrr.io/r/base/c.html)`(``R2 ``=`` ``ad``$``R2``[``1``]``, p ``=`` ``ad``$``` `Pr(>F)` ```[``1``]``)`\
`}``, `[`numeric`](https://rdrr.io/r/base/numeric.html)`(``2``)``)``)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(``beta_stats``, digits ``=`` ``3``)`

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

\
`panels`` ``<-`` `[`lapply`](https://rdrr.io/r/base/lapply.html)`(`[`names`](https://rdrr.io/r/base/names.html)`(``D``)``, ``function``(``k``)`` ``{`\
`    ``p`` ``<-`` `[`plot_pcoa`](https://yixuan39.github.io/embedome/reference/plot_pcoa.md)`(``D``[[``k``]``]``, color ``=`` ``samples``$``group``)`\
`    ``lbl`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``k``, ``"\n"``, ``p``$``labels``$``x``, ``", "``, ``p``$``labels``$``y``)`\
`    `[`transform`](https://rdrr.io/r/base/transform.html)`(``p``$``data``, distance ``=`` ``lbl``)`\
`}``)`\
`pcoa_df`` ``<-`` `[`do.call`](https://rdrr.io/r/base/do.call.html)`(``rbind``, ``panels``)`\
`pcoa_df``$``distance`` ``<-`` `[`factor`](https://rdrr.io/r/base/factor.html)`(``pcoa_df``$``distance``, `[`unique`](https://rdrr.io/r/base/unique.html)`(``pcoa_df``$``distance``)``)`\
`hull`` ``<-`` `[`do.call`](https://rdrr.io/r/base/do.call.html)`(``rbind``, `[`lapply`](https://rdrr.io/r/base/lapply.html)`(`[`split`](https://rdrr.io/r/base/split.html)`(``pcoa_df``, ``~`` ``distance`` ``+`` ``label``)``, ``function``(``d``)`` ``{`\
`    ``d``[`[`chull`](https://rdrr.io/r/grDevices/chull.html)`(``d``$``PCo1``, ``d``$``PCo2``)``, ``]`\
`}``)``)`\
[`ggplot`](https://ggplot2.tidyverse.org/reference/ggplot.html)`(``pcoa_df``, `[`aes`](https://ggplot2.tidyverse.org/reference/aes.html)`(``PCo1``, ``PCo2``, colour ``=`` ``label``)``)`` ``+`\
`    `[`geom_point`](https://ggplot2.tidyverse.org/reference/geom_point.html)`(``size ``=`` ``2``)`` ``+`\
`    `[`geom_polygon`](https://ggplot2.tidyverse.org/reference/geom_polygon.html)`(``data ``=`` ``hull``, fill ``=`` ``NA``)`` ``+`\
`    `[`facet_wrap`](https://ggplot2.tidyverse.org/reference/facet_wrap.html)`(``~``distance``, scales ``=`` ``"free"``)`` ``+`\
`    `[`labs`](https://ggplot2.tidyverse.org/reference/labs.html)`(``x ``=`` ``"PCo1"``, y ``=`` ``"PCo2"``, colour ``=`` ``"Group"``)`` ``+`\
`    `[`theme_minimal`](https://ggplot2.tidyverse.org/reference/ggtheme.html)`(``)`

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

\
`bin_counts`` ``<-`` `[`bin_glom`](https://yixuan39.github.io/embedome/reference/bin_glom.md)`(``counts``, ``bins``)`\
\
`run_voom`` ``<-`` ``function``(``m``)`` ``{`\
`    ``lib`` ``<-`` `[`rowSums`](https://rdrr.io/r/base/colSums.html)`(``m``)`\
`    ``seen`` ``<-`` `[`colMeans`](https://rdrr.io/r/base/colSums.html)`(``m`` ``>`` ``0``)`` ``>=`` ``0.1`\
`    ``group`` ``<-`` `[`factor`](https://rdrr.io/r/base/factor.html)`(``samples``$``group``, `[`c`](https://rdrr.io/r/base/c.html)`(``"B"``, ``"A"``)``)`\
`    ``design`` ``<-`` `[`model.matrix`](https://rdrr.io/r/stats/model.matrix.html)`(``~`` ``group``)`\
`    ``v`` ``<-`` `[`voom`](https://rdrr.io/pkg/limma/man/voom.html)`(`[`t`](https://rdrr.io/r/base/t.html)`(``m``[``, ``seen``, drop ``=`` ``FALSE``]``)``, ``design``, lib.size ``=`` ``lib``, plot ``=`` ``FALSE``)`\
`    ``tt`` ``<-`` `[`topTable`](https://rdrr.io/pkg/limma/man/toptable.html)`(`\
`        `[`eBayes`](https://rdrr.io/pkg/limma/man/ebayes.html)`(`[`lmFit`](https://rdrr.io/pkg/limma/man/lmFit.html)`(``v``, ``design``)``)``, coef ``=`` ``"groupA"``, number ``=`` ``Inf``, sort.by ``=`` ``"P"`\
`    ``)`\
`    `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`\
`        feature ``=`` `[`rownames`](https://rdrr.io/r/base/colnames.html)`(``tt``)``, LFC ``=`` ``tt``$``logFC``, p ``=`` ``tt``$``P.Value``, q ``=`` ``tt``$``adj.P.Val`\
`    ``)`\
`}`\
\
`res_bins`` ``<-`` ``run_voom``(``bin_counts``)`\
`sig_bins`` ``<-`` `[`transform`](https://rdrr.io/r/base/transform.html)`(`\
`    ``res_bins``[``res_bins``$``q`` ``<`` ``0.05``, ``]``,`\
`    LFC ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(``LFC``, ``2``)``,`\
`    p ``=`` `[`formatC`](https://rdrr.io/r/base/formatc.html)`(``p``, format ``=`` ``"e"``, digits ``=`` ``2``)``,`\
`    q ``=`` `[`formatC`](https://rdrr.io/r/base/formatc.html)`(``q``, format ``=`` ``"e"``, digits ``=`` ``2``)`\
`)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(``sig_bins``, row.names ``=`` ``FALSE``)`

| feature |    LFC | p        | q        |
|:--------|-------:|:---------|:---------|
| bin1    | -10.77 | 2.45e-23 | 2.35e-21 |
| bin2    |   9.71 | 2.35e-05 | 1.13e-03 |

Both ground-truth bins — bin2 (`GrpE`, positive LFC in group A) and bin1
(`TpiA`, negative LFC, enriched in group B) — are recovered at
`q < 0.05`, with zero false positives among the 100 background proteins.
At the single-protein level, every spiked homolog appears in one sample
only (`5%` prevalence), so per-protein testing recovers nothing:

\
`design`` ``<-`` `[`model.matrix`](https://rdrr.io/r/stats/model.matrix.html)`(``~`` `[`factor`](https://rdrr.io/r/base/factor.html)`(``samples``$``group``, `[`c`](https://rdrr.io/r/base/c.html)`(``"B"``, ``"A"``)``)``)`\
`v_prot`` ``<-`` `[`voom`](https://rdrr.io/pkg/limma/man/voom.html)`(`[`t`](https://rdrr.io/r/base/t.html)`(``counts``)``, ``design``, lib.size ``=`` `[`rowSums`](https://rdrr.io/r/base/colSums.html)`(``counts``)``, plot ``=`` ``FALSE``)`\
`tt_prot`` ``<-`` `[`topTable`](https://rdrr.io/pkg/limma/man/toptable.html)`(`[`eBayes`](https://rdrr.io/pkg/limma/man/ebayes.html)`(`[`lmFit`](https://rdrr.io/pkg/limma/man/lmFit.html)`(``v_prot``, ``design``)``)``, coef ``=`` ``2``, number ``=`` ``Inf``)`\
[`c`](https://rdrr.io/r/base/c.html)`(`\
`    proteins_q_below_0.05 ``=`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``tt_prot``$``adj.P.Val`` ``<`` ``0.05``)``,`\
`    smallest_q ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(`[`min`](https://rdrr.io/r/base/Extremes.html)`(``tt_prot``$``adj.P.Val``)``, ``3``)`\
`)`\
`#> proteins_q_below_0.05            smallest_q `\
`#>                 0.000                 0.884`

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

\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``2``)`\
`grpe_ids`` ``<-`` ``annotation``$``protein``[``annotation``$``role`` ``==`` ``"GrpE"``]`\
`tpia_ids`` ``<-`` ``annotation``$``protein``[``annotation``$``role`` ``==`` ``"TpiA"``]`\
`bg_ids`` ``<-`` ``annotation``$``protein``[``annotation``$``role`` ``==`` ``"background"``]`\
\
`# Each sample carries its own <30%-id GrpE and TpiA homolog on a linear LFQ`\
`# scale (~1e7); GrpE is 4x higher in Group A and TpiA is 4x higher in Group B`\
`lfq`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``0``, `[`nrow`](https://rdrr.io/r/base/nrow.html)`(``counts``)``, `[`ncol`](https://rdrr.io/r/base/nrow.html)`(``counts``)``, dimnames ``=`` `[`dimnames`](https://rdrr.io/r/base/dimnames.html)`(``counts``)``)`\
`lfq``[``, ``bg_ids``]`` ``<-`` `[`exp`](https://rdrr.io/r/base/Log.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(`[`nrow`](https://rdrr.io/r/base/nrow.html)`(``lfq``)`` ``*`` `[`length`](https://rdrr.io/r/base/length.html)`(``bg_ids``)``, `[`log`](https://rdrr.io/r/base/Log.html)`(``1e7``)``, ``0.35``)``)`\
`for`` ``(``i`` ``in`` `[`seq_len`](https://rdrr.io/r/base/seq.html)`(`[`nrow`](https://rdrr.io/r/base/nrow.html)`(``lfq``)``)``)`` ``{`\
`    ``g_id`` ``<-`` ``grpe_ids``[``(``i`` ``-`` ``1L``)`` `[`%%`](https://rdrr.io/r/base/Arithmetic.html)` `[`length`](https://rdrr.io/r/base/length.html)`(``grpe_ids``)`` ``+`` ``1L``]`\
`    ``t_id`` ``<-`` ``tpia_ids``[``(``i`` ``-`` ``1L``)`` `[`%%`](https://rdrr.io/r/base/Arithmetic.html)` `[`length`](https://rdrr.io/r/base/length.html)`(``tpia_ids``)`` ``+`` ``1L``]`\
`    ``fc_a`` ``<-`` ``if`` ``(``samples``$``group``[``i``]`` ``==`` ``"A"``)`` ``4`` ``else`` ``1`\
`    ``fc_b`` ``<-`` ``if`` ``(``samples``$``group``[``i``]`` ``==`` ``"B"``)`` ``4`` ``else`` ``1`\
`    ``lfq``[``i``, ``g_id``]`` ``<-`` ``fc_a`` ``*`` `[`exp`](https://rdrr.io/r/base/Log.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``1``, `[`log`](https://rdrr.io/r/base/Log.html)`(``1e7``)``, ``0.35``)``)`\
`    ``lfq``[``i``, ``t_id``]`` ``<-`` ``fc_b`` ``*`` `[`exp`](https://rdrr.io/r/base/Log.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``1``, `[`log`](https://rdrr.io/r/base/Log.html)`(``1e7``)``, ``0.35``)``)`\
`}`\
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
`res_lfq_bins`` ``<-`` ``run_lfq_limma``(`[`bin_glom`](https://yixuan39.github.io/embedome/reference/bin_glom.md)`(``lfq``, ``bins``)``)`\
`res_lfq_prot`` ``<-`` ``run_lfq_limma``(``lfq``)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(`\
`    `[`transform`](https://rdrr.io/r/base/transform.html)`(`\
`        ``res_lfq_bins``[``res_lfq_bins``$``q`` ``<`` ``0.05``, ``]``,`\
`        LFC ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(``LFC``, ``2``)``,`\
`        p ``=`` `[`formatC`](https://rdrr.io/r/base/formatc.html)`(``p``, format ``=`` ``"e"``, digits ``=`` ``2``)``,`\
`        q ``=`` `[`formatC`](https://rdrr.io/r/base/formatc.html)`(``q``, format ``=`` ``"e"``, digits ``=`` ``2``)`\
`    ``)``,`\
`    row.names ``=`` ``FALSE`\
`)`

| feature |   LFC | p        | q        |
|:--------|------:|:---------|:---------|
| bin1    | -2.09 | 3.48e-17 | 3.35e-15 |
| bin2    |  1.74 | 3.93e-12 | 1.89e-10 |

\
[`c`](https://rdrr.io/r/base/c.html)`(``protein_lfq_hits ``=`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``res_lfq_prot``$``q`` ``<`` ``0.05``)``)`\
`#> protein_lfq_hits `\
`#>                0`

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
