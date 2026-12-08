# Clustering benchmark

For sample-level beta diversity,
[`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)
works directly on continuous protein embeddings without clustering or
sequence alignment (see [Beta
diversity](https://yixuan39.github.io/embedome/articles/beta_benchmark.md)).
When discrete protein bins are needed for abundance aggregation and
differential abundance
([`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md) +
`limma`: `limma-voom` for spectral counts, `limma-trend` for LFQ
intensities), why combine TM-Vec representations with alignment and
topological overlap instead of clustering by sequence identity or local
alignment `E-value` alone?

1.  **Blocking multi-domain chaining**: a single shared accessory,
    repeat or anchoring domain (`70–180 aa`) produces highly significant
    local alignments (E \ll 0.01), chaining single-domain and
    multi-domain fusion proteins into chimeric clusters. Whole-protein
    `TM-Vec >= 0.5`, `min_length_ratio = 0.5`, and bidirectional local
    alignment coverage `min_coverage = 0.25` enforce compatible global
    architecture without fragmenting remote homologs.
2.  **Separating intra-superfamily paralogs**: sister families inside
    large superfamilies (e.g. ABC transporter ATPases, two-component
    response regulators, SAM-dependent methyltransferases) share
    conserved sequence motifs that pass E \le 0.01; weighting edges by
    topological overlap ([Ravasz et al. 2002](#ref-ravasz2002tom)) times
    predicted TM-score suppresses sparse cross-family bridges.
3.  **Twilight-zone sensitivity and pure-R efficiency**: below 30%
    sequence identity, heuristic k-mer search ([Steinegger and Söding
    2017](#ref-steinegger2017mmseqs2)) misses remote pairs when
    intermediate stepping-stone homologs are absent. Reusing the
    embeddings already computed for
    [`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md),
    `min_sim = 0.5` eliminates ~95% of all \binom{N}{2} pairs in a fast
    matrix product so exact Smith-Waterman ([Smith and Waterman
    1981](#ref-smith1981local)) runs directly in R without external CLI
    aligners.

This page compares five methods under the **exact same Leiden CPM
parameters** (`bin_proteins(..., resolution = 0.05)` ([Traag et al.
2019](#ref-traag2019leiden))) across **NCBI COG 2024** ([Galperin et al.
2025](#ref-galperin2025cog)), **CATH v4.3 FunFams** ([Sillitoe et al.
2021](#ref-sillitoe2021cath); [Das et al. 2015](#ref-das2015funfam)),
and **UniProtKB/Swiss-Prot EC4** ([The UniProt Consortium
2025](#ref-uniprot2025)).

Show code

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`embedome`](https://yixuan39.github.io/embedome/)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`ggplot2`](https://ggplot2.tidyverse.org)`)`\
`bp`` ``<-`` ``BiocParallel``::`[`MulticoreParam`](https://rdrr.io/pkg/BiocParallel/man/MulticoreParam-class.html)`(``BiocParallel``::`[`multicoreWorkers`](https://rdrr.io/pkg/BiocParallel/man/MulticoreParam-class.html)`(``)``)`

## Benchmark datasets

All three datasets in
[`curated/`](https://github.com/Yixuan39/embedome/tree/gh-pages/curated)
are deduplicated below 30–35% sequence identity and combine remote
orthologs, dense intra-superfamily paralogs, multi-domain architectures,
and singleton decoys:

1.  **NCBI COG 2024** (`curated/clustering_cog.rds`): five bacterial
    domain-fusion trios (`COG_A`, `COG_B`, and full-length two-domain
    `COG_A+COG_B`: `FadB`, `GGDEF+EAL`, `HisK+CheY`, `GuaA`, `PolA`), 14
    sister paralogous COGs across SAM-dependent methyltransferases,
    radical SAM enzymes and ABC permeases, 15 `< 30%`-id remote ortholog
    triplets, and singleton COG decoys.
2.  **CATH v4.3 FunFams** (`curated/clustering_cath.rds`):
    `< 35%`-identity pre-segmented prokaryotic single domains across
    multi-FunFam superfamilies (`DOPS >= 70`; Rossmann, P-loop NTPase,
    TIM barrel, winged-helix, CheY-like regulators), remote FunFam
    triplets, and singleton decoys.
3.  **Swiss-Prot EC4** (`curated/clustering_ec.rds`): `< 35%`-identity
    reviewed bacterial enzymes across 19 diverse EC4 families, 20
    paralogous SAM-dependent methyltransferase families (`EC 2.1.1.*`),
    and singleton EC4 decoys.

Show code

\
`cog_d``  ``<-`` `[`readRDS`](https://rdrr.io/r/base/readRDS.html)`(`[`file.path`](https://rdrr.io/r/base/file.path.html)`(``"curated"``, ``"clustering_cog.rds"``)``)`\
`cath_d`` ``<-`` `[`readRDS`](https://rdrr.io/r/base/readRDS.html)`(`[`file.path`](https://rdrr.io/r/base/file.path.html)`(``"curated"``, ``"clustering_cath.rds"``)``)`\
`ec_d``   ``<-`` `[`readRDS`](https://rdrr.io/r/base/readRDS.html)`(`[`file.path`](https://rdrr.io/r/base/file.path.html)`(``"curated"``, ``"clustering_ec.rds"``)``)`\
\
`datasets`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
``     `NCBI COG 2024`  ```=`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
`        proteins ``=`` ``cog_d``$``proteins``,`\
`        proteins_tmvec2 ``=`` ``cog_d``$``proteins_tmvec2``,`\
`        label ``=`` `[`setNames`](https://rdrr.io/r/stats/setNames.html)`(``cog_d``$``annotation``$``cog``, ``cog_d``$``annotation``$``protein``)``,`\
`        stratum ``=`` `[`setNames`](https://rdrr.io/r/stats/setNames.html)`(``cog_d``$``annotation``$``stratum``, ``cog_d``$``annotation``$``protein``)``,`\
`        mmseqs30 ``=`` `[`setNames`](https://rdrr.io/r/stats/setNames.html)`(``cog_d``$``annotation``$``mmseqs30``, ``cog_d``$``annotation``$``protein``)``,`\
`        hits ``=`` ``cog_d``$``hits`\
`    ``)``,`\
``     `CATH v4.3 FunFams`  ```=`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
`        proteins ``=`` ``cath_d``$``proteins``,`\
`        proteins_tmvec2 ``=`` ``cath_d``$``proteins_tmvec2``,`\
`        label ``=`` `[`setNames`](https://rdrr.io/r/stats/setNames.html)`(``cath_d``$``annotation``$``family``, ``cath_d``$``annotation``$``domain``)``,`\
`        stratum ``=`` `[`setNames`](https://rdrr.io/r/stats/setNames.html)`(``cath_d``$``annotation``$``stratum``, ``cath_d``$``annotation``$``domain``)``,`\
`        mmseqs30 ``=`` `[`setNames`](https://rdrr.io/r/stats/setNames.html)`(``cath_d``$``annotation``$``mmseqs30``, ``cath_d``$``annotation``$``domain``)``,`\
`        hits ``=`` ``cath_d``$``hits`\
`    ``)``,`\
``     `Swiss-Prot EC4`  ```=`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
`        proteins ``=`` ``ec_d``$``proteins``,`\
`        proteins_tmvec2 ``=`` ``ec_d``$``proteins_tmvec2``,`\
`        label ``=`` `[`setNames`](https://rdrr.io/r/stats/setNames.html)`(``ec_d``$``annotation``$``ec4``, ``ec_d``$``annotation``$``protein``)``,`\
`        stratum ``=`` `[`setNames`](https://rdrr.io/r/stats/setNames.html)`(``ec_d``$``annotation``$``stratum``, ``ec_d``$``annotation``$``protein``)``,`\
`        mmseqs30 ``=`` `[`setNames`](https://rdrr.io/r/stats/setNames.html)`(``ec_d``$``annotation``$``mmseqs30``, ``ec_d``$``annotation``$``protein``)``,`\
`        hits ``=`` ``ec_d``$``hits`\
`    ``)`\
`)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(`[`do.call`](https://rdrr.io/r/base/do.call.html)`(``rbind``, `[`lapply`](https://rdrr.io/r/base/lapply.html)`(``datasets``, ``function``(``x``)`` ``{`\
`    `[`c`](https://rdrr.io/r/base/c.html)`(``proteins ``=`` `[`length`](https://rdrr.io/r/base/length.html)`(``x``$``proteins``)``,`\
`      families ``=`` `[`length`](https://rdrr.io/r/base/length.html)`(`[`unique`](https://rdrr.io/r/base/unique.html)`(``x``$``label``)``)``,`\
`      mmseqs30_clusters ``=`` `[`length`](https://rdrr.io/r/base/length.html)`(`[`unique`](https://rdrr.io/r/base/unique.html)`(``x``$``mmseqs30``)``)``)`\
`}``)``)``)`

|                   | proteins | families | mmseqs30_clusters |
|:------------------|---------:|---------:|------------------:|
| NCBI COG 2024     |      202 |       68 |               180 |
| CATH v4.3 FunFams |      120 |       76 |               100 |
| Swiss-Prot EC4    |      199 |      117 |               164 |

## Methods

| Method | Edges | Weights | Clustering |
|----|----|----|----|
| `MMseqs2 30%` | 30% identity, 80% coverage ([Steinegger and Söding 2017](#ref-steinegger2017mmseqs2)) | none | greedy set cover |
| `E-value only` | MMseqs2 search, E \le 0.01 | binary (`1`) | Leiden CPM, `resolution = 0.05` |
| `embedome (fast, no align)` | TM-Vec \ge 0.65, length ratio \ge 0.5 | top-20 SNN \times TM-Vec | Leiden CPM, `resolution = 0.05` |
| `embedome (tmvec2)` | TM-Vec 2 \ge 0.5, length ratio \ge 0.5, `pwalign` E \le 0.01, coverage \ge 0.25 | TOM \times TM-Vec 2 | Leiden CPM, `resolution = 0.05` |
| `embedome (tmvec)` | TM-Vec \ge 0.5, length ratio \ge 0.5, `pwalign` E \le 0.01, coverage \ge 0.25 | TOM \times TM-Vec | Leiden CPM, `resolution = 0.05` |

Show code

\
`evalue_graph`` ``<-`` ``function``(``ids``, ``hits``)`` ``{`\
`    ``i`` ``<-`` `[`match`](https://rdrr.io/r/base/match.html)`(``hits``$``query``, ``ids``)`\
`    ``j`` ``<-`` `[`match`](https://rdrr.io/r/base/match.html)`(``hits``$``target``, ``ids``)`\
`    ``A`` ``<-`` ``Matrix``::`[`sparseMatrix`](https://rdrr.io/pkg/Matrix/man/sparseMatrix.html)`(``i ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``i``, ``j``)``, j ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``j``, ``i``)``, x ``=`` ``1``,`\
`        dims ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`[`length`](https://rdrr.io/r/base/length.html)`(``ids``)``, `[`length`](https://rdrr.io/r/base/length.html)`(``ids``)``)``, dimnames ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``ids``, ``ids``)``)`\
`    ``if`` ``(`[`length`](https://rdrr.io/r/base/length.html)`(``A``@``x``)``)`` ``A``@``x``[``]`` ``<-`` ``1`\
`    ``Matrix``::``diag``(``A``)`` ``<-`` ``1`\
`    ``Matrix``::`[`forceSymmetric`](https://rdrr.io/pkg/Matrix/man/forceSymmetric-methods.html)`(``A``, uplo ``=`` ``"U"``)`\
`}`\
\
`run_all`` ``<-`` ``function``(``ds``)`` ``{`\
`    ``ids`` ``<-`` `[`names`](https://rdrr.io/r/base/names.html)`(``ds``$``proteins``)`\
`    ``A_ev`` ``<-`` ``evalue_graph``(``ids``, ``ds``$``hits``)`\
`    ``S_fast`` ``<-`` `[`protein_similarity`](https://yixuan39.github.io/embedome/reference/protein_similarity.md)`(``ds``$``proteins``, min_sim ``=`` ``0.65``,`\
`        max_evalue ``=`` ``Inf``, k_snn ``=`` ``20L``, progress ``=`` ``FALSE``)`\
`    ``S_tmvec2`` ``<-`` `[`protein_similarity`](https://yixuan39.github.io/embedome/reference/protein_similarity.md)`(``ds``$``proteins_tmvec2``, BPPARAM ``=`` ``bp``,`\
`        progress ``=`` ``FALSE``)`\
`    ``S_rep`` ``<-`` `[`protein_similarity`](https://yixuan39.github.io/embedome/reference/protein_similarity.md)`(``ds``$``proteins``, BPPARAM ``=`` ``bp``,`\
`        progress ``=`` ``FALSE``)`\
`    `[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`\
`    ``b_ev`` ``<-`` `[`bin_proteins`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)`(``A_ev``, resolution ``=`` ``0.05``)`\
`    `[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`\
`    ``b_fast`` ``<-`` `[`bin_proteins`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)`(``S_fast``, resolution ``=`` ``0.05``)`\
`    `[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`\
`    ``b_tmvec2`` ``<-`` `[`bin_proteins`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)`(``S_tmvec2``, resolution ``=`` ``0.05``)`\
`    `[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`\
`    ``b_rep`` ``<-`` `[`bin_proteins`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)`(``S_rep``, resolution ``=`` ``0.05``)`\
`    `[`list`](https://rdrr.io/r/base/list.html)`(`\
`        memberships ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
``             `MMseqs2 30%`  ```=`` ``ds``$``mmseqs30``[``ids``]``,`\
``             `E-value only`  ```=`` ``b_ev``$``membership``,`\
``             `embedome (fast, no align)`  ```=`` ``b_fast``$``membership``,`\
``             `embedome (tmvec2)`  ```=`` ``b_tmvec2``$``membership``,`\
``             `embedome (tmvec)`  ```=`` ``b_rep``$``membership`\
`        ``)``,`\
`        S_rep ``=`` ``S_rep``,`\
`        bins_rep ``=`` ``b_rep`\
`    ``)`\
`}`\
\
`results`` ``<-`` `[`lapply`](https://rdrr.io/r/base/lapply.html)`(``datasets``, ``run_all``)`

## Results

Pairwise **precision**, **recall**, **F1**, and chance-corrected
**Adjusted Rand Index (ARI)** ([Hubert and Arabie
1985](#ref-hubert1985ari)) evaluate all \binom{N}{2} protein pairs
against the held-out reference families:

Show code

\
`scores`` ``<-`` ``function``(``m``, ``lab``)`` ``{`\
`    ``tab`` ``<-`` `[`table`](https://rdrr.io/r/base/table.html)`(``m``, ``lab``[`[`names`](https://rdrr.io/r/base/names.html)`(``m``)``]``)`\
`    ``tp`` ``<-`` `[`sum`](https://rdrr.io/r/base/sum.html)`(`[`choose`](https://rdrr.io/r/base/Special.html)`(``tab``, ``2``)``)`\
`    ``sum_r`` ``<-`` `[`sum`](https://rdrr.io/r/base/sum.html)`(`[`choose`](https://rdrr.io/r/base/Special.html)`(`[`rowSums`](https://rdrr.io/r/base/colSums.html)`(``tab``)``, ``2``)``)`\
`    ``sum_c`` ``<-`` `[`sum`](https://rdrr.io/r/base/sum.html)`(`[`choose`](https://rdrr.io/r/base/Special.html)`(`[`colSums`](https://rdrr.io/r/base/colSums.html)`(``tab``)``, ``2``)``)`\
`    ``prec`` ``<-`` ``if`` ``(``sum_r`` ``>`` ``0``)`` ``tp`` ``/`` ``sum_r`` ``else`` ``1`\
`    ``rec`` ``<-`` ``tp`` ``/`` ``sum_c`\
`    ``n2`` ``<-`` `[`choose`](https://rdrr.io/r/base/Special.html)`(`[`length`](https://rdrr.io/r/base/length.html)`(``m``)``, ``2``)`\
`    ``exp_tp`` ``<-`` ``sum_r`` ``*`` ``sum_c`` ``/`` ``n2`\
`    ``ari`` ``<-`` ``(``tp`` ``-`` ``exp_tp``)`` ``/`` ``(``0.5`` ``*`` ``(``sum_r`` ``+`` ``sum_c``)`` ``-`` ``exp_tp``)`\
`    `[`c`](https://rdrr.io/r/base/c.html)`(``clusters ``=`` `[`nrow`](https://rdrr.io/r/base/nrow.html)`(``tab``)``,`\
`      precision ``=`` ``prec``,`\
`      recall ``=`` ``rec``,`\
`      F1 ``=`` ``2`` ``*`` ``prec`` ``*`` ``rec`` ``/`` ``(``prec`` ``+`` ``rec``)``,`\
`      ARI ``=`` ``ari``)`\
`}`\
\
`bench_tables`` ``<-`` `[`lapply`](https://rdrr.io/r/base/lapply.html)`(`[`names`](https://rdrr.io/r/base/names.html)`(``datasets``)``, ``function``(``nm``)`` ``{`\
`    `[`t`](https://rdrr.io/r/base/t.html)`(`[`vapply`](https://rdrr.io/r/base/lapply.html)`(``results``[[``nm``]``]``$``memberships``, ``scores``, `[`numeric`](https://rdrr.io/r/base/numeric.html)`(``5``)``,`\
`        lab ``=`` ``datasets``[[``nm``]``]``$``label``)``)`\
`}``)`\
[`names`](https://rdrr.io/r/base/names.html)`(``bench_tables``)`` ``<-`` `[`names`](https://rdrr.io/r/base/names.html)`(``datasets``)`\
\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(``bench_tables``[[``"NCBI COG 2024"``]``]``, digits ``=`` ``3``,`\
`    caption ``=`` ``"NCBI COG 2024"``)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(``bench_tables``[[``"CATH v4.3 FunFams"``]``]``, digits ``=`` ``3``,`\
`    caption ``=`` ``"CATH v4.3 FunFams"``)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(``bench_tables``[[``"Swiss-Prot EC4"``]``]``, digits ``=`` ``3``,`\
`    caption ``=`` ``"Swiss-Prot EC4"``)`

|                           | clusters | precision | recall |    F1 |   ARI |
|:--------------------------|---------:|----------:|-------:|------:|------:|
| MMseqs2 30%               |      180 |     1.000 |  0.115 | 0.206 | 0.203 |
| E-value only              |       89 |     0.510 |  0.774 | 0.615 | 0.607 |
| embedome (fast, no align) |       48 |     0.324 |  0.961 | 0.484 | 0.472 |
| embedome (tmvec2)         |       80 |     0.812 |  0.862 | 0.836 | 0.834 |
| embedome (tmvec)          |       79 |     0.734 |  0.869 | 0.796 | 0.792 |

NCBI COG 2024 {.table}

|                           | clusters | precision | recall |    F1 |   ARI |
|:--------------------------|---------:|----------:|-------:|------:|------:|
| MMseqs2 30%               |      100 |     0.963 |  0.366 | 0.531 | 0.528 |
| E-value only              |       81 |     0.701 |  0.859 | 0.772 | 0.770 |
| embedome (fast, no align) |       60 |     0.454 |  0.972 | 0.619 | 0.614 |
| embedome (tmvec2)         |       75 |     0.723 |  0.958 | 0.824 | 0.822 |
| embedome (tmvec)          |       73 |     0.732 |  1.000 | 0.845 | 0.843 |

CATH v4.3 FunFams {.table}

|                           | clusters | precision | recall |    F1 |   ARI |
|:--------------------------|---------:|----------:|-------:|------:|------:|
| MMseqs2 30%               |      164 |     0.961 |  0.186 | 0.311 | 0.308 |
| E-value only              |      110 |     0.412 |  0.924 | 0.570 | 0.562 |
| embedome (fast, no align) |       69 |     0.289 |  0.951 | 0.443 | 0.431 |
| embedome (tmvec2)         |      103 |     0.637 |  0.924 | 0.754 | 0.750 |
| embedome (tmvec)          |      103 |     0.660 |  0.947 | 0.778 | 0.774 |

Swiss-Prot EC4 {.table}

### Performance by biological challenge (pairwise F1)

Breaking out F1 across the underlying benchmark strata shows why each
single ingredient is insufficient on its own:

Show code

\
`stratum_f1`` ``<-`` ``function``(``nm``, ``st``)`` ``{`\
`    ``ds`` ``<-`` ``datasets``[[``nm``]``]`\
`    ``sub_ids`` ``<-`` `[`names`](https://rdrr.io/r/base/names.html)`(``ds``$``stratum``)``[``ds``$``stratum`` ``==`` ``st``]`\
`    `[`vapply`](https://rdrr.io/r/base/lapply.html)`(``results``[[``nm``]``]``$``memberships``, ``function``(``m``)`` ``{`\
`        `[`scores`](https://vegandevs.github.io/vegan/reference/scores.html)`(``m``[``sub_ids``]``, ``ds``$``label``[``sub_ids``]``)``[[``"F1"``]``]`\
`    ``}``, `[`numeric`](https://rdrr.io/r/base/numeric.html)`(``1``)``)`\
`}`\
\
`challenge_tab`` ``<-`` `[`rbind`](https://rdrr.io/r/base/cbind.html)`(`\
``     `Remote orthologs (<30% id, COG)`  ```=`` ``stratum_f1``(``"NCBI COG 2024"``, ``"remote"``)``,`\
``     `Remote FunFams (<35% id, CATH)`  ```=`` ``stratum_f1``(``"CATH v4.3 FunFams"``, ``"remote"``)``,`\
``     `Multi-domain fusions (COG)`  ```=`` ``stratum_f1``(``"NCBI COG 2024"``, ``"chaining"``)``,`\
``     `Paralogous superfamilies (COG)`  ```=`` ``stratum_f1``(``"NCBI COG 2024"``, ``"paralog"``)``,`\
``     `Paralogous EC 2.1.1.* methyltransferases (EC4)`  ```=`\
`        ``stratum_f1``(``"Swiss-Prot EC4"``, ``"hard"``)`\
`)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(``challenge_tab``, digits ``=`` ``3``,`\
`    caption ``=`` ``"Pairwise F1 within individual benchmark strata"``)`

|  | MMseqs2 30% | E-value only | embedome (fast, no align) | embedome (tmvec2) | embedome (tmvec) |
|:---|---:|---:|---:|---:|---:|
| Remote orthologs (\<30% id, COG) | 0.125 | 0.475 | 0.812 | 0.831 | 0.861 |
| Remote FunFams (\<35% id, CATH) | 0.612 | 0.828 | 0.889 | 0.954 | 1.000 |
| Multi-domain fusions (COG) | 0.248 | 0.481 | 0.824 | 0.785 | 0.693 |
| Paralogous superfamilies (COG) | 0.194 | 0.842 | 0.427 | 0.885 | 0.885 |
| Paralogous EC 2.1.1.\* methyltransferases (EC4) | 0.361 | 0.571 | 0.472 | 0.800 | 0.816 |

Pairwise F1 within individual benchmark strata {.table}

- **`MMseqs2 30%`** leaves most `< 30–35%`-identity orthologs as
  singletons (F1 `0.125–0.612` on remote families).
- **`E-value only`** collapses multi-domain fusion trios (`COG_A`,
  `COG_B`, `COG_A+COG_B`, F1 `0.481`) and bridges paralogous
  `EC 2.1.1.*` methyltransferases (`0.571`), while k-mer prefiltering
  still misses twilight-zone orthologs (`0.475` on COG remote, `0.828`
  on CATH remote). (On pre-segmented single-domain CATH FunFams,
  multi-domain chaining cannot occur by construction, narrowing the
  overall gap.)
- **`embedome (fast, no align)`** avoids length-mismatched domain
  chaining and recovers remote homologs without alignment, but merges
  sister paralogs sharing the same fold (`0.427` on COG paralogs,
  `0.472` on EC4 methyltransferases).
- **`embedome (tmvec2)`** (default ~210 MB Lobster-24M model ([Keluskar
  et al. 2026](#ref-keluskar2026tmvec2))) leads **NCBI COG 2024**
  (`0.836` F1, `+22.1` points over `E-value only`) and closely tracks
  `embedome (tmvec)` on **CATH v4.3 FunFams** (`0.824` vs `0.845`) and
  **Swiss-Prot EC4** (`0.754` vs `0.778`, reaching `0.800` on paralogous
  Rossmann-fold `EC 2.1.1.*` methyltransferases) at ~1/50th the download
  size.
- **`embedome (tmvec)`** (~10.9 GB ProtT5-XL model ([Hamamsy et al.
  2024](#ref-hamamsy2024tmvec))) leads overall F1 and ARI on **CATH v4.3
  FunFams** (`0.845` F1, `1.000` on remote FunFams) and **Swiss-Prot
  EC4** (`0.778` F1, `+20.8` points over `E-value only`), recovering
  remote homologs (`0.861` and `1.000`) while separating closely related
  `EC 2.1.1.*` substrate subfamilies (`0.816`).

## Spotting outliers and merged subfamilies with `plot_bin_similarity()`

When an imperfect bin bridges two related families or attaches a
peripheral outlier,
[`plot_bin_similarity()`](https://yixuan39.github.io/embedome/reference/plot_bin_similarity.md)
surfaces it through the **average-linkage dendrogram** on top and
**light-grey missing-edge blocks** off the diagonal:

Show code

\
`ec_bins`` ``<-`` ``results``[[``"Swiss-Prot EC4"``]``]``$``bins_rep`\
`ec_S``    ``<-`` ``results``[[``"Swiss-Prot EC4"``]``]``$``S_rep`\
`ec_lab``  ``<-`` ``datasets``[[``"Swiss-Prot EC4"``]``]``$``label`\
`cand`` ``<-`` `[`names`](https://rdrr.io/r/base/names.html)`(``ec_bins``$``clusters``)``[`[`lengths`](https://rdrr.io/r/base/lengths.html)`(``ec_bins``$``clusters``)`` ``>=`` ``5`` ``&`\
`    `[`lengths`](https://rdrr.io/r/base/lengths.html)`(``ec_bins``$``clusters``)`` ``<=`` ``18``]`\
`mix_bin`` ``<-`` `[`Filter`](https://rdrr.io/r/base/funprog.html)`(``function``(``b``)`` `[`length`](https://rdrr.io/r/base/length.html)`(`[`unique`](https://rdrr.io/r/base/unique.html)`(``ec_lab``[``ec_bins``$``clusters``[[``b``]``]``]``)``)`` ``>`` ``1``,`\
`    ``cand``)``[``1``]`\
[`plot_bin_similarity`](https://yixuan39.github.io/embedome/reference/plot_bin_similarity.md)`(``ec_bins``, ``mix_bin``, ``ec_S``)`

![plot_bin_similarity highlighting sub-clade structure and missing-edge
blocks in a mixed
bin](clustering_files/figure-html/diagnostic-bin-1.png)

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
    #> [1] ggplot2_4.0.3   embedome_0.99.0
    #> 
    #> loaded via a namespace (and not attached):
    #>  [1] sass_0.4.10         generics_0.1.4      lattice_0.22-9     
    #>  [4] digest_0.6.39       magrittr_2.0.5      evaluate_1.0.5     
    #>  [7] grid_4.5.2          RColorBrewer_1.1-3  fastmap_1.2.0      
    #> [10] jsonlite_2.0.0      Matrix_1.7-5        viridisLite_0.4.3  
    #> [13] scales_1.4.0        Biostrings_2.78.0   codetools_0.2-20   
    #> [16] textshaping_1.0.5   jquerylib_0.1.4     cli_3.6.6          
    #> [19] rlang_1.3.0         crayon_1.5.3        XVector_0.50.0     
    #> [22] withr_3.0.3         cachem_1.1.0        yaml_2.3.12        
    #> [25] otel_0.2.0          tools_4.5.2         parallel_4.5.2     
    #> [28] BiocParallel_1.44.0 dplyr_1.2.1         BiocGenerics_0.56.0
    #> [31] vctrs_0.7.3         R6_2.6.1            stats4_4.5.2       
    #> [34] lifecycle_1.0.5     Seqinfo_1.0.0       S4Vectors_0.48.1   
    #> [37] fs_2.1.0            htmlwidgets_1.6.4   IRanges_2.44.0     
    #> [40] ragg_1.5.2          pkgconfig_2.0.3     desc_1.4.3         
    #> [43] pkgdown_2.2.0       bslib_0.11.0        pillar_1.11.1      
    #> [46] gtable_0.3.6        glue_1.8.1          systemfonts_1.3.2  
    #> [49] xfun_0.58           tibble_3.3.1        tidyselect_1.2.1   
    #> [52] knitr_1.51          farver_2.1.2        igraph_2.3.1       
    #> [55] htmltools_0.5.9     labeling_0.4.3      rmarkdown_2.31     
    #> [58] compiler_4.5.2      S7_0.2.2

## References

Das, Sayoni, David Lee, Ian Sillitoe, Natalie L. Dawson, Jonathan G.
Lees, and Christine A. Orengo. 2015. “Functional Classification of CATH
Superfamilies: A Domain-Based Approach for Protein Function Annotation.”
*Bioinformatics* 31 (21): 3460–67.
<https://doi.org/10.1093/bioinformatics/btv398>.

Galperin, Michael Y., Roberto Vera Alvarez, Svetlana Karamycheva, et al.
2025. “COG Database Update 2024.” *Nucleic Acids Research* 53 (D1):
D356–63. <https://doi.org/10.1093/nar/gkae983>.

Hamamsy, Tymor, James T. Morton, Robert Blackwell, et al. 2024. “Protein
Remote Homology Detection and Structural Alignment Using Deep Learning.”
*Nature Biotechnology* 42 (6): 975–85.
<https://doi.org/10.1038/s41587-023-01917-2>.

Hubert, Lawrence, and Phipps Arabie. 1985. “Comparing Partitions.”
*Journal of Classification* 2 (1): 193–218.
<https://doi.org/10.1007/BF01908075>.

Keluskar, Aryan, Paarth Batra, Valentyn Bezshapkin, James T. Morton, and
Qiyun Zhu. 2026. “TM-Vec 2: Accelerated Protein Homology Detection for
Structural Similarity.” *bioRxiv*, ahead of print.
<https://doi.org/10.64898/2026.02.05.704073>.

Ravasz, Erzsébet, Anna Lisa Somera, Dale A. Mongru, Zoltán N. Oltvai,
and Albert-László Barabási. 2002. “Hierarchical Organization of
Modularity in Metabolic Networks.” *Science* 297 (5586): 1551–55.
<https://doi.org/10.1126/science.1073374>.

Sillitoe, Ian, Nicola Bordin, Natalie Dawson, et al. 2021. “CATH:
Increased Structural Coverage of Functional Space.” *Nucleic Acids
Research* 49 (D1): D266–73. <https://doi.org/10.1093/nar/gkaa1079>.

Smith, Temple F., and Michael S. Waterman. 1981. “Identification of
Common Molecular Subsequences.” *Journal of Molecular Biology* 147 (1):
195–97. <https://doi.org/10.1016/0022-2836(81)90087-5>.

Steinegger, Martin, and Johannes Söding. 2017. “MMseqs2 Enables
Sensitive Protein Sequence Searching for the Analysis of Massive Data
Sets.” *Nature Biotechnology* 35 (11): 1026–28.
<https://doi.org/10.1038/nbt.3988>.

The UniProt Consortium. 2025. “UniProt: The Universal Protein
Knowledgebase in 2025.” *Nucleic Acids Research* 53 (D1): D609–17.
<https://doi.org/10.1093/nar/gkae1010>.

Traag, Vincent A., Ludo Waltman, and Nees Jan van Eck. 2019. “From
Louvain to Leiden: Guaranteeing Well-Connected Communities.” *Scientific
Reports* 9: 5233. <https://doi.org/10.1038/s41598-019-41695-z>.
