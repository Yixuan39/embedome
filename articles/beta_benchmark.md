# Sample-level distance benchmark

[`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)
compares samples as abundance-weighted distributions over protein
embeddings under a data-driven multi-scale Gaussian mixture kernel
([Gretton et al. 2012](#ref-gretton2012mmd); [Muandet et al.
2017](#ref-muandet2017kme)), requiring neither sequence alignments,
phylogenetic trees, nor protein clustering. Because the Gaussian mixture
kernel is positive definite and accumulates in blocked matrix products
in linear memory, it induces a valid Euclidean RKHS distance directly
usable in PCoA and PERMANOVA ([Anderson
2001](#ref-anderson2001permanova)) without solving \binom{N}{2}
optimal-transport linear programs ([Peyré and Cuturi
2019](#ref-peyre2019cot)).

This page evaluates both representation families in
[`known_models()`](https://yixuan39.github.io/embedome/reference/known_models.md)
— structure-calibrated **TM-Vec 2** (`"tmvec2"` default, ~210 MB
([Keluskar et al. 2026](#ref-keluskar2026tmvec2))) and **TM-Vec**
(`"tmvec"`, ~10.9 GB ([Hamamsy et al. 2024](#ref-hamamsy2024tmvec))),
alongside sequence-evolutionary **ESM-2** (`"esm2-650m"`, ~2.5 GB, the
full-scale 650M-parameter model among `esm2-8m` / `esm2-150m` /
`esm2-650m` ([Lin et al. 2023](#ref-lin2023esm2))) — across the same
three `< 35%`-identity biological ground truths used in [Clustering
benchmark](https://yixuan39.github.io/embedome/articles/clustering.md):

1.  **Detection power**: sensitivity across perturbation shares \rho
    against protein-level Bray-Curtis, MMseqs2 30%-cluster Bray-Curtis
    ([Steinegger and Söding 2017](#ref-steinegger2017mmseqs2)), and
    `embedome` bin Bray-Curtis (`tmvec2` and `tmvec` bins);
2.  **Null calibration**: empirical Type-I error rates for PERMANOVA and
    PERMDISP ([Anderson 2006](#ref-anderson2006permdisp)) under
    unperturbed abundances (\rho = 0\\) and uninformative random
    embeddings (\rho = 5\\).

Show code

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`embedome`](https://yixuan39.github.io/embedome/)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`ggplot2`](https://ggplot2.tidyverse.org)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`vegan`](https://vegandevs.github.io/vegan/)`)`\
`bpparam`` ``<-`` ``BiocParallel``::`[`MulticoreParam`](https://rdrr.io/pkg/BiocParallel/man/MulticoreParam-class.html)`(``BiocParallel``::`[`multicoreWorkers`](https://rdrr.io/pkg/BiocParallel/man/MulticoreParam-class.html)`(``)``)`

## Simulation setup

All three catalogs in
[`curated/`](https://github.com/Yixuan39/embedome/tree/gh-pages/curated)
are deduplicated globally below **35% MMseqs2 sequence identity**
(`-c 0.8 -s 7.5`) and combine multi-member target families (\ge 10
remote homologs each) with 120 singleton background families:

1.  **NCBI COG 2024** (`curated/simulation_cog.rds` ([Galperin et al.
    2025](#ref-galperin2025cog))): full-length prokaryotic ortholog
    families (`COG`);
2.  **CATH v4.3** (`curated/simulation_cath.rds` ([Sillitoe et al.
    2021](#ref-sillitoe2021cath); [Das et al.
    2015](#ref-das2015funfam))): prokaryotic structural domains grouped
    by CATH superfamily;
3.  **Swiss-Prot EC4** (`curated/simulation_ec.rds` ([The UniProt
    Consortium 2025](#ref-uniprot2025))): experimentally reviewed
    bacterial enzyme families (`EC4`).

Each replicate draws 20 samples (`10` Group A, `10` Group B,
negative-binomial counts around depth 2 \times 10^4). Every sample
shares the same log-normal baseline proteome (1 - \rho); each Group-A
sample places share \rho on a **distinct** `< 35%`-identity homolog of
one randomly chosen family, and each Group-B sample places share \rho on
a **distinct** `< 35%`-identity homolog of a second family with matched
baseline abundances.

Show code

\
`cog_s``  ``<-`` `[`readRDS`](https://rdrr.io/r/base/readRDS.html)`(`[`file.path`](https://rdrr.io/r/base/file.path.html)`(``"curated"``, ``"simulation_cog.rds"``)``)`\
`cath_s`` ``<-`` `[`readRDS`](https://rdrr.io/r/base/readRDS.html)`(`[`file.path`](https://rdrr.io/r/base/file.path.html)`(``"curated"``, ``"simulation_cath.rds"``)``)`\
`ec_s``   ``<-`` `[`readRDS`](https://rdrr.io/r/base/readRDS.html)`(`[`file.path`](https://rdrr.io/r/base/file.path.html)`(``"curated"``, ``"simulation_ec.rds"``)``)`\
\
`prep_sim`` ``<-`` ``function``(``d``)`` ``{`\
`    ``ann`` ``<-`` ``d``$``annotation`\
`    ``id_col`` ``<-`` ``if`` ``(``"domain"`` `[`%in%`](https://rdrr.io/r/base/match.html)` `[`names`](https://rdrr.io/r/base/names.html)`(``ann``)``)`` ``"domain"`` ``else`` ``"protein"`\
`    ``ids`` ``<-`` ``ann``[[``id_col``]``]`\
`    `[`list`](https://rdrr.io/r/base/list.html)`(`\
`        proteins ``=`` ``d``$``proteins``,`\
`        proteins_tmvec2 ``=`` ``d``$``proteins_tmvec2``,`\
`        proteins_esm ``=`` ``d``$``proteins_esm2_650m``,`\
`        ids ``=`` ``ids``,`\
`        family ``=`` ``ann``$``family``,`\
`        fams_10 ``=`` `[`names`](https://rdrr.io/r/base/names.html)`(`[`which`](https://rdrr.io/r/base/which.html)`(`[`table`](https://rdrr.io/r/base/table.html)`(``ann``$``family``)`` ``>=`` ``10L``)``)``,`\
`        mm30_bins ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
`            clusters ``=`` `[`split`](https://rdrr.io/r/base/split.html)`(``ids``, ``ann``$``mmseqs30``)``,`\
`            membership ``=`` `[`setNames`](https://rdrr.io/r/stats/setNames.html)`(``ann``$``mmseqs30``, ``ids``)`\
`        ``)`\
`    ``)`\
`}`\
\
`sim_datasets`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
``     `NCBI COG 2024`  ```=`` ``prep_sim``(``cog_s``)``,`\
``     `CATH v4.3`      ```=`` ``prep_sim``(``cath_s``)``,`\
``     `Swiss-Prot EC4`  ```=`` ``prep_sim``(``ec_s``)`\
`)`\
\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(`[`do.call`](https://rdrr.io/r/base/do.call.html)`(``rbind``, `[`lapply`](https://rdrr.io/r/base/lapply.html)`(``sim_datasets``, ``function``(``x``)`` ``{`\
`    `[`c`](https://rdrr.io/r/base/c.html)`(``proteins ``=`` `[`length`](https://rdrr.io/r/base/length.html)`(``x``$``proteins``)``,`\
`      families ``=`` `[`length`](https://rdrr.io/r/base/length.html)`(`[`unique`](https://rdrr.io/r/base/unique.html)`(``x``$``family``)``)``,`\
`      target_families ``=`` `[`length`](https://rdrr.io/r/base/length.html)`(``x``$``fams_10``)``,`\
`      mmseqs30_clusters ``=`` `[`length`](https://rdrr.io/r/base/length.html)`(``x``$``mm30_bins``$``clusters``)``)`\
`}``)``)``)`\
\
`sim_contrast`` ``<-`` ``function``(``ds``, ``rho``, ``seed``)`` ``{`\
`    `[`set.seed`](https://rdrr.io/r/base/Random.html)`(``seed``)`\
`    ``ids_all`` ``<-`` ``ds``$``ids`\
`    ``chosen`` ``<-`` `[`sample`](https://rdrr.io/r/base/sample.html)`(``ds``$``fams_10``, ``2L``)`\
`    ``pair_doms`` ``<-`` `[`vapply`](https://rdrr.io/r/base/lapply.html)`(``chosen``, ``function``(``f``)`` ``{`\
`        `[`sample`](https://rdrr.io/r/base/sample.html)`(``ids_all``[``ds``$``family`` ``==`` ``f``]``, ``10L``)`\
`    ``}``, `[`character`](https://rdrr.io/r/base/character.html)`(``10L``)``)`\
`    ``pi`` ``<-`` `[`setNames`](https://rdrr.io/r/stats/setNames.html)`(`[`rlnorm`](https://rdrr.io/r/stats/Lognormal.html)`(`[`length`](https://rdrr.io/r/base/length.html)`(``ids_all``)``, ``0``, ``1.2``)``, ``ids_all``)`\
`    ``pi``[``pair_doms``[``, ``2L``]``]`` ``<-`` ``pi``[``pair_doms``[``, ``1L``]``]`\
`    ``pi`` ``<-`` ``pi`` ``/`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``pi``)`\
\
`    ``n`` ``<-`` ``20L`\
`    ``s`` ``<-`` `[`rlnorm`](https://rdrr.io/r/stats/Lognormal.html)`(``n``, ``0``, ``0.25``)`\
`    ``e`` ``<-`` `[`rlnorm`](https://rdrr.io/r/stats/Lognormal.html)`(`[`length`](https://rdrr.io/r/base/length.html)`(``ids_all``)``, ``0``, ``0.5``)`\
`    ``p`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``(``1`` ``-`` ``rho``)`` ``*`` ``pi``, ``n``, `[`length`](https://rdrr.io/r/base/length.html)`(``ids_all``)``, byrow ``=`` ``TRUE``,`\
`        dimnames ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(`[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"A%02d"``, ``1``:``10``)``, `[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"B%02d"``, ``1``:``10``)``)``,`\
`            ``ids_all``)``)`\
`    ``spiked`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``pair_doms``[``, ``1L``]``, ``pair_doms``[``, ``2L``]``)`\
`    ``p``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(`[`seq_len`](https://rdrr.io/r/base/seq.html)`(``n``)``, `[`match`](https://rdrr.io/r/base/match.html)`(``spiked``, ``ids_all``)``)``]`` ``<-`\
`        ``p``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(`[`seq_len`](https://rdrr.io/r/base/seq.html)`(``n``)``, `[`match`](https://rdrr.io/r/base/match.html)`(``spiked``, ``ids_all``)``)``]`` ``+`` ``rho`\
`    ``mu`` ``<-`` ``s`` ``*`` ``2e4`` ``*`` ``p`\
`    ``phi`` ``<-`` ``(``0.1`` ``+`` ``1`` ``/`` ``mu``)`` ``*`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``e``, each ``=`` ``n``)`\
`    ``cts`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`rnbinom`](https://rdrr.io/r/stats/NegBinomial.html)`(`[`length`](https://rdrr.io/r/base/length.html)`(``mu``)``, mu ``=`` ``mu``, size ``=`` ``1`` ``/`` ``phi``)``, ``n``,`\
`        dimnames ``=`` `[`dimnames`](https://rdrr.io/r/base/dimnames.html)`(``p``)``)`\
`    `[`list`](https://rdrr.io/r/base/list.html)`(``counts ``=`` ``cts``, group ``=`` `[`factor`](https://rdrr.io/r/base/factor.html)`(`[`rep`](https://rdrr.io/r/base/rep.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"A"``, ``"B"``)``, each ``=`` ``10L``)``)``)`\
`}`

|                | proteins | families | target_families | mmseqs30_clusters |
|:---------------|---------:|---------:|----------------:|------------------:|
| NCBI COG 2024  |      357 |      140 |              20 |               303 |
| CATH v4.3      |      334 |      138 |              18 |               306 |
| Swiss-Prot EC4 |      332 |      138 |              18 |               305 |

## 1. Power across perturbation shares

Show code

\
`rhos`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.005``, ``0.01``, ``0.02``, ``0.05``)`\
\
`power_rows`` ``<-`` `[`do.call`](https://rdrr.io/r/base/do.call.html)`(``rbind``, `[`lapply`](https://rdrr.io/r/base/lapply.html)`(`[`names`](https://rdrr.io/r/base/names.html)`(``sim_datasets``)``, ``function``(``ds_nm``)`` ``{`\
`    ``ds`` ``<-`` ``sim_datasets``[[``ds_nm``]``]`\
`    ``S_tmvec2`` ``<-`` `[`protein_similarity`](https://yixuan39.github.io/embedome/reference/protein_similarity.md)`(``ds``$``proteins_tmvec2``, BPPARAM ``=`` ``bpparam``,`\
`        progress ``=`` ``FALSE``)`\
`    ``S_tmvec``  ``<-`` `[`protein_similarity`](https://yixuan39.github.io/embedome/reference/protein_similarity.md)`(``ds``$``proteins``, BPPARAM ``=`` ``bpparam``,`\
`        progress ``=`` ``FALSE``)`\
`    `[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`\
`    ``bins_tmvec2`` ``<-`` `[`bin_proteins`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)`(``S_tmvec2``)`\
`    `[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`\
`    ``bins_tmvec``  ``<-`` `[`bin_proteins`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)`(``S_tmvec``)`\
\
`    `[`do.call`](https://rdrr.io/r/base/do.call.html)`(``rbind``, `[`lapply`](https://rdrr.io/r/base/lapply.html)`(``rhos``, ``function``(``rho``)`` ``{`\
`        `[`do.call`](https://rdrr.io/r/base/do.call.html)`(``rbind``, `[`lapply`](https://rdrr.io/r/base/lapply.html)`(`[`seq_len`](https://rdrr.io/r/base/seq.html)`(``30L``)``, ``function``(``r``)`` ``{`\
`            ``sim`` ``<-`` ``sim_contrast``(``ds``, rho ``=`` ``rho``, seed ``=`` ``2000L`` ``+`` ``r``)`\
`            ``rel`` ``<-`` ``sim``$``counts`` ``/`` `[`rowSums`](https://rdrr.io/r/base/colSums.html)`(``sim``$``counts``)`\
`            ``d_list`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
``                 `MMD (tmvec2)`  ```=`` `[`sample_mmd`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)`(``sim``$``counts``, ``ds``$``proteins_tmvec2``)``,`\
``                 `MMD (tmvec)`  ```=`` `[`sample_mmd`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)`(``sim``$``counts``, ``ds``$``proteins``)``,`\
``                 `MMD (esm2-650m)`  ```=`` `[`sample_mmd`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)`(``sim``$``counts``, ``ds``$``proteins_esm``)``,`\
``                 `Bray-Curtis (tmvec2 bins)`  ```=`` `[`vegdist`](https://vegandevs.github.io/vegan/reference/vegdist.html)`(`\
`                    `[`bin_glom`](https://yixuan39.github.io/embedome/reference/bin_glom.md)`(``rel``, ``bins_tmvec2``)``, ``"bray"``)``,`\
``                 `Bray-Curtis (tmvec bins)`  ```=`` `[`vegdist`](https://vegandevs.github.io/vegan/reference/vegdist.html)`(`\
`                    `[`bin_glom`](https://yixuan39.github.io/embedome/reference/bin_glom.md)`(``rel``, ``bins_tmvec``)``, ``"bray"``)``,`\
``                 `Bray-Curtis (MMseqs2 30%)`  ```=`` `[`vegdist`](https://vegandevs.github.io/vegan/reference/vegdist.html)`(`\
`                    `[`bin_glom`](https://yixuan39.github.io/embedome/reference/bin_glom.md)`(``rel``, ``ds``$``mm30_bins``)``, ``"bray"``)``,`\
``                 `Bray-Curtis (protein)`  ```=`` `[`vegdist`](https://vegandevs.github.io/vegan/reference/vegdist.html)`(``rel``, ``"bray"``)`\
`            ``)`\
`            `[`do.call`](https://rdrr.io/r/base/do.call.html)`(``rbind``, `[`lapply`](https://rdrr.io/r/base/lapply.html)`(`[`names`](https://rdrr.io/r/base/names.html)`(``d_list``)``, ``function``(``m``)`` ``{`\
`                `[`set.seed`](https://rdrr.io/r/base/Random.html)`(``3000L`` ``+`` ``r``)`\
`                ``ad`` ``<-`` `[`adonis2`](https://vegandevs.github.io/vegan/reference/adonis.html)`(``d_list``[[``m``]``]`` ``~`` ``sim``$``group``, permutations ``=`` ``199``)`\
`                `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``dataset ``=`` ``ds_nm``, rho ``=`` ``rho``, method ``=`` ``m``,`\
`                    p ``=`` ``ad``$``` `Pr(>F)` ```[``1``]``, stringsAsFactors ``=`` ``FALSE``)`\
`            ``}``)``)`\
`        ``}``)``)`\
`    ``}``)``)`\
`}``)``)`\
\
`agg_pow`` ``<-`` `[`aggregate`](https://rdrr.io/r/stats/aggregate.html)`(`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``power ``=`` ``p`` ``<`` ``0.05``)`` ``~`` ``dataset`` ``+`` ``rho`` ``+`` ``method``,`\
`    data ``=`` ``power_rows``, FUN ``=`` ``mean``)`\
`m_levels`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`    ``"MMD (tmvec2)"``, ``"MMD (tmvec)"``, ``"MMD (esm2-650m)"``,`\
`    ``"Bray-Curtis (tmvec2 bins)"``, ``"Bray-Curtis (tmvec bins)"``,`\
`    ``"Bray-Curtis (MMseqs2 30%)"``, ``"Bray-Curtis (protein)"`\
`)`\
`agg_pow``$``method`` ``<-`` `[`factor`](https://rdrr.io/r/base/factor.html)`(``agg_pow``$``method``, ``m_levels``)`\
`agg_pow``$``dataset`` ``<-`` `[`factor`](https://rdrr.io/r/base/factor.html)`(``agg_pow``$``dataset``, `[`names`](https://rdrr.io/r/base/names.html)`(``sim_datasets``)``)`\
\
[`ggplot`](https://ggplot2.tidyverse.org/reference/ggplot.html)`(``agg_pow``, `[`aes`](https://ggplot2.tidyverse.org/reference/aes.html)`(``rho`` ``*`` ``100``, ``power``, colour ``=`` ``method``, linetype ``=`` ``method``)``)`` ``+`\
`    `[`geom_line`](https://ggplot2.tidyverse.org/reference/geom_path.html)`(``linewidth ``=`` ``0.85``)`` ``+`\
`    `[`geom_point`](https://ggplot2.tidyverse.org/reference/geom_point.html)`(``size ``=`` ``2.0``)`` ``+`\
`    `[`facet_wrap`](https://ggplot2.tidyverse.org/reference/facet_wrap.html)`(``~`` ``dataset``, nrow ``=`` ``1``)`` ``+`\
`    `[`scale_linetype_manual`](https://ggplot2.tidyverse.org/reference/scale_manual.html)`(``values ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
``         `MMD (tmvec2)`  ```=`` ``"solid"``,`\
``         `MMD (tmvec)`  ```=`` ``"solid"``,`\
``         `MMD (esm2-650m)`  ```=`` ``"solid"``,`\
``         `Bray-Curtis (tmvec2 bins)`  ```=`` ``"dashed"``,`\
``         `Bray-Curtis (tmvec bins)`  ```=`` ``"dashed"``,`\
``         `Bray-Curtis (MMseqs2 30%)`  ```=`` ``"dotdash"``,`\
``         `Bray-Curtis (protein)`  ```=`` ``"dotted"`\
`    ``)``)`` ``+`\
`    `[`scale_y_continuous`](https://ggplot2.tidyverse.org/reference/scale_continuous.html)`(``limits ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``1``)``)`` ``+`\
`    `[`labs`](https://ggplot2.tidyverse.org/reference/labs.html)`(``x ``=`` ``"Enriched family share (%)"``, y ``=`` ``"Power (p < 0.05)"``,`\
`        colour ``=`` ``NULL``, linetype ``=`` ``NULL``)`` ``+`\
`    `[`theme_minimal`](https://ggplot2.tidyverse.org/reference/ggtheme.html)`(``)`` ``+`\
`    `[`theme`](https://ggplot2.tidyverse.org/reference/theme.html)`(``legend.position ``=`` ``"bottom"``)`

![PERMANOVA detection power across perturbation shares rho on NCBI COG
2024, CATH v4.3, and Swiss-Prot
EC4](beta_benchmark_files/figure-html/power-plot-1.png)

Show code

\
`pow_2pct`` ``<-`` `[`subset`](https://rdrr.io/r/base/subset.html)`(``agg_pow``, ``rho`` ``==`` ``0.02``)`\
`pow_5pct`` ``<-`` `[`subset`](https://rdrr.io/r/base/subset.html)`(``agg_pow``, ``rho`` ``==`` ``0.05``)`\
`fmt_cell`` ``<-`` ``function``(``ds_nm``, ``m``)`` ``{`\
`    ``p2`` ``<-`` ``pow_2pct``$``power``[``pow_2pct``$``dataset`` ``==`` ``ds_nm`` ``&`` ``pow_2pct``$``method`` ``==`` ``m``]`\
`    ``p5`` ``<-`` ``pow_5pct``$``power``[``pow_5pct``$``dataset`` ``==`` ``ds_nm`` ``&`` ``pow_5pct``$``method`` ``==`` ``m``]`\
`    `[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"%.2f / %.2f"``, ``p2``, ``p5``)`\
`}`\
`pow_summary`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`\
`    Method ``=`` ``m_levels``,`\
``     `NCBI COG 2024`  ```=`` `[`vapply`](https://rdrr.io/r/base/lapply.html)`(``m_levels``, ``function``(``m``)`` ``fmt_cell``(``"NCBI COG 2024"``, ``m``)``, ``""``)``,`\
``     `CATH v4.3`  ```=`` `[`vapply`](https://rdrr.io/r/base/lapply.html)`(``m_levels``, ``function``(``m``)`` ``fmt_cell``(``"CATH v4.3"``, ``m``)``, ``""``)``,`\
``     `Swiss-Prot EC4`  ```=`` `[`vapply`](https://rdrr.io/r/base/lapply.html)`(``m_levels``, ``function``(``m``)`` ``fmt_cell``(``"Swiss-Prot EC4"``, ``m``)``, ``""``)``,`\
`    check.names ``=`` ``FALSE`\
`)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(``pow_summary``, row.names ``=`` ``FALSE``,`\
`    caption ``=`` ``"PERMANOVA detection power at rho = 2% / 5% (p < 0.05)"``)`

| Method                    | NCBI COG 2024 | CATH v4.3   | Swiss-Prot EC4 |
|:--------------------------|:--------------|:------------|:---------------|
| MMD (tmvec2)              | 0.97 / 1.00   | 0.97 / 1.00 | 0.87 / 0.97    |
| MMD (tmvec)               | 1.00 / 1.00   | 0.90 / 1.00 | 0.93 / 1.00    |
| MMD (esm2-650m)           | 0.77 / 0.97   | 0.50 / 0.87 | 0.63 / 0.93    |
| Bray-Curtis (tmvec2 bins) | 0.97 / 1.00   | 0.17 / 0.63 | 0.63 / 0.90    |
| Bray-Curtis (tmvec bins)  | 0.97 / 1.00   | 0.20 / 0.63 | 0.60 / 0.90    |
| Bray-Curtis (MMseqs2 30%) | 0.07 / 0.23   | 0.03 / 0.13 | 0.13 / 0.20    |
| Bray-Curtis (protein)     | 0.03 / 0.03   | 0.03 / 0.00 | 0.10 / 0.03    |

PERMANOVA detection power at rho = 2% / 5% (p \< 0.05) {.table}

- **Sequence-identity baselines fail in the twilight zone**:
  protein-level Bray-Curtis misses the shift because no spiked accession
  is shared across samples, and `MMseqs2 30%` fragments `< 35%`-identity
  families into mostly unconnected singletons.
- **Structure-calibrated vs sequence-evolutionary MMD**:
  `MMD (esm2-650m)` recovers substantial evolutionary signal without
  alignments or trees, while structure-calibrated `MMD (tmvec2)` and
  `MMD (tmvec)` achieve higher sensitivity across low perturbation
  shares and divergent structural superfamilies (`CATH v4.3`).
- **Default `tmvec2` (~210 MB) matches `tmvec` (~10.9 GB)**: both
  continuous `MMD (tmvec2)` and discrete `Bray-Curtis (tmvec2 bins)`
  closely track `tmvec` across all three databases at ~1/50th the weight
  size, with
  [`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)
  requiring neither sequence alignments nor graph clustering.

## 2. Null calibration

Across R = 100 independent null replicates per dataset under (i) no
functional shift (\rho = 0\\, true `tmvec2`, `tmvec`, and `esm2-650m`
embeddings — including anisotropic sequence pLM embeddings calibrated
automatically by
[`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)’s
distance-quantile bandwidths) and (ii) \rho = 5\\ sample-specific spikes
with isotropic Gaussian noise embeddings, empirical false-positive rates
for both PERMANOVA and PERMDISP remain near the nominal \alpha = 5\\
level:

Show code

\
`run_null`` ``<-`` ``function``(``ds``, ``ds_nm``, ``rho``, ``x_base``, ``random_embed``, ``label``)`` ``{`\
`    ``p_mat`` ``<-`` `[`vapply`](https://rdrr.io/r/base/lapply.html)`(`[`seq_len`](https://rdrr.io/r/base/seq.html)`(``100L``)``, ``function``(``r``)`` ``{`\
`        ``sim`` ``<-`` ``sim_contrast``(``ds``, rho ``=`` ``rho``, seed ``=`` ``1000L`` ``+`` ``r``)`\
`        ``x_use`` ``<-`` ``x_base`\
`        ``if`` ``(``random_embed``)`` ``{`\
`            `[`set.seed`](https://rdrr.io/r/base/Random.html)`(``5000L`` ``+`` ``r``)`\
`            ``Z0`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(`[`length`](https://rdrr.io/r/base/length.html)`(``x_use``)`` ``*`` ``64L``)``, `[`length`](https://rdrr.io/r/base/length.html)`(``x_use``)``, ``64L``)`\
`            ``S4Vectors``::`[`mcols`](https://rdrr.io/pkg/S4Vectors/man/Vector-class.html)`(``x_use``)``$``embedding`` ``<-`` ``Z0`` ``/`` `[`sqrt`](https://rdrr.io/r/base/MathFun.html)`(`[`rowSums`](https://rdrr.io/r/base/colSums.html)`(``Z0``^``2``)``)`\
`        ``}`\
`        ``Dk`` ``<-`` `[`sample_mmd`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)`(``sim``$``counts``, ``x_use``)`\
`        `[`set.seed`](https://rdrr.io/r/base/Random.html)`(``6000L`` ``+`` ``r``)`\
`        ``p1`` ``<-`` `[`adonis2`](https://vegandevs.github.io/vegan/reference/adonis.html)`(``Dk`` ``~`` ``sim``$``group``, permutations ``=`` ``199``)``$``` `Pr(>F)` ```[``1``]`\
`        `[`set.seed`](https://rdrr.io/r/base/Random.html)`(``7000L`` ``+`` ``r``)`\
`        ``p2`` ``<-`` `[`permutest`](https://vegandevs.github.io/vegan/reference/anova.cca.html)`(`[`betadisper`](https://vegandevs.github.io/vegan/reference/betadisper.html)`(``Dk``, ``sim``$``group``)``,`\
`            permutations ``=`` ``199``)``$``tab``[``1``, ``"Pr(>F)"``]`\
`        `[`c`](https://rdrr.io/r/base/c.html)`(``PERMANOVA ``=`` ``p1``, PERMDISP ``=`` ``p2``)`\
`    ``}``, `[`numeric`](https://rdrr.io/r/base/numeric.html)`(``2``)``)`\
`    `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`\
`        Dataset ``=`` ``ds_nm``,`\
`        Scenario ``=`` ``label``,`\
`        PERMANOVA ``=`` `[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"%.1f%% (%d/%d)"``,`\
`            ``100`` ``*`` `[`mean`](https://rdrr.io/r/base/mean.html)`(``p_mat``[``"PERMANOVA"``, ``]`` ``<`` ``0.05``)``,`\
`            `[`sum`](https://rdrr.io/r/base/sum.html)`(``p_mat``[``"PERMANOVA"``, ``]`` ``<`` ``0.05``)``, `[`ncol`](https://rdrr.io/r/base/nrow.html)`(``p_mat``)``)``,`\
`        PERMDISP ``=`` `[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"%.1f%% (%d/%d)"``,`\
`            ``100`` ``*`` `[`mean`](https://rdrr.io/r/base/mean.html)`(``p_mat``[``"PERMDISP"``, ``]`` ``<`` ``0.05``)``,`\
`            `[`sum`](https://rdrr.io/r/base/sum.html)`(``p_mat``[``"PERMDISP"``, ``]`` ``<`` ``0.05``)``, `[`ncol`](https://rdrr.io/r/base/nrow.html)`(``p_mat``)``)``,`\
`        stringsAsFactors ``=`` ``FALSE`\
`    ``)`\
`}`\
\
`fpr_tab`` ``<-`` `[`do.call`](https://rdrr.io/r/base/do.call.html)`(``rbind``, `[`lapply`](https://rdrr.io/r/base/lapply.html)`(`[`names`](https://rdrr.io/r/base/names.html)`(``sim_datasets``)``, ``function``(``ds_nm``)`` ``{`\
`    ``ds`` ``<-`` ``sim_datasets``[[``ds_nm``]``]`\
`    `[`rbind`](https://rdrr.io/r/base/cbind.html)`(`\
`        ``run_null``(``ds``, ``ds_nm``, ``0``, ``ds``$``proteins_tmvec2``, ``FALSE``, ``"Abundance null (rho = 0%, tmvec2)"``)``,`\
`        ``run_null``(``ds``, ``ds_nm``, ``0``, ``ds``$``proteins``, ``FALSE``, ``"Abundance null (rho = 0%, tmvec)"``)``,`\
`        ``run_null``(``ds``, ``ds_nm``, ``0``, ``ds``$``proteins_esm``, ``FALSE``, ``"Abundance null (rho = 0%, esm2-650m)"``)``,`\
`        ``run_null``(``ds``, ``ds_nm``, ``0.05``, ``ds``$``proteins_tmvec2``, ``TRUE``, ``"Random-embedding null (rho = 5%, noise)"``)`\
`    ``)`\
`}``)``)`\
[`colnames`](https://rdrr.io/r/base/colnames.html)`(``fpr_tab``)`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"Dataset"``, ``"Null scenario"``,`\
`    ``"PERMANOVA FPR (nominal 5.0%)"``, ``"PERMDISP FPR (nominal 5.0%)"``)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(``fpr_tab``, row.names ``=`` ``FALSE``)`

| Dataset | Null scenario | PERMANOVA FPR (nominal 5.0%) | PERMDISP FPR (nominal 5.0%) |
|:---|:---|:---|:---|
| NCBI COG 2024 | Abundance null (rho = 0%, tmvec2) | 6.0% (6/100) | 3.0% (3/100) |
| NCBI COG 2024 | Abundance null (rho = 0%, tmvec) | 7.0% (7/100) | 1.0% (1/100) |
| NCBI COG 2024 | Abundance null (rho = 0%, esm2-650m) | 8.0% (8/100) | 2.0% (2/100) |
| NCBI COG 2024 | Random-embedding null (rho = 5%, noise) | 6.0% (6/100) | 3.0% (3/100) |
| CATH v4.3 | Abundance null (rho = 0%, tmvec2) | 7.0% (7/100) | 0.0% (0/100) |
| CATH v4.3 | Abundance null (rho = 0%, tmvec) | 2.0% (2/100) | 2.0% (2/100) |
| CATH v4.3 | Abundance null (rho = 0%, esm2-650m) | 2.0% (2/100) | 3.0% (3/100) |
| CATH v4.3 | Random-embedding null (rho = 5%, noise) | 4.0% (4/100) | 6.0% (6/100) |
| Swiss-Prot EC4 | Abundance null (rho = 0%, tmvec2) | 1.0% (1/100) | 2.0% (2/100) |
| Swiss-Prot EC4 | Abundance null (rho = 0%, tmvec) | 3.0% (3/100) | 2.0% (2/100) |
| Swiss-Prot EC4 | Abundance null (rho = 0%, esm2-650m) | 3.0% (3/100) | 3.0% (3/100) |
| Swiss-Prot EC4 | Random-embedding null (rho = 5%, noise) | 2.0% (2/100) | 2.0% (2/100) |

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
    #> [1] vegan_2.7-5     permute_0.9-10  ggplot2_4.0.3   embedome_0.99.0
    #> 
    #> loaded via a namespace (and not attached):
    #>  [1] sass_0.4.10         generics_0.1.4      lattice_0.22-9     
    #>  [4] digest_0.6.39       magrittr_2.0.5      evaluate_1.0.5     
    #>  [7] grid_4.5.2          RColorBrewer_1.1-3  fastmap_1.2.0      
    #> [10] jsonlite_2.0.0      Matrix_1.7-5        mgcv_1.9-4         
    #> [13] scales_1.4.0        Biostrings_2.78.0   codetools_0.2-20   
    #> [16] textshaping_1.0.5   jquerylib_0.1.4     cli_3.6.6          
    #> [19] rlang_1.3.0         crayon_1.5.3        XVector_0.50.0     
    #> [22] splines_4.5.2       withr_3.0.3         cachem_1.1.0       
    #> [25] yaml_2.3.12         otel_0.2.0          parallel_4.5.2     
    #> [28] tools_4.5.2         BiocParallel_1.44.0 dplyr_1.2.1        
    #> [31] BiocGenerics_0.56.0 vctrs_0.7.3         R6_2.6.1           
    #> [34] stats4_4.5.2        lifecycle_1.0.5     Seqinfo_1.0.0      
    #> [37] S4Vectors_0.48.1    fs_2.1.0            htmlwidgets_1.6.4  
    #> [40] IRanges_2.44.0      MASS_7.3-65         cluster_2.1.8.2    
    #> [43] ragg_1.5.2          pkgconfig_2.0.3     desc_1.4.3         
    #> [46] pkgdown_2.2.0       bslib_0.11.0        pillar_1.11.1      
    #> [49] gtable_0.3.6        glue_1.8.1          systemfonts_1.3.2  
    #> [52] xfun_0.58           tibble_3.3.1        tidyselect_1.2.1   
    #> [55] knitr_1.51          farver_2.1.2        igraph_2.3.1       
    #> [58] nlme_3.1-169        htmltools_0.5.9     labeling_0.4.3     
    #> [61] rmarkdown_2.31      compiler_4.5.2      S7_0.2.2

## References

Anderson, Marti J. 2001. “A New Method for Non-Parametric Multivariate
Analysis of Variance.” *Austral Ecology* 26 (1): 32–46.
<https://doi.org/10.1111/j.1442-9993.2001.01070.pp.x>.

Anderson, Marti J. 2006. “Distance-Based Tests for Homogeneity of
Multivariate Dispersions.” *Biometrics* 62 (1): 245–53.
<https://doi.org/10.1111/j.1541-0420.2005.00440.x>.

Das, Sayoni, David Lee, Ian Sillitoe, Natalie L. Dawson, Jonathan G.
Lees, and Christine A. Orengo. 2015. “Functional Classification of CATH
Superfamilies: A Domain-Based Approach for Protein Function Annotation.”
*Bioinformatics* 31 (21): 3460–67.
<https://doi.org/10.1093/bioinformatics/btv398>.

Galperin, Michael Y., Roberto Vera Alvarez, Svetlana Karamycheva, et al.
2025. “COG Database Update 2024.” *Nucleic Acids Research* 53 (D1):
D356–63. <https://doi.org/10.1093/nar/gkae983>.

Gretton, Arthur, Karsten M. Borgwardt, Malte J. Rasch, Bernhard
Schölkopf, and Alexander Smola. 2012. “A Kernel Two-Sample Test.”
*Journal of Machine Learning Research* 13: 723–73.

Hamamsy, Tymor, James T. Morton, Robert Blackwell, et al. 2024. “Protein
Remote Homology Detection and Structural Alignment Using Deep Learning.”
*Nature Biotechnology* 42 (6): 975–85.
<https://doi.org/10.1038/s41587-023-01917-2>.

Keluskar, Aryan, Paarth Batra, Valentyn Bezshapkin, James T. Morton, and
Qiyun Zhu. 2026. “TM-Vec 2: Accelerated Protein Homology Detection for
Structural Similarity.” *bioRxiv*, ahead of print.
<https://doi.org/10.64898/2026.02.05.704073>.

Lin, Zeming, Halil Akin, Roshan Rao, et al. 2023. “Evolutionary-Scale
Prediction of Atomic-Level Protein Structure with a Language Model.”
*Science* 379 (6637): 1123–30.
<https://doi.org/10.1126/science.ade2574>.

Muandet, Krikamol, Kenji Fukumizu, Bharath Sriperumbudur, and Bernhard
Schölkopf. 2017. “Kernel Mean Embedding of Distributions: A Review and
Beyond.” *Foundations and Trends in Machine Learning* 10 (1–2): 1–141.
<https://doi.org/10.1561/2200000060>.

Peyré, Gabriel, and Marco Cuturi. 2019. “Computational Optimal
Transport.” *Foundations and Trends in Machine Learning* 11 (5–6):
355–607. <https://doi.org/10.1561/2200000073>.

Sillitoe, Ian, Nicola Bordin, Natalie Dawson, et al. 2021. “CATH:
Increased Structural Coverage of Functional Space.” *Nucleic Acids
Research* 49 (D1): D266–73. <https://doi.org/10.1093/nar/gkaa1079>.

Steinegger, Martin, and Johannes Söding. 2017. “MMseqs2 Enables
Sensitive Protein Sequence Searching for the Analysis of Massive Data
Sets.” *Nature Biotechnology* 35 (11): 1026–28.
<https://doi.org/10.1038/nbt.3988>.

The UniProt Consortium. 2025. “UniProt: The Universal Protein
Knowledgebase in 2025.” *Nucleic Acids Research* 53 (D1): D609–17.
<https://doi.org/10.1093/nar/gkae1010>.
