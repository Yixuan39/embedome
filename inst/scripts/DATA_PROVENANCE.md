# Example data provenance

## metaproteomics.fasta, metaproteomics_counts.tsv, metaproteomics_samples.tsv

100 microbial proteins from the mouse gut metaproteomes of Blakeley-Ruiz et
al. (2025), *Dietary protein source alters gut microbiota composition and
function*, ISME Journal 19, wraf048, https://doi.org/10.1093/ismejo/wraf048.
The article and its supplementary material are distributed under CC BY 4.0
(https://creativecommons.org/licenses/by/4.0/); raw proteomics accession
PXD041586.

`metaproteomics.fasta` holds their sequences, cut from `curated/diet_series.rds`
on the `gh-pages` branch (built by `data-raw/diet_series.R`). The 100 proteins
are the 12 GH92-annotated proteins seen on the 20% yeast and 20% casein diets,
plus the 88 most abundant other proteins on those diets.
`metaproteomics_counts.tsv` holds their PSM counts in the 23 samples of those
two diets, and `metaproteomics_samples.tsv` the sample metadata.
`inst/scripts/make_metaproteomics_example.R` writes all three files.

## data/simulate_cog.rda and simulate_cog.fasta

The vignette's symmetric dataset (`data(simulate_cog)`): 20 simulated samples
(10 Group A, 10 Group B) over 120 bacterial and archaeal proteins of the NCBI
COG 2024 release (https://ftp.ncbi.nih.gov/pub/COG/COG2024/data/; Galperin et
al. 2025, https://doi.org/10.1093/nar/gkae983). NCBI places no restrictions on
the use or distribution of its data
(https://www.ncbi.nlm.nih.gov/home/about/policies/).

The proteins, labels and counts come from `data-raw/simulate_cog.R` on the
`gh-pages` branch: proteins with a single full-length COG assignment
(membership class 0, 50-1000 residues); 10 GrpE (COG0576) proteins from 10
distinct MMseqs2 30%-identity clusters spiked one per Group-A sample at 5%
abundance; 10 TpiA (COG0149, triosephosphate isomerase) proteins from 10
distinct MMseqs2 30%-identity clusters spiked one per Group-B sample at 5%
abundance; and 100 random background proteins from other COGs with no MMseqs2
hit (E <= 1e-3, 80% coverage) to any of the 20 treatment proteins.
`inst/scripts/make_simulate_cog.R` adds TM-Vec embeddings from
`embed_proteins()` (rounded to 4 decimals) and writes `data/simulate_cog.rda`
and `inst/extdata/simulate_cog.fasta`. Design, seeds and session are recorded
in `simulate_cog$provenance`.
