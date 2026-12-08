#' Structure-aware protein distances, clustering and beta diversity
#'
#' Embed protein sequences with [read_fasta()] and [embed_proteins()], which
#' gives an `AAStringSet` with the embeddings in `mcols()`.
#'
#' [protein_similarity()] builds the protein-by-protein similarity graph from
#' candidate fold matches, length compatibility, optional alignment E-value
#' verification and topological overlap.
#' [bin_proteins()] groups proteins into structural bins by Leiden clustering
#' of it; [bin_glom()] sums a count or linear intensity table (or
#' `SummarizedExperiment`) to those bins. [plot_embedding_qc()] summarises
#' nearest-neighbour similarities across
#' a catalog, [plot_tsne()] maps the embeddings, [plot_bin_similarity()] shows
#' the pairwise similarities inside one bin, and [plot_pcoa()] plots principal
#' coordinates of sample distances.
#'
#' [sample_mmd()] computes sample-level distances (e.g. beta diversity in
#' metaproteomics): it represents each sample as a weighted distribution over
#' the same embeddings and compares samples by maximum mean discrepancy under a
#' multi-scale Gaussian kernel, accepting either a sample-by-protein matrix or
#' a `SummarizedExperiment`.
#'
#' See `vignette("embedome")` for sample-level comparison, protein bins and
#' differential abundance.
#'
#' @references Gretton et al. (2012). A Kernel Two-Sample Test. JMLR 13,
#' 723-773. <https://jmlr.org/papers/v13/gretton12a.html>.
#'
#' Keluskar et al. (2026). TM-Vec 2: Accelerated Protein Homology Detection
#' for Structural Similarity. \doi{10.64898/2026.02.05.704073}.
#'
#' Hamamsy et al. (2024). Protein remote homology detection and structural
#' alignment using deep learning. \doi{10.1038/s41587-023-01917-2}.
#'
#' @author Yixuan Yang \email{yixuanyang309@icloud.com}
#'   (\href{https://orcid.org/0009-0003-5064-6512}{ORCID})
#'
#' @seealso Source and issue tracker:
#'   \url{https://github.com/Yixuan39/embedome}
#'
#' @keywords internal
#' @importFrom utils globalVariables
"_PACKAGE"

# Loads Biostrings with the package. Without it, an AAStringSet that readRDS()
# brings back, such as the vignette's data, cannot be subset with `[`.
#' @importFrom Biostrings AAStringSet
#' @importFrom Matrix diag diag<-
NULL

#' Simulated symmetric two-COG metaproteome
#'
#' Twenty simulated samples, ten in group A and ten in group B, over 120
#' bacterial and archaeal proteins of the NCBI COG 2024 release, each carrying
#' a single full-length COG assignment (membership class 0, 50-1000 residues).
#' 100 shared background proteins from other COGs are present in every sample.
#' Each group-A sample puts 5% of its abundance on its own GrpE protein
#' (COG0576, nucleotide exchange factor of HSP-70) drawn from ten distinct
#' 30%-identity MMseqs2 clusters; symmetrically, each group-B sample puts 5%
#' of its abundance on its own TpiA protein (COG0149, triosephosphate
#' isomerase) drawn from ten distinct 30%-identity MMseqs2 clusters. Both
#' groups therefore have identical richness and sparsity, while no protein or
#' sequence cluster is enriched in more than one sample. Load with
#' `data(simulate_cog, package = "embedome")`; the sequences alone are in
#' `system.file("extdata", "simulate_cog.fasta", package = "embedome")`.
#'
#' @format A list of six elements:
#' - `proteins`: `AAStringSet` of the sequences, with TM-Vec 2
#'   embeddings rounded to 4 decimals in `mcols(proteins)$embedding`
#'   (120 x 512) and model provenance in `metadata(proteins)`.
#' - `counts`: integer matrix, 20 samples x 120 proteins (spectral counts).
#' - `lfq`: numeric matrix, 20 samples x 120 proteins of linear label-free
#'   intensities (`0` when undetected).
#' - `samples`: data frame with `sample`, `group` (`"A"` or `"B"`),
#'   `spiked_role` (`"GrpE"` or `"TpiA"`), and `spiked_protein`.
#' - `annotation`: data frame, one row per protein: `protein`
#'   (NCBI protein id), `role` (`"GrpE"`, `"TpiA"`, or `"background"`),
#'   `enriched_in` (the sample a treatment protein is spiked into), `cog`,
#'   `cog_name`, `gene`, `category` and `category_name`, `length`,
#'   `organism`, and `mmseqs30` (MMseqs2 30%-identity cluster representative).
#' - `provenance`: source, license, design, seeds and session.
#'
#' @source NCBI COG 2024, <https://ftp.ncbi.nih.gov/pub/COG/COG2024/data/>.
#'   Built by `inst/scripts/make_simulate_cog.R`; see
#'   `inst/scripts/DATA_PROVENANCE.md`.
#'
#' @references Galperin MY, Vera Alvarez R, Karamycheva S, Makarova KS, Wolf
#' YI, Landsman D, Koonin EV (2025). COG database update 2024. Nucleic Acids
#' Research 53(D1), D356-D363. \doi{10.1093/nar/gkae983}.
#'
#' @examples
#' data(simulate_cog, package = "embedome")
#' dim(simulate_cog$counts)
#' table(simulate_cog$annotation$role)
"simulate_cog"
