# Package index

## Protein embeddings and input

Read amino-acid FASTA catalogs and compute pretrained structural (TM-Vec
2) or sequence-evolutionary (Lobster) protein embeddings.

- [`read_fasta()`](https://yixuan39.github.io/embedome/reference/read_fasta.md)
  : Read and validate protein sequences from a FASTA file
- [`embed_proteins()`](https://yixuan39.github.io/embedome/reference/embed_proteins.md)
  : Embed protein sequences with TM-Vec 2 or Lobster
- [`known_models()`](https://yixuan39.github.io/embedome/reference/known_models.md)
  : Registered protein embedding models

## Sample-level distance

Compare samples as power-weighted distributions in embedding space using
maximum mean discrepancy (MMD).

- [`sample_mmd()`](https://yixuan39.github.io/embedome/reference/sample_mmd.md)
  : MMD distance between samples

## Similarity graph and protein bins

Build fold-screened, alignment-verified topological-overlap graphs,
partition proteins into Leiden structural bins, and aggregate abundances
for differential testing.

- [`protein_similarity()`](https://yixuan39.github.io/embedome/reference/protein_similarity.md)
  : Protein similarity graph from embeddings
- [`bin_proteins()`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)
  [`print(`*`<embedome_bins>`*`)`](https://yixuan39.github.io/embedome/reference/bin_proteins.md)
  : Cluster proteins into structural bins
- [`bin_glom()`](https://yixuan39.github.io/embedome/reference/bin_glom.md)
  : Aggregate protein abundances within bins

## Quality control and ordination plots

Inspect catalog nearest-neighbour similarities, embedding t-SNE layouts,
intra-bin similarity heatmaps, and sample PCoA ordinations.

- [`plot_embedding_qc()`](https://yixuan39.github.io/embedome/reference/plot_embedding_qc.md)
  : Inspect nearest-neighbour similarities across a protein catalog
- [`plot_tsne()`](https://yixuan39.github.io/embedome/reference/plot_tsne.md)
  : Plot protein embeddings with t-SNE
- [`plot_bin_similarity()`](https://yixuan39.github.io/embedome/reference/plot_bin_similarity.md)
  : Plot the similarity matrix and dendrogram inside one bin
- [`plot_pcoa()`](https://yixuan39.github.io/embedome/reference/plot_pcoa.md)
  : Principal coordinates plot of sample distances

## Example data

Symmetric two-COG remote-homology metaproteome with precomputed TM-Vec 2
embeddings.

- [`simulate_cog`](https://yixuan39.github.io/embedome/reference/simulate_cog.md)
  : Simulated symmetric two-COG metaproteome
