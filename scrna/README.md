# scrna: single-cell RNA-seq

From raw reads (FASTQ) or 10x count matrices to cell types, cell-type composition and differential expression per cell
type between two groups of samples; then RNA velocity, cell-cell communication, splicing and poly(A) site usage per cell
type, and integration with other omics measured on the same samples (v0.11.0). Built like the code bank's other modules: run folders, one log per step, provenance, a manifest
entry, parameters only (the methods are fixed), and tests with planted answers.

```bash
scrna/install/install_scrna.sh            # once per server: R with Seurat & co. in $COPILOT_HOME/envs/scrna
R=$COPILOT_HOME/envs/scrna/bin/Rscript

# 10x output, one folder (or .h5) per sample, named by sample ID
$R scrna/scripts/run_scrna.R --input_dir cellranger/ --metadata_file samples.csv \
   --condition treatment --reference_level ctrl --test_level stim --set "covariates=[donor]"

# or one Seurat object / SingleCellExperiment with raw counts
$R scrna/scripts/run_scrna.R --input_rds pbmc.rds --sample_column sample \
   --condition stim --reference_level ctrl --test_level stim --set "annotation_reference=monaco_immune"

# change the composition / DE settings without redoing the clusters (reuses steps 1-7 of the earlier run)
$R scrna/scripts/run_scrna.R --based_on runs/<run> --steps 8-10 --set "log2fc_cutoff=0.5"

# from raw reads: STARsolo counts first (SC00), and then velocity, splicing and poly(A) sites have their inputs
$R scrna/scripts/run_scrna.R --fastq_dir fastq/ --metadata_file samples.csv --condition treatment \
   --reference_level ctrl --test_level stim --set "genome_fasta=GRCh38.fa;gtf=gencode.v44.gtf;covariates=[donor]"

# add other omics of the same samples, and bulk RNA-seq to deconvolve, without redoing anything else
$R scrna/scripts/run_scrna.R --based_on runs/<run> --steps 15 \
   --set "extra_layers=[lipids_per_sample.csv];bulk_counts_file=bulk/counts.csv;bulk_metadata_file=bulk/samples.csv"
```

## Steps

| Step | What it does | Key outputs |
|---|---|---|
| SC01 validate | Reads the samples (10x folders with `matrix.mtx(.gz)`, `features.tsv(.gz)`, `barcodes.tsv(.gz)`, also inside `outs/filtered_feature_bc_matrix/`; 10x `.h5`; or one `.rds`). Checks the sample table, groups, replicates, covariates, raw integer counts, gene names, mitochondrial genes. | `validation_report.json`, `cells_per_sample.csv` |
| SC02 cell QC | UMIs, genes and % mitochondrial per cell. Limits per sample: median ± 3 MADs (log scale for UMIs and genes), never looser than 500 UMIs, 200 genes, 20% mitochondrial. Flags samples with few cells, high removal or high mitochondrial %. | `qc_per_sample.csv`, `qc_summary.json`, `qc_violins.png` |
| SC03 doublets | scDblFinder per sample (doublets form within one lane); removed. | `doublets_per_sample.csv` |
| SC04 normalise | LogNormalize (or SCTransform v2), 2,000 variable genes, PCA; Harmony across samples. | `normalise_summary.json`, `pca_elbow.png` |
| SC05 clusters | SNN graph on 30 components, Louvain clusters (resolution 0.5), UMAP. Flags clusters made of one sample. | `cells.csv.gz`, `umap_*.png` |
| SC06 markers | Marker genes per cluster (FindAllMarkers, Wilcoxon, one cluster vs the rest). | `markers_top.csv`, `markers_dotplot.png` |
| SC07 cell types | SingleR against a celldex reference (HPCA for human, mouse bulk RNA-seq for mouse by default; Monaco for blood) or a reference file; each cluster takes the label of most of its cells. | `cell_types_per_cluster.csv`, `umap_cell_types.png`, `sc.rds` |
| SC08 composition | Cell-type proportions per sample; propeller test between the groups (samples as replicates; covariates in the design). | `composition_test.csv`, `composition.png` |
| SC09 pseudobulk DE | Per cell type: raw counts summed per sample, then the main pipeline's DESeq2 analysis (`R/deseq.R`): design ~ covariates + condition, apeglm log2FC, padj < 0.05 and \|log2FC\| > 1. | `pseudobulk_de_all.csv`, `pseudobulk_summary.json` |
| SC10 report | Methods text from what the run did. | `methods.md` |
| SC00 reads *(only with `fastq_dir`)* | STARsolo per sample (Cell Ranger 4+ settings: barcode correction against the 10x whitelist, UMI collapsing, EmptyDrops cell calling). Counts genes (`Gene`; nuclei: `GeneFull`, introns included), spliced / unspliced reads (`Velocyto`), reads per splice junction and cell (`SJ`), and keeps a tagged BAM for SC14. Chemistry (10x v2 / v3) from the R1 length; the STAR index is built once from `genome_fasta` + `gtf`. Flags low valid-barcode, mapping or in-gene rates. | `reads_per_sample.csv`, `reads_summary.json`, `counts/` |
| SC11 velocity | scVelo (stochastic; dynamical optional) on the spliced / unspliced counts, using the study's own embedding and UMAP: arrows, velocity pseudotime, mean velocity of every gene per cell type (+ switching on, − off), genes driving each cell type. Needs SC00 or `velocyto_dir`. | `velocity_stream_cell_types.png`, `velocity_per_gene_and_cell_type.csv`, `cells_velocity.csv.gz` |
| SC12 communication | LIANA's consensus ranking (CellPhoneDB, CellChat-like, NATMI, Connectome, SingleCellSignalR scores over OmniPath's curated pairs) per group; then each interaction's strength (ligand mean in the sender × receptor mean in the receiver) per sample, groups compared with samples as replicates: moderated t-test (paired with a donor covariate), BH FDR. | `interactions_differential.csv`, `top_interactions.png`, `interaction_changes.png` |
| SC13 splicing | STARsolo junction reads summed per sample and cell type; junctions assigned to genes; edgeR `diffSpliceDGE` per cell type (design ~ covariates + condition), gene-level Simes FDR, percent used per junction and group. | `splicing_genes_all.csv`, `splicing_junctions_all.csv.gz` |
| SC14 poly(A) sites | From the BAM: one read per molecule in each gene's 3' end (last exons + up to 1 kb past the annotation, never into the next gene); sites = peaks of read 3' ends; molecules per site, cell type and sample; edgeR `diffSpliceDGE` over each gene's sites; proximal site share per group (up = shorter 3' ends). | `apa_genes_all.csv`, `polya_sites.csv`, `apa_proximal_shift.png` |
| SC15 integration | **Bulk deconvolution** (`bulk_counts_file`): NNLS of each bulk sample on this study's cell-type profiles over cell-type-specific genes; mRNA and cell shares; groups compared. **MOFA2** (≥ 6 samples): factors shared across pseudobulk expression per cell type, composition and `extra_layers` (lipids, metabolites, proteins, methylation ... per sample), variance explained per layer, driving features, relation to the groups. | `deconvolution_proportions.csv`, `mofa_variance_explained.csv`, `mofa_factor_associations.csv` |

Steps 11-15 are optional (`critical: false`): each runs when its inputs exist and otherwise records why it did not
(`*_summary.json`, `run: false`), so a run from count matrices still finishes cleanly.

## Why these choices

- **Samples are the replicates, not cells.** Cells from one sample share its biology and handling; testing them as
  independent observations makes thousands of genes "significant" by chance (Squair et al. 2021). Differential
  expression therefore uses pseudobulk counts per sample and cell type, and needs at least 2 samples per group.
  The composition test also uses samples. With one sample per group the module still runs QC, clusters and cell
  types, and says why the comparisons were skipped.
- **Pseudobulk uses the code bank's DESeq2.** `R/deseq.R` is the same function as the main pipeline's step 04, so
  thresholds, shrinkage and the sign convention are identical, and the tests that check the main pipeline against a
  hand-written DESeq2 analysis cover it too.
- **Integration changes the picture, not the numbers.** Harmony aligns the samples' embeddings so the same cell type
  clusters together across samples and groups; counts and DE are never corrected.
- **Cell types come from a reference, by code.** SingleR's labels (and the cluster's majority label) are the result; the
  site's assistant can explain them but not assign cell types itself. A cluster without a clear majority is "mixed".
  Choose the reference that fits the tissue: `monaco_immune` or `dice` for human blood, `immgen` for mouse immune cells,
  `hpca` / `blueprint_encode` for general human tissue, or your own (`annotation_reference: file`).
- **Raw reads with STARsolo, not Cell Ranger.** STARsolo is open source, gives the same counts as Cell Ranger with
  these settings (Kaminow et al. 2021), and produces in one pass the spliced / unspliced counts, the per-cell junction
  counts and the tagged BAM the later steps need.
- **Velocity describes; it does not compare.** Arrows and pseudotime are drawn on the study's own UMAP. Pseudotime
  per sample and cell type is given for anyone who wants to compare groups, but the module does not test it.
- **Communication: samples are the replicates here too.** LIANA's rankings say which interactions are strongest in
  each group; the change between groups is tested on per-sample strengths (on the counts-per-10,000 scale, so a
  4-fold rise in a ligand reads as about 4-fold), with variance moderation for small studies. These are
  predictions from expression.
- **Splicing and poly(A) sites from 3' data, with their limits.** 10x 3' reads see mostly the end of each transcript:
  junctions near that end and the poly(A) sites themselves. Genes without enough junction reads are not tested,
  which is not evidence of no change. For deep splicing questions, sorted populations with the bulk splicing tools
  (rMATS, MAJIQ, SUPPA) remain the stronger design.
- **Integration keeps each layer's own normalisation.** Deconvolution uses this study's cell types as the reference
  (no external atlas); MOFA2 scales each layer and reports what it explains; both are exploratory with few samples.
- **Markers describe clusters.** The Wilcoxon test in SC06 compares one cluster with the rest of the cells, to name and
  check clusters; it never compares the groups.

## Tests

```bash
$R scrna/tests/run_scrna_tests.R                    # synthetic data with planted answers (about 5 minutes)
SCRNA_TEST_KANG=1 $R scrna/tests/run_scrna_tests.R  # + Kang et al. 2018 PBMCs, 8 donors, ctrl vs IFN-beta (download)
```

Section F (v0.11.0) simulates a genome, a GTF and 10x v3 FASTQ files (`scrna/tests/make_reads_data.py`, standard
library Python) and runs everything from STARsolo on, with planted answers: the called cells, cell types, genes
switching on (Alpha) and off (Gamma) for velocity, CXCL12 → CXCR4 up between Alpha and Beta cells (and an unchanged
CCL5 → CCR5), a cassette exon skipped in Alpha cells only, a proximal poly(A) site used more in Beta cells only (on
both strands), bulk mixtures with known cell shares and a lipid layer with a planted group difference. It needs
STAR and the scrna Python, and is skipped without them.

The synthetic data (written as 10x folders) plant low-quality cells, doublets, three cell types with their markers, a
cell type that doubles with stimulation, interferon-like genes induced in every cell type, a response specific to
one cell type, and 2,800 unchanged genes; the tests check that each is found, and that bad inputs fail with a clear
check. With Kang 2018 they check the cell types against the authors' labels and the known interferon response.

## Software

Seurat 5, scDblFinder, harmony, SingleR (references from celldex through ExperimentHub; cached in
`$COPILOT_HOME/cache/experimenthub`), speckle, DESeq2, apeglm; since v0.11.0 STAR (STARsolo), samtools, edgeR,
Rsamtools, GenomicAlignments, rtracklayer, nnls, MOFA2, and in a small Python environment scanpy, scVelo, LIANA and
mofapy2. All open source. Installed by `scrna/install/install_scrna.sh` into `$COPILOT_HOME/envs/scrna` and
`$COPILOT_HOME/envs/scpy`, not into the site image. The 10x barcode whitelists are downloaded once (the kallisto | bustools
project's copies on GitHub; barcode counts checked) into `$COPILOT_HOME/cache/scrna_reads`, with the STAR index built there.
