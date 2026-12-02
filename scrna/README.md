# scrna: single-cell RNA-seq

From 10x count matrices to cell types, cell-type composition and differential expression per cell type between two
groups of samples. Built like the code bank's other modules: run folders, one log per step, provenance, a manifest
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
- **Markers describe clusters.** The Wilcoxon test in SC06 compares one cluster with the rest of the cells, to name and
  check clusters; it never compares the groups.

## Tests

```bash
$R scrna/tests/run_scrna_tests.R                    # synthetic data with planted answers (about 5 minutes)
SCRNA_TEST_KANG=1 $R scrna/tests/run_scrna_tests.R  # + Kang et al. 2018 PBMCs, 8 donors, ctrl vs IFN-beta (download)
```

The synthetic data (written as 10x folders) plant low-quality cells, doublets, three cell types with their markers, a
cell type that doubles with stimulation, interferon-like genes induced in every cell type, a response specific to
one cell type, and 2,800 unchanged genes; the tests check that each is found, and that bad inputs fail with a clear
check. With Kang 2018 they check the cell types against the authors' labels and the known interferon response.

## Software

Seurat 5, scDblFinder, harmony, SingleR (references from celldex through ExperimentHub; cached in
`$COPILOT_HOME/cache/experimenthub`), speckle, DESeq2, apeglm. All open source. Installed by
`scrna/install/install_scrna.sh` into `$COPILOT_HOME/envs/scrna`, not into the site image.
