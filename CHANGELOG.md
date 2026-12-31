# Changelog

Each release is tagged in git (`git tag v0.1.0`). Every run records the commit it used in `provenance.json`.

## v0.11.0

Single-cell module (`scrna/`): from raw reads to velocity, communication, splicing, poly(A) sites and integration with
other omics. Steps 1-10 are unchanged.
- **SC00 raw reads** (only with `fastq_dir`): STARsolo with Cell Ranger 4+ settings (whitelist correction, UMI
  collapsing, EmptyDrops cell calling); counts genes (cells) or genes with introns (`assay: nuclei`), spliced /
  unspliced reads, per-cell junction reads, and keeps a tagged BAM. Chemistry from the R1 length; 10x whitelist
  downloaded once (the kallisto | bustools copies; barcode count checked); STAR index built once from `genome_fasta` + `gtf`. Flags low valid-barcode / mapping / in-gene rates.
- **SC11 RNA velocity**: scVelo on the study's own embedding and UMAP (stream plots, pseudotime, velocity per gene and
  cell type, driver genes). Patches two scVelo 0.3 incompatibilities with current numpy / scipy at run time.
- **SC12 cell-cell communication**: LIANA consensus per group; per-sample interaction strengths (counts per 10,000,
  continuous even near the expression threshold) compared between groups with a moderated t-test (paired with a
  donor covariate). `lr_resource` can also be a CSV of your own pairs.
- **SC13 splicing per cell type**: pseudobulk junction counts, edgeR diffSpliceDGE, gene-level FDR, percent used.
- **SC14 poly(A) sites per cell type**: sites from peaks of read 3' ends in each gene's 3' region (extension stops
  before the next gene on the same strand), edgeR diffSpliceDGE over sites, proximal share (shorter / longer 3' ends).
- **SC15 integration**: bulk RNA-seq deconvolution with the study's own cell types (NNLS, cell shares corrected for
  RNA per cell; groups compared), and MOFA2 across pseudobulk expression, composition and `extra_layers` (other omics
  per sample), with factors related to the groups.
- Steps 11-15 are optional and say why when they cannot run; `--steps` defaults to 1-15; a `--based_on` rerun no
  longer needs the earlier run's optional step folders.
- Tests: section F, a simulated genome and 10x v3 FASTQ run end to end with planted answers for every new step.
- Install: `scrna/install/install_scrna.sh` adds STAR, samtools, edgeR, Rsamtools, GenomicAlignments, rtracklayer,
  nnls, MOFA2 to the scrna R environment (in place for existing ones) and makes `$COPILOT_HOME/envs/scpy` (scanpy,
  scVelo, LIANA, mofapy2).
- Methods policy: STARsolo, scVelo, LIANA, diffSpliceDGE (splicing, poly(A) sites), NNLS deconvolution and MOFA2 added
  as allowed methods (scrna module).

### For the copilot

- The single-cell workspace runs steps 1-15 automatically (the step list comes from the manifest); steps 11-15 report
  "not run" with the reason until the site offers FASTQ input, bulk counts and extra layers in its setup.

## v0.10.1

- **Rare disease: the example is real data, nothing planted.** `rare/scripts/make_example_data.R` now writes splice
  counts of 12 individuals from Kremer et al. 2017 (the FRASER package's subset, with the real hg19 genes of its two
  regions); sample1 (TIMMDC1 defect) and sample3 (MCOLN1 defect) are the patients. MCOLN1 is found as a significant
  splicing outlier; TIMMDC1 ranks first for sample1 but is not significant with a 10-person cohort. The data with
  planted answers moved to `rare/tests/make_test_data.R` and are used by the tests only (the expression and splicing
  samples there are different people renamed to match: fine for testing code, not for showing results).
- Tests: 19 (new: the example's findings).
- Analyses: unchanged.

## v0.10.0

- New **rare-disease module** (`rare/`), Tier 1 of the lab's rare-disease RNA plan: for each patient (proband), what is
  abnormal compared with a reference cohort of the same tissue and protocol. Built like the other modules (run
  folders, logs, provenance, manifest entry, tests).
  - R01 checks the sample sheet (roles proband / affected / parent / sibling / control, families, sex), counts (raw
    integers), GTF, junction counts or BAM files, allele counts and VCFs, and the cohort size (at least 30 samples per
    outlier analysis, 50 recommended); decides which analyses can run.
  - R02 QC and identity: library sizes, sex from the RNA (XIST against Y genes) against the sheet, cohort PCA with
    probands marked, DNA-RNA identity from heterozygous SNVs.
  - R03 expression outliers with OUTRIDER (autoencoder, negative binomial, sample-wise FDR).
  - R04 splicing outliers with FRASER 2 (Intron Jaccard Index) from FRASER/DROP count tables, junction counts only, or
    BAM files.
  - R05 mono-allelic expression at heterozygous SNVs (beta-binomial with cohort over-dispersion, allele ratio >= 0.8);
    genes mono-allelic in many cohort samples are marked and not counted.
  - R06 one ranked candidate list per proband: RNA signals, phenotype panel, rare variants (gnomAD AF <= 1%) within
    100 kb from the VCF, and whether family members or the cohort share the signal.
  - R07 report per proband and methods text.
  - Tests on the packages' real example data (Kremer 2017 cohort with planted outliers; FRASER's TIMMDC1 / MCOLN1
    patients) plus synthetic allele counts and a VCF: 15 checks.
  - Install per server: `rare/install/install_rare.sh` (R, OUTRIDER, FRASER; open source).
- Methods policy: OUTRIDER, FRASER 2 and the allelic test added as allowed methods (rare module).

### For the copilot

- Not on the website yet (`site.attach_to: none`): the rare-disease workspace and agent come next.

## v0.9.0

The tables behind every figure, so the site can draw them all interactively and add new ones. No result changes: the
existing outputs are unchanged, every new file is an addition.

- **Main pipeline**
  - 03: `pca_loadings.csv` (the 30 genes with the largest |loading| on PC1-PC5) and `sample_correlation.csv` (Pearson correlation between samples, VST of all genes).
  - 04: `dispersions.csv` (per gene: mean, gene-wise, fitted and final dispersion, outlier flag), the numbers behind `dispersion_plot.png`.
  - 06: `gsea_ranks.csv` (the ranked list GSEA used: symbol and Wald statistic) and `<collection>/gene_sets_significant.json` (the ranked members of every gene set significant in GSEA or over-representation, up to 200), for GSEA running-score plots.
- **Single-cell module**
  - SC02: `cells_qc.csv.gz`: every cell before QC with UMIs, genes, % mitochondrial, kept, and why it was removed.
  - SC04: `pca_variance.csv`: variance explained by every computed component, and which were used.
  - SC06: `markers_dotplot.csv` (the dot plot's numbers: average expression, scaled, and % of cells expressing, per gene and cluster) and `expression/` (the normalised expression of every gene in every cell, sparse, one column per gene, plain little-endian binary files described by `expression.json`; new setting `export_expression`, default true; about 100-200 MB for 30,000 cells).
  - SC09: `pseudobulk_pca.csv`: each tested cell type's samples on PC1/PC2 of its pseudobulk profiles (VST, top 500 genes).
- Tests: the main tests check the new bulk tables (dispersions per tested gene, symmetric correlation with 1 on the diagonal, 30 loadings per component in order, ranked members of the significant sets); the single-cell tests check that `cells_qc` has every cell and matches the QC counts, the dot-plot table, the variance table, that `expression/` returns a gene's values exactly as in the Seurat object, and a pseudobulk PCA row for every sample of every tested cell type.

### For the copilot (site changes this release needs; the release agent's job)

- The site's interactive figures read these files (`backend/app/figspecs.py`): the dispersion plot, the marker dot plot, the per-cell QC plots and the full PCA variance become interactive, and new figures appear (gene counts per sample, sample correlation, PCA loadings, GSEA running score, pathway-gene heatmap, own-genes heatmap; single-cell gene explorer on the UMAP and per cell type, cell-type shares by group, volcano plots per cell type, pseudobulk PCA). Runs made with earlier code bank versions keep their images and say the data is missing for the new figures.
- `expression/` is read with numpy only (no HDF5), so the site image needs no new package.

## v0.8.0

- New **single-cell RNA-seq module** (`scrna/`, R / Seurat 5): from 10x count matrices (folders, gzipped or not, or `.h5`; or one Seurat / SingleCellExperiment `.rds`) to cell types, composition and differential expression per cell type between two groups of samples. Built like the other modules (run folders, logs, provenance, manifest entry, tests).
  - SC01 checks the inputs (sample table or cell metadata, groups, replicates, covariates, raw integer counts, gene names, mitochondrial genes). SC02 cell QC with per-sample MAD limits, never looser than fixed limits; flags samples (`few_cells`, `high_removal`, `high_mito`) in the main pipeline's `qc_summary.json` format. SC03 doublets with scDblFinder per sample. SC04 LogNormalize (or SCTransform v2), PCA, Harmony across samples (embedding only). SC05 Louvain clusters and UMAP; flags one-sample clusters. SC06 cluster markers (FindAllMarkers, Wilcoxon). SC07 cell types with SingleR against celldex references (read through ExperimentHub; the celldex package is not needed) or a reference file; one label per cluster from the majority of its cells. SC08 cell-type composition with propeller (samples as replicates, covariates in the design). SC09 pseudobulk DE per cell type with the main pipeline's DESeq2. SC10 methods text.
  - `--based_on <run> --steps 8-10` reuses steps 1-7 of an earlier run to change the composition / DE settings without reclustering. Only the last Seurat object is kept (`keep_objects: final`).
  - `scrna/install/install_scrna.sh`: R with the module's packages in a conda environment at `$COPILOT_HOME/envs/scrna` (not in the site image). Cell-type references are cached in `$COPILOT_HOME/cache/experimenthub`.
  - `scrna/tests/run_scrna_tests.R`: synthetic data written as 10x folders with planted low-quality cells, doublets, cell types, a composition change, a shared and a cell-type-specific response and unchanged genes; `--based_on` rerun; `.rds` input with one sample per group (comparisons skipped with a reason); bad inputs. `SCRNA_TEST_KANG=1` adds Kang et al. 2018 (PBMCs, 8 donors, control vs IFN-beta).
- **`R/deseq.R`** (new): the main pipeline's DESeq2 analysis moved into `deseq2_two_group()`, used by step 04 and by the pseudobulk step. Step 04's results are unchanged: the DE tables and summaries of the airway and pasilla test runs are byte-identical before and after, and the main tests (35) pass.
- Methods policy: new allowed entries `single_cell_qc`, `single_cell_embedding`, `single_cell_markers`, `single_cell_annotation`, `single_cell_composition`, `single_cell_de`. Not allowed: per-cell tests between groups (MAST, NEBULA, ...; use pseudobulk) and other single-cell toolkits (scanpy, Monocle, CellTypist, scVI, ...). `RunHarmony` is no longer listed under "merging counts across studies": Harmony across the samples of one single-cell study is allowed (the entry still blocks merging studies).
- `scripts/release.sh` tests the scrna module with its own R (`$COPILOT_HOME/envs/scrna/bin/Rscript`, or `SCRNA_RSCRIPT`) and stops with the install command if it is missing.

### For the copilot (site changes this release needs; the release agent's job)

- None for this release: the module's `site.attach_to` is `none`, so the site does not offer it yet. Its own page (uploading 10x output, choosing the groups and the cell-type reference, showing the UMAPs, cell types, composition and per-cell-type DE) is planned as separate website work.
- The guardrails policy (`backend/app/guardrails.py`) reads `methods` from the manifest: the new allowed entries and the narrowed Harmony rule arrive with it. Check that the chat no longer flags "Harmony" when it explains a single-cell run, and still flags merging studies.

## v0.7.2

- **SUPPA2 (SU03): the reference group's PSI was missing.** SUPPA2 does not name the columns of its `.psivec` file after the samples but `<psi file name up to the first dot>_1, _2, ...` (e.g. `Non.targeting.psi` gives `Non_1`, `Non_2`, ...). SU03 matched those columns to sample IDs, so a group's PSI was found only when its samples happened to be named `<group>_1`, `<group>_2`, ...; otherwise `psi_reference` / `psi_test` were empty and `psi_scatter.png` was not made. dPSI and p-values (SUPPA's own) were not affected. SU03 now names the columns by position from the `.psi` headers (reference samples, then test samples) and stops if the counts differ.
- `suppa/tests/run_suppa_tests.R`: the synthetic samples are now named unlike their groups (`mouse1-wt`, ...), and a new test checks both groups' PSI are reported and dPSI = PSI(test) − PSI(reference) (20 tests).

## v0.7.1

- `scripts/release.sh` picks an R that can run the tests: the server's `Rscript` when it has the code bank's packages, otherwise the site image's (new `scripts/rscript_image.sh`, which runs the image's Rscript with `$COPILOT_HOME` bound), otherwise it stops with a clear message. On fuji the system R lacks optparse, fgsea and msigdbr, so every module test failed at start-up. `RSCRIPT=...` still overrides.

## v0.7.0

- New **SUPPA2 module** (`suppa/`): alternative splicing from Salmon transcript abundance, adapted from the lab's SUPPA2 scripts. Built like the other modules (run folders, logs, provenance, manifest entry with a `site` block, tests).
  - SU01 checks SUPPA2, the groups, quant.sf per sample and the GTF match, and writes SUPPA's TPM table per group. SU02 runs `generateEvents` (SE, SS, MX, RI, FL; strict) and `psiPerEvent`. SU03 runs `diffSplice -m empirical` with the reference first (dPSI = test − reference), gene-level correction by default and `-pa` only for paired samples, and writes event and gene tables, a summary and figures. SU04 (optional, `rmats_dir`) matches events with rMATS by their splice junctions, ported from the lab's `compare_SUPPA_rMATS.py` (MX sign on the − strand handled). SU05 writes the methods.
  - `suppa/install/install_suppa.sh`: SUPPA2 in a conda environment at `$COPILOT_HOME/envs/suppa`, with pandas < 2 and statsmodels 0.13 pinned (newer versions break diffSplice).
  - `suppa/tests/run_suppa_tests.R`: 19 tests with real SUPPA2 on a synthetic annotation and Salmon output with planted skipped exons and retained introns.
- New **MAJIQ module** (`majiq/`): local splicing variations from BAMs with MAJIQ v3, adapted from the lab's `run_MAJIQ.sh`: build, psi-coverage per group, sg-coverage, deltapsi (reference as `-psi1`), voila tsv (all and changing) and voila modulize; MJ05 turns voila's tables into changing LSVs, genes, event types, a summary and figures.
  - MAJIQ has an academic licence and is not in the site image: `majiq/install/install_majiq.sh` installs it per server at `$COPILOT_HOME/envs/majiq` with the licence file in `$COPILOT_HOME` (no personal details in the script).
  - `majiq/tests/run_majiq_tests.R`: 24 tests with stand-in majiq / voila programs (commands, table parsing, failures); `MAJIQ_TEST_REAL=1` also checks a real installation.
  - voila's column names vary between versions: MJ05 finds them by name and, if one is missing, stops with the columns it saw (please send that list).
- Methods policy: SUPPA2 and MAJIQ moved from `not_allowed` to `allowed` (`alternative_splicing_suppa`, `alternative_splicing_majiq`); leafcutter, JunctionSeq, VAST-tools, SplAdder, Whippet and SGSeq stay not allowed.
- Manifest: new optional keys `install` (install script) and `licence` per module.
- `scripts/release.sh` tests every module listed in the manifest that changed (it had a fixed list without the new modules).

### For the copilot (site changes this release needs; the release agent's job)

The `site` blocks use only existing handlers (`sample_folders`, `file`, `files`), so both modules appear on the "More analyses" tab with upload forms as they are. On a server with "Start from FASTQ", runs made from FASTQ results should also be able to use those results directly, as `splicing` and `isoforms` already do (`backend/app/fastq.py`, `extras_inputs` / `extras_available` / `_auto_fastq_extras`):
- **suppa:** `quant_zip` = the job's `salmon/<sample>/quant.sf` (as for isoforms); `gtf` = the reference GTF the job used (`refs/<species>/...annotation.gtf`); `rmats_tables` = the job's rMATS tables for this comparison when present (as for splicing). Cheap enough to start automatically after the analysis, like isoforms.
- **majiq:** `bams` = the job's STAR BAMs (`star/star/<sample>/Aligned.sortedByCoord.out.bam` + `.bai`; link them rather than copy, they are tens of GB) and `gff3` = a GFF3 of the job's reference release. The references (`REFERENCES` in fastq.py) need a GFF3 entry per species (GENCODE: `gencode.v44.primary_assembly.annotation.gff3.gz`, `gencode.vM33.primary_assembly.annotation.gff3.gz`; MAJIQ reads .gz). Only offer MAJIQ when it is installed (`$COPILOT_HOME/envs/majiq/bin/majiq` and a licence file); do not start it automatically (hours, licence).
- No change to the site image: SUPPA2 and MAJIQ live in `$COPILOT_HOME/envs/` (bound into the container); `COPILOT_HOME` is already set inside it.

## v0.6.0

- Every module's manifest entry now has a **`site` block** that describes how the website offers it: uploads (with a named handler), settings the user can change, values taken from the run, result tiles, headline sentences, figures, top tables, downloads, methods and the files the chat assistant reads. The copilot draws its "More analyses" tab, report section, PowerPoint slide, chat context and code .zip from it, so a new module, setting, figure or table needs no website code. `compare` is marked as its own page, `later` as not on the site yet.
- New `docs/ADDING_A_MODULE.md`: how to add a module and every `site` field.
- New `tests/check_manifest.R`: checks that every module's parameters match its defaults file, that its scripts exist, and that its `site` block only uses known building blocks. Run it before every release.
- Manifest: added the parameters that were in the defaults but not listed (`run_name` and `seed` for splicing, isoforms and compare; `organism`, `n_label` and `group_colours` for isoforms).
- Splicing S02: `splicing_vs_expression.png` is no longer drawn (empty) when no gene matches the DE results; a warning says why.

## v0.5.0

- New **compare module** (`compare/`): compares the results of 2 to 8 RNA-seq studies, never their raw counts. Each study keeps its own normalisation and design. Built like the other modules (run folders with copies of the inputs, parameters, logs, provenance, manifest entry, tests).
  - Studies are main-pipeline runs or published DE tables (DESeq2, edgeR or limma column names are recognised); `flip: true` reverses a study that compared the groups the other way round.
  - C01 matches genes by gene ID, Entrez ID or symbol, or human-mouse one-to-one orthologs (babelgene), and calls significant genes with one rule for every study.
  - C02: fold-change correlation (Pearson, Spearman), overlap of significant genes by direction with one-sided Fisher's exact tests, Jaccard index, direction agreement, scatter and overlap figures, correlation heatmap, genes significant in several studies, intersections (3+ studies). Warns when fold changes are negatively correlated (a study probably needs `flip`).
  - C03: stratified rank-rank hypergeometric overlap (RRHO2) with Benjamini-Yekutieli correction, maps and the genes at the strongest cells.
  - C04: pathway comparison from each run's own GSEA (GSEA run here for tables): NES heatmap across studies, NES correlation and shared pathways per pair.
  - C05: methods paragraph.
  - `compare/tests/run_compare_tests.R`: 32 tests with planted concordant, study-specific and discordant genes, a flipped edgeR table, and a human vs mouse comparison.
- Methods policy: cross-study comparison added as allowed; merging counts across studies and other RRHO implementations listed under `not_allowed`.
- `babelgene` added to `scripts/00_setup_environment.R`.

## v0.4.0 

- New **isoform module** (`isoforms/`), built like the other modules (run folders, logs, provenance, manifest entry, tests):
  - DEI, differential isoform expression: DESeq2 per transcript, with the main pipeline's filter, design, test and shrinkage, on tximport counts with length offsets.
  - DUI, differential isoform usage: DEXSeq on `dtuScaledTPM` transcript counts within genes, with a DRIMSeq-style filter and stageR two-stage FDR control (Love, Soneson & Patro 2018). It reports isoform switches and draws transcript-share figures.
  - `isoforms/tests/run_isoform_tests.R`: 15 tests with planted expression-only and switch genes.
- `later/` additions:
  - `U00_fastq_qc_trim.R`: fastp trimming and QC, plus a sample sheet for the trimmed files.
  - `U06_star_align.R`: STAR index build and alignment, sorted and indexed BAM files, mapping statistics, gene counts, and strandedness detected from them.
  - `run_upstream.R`: every step, including the splicing and isoform modules, from one config, with a summary of outputs.
  - The test now covers all of them (22 tests).
- Splicing module, covering the lab's `rMATS_Plots.R` and GSE script:
  - a ΔPSI distribution figure;
  - optional `de_run`, which sorts genes into splicing only / expression only / both, with a figure;
  - S03 also tests genes that only gain or only lose inclusion.
  - 20 tests.
- `R/gtf.R`: GTF reading and transcript-to-gene mapping shared by `later/` and `isoforms/`.
- Methods policy: added isoform expression (DESeq2), isoform usage (DEXSeq + stageR) and read processing (fastp, STAR, Salmon) as allowed. DEXSeq moved from not allowed to allowed (for DUI). Other isoform-usage tools (DRIMSeq, IsoformSwitchAnalyzeR, satuRn, swish) listed under `not_allowed`.
- All `later/` scripts read their options exactly (`opt[["x"]]`). R's `$` partial matching had made `opt$star` return `--star_index`.

## v0.3.0 

- New **splicing module** (`splicing/`): differential alternative splicing from rMATS output tables, built like the main pipeline (run folders, parameters, logs, provenance, run summary, manifest entry under `modules`, tests).
  - S01 checks the tables (columns, statistics present, replicates, group names) and standardises all five event types (1-based coordinates).
  - S02 calls significant events (rMATS FDR, |dPSI| and a read-coverage filter in both groups), writes tables and figures (event counts, dPSI volcano, PSI scatter, per-sample PSI heatmap).
  - S03 tests pathway over-representation among spliced genes with `fgsea::fora` against all genes with tested events (no GSEA: splicing has no gene-level ranking).
  - S04 writes a methods paragraph.
  - `splicing/tests/run_splicing_tests.R`: 16 tests on synthetic rMATS tables with planted events.
- New **`later/` folder**: R versions of the lab's FASTQ / BAM scripts, kept for the Globus upload integration and not used by the website yet.
  - U01 read length (checks many reads, flags variable lengths).
  - U02 Salmon (paired and single-end, checks every exit code, detects strandedness).
  - U03 tximport gene counts plus a sample table for the main pipeline.
  - U04 rMATS for each group against the control, with valid library types; it writes a config for the splicing module.
  - U05 sashimi plots (samtools + ggplot2, windows from the event's own coordinates).
  - `later/tests/run_later_tests.R` runs all of them end to end on a synthetic genome (needs salmon, STAR, samtools, rMATS).
- Fixed from the Python versions: enrichment input no longer uses random fold changes and p-values; sashimi windows come from the event's own coordinates; failures stop with an error instead of exiting 0; the unstranded library type is `fr-unstranded`.
- `R/genesets.R`: gene-set loading moved out of step 06 so both enrichment steps share it (step 06 output unchanged).
- Methods policy: rMATS added as the splicing method; other splicing tools (leafcutter, MAJIQ, SUPPA2, DEXSeq, ...) listed under `not_allowed`.

## v0.2.0 

- Plot options (they change how figures look, never what is computed): `plot_palette` (okabe_ito, set2, viridis, greys), `group_colours` (e.g. `["WT=#000000"]`), `up_colour` / `down_colour` for volcano and MA plots, `volcano_label_genes` (label exactly these genes), `pca_colour_by`, `pca_shape_by` (`none` for no shapes) and `pca_label_samples`. The colours used are recorded in `plots_summary.json` and `exploratory_summary.json`.
- New `methods` section in `manifest/tools.yaml`: the statistical methods of the code bank (`allowed`) and common alternatives agents must not substitute (`not_allowed`, with what to use instead). The website's guardrails read it.
- New parameter types in the manifest: `column` (a sample-table column) and `colour`.
- Test H: plot options change the figures but leave the DE table identical.

## Earlier changes since v0.1.0

- Added `scripts/07_report.R`, listed in the manifest and run by `run_pipeline.R` but missing from v0.1.0. It writes `methods.md` from the run's recorded parameters, summaries and package versions, then renders `templates/Report.Rmd` to `report.html`. A missing pandoc or failed render leaves `methods.md` in place and logs a warning.
- The report header now shows the code-bank commit (passed in by step 07, since `provenance.json` is written after the last step).
- New example dataset `gse60450` (mouse mammary gland, luminal vs basal; GEO GSE60450) in `make_example_data.R`, with `config/examples/gse60450.yaml`.
- Step 01 ignores numeric gene annotation columns written by counting tools (`Length`, `Start`, `End`, ...) instead of failing on them as unknown samples (new check id `annotation_columns`).
- NCBI Entrez Gene IDs are accepted (e.g. GEO's NCBI-generated raw count tables). Human or mouse is chosen by looking the IDs up in org.Hs.eg.db / org.Mm.eg.db.

## v0.1.0

First version of the code bank.

- Steps 01-07: input validation, QC, exploratory analysis (VST, PCA, outlier flags), DESeq2 differential expression with apeglm shrinkage, DE figures, pathway enrichment (fgsea ORA + GSEA on MSigDB or custom GMT gene sets), HTML report with an auto-generated methods paragraph.
- `run_pipeline.R` with run folders, per-step logs, provenance and run summaries; `--based_on` for reruns with changed settings.
- `manifest/tools.yaml` describing every step, parameter and output for the agent.
- Tests on airway and pasilla, including a comparison against a hand-written DESeq2 analysis and planted input errors.
- Developed and tested with R 4.3.3, DESeq2 1.42.0, apeglm 1.27.0, fgsea 1.39.4, msigdbr 26.1.1.
