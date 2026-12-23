# Statistical methods and the reasons behind them

This file explains each analysis choice in plain language. It is written for wet-lab users who want to understand their results, and as the reference the chat agent uses to answer "why" and "what does this mean" questions.

## Filtering low-count genes

Genes with fewer than `min_count` reads (default 10) in fewer than `min_samples` samples (default: the size of the smaller compared group) are removed before testing. A gene seen in only one or two samples at a handful of reads cannot show a reliable difference, and testing it only adds to the multiple-testing burden. Tying `min_samples` to the group size means a gene expressed in just one group is kept.

## Normalisation

DESeq2 estimates a **size factor** per sample with the median-of-ratios method. It corrects for sequencing depth and for differences in RNA composition, so that counts are comparable between samples. Normalised counts are the raw counts divided by the size factor (`04_differential_expression/normalized_counts.csv`). They are good for plotting a single gene, but the statistical test always works on the raw counts.

## Variance-stabilising transformation (VST)

Raw counts have a variance that grows with the mean, which makes highly expressed genes dominate distances and PCA. The VST puts counts on a log2-like scale where variance is roughly constant. It is used **only for visualisation** (PCA, sample distances, heatmaps), with `blind = TRUE` so the group labels do not influence the quality check.

## PCA and outlier flags

PCA summarises the 500 most variable genes into a few axes. Samples that are similar sit close together. When the groups separate along PC1 or PC2, the treatment effect is one of the largest sources of variation. `exploratory_summary.json` reports how much of PC1 and PC2 each metadata variable explains (R²), which helps spot batch effects.

Two automatic flags are raised, never acted on automatically:

- **clusters_with_other_group**: a sample sits closer to the centre of another group than to its own (the own-group centre is computed without the sample). Possible causes: a swapped label, a failed treatment, or a batch effect stronger than the treatment.
- **far_from_own_group** (6 or more samples only): a sample is unusually far from its own group (robust z > 3.5).

A flagged sample should be checked against lab records before anyone decides to remove it.

## The DESeq2 model

Counts for each gene are modelled with a **negative binomial** distribution, which handles the extra variability of biological replicates better than a Poisson or normal model. The design formula (e.g. `~ batch + condition`) lists what explains the counts; the last term is the comparison of interest and the others are adjusted for. DESeq2 shares information across genes to estimate each gene's variability (dispersion), which makes small experiments more stable. `dispersion_plot.png` shows this fit: black dots (per-gene) should scatter around the red line (trend).

## Testing and p-values

The **Wald test** asks whether the log2 fold change for the comparison differs from zero.

- **pvalue**: the chance of a difference at least this large if the gene were truly unchanged.
- **padj**: the p-value adjusted for testing thousands of genes at once (Benjamini-Hochberg). Keeping genes with padj < 0.05 means about 5% of the genes on the list are expected to be false positives. Use padj, not pvalue, to decide significance.
- **Independent filtering**: DESeq2 automatically leaves very low-count genes out of the multiple-testing correction, which increases power. Those genes get `padj = NA`; the `note` column says so.
- **Cook's distance**: a gene whose result is driven by one extreme sample gets `pvalue = NA` and a note.

## Fold changes and shrinkage

**log2FoldChange** compares the test group with the reference: +1 means twice as high in the test group, −1 means half, 0 means no change. Positive is always "higher in the test group".

Genes with low counts or high variability can show huge but unreliable fold changes. **Shrinkage** (apeglm by default) pulls those noisy estimates towards zero while barely changing well-measured genes. That makes the fold change more trustworthy for ranking, plots, and the fold-change cutoff. The unshrunken value is kept in `log2FoldChange_unshrunken`. P-values are not affected by shrinkage.

## What counts as "significant"

A gene is significant when **padj < 0.05 and |shrunken log2FC| > 1** (at least a 2-fold change). Both cutoffs can be changed; for subtle effects people often use |log2FC| > 0.58 (1.5-fold). A gene that is not significant is not proven unchanged; the experiment may simply lack the power to detect a small change.

## Pathway analysis

Two complementary approaches, both from the fgsea package:

**Over-representation analysis (ORA)** takes the list of significant up-regulated genes (and separately the down-regulated ones) and asks which gene sets contain more of them than expected by chance. The background is every gene that was tested, not the whole genome, which avoids inflated results. `fold_enrichment` is how many times more often than expected the set's genes appear in the list.

**Gene set enrichment analysis (GSEA)** uses every tested gene ranked by the DESeq2 test statistic, so no cutoff is needed. It detects pathways where many genes shift a little in the same direction, which ORA can miss. **NES** (normalised enrichment score) is positive when the set is shifted towards the test group and negative when shifted towards the reference. **Leading-edge genes** are the genes driving the result.

Gene sets come from MSigDB through the msigdbr package: Hallmark (50 well-defined biological states, a good first look), GO biological process, Reactome and KEGG. Mouse analyses use the human MSigDB with ortholog mapping. Gene sets with fewer than 15 or more than 500 tested genes are skipped, and p-values are adjusted per collection.

Enrichment results suggest biology; they do not prove that a pathway is active. Overlapping gene sets (common in GO) often appear together for the same few genes, so check the overlap and leading-edge genes.

## Single-cell RNA-seq (scrna module)

**Cell quality.** Each cell's UMIs, detected genes and share of mitochondrial UMIs are compared with the other cells of the same sample: cells more than 3 median absolute deviations (MADs) below the sample's median for UMIs or genes, above it for genes (possible multiplets) or above it for % mitochondrial (damaged cells) are removed, and fixed limits (500 UMIs, 200 genes, 20% mitochondrial) are never loosened. Per-sample limits follow each sample's own sequencing depth instead of one cut-off for all.

**Doublets.** Two cells captured in one droplet look like a cell expressing both programmes. scDblFinder simulates such doublets from each sample's own cells and scores every cell by its resemblance to them; the expected rate grows with the number of cells loaded (about 1% per 1,000).

**Normalisation and integration.** Counts are scaled to 10,000 per cell and log-transformed for the embedding, clustering and markers. Harmony aligns the samples in PCA space so the same cell type from different samples and groups clusters together; it changes only the embedding, never the counts used for testing.

**Clusters and cell types.** Clusters come from a nearest-neighbour graph of the cells (Louvain). Cell types come from SingleR, which correlates each cell with a reference of purified cell types and keeps a label only when it is clearly better than the next one; a cluster takes the label of most of its cells, or is called "mixed". Labels are only as good as the reference: choose one that contains the tissue's cell types.

**Marker genes** (Wilcoxon test of one cluster against all other cells) describe clusters. They are not a comparison of the groups.

**Composition.** Whether a cell type makes up a different share of the cells between the groups is tested with propeller: the proportions per sample are logit-transformed and compared with a moderated t-test, so samples, not cells, are the replicates.

**Differential expression per cell type (pseudobulk).** Cells from one sample are not independent replicates: they share the sample's biology and handling, and treating them as replicates inflates significance enormously (Squair et al. 2021). For each cell type, the raw counts of its cells are therefore summed per sample, and the samples are compared with exactly the same DESeq2 analysis as the bulk pipeline (same filter, test, shrinkage, thresholds and sign convention). This needs at least 2 samples per group; with paired samples (the same donor in both groups) the donor goes in the design.

## Rare-disease outliers (rare module)

**Why a cohort, not a control group.** A patient is one sample, so there is no group to compare. Instead, each gene, intron and allele of the patient is compared with what is normal for it, learned from a reference cohort of other people's RNA of the same tissue and protocol (other patients with different diseases serve well, as each has a different cause). Outlier methods need about 30 samples at least, and work best with 50 or more.

**Expression outliers (OUTRIDER).** Hidden effects (batch, sex, age, cell composition) make genes co-vary across samples. OUTRIDER learns them with a denoising autoencoder and predicts each gene's count in each sample; the observed count is then tested against a negative binomial around that prediction. P values are adjusted within each sample (BH), because the question is "which genes are unusual in this person". Genes are tested only if expressed (FPKM above 1 in at least 5% of samples: a filter, not a normalisation). Reported: z score, fold change, FDR (Brechtmann et al. 2018).

**Splicing outliers (FRASER 2).** For every intron, the Intron Jaccard Index is the reads that splice that intron over all reads at its donor and acceptor sites, so exon skipping, new splice sites and intron retention all lower or raise it. As in OUTRIDER, an autoencoder learns what is normal for each sample and a beta-binomial test finds introns far from it; p values are combined per gene and adjusted within each sample. An outlier also needs a change of at least 0.1 and at least 5 supporting reads, so tiny changes in deep genes are not reported (Mertes et al. 2021; Scheller et al. 2023).

**Mono-allelic expression.** At a heterozygous SNV, half the reads should carry each allele. Read counts vary more than a binomial would allow, so the test is beta-binomial with over-dispersion estimated from all sites in the cohort. A site is mono-allelic when one allele carries at least 80% of reads at FDR < 0.05. Genes that are mono-allelic in many people (imprinted genes, random X-inactivation in females) are marked and not counted as evidence.

**From signals to candidates.** For each patient, genes are ranked by the number of independent RNA signals (expression, splicing, allele), then genes on the phenotype panel, then genes with a rare variant in or near them in the patient's genome (population allele frequency at most 1%), then by the strongest p value. A signal shared by unaffected family members or many cohort samples is shown, as it is less likely to cause the disease. The list is for review: confirm a candidate with an independent method before acting on it.

## Reproducibility

Every run records the code-bank git commit, R and package versions, all parameters, input file checksums and timings in `provenance.json`. Rerunning from those parameters with the same code and package versions gives identical results (checked by `tests/run_tests.R`). Exact package versions are pinned with `renv.lock` (see the README).

## References

- Brechtmann F, et al. OUTRIDER: a statistical method for detecting aberrantly expressed genes in RNA sequencing data. Am J Hum Genet 2018.
- Mertes C, et al. Detection of aberrant splicing events in RNA-seq data using FRASER. Nat Commun 2021.
- Scheller IF, et al. Improved detection of aberrant splicing with FRASER 2.0 and the intron Jaccard index. Am J Hum Genet 2023.
- Kremer LS, et al. Genetic diagnosis of Mendelian disorders via RNA sequencing. Nat Commun 2017.
- Yépez VA, et al. Detection of aberrant gene expression events in RNA sequencing data (DROP). Nat Protoc 2021.


- Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15:550.
- Zhu A, Ibrahim JG, Love MI (2019). Heavy-tailed prior distributions for sequence count data. *Bioinformatics* 35:2084–2092.
- Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate. *J R Stat Soc B* 57:289–300.
- Korotkevich G, et al. (2021). Fast gene set enrichment analysis. *bioRxiv* 060012.
- Subramanian A, et al. (2005). Gene set enrichment analysis. *PNAS* 102:15545–15550.
- Liberzon A, et al. (2015). The MSigDB hallmark gene set collection. *Cell Systems* 1:417–425.
- Squair JW, et al. (2021). Confronting false discoveries in single-cell differential expression. *Nature Communications* 12:5692.
- Germain P-L, et al. (2021). Doublet identification in single-cell sequencing data using scDblFinder. *F1000Research* 10:979.
- Korsunsky I, et al. (2019). Fast, sensitive and accurate integration of single-cell data with Harmony. *Nature Methods* 16:1289–1296.
- Aran D, et al. (2019). Reference-based analysis of lung single-cell sequencing reveals a transitional profibrotic macrophage. *Nature Immunology* 20:163–172.
- Phipson B, et al. (2022). propeller: testing for differences in cell type proportions in single cell data. *Bioinformatics* 38:4720–4726.
