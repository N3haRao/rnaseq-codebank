# rare/: rare-disease RNA analysis (Tier 1)

Which gene, splice junction or allele is abnormal in a patient? The module compares each **proband** with a
**reference cohort** of RNA samples of the same tissue and protocol, then puts everything it finds for one
person in a single ranked list of candidate genes, next to the rare variants of that person's genome near each
gene. It is Tier 1 of the lab's rare-disease plan (the core analyses both planning documents agree on):
expression outliers, splicing outliers, mono-allelic expression, and the "RNA-first, cis" look at the DNA.

```
sample sheet ─R01 check─┬─R02 QC + identity (sex, PCA, DNA-RNA match)
counts, GTF             ├─R03 expression outliers (OUTRIDER)
junctions / BAMs        ├─R04 splicing outliers (FRASER 2)            ─R06 ranked candidates ─R07 report
allele counts, VCFs     └─R05 mono-allelic expression                   per proband (+ variants)
```

## Inputs

| Input | What | Needed for |
|---|---|---|
| `sample_sheet` | one row per RNA sample: `sample_id`, `role` (proband, affected, parent, sibling, control), optional `family_id`, `sex`, `batch`, `bam`, `allele_counts`, `vcf`, `hpo_terms`. Every sample is part of the reference cohort; probands and affected relatives are reported. | always |
| `counts_file` | gene counts, genes x samples (the main pipeline's format) | R03 |
| `gtf_file` | GTF of the same genome | gene lengths (FPKM filter), names, positions (variants near a gene, junction-to-gene) |
| `junction_counts_file` + `site_counts_file` | FRASER / DROP raw counts (split reads per intron; non-split reads at splice sites). Junctions only also works (intron retention is then not measured). Or a `bam` column for every sample: R04 counts the reads itself. | R04 |
| `allele_counts` (column) | per sample, GATK ASEReadCounter output at heterozygous SNVs | R05, DNA-RNA identity |
| `vcf` (column) | the proband's (or anyone's) VCF, ideally annotated with gnomAD frequencies | R06 variants, R05 SNV list |
| `candidate_genes` / `candidate_genes_file` | genes from the phenotype (a panel) | marked and always listed |

**Cohort size.** Outliers are learned from the cohort, so it matters: at least `min_cohort` (30) samples per
analysis, ideally 50 or more, all the same tissue and protocol. Public samples (e.g. GTEx fibroblasts or
blood) can fill a cohort if they are processed the same way. Below 30, R03 / R04 are skipped with a warning.

## Run

```bash
$COPILOT_HOME/envs/rare/bin/Rscript rare/scripts/run_rare.R --config rare.yaml
```
```yaml
# rare.yaml (paths relative to this file)
sample_sheet: samples.tsv
counts_file: counts.csv
gtf_file: gencode.v44.annotation.gtf.gz
junction_counts_file: fraser/raw_junction_counts.tsv.gz
site_counts_file: fraser/raw_site_counts.tsv.gz
candidate_genes: [TIMMDC1, NDUFS4, ...]
run_name: family_17
```
Install once per server: `rare/install/install_rare.sh` (R, OUTRIDER, FRASER; open source).

## Steps and outputs

| Step | Does | Main outputs |
|---|---|---|
| R01 | Checks the sheet, roles, files, counts (raw integers), cohort sizes; decides which analyses run | `validation_report.json`, `resolved_params.yaml` |
| R02 | Library sizes; sex from XIST against Y genes vs the sheet; cohort PCA with probands marked; DNA-RNA identity (share of heterozygous DNA SNVs where the RNA shows both alleles) | `qc_samples.csv`, `figures/` |
| R03 | OUTRIDER on expressed genes; outliers at sample-wise FDR < 0.05 | `outliers.csv`, `<proband>/expression.csv`, volcano and rank plots |
| R04 | FRASER 2 Intron Jaccard Index; gene-level FDR < 0.1, change >= 0.1, >= 5 reads | `outliers.csv`, `<proband>/splicing.csv`, volcano plots |
| R05 | Allelic ratios at heterozygous SNVs; beta-binomial test; one allele >= 80% at FDR < 0.05; genes mono-allelic in >= 10% of the cohort marked (imprinting, X-inactivation) | `mae_results.csv`, `<proband>/mae.csv`, allele plots |
| R06 | Per proband: every gene with an RNA signal or in the panel; rare variants within 100 kb; same signal in family or cohort; ranked (number of independent signals, panel, rare variant, p) | `<proband>/candidates.csv`, `candidates_summary.json` |
| R07 | Readable report per proband and methods text | `report.md`, `methods.md` |

## Tests

`Rscript rare/tests/run_rare_tests.R` (about 4 minutes) builds test data with planted answers
(`rare/tests/make_test_data.R`) from the packages' real example data: the Kremer et al. 2017 fibroblast cohort (119 samples) with two planted expression outliers;
FRASER's example junction counts of 12 of these patients, three with known TIMMDC1 and MCOLN1 splicing
defects; synthetic allele counts with planted mono-allelic expression; and a VCF with one rare and one common
variant in the planted gene. It checks that the planted gene is the first candidate with both signals and
only the rare variant, that MCOLN1 is called and TIMMDC1 ranks first, that a gene mono-allelic in half the
cohort is marked and ranked down, reruns, and bad inputs. It also runs the example (below) and checks its findings.

## The example (real patients, nothing planted)

`Rscript rare/scripts/make_example_data.R --out example_rare` writes the website's example: split-read and
splice-site counts of 12 individuals from Kremer et al. 2017 (*Nat Commun* 8:15824), the subset shipped with the
FRASER package (around TIMMDC1 and MCOLN1, hg19), with the real genes of those regions. Two of them are the example's
patients: sample1 (diagnosed with a TIMMDC1 splice defect in the study) and sample3 (MCOLN1); the other ten are the
reference cohort. The analysis is not told the diagnoses. MCOLN1 comes out as a significant splicing outlier in
sample3; TIMMDC1 is sample1's strongest signal but not significant with so small a cohort (50 or more people are
recommended). These public data have only splicing for the same people, so the example has no expression,
one-copy expression or variants (the tests cover those).

## What comes next (Tier 2, from the plan)

Isoform usage and APA outliers, TSS / 5' UTR changes, aberrant-transcript load indices (e.g. minor-intron
retention pointing to RNU4ATAC), haplotype-resolved allelic analyses, RNA variant calling and editing,
single-cell cell-type-resolved outliers, and trio-aware inheritance checks.
