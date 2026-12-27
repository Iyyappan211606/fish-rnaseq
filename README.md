# Fish RNA-seq analysis

[![RNA-seq checks](https://github.com/Iyyappan211606/fish-rnaseq/actions/workflows/check.yml/badge.svg)](https://github.com/Iyyappan211606/fish-rnaseq/actions/workflows/check.yml)

**Which genes change expression when fish receive different diets?** Start with a gene count matrix and a sample sheet. [The R script](rnaseq.R) compares each diet with a reference or runs every pairwise contrast. It produces sample diagnostics, differential expression tables and gene set enrichment results.

The example uses **simulated data** from 12 independent tanks. It contains no experimental measurements. The same workflow can be used for other single-factor bulk RNA-seq studies.

## Quick start

Install the core packages once in R.

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("DESeq2", "ggplot2"))
```

From a terminal, run the example.

```bash
git clone https://github.com/Iyyappan211606/fish-rnaseq.git
cd fish-rnaseq
Rscript rnaseq.R --demo
```

Open [the input generator](rnaseq.R) or inspect `demo-results/inputs/`. The demo shuffles sample rows so the analysis must match each tank by ID. It simulates 2,000 genes with four tanks per group and a fixed seed.

| Comparison | Simulated effect | What to check |
| --- | --- | --- |
| dietA vs control | 12-fold higher mean for genes 0001–0060 | Positive log₂ fold changes and enrichment of SignalA in `ora_up.csv` |
| dietB vs control | 12-fold lower mean for genes 0061–0120 | Negative log₂ fold changes and enrichment of SignalB in `ora_down.csv` |

Run `Rscript tests.R` to check the expected signals, sample matching, plot creation and rejection of invalid input. The [automated checks](tests.R) use a temporary directory. Each analysis run needs a fresh output directory to avoid mixing results.

## Use your own counts

Use raw, non-negative integer gene counts. TPM, FPKM and log-transformed values are unsuitable. The two tables below show the file layout only. Use the complete demo files to try the workflow.

**counts.csv**

```csv
gene_id,T01,T02,T03,T04,T05,T06
gene0001,107,93,105,391,455,398
gene0002,290,311,269,64,70,62
```

**samples.csv**

```csv
sample_id,condition
T01,control
T02,control
T03,control
T04,dietA
T05,dietA
T06,dietA
```

- Supply one unique gene ID per row. Sample IDs must match exactly across both files.
- Use condition names that start with a letter and contain only letters and digits.
- Each condition needs at least two independent biological replicates for this script. Plan replication for the study's statistical power. If diet was assigned by tank, account for that design before treating individual fish as replicates.
- The model is `~ condition`. Paired observations, repeated measurements, batch effects and tissue-by-diet interactions require a different design. Analyze a single tissue at a time for the example shown here.

```bash
# Compare every treatment with control
Rscript rnaseq.R counts.csv samples.csv control results

# Run all pairwise comparisons
Rscript rnaseq.R counts.csv samples.csv --all pairwise

# Add over-representation analysis using a custom gene set collection
Rscript rnaseq.R counts.csv samples.csv control results-ora sets.gmt
```

## Read the results

Start with `pca.pdf` to look for unusual samples. Check the sample assignments and size factors in `samples.csv` before reading `summary.csv`. Each comparison has a directory named `numerator_vs_denominator`. A positive log₂ fold change means higher expression in the numerator.

| Output | Contents |
| --- | --- |
| `pca.csv`, `pca.pdf` | Sample coordinates and PCA plot using variance-stabilized counts |
| `summary.csv`, `session.txt` | Counts by comparison, analysis settings and software versions |
| `genes.csv` | DESeq2 statistics for all retained genes, including genes without an adjusted p-value |
| `up.csv`, `down.csv`, `volcano.pdf` | Directional gene lists and an overview of effect size and adjusted significance |
| `ora_up.csv`, `ora_down.csv` | Separate enrichment tests for each direction when eligible terms are present |
| `gsea.csv` | Optional preranked enrichment with normalized scores and leading-edge genes |

### Statistical choices

The workflow keeps genes with at least 10 counts across all samples. DESeq2 fits the raw counts and tests the null hypothesis of zero log₂ fold change. The reporting rule is **BH-adjusted p < 0.01 and absolute log₂ fold change > 2**. The effect threshold is a filter applied after testing. Adjustment is per contrast. Genes without an adjusted p-value are marked `unavailable`.

### GO, KEGG and other gene sets

Supply a tab-separated GMT file with one unique term ID, a description and member gene IDs per line. Use the same ID system as the count matrix and record the annotation source and version. The script accepts species-specific annotations, including those for non-model fish.

The over-representation test uses a one-sided hypergeometric probability. The background contains annotated genes with a finite adjusted p-value for that contrast. Terms with 10–500 eligible genes are tested, including terms with zero hits. The script adjusts p-values using Benjamini–Hochberg separately for each direction and comparison.

For optional GSEA, install `BiocManager::install("fgsea")` in R and run the following command.

```bash
Rscript rnaseq.R counts.csv samples.csv control results-gsea sets.gmt --gsea
```

This ranks genes by the signed Wald statistic, retaining finite statistics with finite raw p-values. The automated demo covers DESeq2 and over-representation analysis. The optional GSEA extension requires a separate run.

## Methods and software

- [Love, Huber & Anders (2014), DESeq2](https://doi.org/10.1186/s13059-014-0550-8)
- [DESeq2 documentation](https://bioconductor.org/packages/DESeq2/)
- [fgsea documentation](https://bioconductor.org/packages/fgsea/)
