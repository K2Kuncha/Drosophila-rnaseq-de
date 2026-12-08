# Differential gene expression in *Drosophila melanogaster* (edgeR vs DESeq2)

**Questions:** Which genes change between early (0-2 h) and late (20-22 h) embryos, and between 5-day adult females and males? Do edgeR and DESeq2 agree?

![Late vs early embryo volcano plot](results/embryo_late_vs_early_volcano.png)

## Data
modENCODE fly developmental RNA-seq counts, as distributed in the [rbioinfcookbook](https://github.com/danmaclean/rbioinfcookbook) package.

## Methods
- Both tools run on the same samples and the same genes (filtered with `filterByExpr`)
- edgeR: TMM normalisation, quasi-likelihood F-test
- DESeq2: Wald test
- Significance: FDR < 0.01

## Results

| Comparison | Samples | Genes tested | edgeR | DESeq2 | Both | Both and at least 2-fold |
|---|---|---|---|---|---|---|
| Late vs early embryo | 5 / 5 | 9,494 | 8,540 | 8,828 | 8,097 | 6,146 |
| Adult male vs female | 6 / 6 | 11,268 | 10,213 | 10,254 | 10,045 | 7,384 |

Fold changes from the two tools were almost identical (Pearson r of at least 0.999).

## Limitations
Most tested genes come out significant. The samples within a stage are likely not independent biological replicates, which would make the variance too small and the p-values too optimistic. Treat the gene counts as exploratory and give more weight to effect sizes.

## Run it
Requires R with Biobase, edgeR, DESeq2 and ggplot2. From this folder:

```bash
Rscript scripts/01_download_data.R
Rscript scripts/02_differential_expression.R
```

Package versions used are in `results/session_info.txt`.

## Background
Developed from graduate bioinformatics coursework (2025), then restructured and revised with AI assistance (Claude).
