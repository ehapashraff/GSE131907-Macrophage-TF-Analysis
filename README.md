# Macrophage transcription factor activity in lung adenocarcinoma

Ehap Ashraf Ahmed Awad

This R project reanalyzes public single-cell RNA-seq data from [GSE131907](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131907) to compare inferred transcription factor activity between primary lung adenocarcinoma and matched normal lung. It compares pooled macrophages with monocyte-derived macrophages (mo-Mac) to assess how much of the pooled signal persists within one subtype.

## Results

![Inferred transcription factor activity in pooled and monocyte-derived macrophages](matched-patient-tf-activity.svg)

**Same seven patient pairs.** RELA and NFKB1 had lower inferred activity scores in monocyte-derived macrophages than in pooled macrophages. Differences in cell counts and target-gene coverage can affect the scores.

![Sensitivity of inferred transcription factor activity to the minimum number of mo-Mac cells per sample](mo-mac-threshold-sensitivity.svg)

**Cell-count sensitivity.** FOXO3 and BMAL1 remained negative and IRF9 remained positive at both thresholds (BH FDR < 0.05). STAT1 remained positive but crossed above the FDR cutoff at the stricter threshold. The six pairs are a subset of the original seven.

## Analysis

The script uses published cell annotations, aggregates raw counts by patient and tissue, and runs paired differential expression with DESeq2. It estimates transcription factor activity using decoupleR's univariate linear model and the CollecTRI regulon network. The pooled analysis uses 10 patient pairs. The mo-Mac analysis uses seven pairs at the 30-cell threshold and six at the 50-cell threshold. It also compares pooled and mo-Mac results using the same seven patients.

Pooled macrophages showed positive inferred RELA and NFKB1 activity. These signals were weaker within mo-Mac, while negative inferred FOXO3 and BMAL1 activity persisted across both mo-Mac thresholds. These scores are based on target-gene expression.

## Run the analysis

Install R and the packages Matrix, BPCells, Seurat v5, DESeq2, decoupleR, and ggplot2. From the GEO record, download these files into the repository root:

- `GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz`
- `GSE131907_Lung_Cancer_cell_annotation.txt.gz`
- `GSE131907_series_matrix.txt.gz`

From the repository root, run:

```sh
Rscript GSE131907_macrophage_analysis.R
```

The script downloads the [CollecTRI snapshot](https://zenodo.org/records/8192729) if it is missing. The first run needs substantial memory and disk space to convert the raw matrix to BPCells format. Tables and figures are written to `results/`.

## Source study

Kim et al. (2020), [Single-cell RNA sequencing demonstrates the molecular and cellular reprogramming of metastatic lung adenocarcinoma](https://doi.org/10.1038/s41467-020-16164-1).
