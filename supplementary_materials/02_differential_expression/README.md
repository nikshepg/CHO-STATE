# 02 — Differential Gene Expression

Gene expression compared between each of four CHO cell lineages and Chinese
hamster ovary tissue. Genes are classified as Gained, Lost, or Reduced
relative to tissue.

## Files

| File | Description |
| --- | --- |
| `deg_summary_per_subset.csv` | Counts of Gained / Lost / Reduced / Total DEG per lineage |
| `common_gained_genes_all_4_subsets.csv` | 4 genes gained in all four CHO lineages |
| `common_lost_genes_all_4_subsets.csv` | 464 genes lost in all four CHO lineages |
| `common_reduced_genes_all_4_subsets.csv` | 3,077 genes reduced in all four CHO lineages |
| `unique_gained_genes.csv` | Genes gained uniquely in only one lineage |
| `unique_lost_genes.csv` | Genes lost uniquely in only one lineage |
| `unique_reduced_genes.csv` | Genes reduced uniquely in only one lineage |
| `deg_full_data_per_lineage.xlsx` | Multi-sheet workbook: per-lineage Gained / Lost / Reduced tables with logFC, p-values, expression means |
| `rnaseq_samples_cho.csv` | Cleaned CHO RNA-seq sample metadata (SRA accessions, study, cell line, producer status, media, library prep) |
| `rnaseq_samples_tissue.csv` | Cleaned hamster tissue RNA-seq sample metadata (SRA accessions, study, tissue type, library prep) |

## Lineage mapping

| Numeric subset | CHO lineage |
| --- | --- |
| Subset 1 | CHO-S |
| Subset 2 | CHO-K1/S |
| Subset 3 | CHO-K1/DXB11 |
| Subset 4 | DG44 |

## DEG categories

* **Gained** — gene is expressed in the CHO lineage but not in tissue.
* **Lost** — gene is expressed in tissue but not in the CHO lineage.
* **Reduced** — gene is expressed in both but at significantly lower levels
  in the CHO lineage.

## Column definitions — per-lineage DEG sheets

| Column | Meaning |
| --- | --- |
| `Gene` | Gene symbol (NCBI annotation, with isoform suffix where applicable) |
| `CHO` | Expression status in CHO (Expressed / Non-expressed / Indeterminate) |
| `Tissue` | Expression status in hamster ovary tissue |
| `CHO_mean` | Mean expression value in CHO replicates |
| `Tissue_mean` | Mean expression value in tissue replicates |
| `logFC` | log2 fold change, CHO vs tissue |
| `AveExpr` | Average expression across CHO and tissue |
| `P.Value` | Raw p-value from limma test |

## Methods

* Expression cutoff: 1 (gene considered expressed if mean expression > 1)
* Proportion threshold: 0.85 of replicates must agree on expressed status
* Statistical test for Reduced category: limma with Benjamini-Hochberg FDR
  correction
* Reference tissue: Chinese hamster (Cricetulus griseus) ovary
