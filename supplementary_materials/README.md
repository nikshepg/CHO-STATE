# Supplementary Materials

Cleaned supplementary outputs for the CHO-STATE thesis.

This directory contains compact, git-suitable tables and canonical figures.
Large raw or intermediate files are excluded from this repository and should be
kept in the separate thesis data archive.

## Contents

| Path | Contents |
| --- | --- |
| `master_summary_statistics.csv` | Single-table overview of headline counts |
| `01_genomic_variants/` | Variant summary tables and per-gene variant counts |
| `02_differential_expression/` | DEG summaries, common/unique DEG lists, RNA-seq sample metadata |
| `03_alternative_splicing/` | Exon-skipping DAS summary counts |
| `04_multi_omic_integration/` | Integration tables, priority candidates, Fisher test, pathway enrichment |
| `05_reference_annotations/` | README describing external reference annotation files |
| `figures/` | Final manuscript figures as PNG and PDF |

## Lineage Naming

| Numeric ID | CHO lineage |
| --- | --- |
| Subset 1 / CHO1 | CHO-S |
| Subset 2 / CHO2 | CHO-K1/S |
| Subset 3 / CHO3 | CHO-K1/DXB11 |
| Subset 4 / CHO4 | DG44 |

## Caveats

* The variant layer captures fixed CHO-K1 differences only.
* Variant calls are classified by genomic location, not predicted impact.
* The splicing layer covers skipped-exon events only.
* CDS variants are depleted in DEG genes (Fisher OR = 0.53, p = 6.6e-62);
  the thesis interprets the 203 triple-hit genes as an anti-correlation
  residual rather than as a naive independence signal.
