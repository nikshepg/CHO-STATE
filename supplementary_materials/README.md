# Supplementary Materials

**Thesis:** Multi-omic regulatory consensus analysis of CHO cell lines versus Chinese hamster ovary tissue
**Author:** Nikshep Grampurohit
**Affiliation:** Indian Institute of Technology Madras
**Generated:** 2026-05-15

---

## Overview

This archive contains all data, results, figures, source code, and reports
underlying the thesis. The analysis integrates three regulatory layers
(genomic variants, differential gene expression, alternative splicing)
between four CHO cell lineages (CHO-S, CHO-K1/S, CHO-K1/DXB11, DG44) and
wild-type Chinese hamster ovary tissue.

## Top-level files

| File | Contents |
| --- | --- |
| `README.md` | This file |
| `master_summary_statistics.csv` | Single-table overview of every headline number from all four analysis stages (variants, DEG, DAS, integration) |

## Directory layout

| Folder | Contents |
| --- | --- |
| `01_genomic_variants/` | CHO-K1 vs wild-type hamster variant calls, per-gene variant counts, summary tables |
| `02_differential_expression/` | Per-lineage DEG tables, common and unique gained/lost/reduced gene lists, RNA-seq sample metadata |
| `03_alternative_splicing/` | Per-lineage skipped-exon DAS results, common DAS genes, DEG-DAS overlap |
| `04_multi_omic_integration/` | Three-way integration outputs: 203 triple-hit genes, 13 priority candidates, Fisher's test, functional categorization |
| `05_reference_annotations/` | Reference genome annotations (Ensembl GTF, NCBI GFF) and assembly report for CriGri-PICR |
| `06_figures/` | All figure panels (PNG) referenced in the manuscript and HTML report |
| `07_reports/` | Final HTML and PDF reports, manuscript draft |
| `08_code/` | Notebooks and scripts used to produce all outputs |

## Lineage naming

The raw analysis files used numeric subset IDs. The mapping used throughout
the cleaned tables is:

| Numeric ID | CHO lineage |
| --- | --- |
| Subset 1 / CHO1 | CHO-S |
| Subset 2 / CHO2 | CHO-K1/S |
| Subset 3 / CHO3 | CHO-K1/DXB11 |
| Subset 4 / CHO4 | DG44 |

## Headline numbers

| Metric | Value |
| --- | --- |
| Total filtered genomic variants (CHO-K1 vs hamster) | 2,102,522 |
| Variants in CDS regions | 11,128 (0.53%) |
| Genes with at least one variant | 10,744 |
| Differentially expressed genes (any of 4 lineages) | 7,526 |
| Differentially alternatively spliced genes (any of 4 lineages) | 885 |
| Triple-hit genes (Variant + DEG + DAS) | 203 |
| Top-priority candidates (priority score >= 9) | 13 |

## Methods summary

* **Variant calling.** CHO-K1 assembly (CriGri_1.0) aligned to the wild-type
  hamster reference (CriGri-PICR) with minimap2 v2.28 (asm5 preset, --cs flag).
  Variants called with paftools.js (min alignment length 10 kb, min confident
  alignment 50 kb, min mapping quality 60). Filtered to QUAL >= 40 with
  non-missing ALT alleles. Annotated against the NCBI GFF3 annotation
  (GCF_003668045.1) using interval trees.
* **Differential gene expression.** Expression compared between each of four
  CHO subsets and hamster ovary tissue using an expression cutoff of 1 with a
  proportion threshold of 0.85. Genes classified as Gained, Lost, or Reduced.
  Statistical testing for the Reduced category used limma with
  Benjamini-Hochberg correction.
* **Differential alternative splicing.** Exon-skipping events were quantified
  between each CHO subset and tissue using rMATS-style junction count
  analysis. Significance threshold: FDR <= 0.05 and |delta_PSI| >= 0.1.
* **Three-way integration.** Performed at the gene-symbol level after
  normalisation of isoform suffixes. Priority score per gene:
  `N_DEG_lineages + N_DAS_lineages + 2 * has_CDS_variant`, range 0-10.

## How to reproduce

1. The reference annotations in `05_reference_annotations/` (gzipped GTF/GFF)
   plus the input RNA-seq accessions listed in
   `02_differential_expression/rnaseq_sample_metadata_raw.csv` are sufficient
   to re-run from raw data.
2. Variant calls and PAF alignment are provided in `01_genomic_variants/` as
   gzipped files for direct use.
3. The analysis notebooks in `08_code/` produce the integration tables in
   `04_multi_omic_integration/`. The reports in `07_reports/` are produced by
   the `03_generate_html_report.py` and `04_generate_pdf_report.py` scripts.

## Caveats acknowledged in this work

* The variant layer captures only fixed lineage differences in CHO-K1; other
  CHO sublineages may carry additional variants not represented here.
* Variants are classified by genomic location, not by predicted functional
  consequence; VEP-style annotation is a natural next step.
* The splicing analysis is restricted to exon-skipping events; other event
  classes (alternative 5'/3' splice sites, intron retention, mutually
  exclusive exons) are not covered.
* Fisher's exact test (folder 04) shows that CDS variants are *depleted* in
  DEG genes (OR = 0.53, p = 6.6e-62). This is discussed in the thesis as a
  layer-independence caveat that informs interpretation of the 203 triple-hit
  set.

## File-format conventions

* All tabular data are provided as both CSV and (where multi-sheet) as
  Excel `.xlsx` files. Excel files include a `README` sheet describing each
  data sheet.
* Large alignment / variant files are gzip-compressed.
* All figures are 300 dpi PNGs.
