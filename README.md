# CHO-STATE

**Cross-axis regulatory consensus analysis of CHO cell lines versus
Chinese hamster ovary tissue.**

This repository contains the source code (notebooks and scripts) for a
multi-omic integration analysis comparing four CHO cell lineages — CHO-S,
CHO-K1/S, CHO-K1/DXB11, and DG44 — against wild-type Chinese hamster ovary
tissue. The analysis integrates three regulatory layers:

1. **Genomic variants** — CHO-K1 assembly vs CriGri-PICR reference
   (assembly-to-assembly alignment, paftools.js variant calling)
2. **Differential gene expression** — limma-based DEG analysis (Gained /
   Lost / Reduced classification)
3. **Differential alternative splicing** — rMATS-style exon-skipping
   analysis (FDR ≤ 0.05, |ΔPSI| ≥ 0.1)

A cross-axis consensus filter intersects all three layers to produce a
short list of high-confidence genes whose regulatory state has diverged
between CHO cell lines and tissue at multiple independent levels.

## Headline numbers

| Metric | Value |
| --- | --- |
| Total filtered genomic variants | 2,102,522 |
| Variants in CDS regions | 11,128 (0.53%) |
| Differentially expressed genes (any lineage) | 7,526 |
| Differentially spliced genes (any lineage) | 885 |
| Triple-hit genes (Variant + DEG + DAS) | 203 |
| Top-priority candidates (score ≥ 9) | 13 |

## Repository contents

| File | Purpose |
| --- | --- |
| `CHO_K1_variant_calling.ipynb` | Variant calling pipeline: minimap2 alignment, paftools.js variant calling, filtering, annotation |
| `CHO_vs_Tissue_Integration.ipynb` | Three-way integration: harmonises DEG / DAS / variant tables, computes overlaps, produces triple-hit set and priority scores |
| `generate_report.py` | Builds the HTML analysis report |
| `generate_pdf_report.py` | Renders the HTML report to PDF |
| `build_supplementary.py` | Consolidates and cleans all outputs into a `supplementary_materials/` archive |

## Data

Large data files (VCFs, alignments, reference annotations, figures,
reports) are not included in this repository — they are released
separately as a supplementary archive accompanying the thesis. See
`.gitignore` for the file patterns excluded from version control.

## Methods

* **Aligner:** minimap2 v2.28, preset `asm5`
* **Variant caller:** paftools.js (min alignment length 10 kb, min
  confident alignment length 50 kb, min MAPQ 60)
* **Variant filter:** QUAL ≥ 40, non-missing ALT
* **Annotation reference:** NCBI GFF3 (GCF_003668045.1) and Ensembl GTF
  release 105
* **DEG threshold:** expression cutoff = 1, proportion threshold = 0.85,
  limma + Benjamini–Hochberg
* **DAS threshold:** FDR ≤ 0.05 AND |ΔPSI| ≥ 0.1, skipped-exon events only
* **Priority score:** `N_DEG_lineages + N_DAS_lineages + 2 × has_CDS_variant`
  (range 0–10)

## Thesis

This code accompanies the M.Tech thesis at the Indian Institute of
Technology Madras. The thesis manuscript and full data archive are
provided as supplementary materials with the thesis submission.
