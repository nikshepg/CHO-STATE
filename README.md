# CHO-STATE

Cross-axis regulatory consensus analysis of CHO cell lines versus Chinese
hamster ovary tissue.

This repository contains the cleaned thesis manuscript, source notebooks,
figure-generation scripts, and compact supplementary tables for a multi-omic
analysis comparing four CHO lineages (CHO-S, CHO-K1/S, CHO-K1/DXB11, DG44)
against wild-type Chinese hamster ovary tissue.

## Repository Layout

| Path | Contents |
| --- | --- |
| `thesis/` | LaTeX thesis source, bibliography, IITM logo, manuscript figures, and compiled PDF |
| `notebooks/` | Source notebooks for variant calling and multi-omic integration |
| `scripts/` | Reproducible scripts for pathway enrichment and canonical figure generation |
| `supplementary_materials/` | Cleaned CSV tables, pathway enrichment outputs, and final figure files |
| `design.md` | Figure design system and plotting conventions |

Large raw/intermediate files (FASTA/GTF/GFF, PAF, VCF, XLSX workbooks, SRA
downloads, and exploratory figures) are intentionally not stored in this git
repo. They belong in the separate data archive accompanying the thesis.

## Headline Results

| Metric | Value |
| --- | ---: |
| Total filtered genomic variants | 2,102,522 |
| Variants in CDS regions | 11,128 |
| Genes with CDS variants | 3,731 |
| Differentially expressed genes | 7,526 |
| Exon-skipping DAS genes | 885 |
| Triple-hit genes (variant + DEG + DAS) | 203 |
| Priority candidates (score >= 9) | 13 |

## Reproducing Figures

Create an environment with the packages in `requirements.txt`, then run:

```bash
python3 scripts/pathway_enrichment.py
python3 scripts/regenerate_figures.py
```

`pathway_enrichment.py` calls the g:Profiler REST API and therefore requires
network access. `regenerate_figures.py` writes synchronized copies to
`supplementary_materials/figures/` and `thesis/figures/`.

## Building The Thesis

From the repository root:

```bash
cd thesis
tectonic thesis.tex
```

The citation style is `unsrtnat`, so numbered references follow first
appearance in the manuscript.

## Main Methods

* Variant calling: CHO-K1 assembly versus CriGri-PICR reference with
  minimap2 v2.28 and `paftools.js`; QUAL >= 40; non-missing ALT.
* Differential expression: expression cutoff 1, replicate proportion
  threshold 0.85, limma with Benjamini-Hochberg correction.
* Differential splicing: skipped-exon events only; FDR <= 0.05 and
  `|delta PSI| >= 0.1`.
* Priority score: `N_DEG_lineages + N_DAS_lineages + 2 * has_CDS_variant`.
