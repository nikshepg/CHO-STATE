# 08 — Code

All notebooks and scripts used to produce the outputs in folders 01-07.

## Files

| File | Description |
| --- | --- |
| `01_variant_calling.ipynb` | Variant calling pipeline: minimap2 alignment, paftools.js variant calling, filtering, annotation against NCBI GFF3 |
| `02_multi_omic_integration.ipynb` | Three-way integration: harmonises DEG / DAS / variant tables, computes overlaps, generates triple-hit set and priority scores |
| `02_multi_omic_integration_executed.ipynb` | The same notebook with all outputs/figures inline, as run for the final report |
| `03_generate_html_report.py` | Builds the HTML report in folder 07 from the integration outputs |
| `04_generate_pdf_report.py` | Renders the HTML report to PDF |
| `05_build_supplementary_materials.py` | Script that constructed this supplementary archive — cleans column names, harmonises lineage labels, produces the tidy CSVs and XLSX workbooks in folders 01-04 |

## Dependencies

Python packages used:

* `pandas` (data wrangling)
* `numpy` (numerical operations)
* `scipy` (Fisher's exact test, hypergeometric)
* `openpyxl` (Excel I/O)
* `matplotlib`, `seaborn`, `matplotlib_venn` (figures)
* `upsetplot` (UpSet diagrams)

External tools:

* `minimap2` v2.28
* `paftools.js` (bundled with minimap2)
* `samtools`, `bcftools` (for VCF handling, where applicable)

## Reproducibility entry points

* To reproduce variant calls: run `01_variant_calling.ipynb` against the
  CHO-K1 assembly (CriGri_1.0) and the reference annotations in folder 05.
* To reproduce the integration: run `02_multi_omic_integration.ipynb`
  against the DEG / DAS / variant input tables in folders 01-03.
* To regenerate the report: run `03_generate_html_report.py` followed by
  `04_generate_pdf_report.py`.
* To rebuild this supplementary archive: run
  `05_build_supplementary_materials.py`.
