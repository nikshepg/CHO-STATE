# 03 — Differential Alternative Splicing

Exon-skipping (SE) events compared between each CHO lineage and hamster
ovary tissue. 885 unique genes show significant skipping changes in at least
one lineage; 207 are differentially spliced in all four.

## Files

| File | Description |
| --- | --- |
| `das_summary_per_subset.csv` | DAS event count, DAS gene count, DEG-DAS overlap per lineage |
| `das_full_data_per_lineage.xlsx` | Multi-sheet workbook: per-lineage exon-skipping event tables, common-DAS sheet, DAS-vs-DEG overlap sheet |

## Lineage mapping

| Source label | CHO lineage |
| --- | --- |
| CHO1vsTissue | CHO-S |
| CHO2vsTissue | CHO-K1/S |
| CHO3vsTissue | CHO-K1/DXB11 |
| CHO4vsTissue | DG44 |

## Column definitions — per-lineage event sheets

| Column | Meaning |
| --- | --- |
| `ID` | Event identifier (internal rMATS-style row index) |
| `GeneID` | NCBI gene symbol |
| `chr`, `strand` | Genomic location |
| `exonStart_0base`, `exonEnd` | Coordinates of the cassette exon |
| `upstreamES`, `upstreamEE` | Upstream flanking exon coordinates |
| `downstreamES`, `downstreamEE` | Downstream flanking exon coordinates |
| `IJC_*`, `SJC_*` | Inclusion / Skipping junction counts per sample |
| `IncLevel*` | PSI (Percent Spliced In) per sample / condition |
| `IncLevelDifference` | delta PSI between conditions |
| `PValue`, `FDR` | Statistical significance |

## Methods

* Event type: Skipped exon (SE) — rMATS-style junction count analysis
* Significance threshold: FDR <= 0.05 AND |delta_PSI| >= 0.1
* Reference tissue: Chinese hamster ovary

## Known limitations (also discussed in the thesis)

This analysis covers only skipped-exon events. Other rMATS event classes
(alternative 5'/3' splice sites, intron retention, mutually exclusive exons)
are *not* covered in this work and would extend the DAS gene set.
