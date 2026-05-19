# 03 — Differential Alternative Splicing

Exon-skipping (SE) events compared between each CHO lineage and hamster
ovary tissue. 885 unique genes show significant skipping changes in at least
one lineage; 207 are differentially spliced in all four.

## Files

| File | Description |
| --- | --- |
| `das_summary_per_subset.csv` | DAS event count, DAS gene count, DEG-DAS overlap per lineage |
| `splicing_direction_per_subset.csv` | Significant skipped-exon events split by exon exclusion versus inclusion in CHO |

## Lineage mapping

| Source label | CHO lineage |
| --- | --- |
| CHO1vsTissue | CHO-S |
| CHO2vsTissue | CHO-K1/S |
| CHO3vsTissue | CHO-K1/DXB11 |
| CHO4vsTissue | DG44 |

## Methods

* Event type: Skipped exon (SE) — rMATS-style junction count analysis
* Significance threshold: FDR <= 0.05 AND |delta_PSI| >= 0.1
* Reference tissue: Chinese hamster ovary

## Known limitations (also discussed in the thesis)

This analysis covers only skipped-exon events. Other rMATS event classes
(alternative 5'/3' splice sites, intron retention, mutually exclusive exons)
are *not* covered in this work and would extend the DAS gene set.
