# 05 — Reference Annotations

The reference annotation files used for variant annotation are excluded from
this git repository because they are large public resources. They are retained
in the external thesis data archive.

Required files for a full raw-data rerun:

| File | Source |
| --- | --- |
| `CriGri-PICR_ensembl_v105.gtf.gz` | Ensembl release 105 |
| `CriGri-PICR_ncbi.gff.gz` | NCBI RefSeq GCF_003668045.1 |
| `CriGri-PICR_assembly_report.txt` | NCBI assembly report for CriGri-PICR |

The variant annotation step used the NCBI GFF3 with interval-tree
intersection against gene, exon, and CDS records.
