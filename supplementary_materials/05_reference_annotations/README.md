# 05 — Reference Annotations

Annotation files for the Chinese hamster (Cricetulus griseus) PICR reference
assembly, used for variant annotation and gene-level integration.

## Files

| File | Description |
| --- | --- |
| `CriGri-PICR_ensembl_v105.gtf.gz` | Ensembl release 105 GTF annotation for CriGri-PICR (gzipped) |
| `CriGri-PICR_ncbi.gff.gz` | NCBI RefSeq GFF3 annotation for CriGri-PICR, GCF_003668045.1 (gzipped) |
| `CriGri-PICR_assembly_report.txt` | NCBI assembly report listing scaffolds, lengths, accessions |

## Provenance

* **Reference assembly:** Chinese hamster reference genome CriGri-PICR
  (Rupp et al. 2018, *Biotechnol Bioeng* 115: 2087-2100)
* **Ensembl annotation:** release 105, downloaded from ftp.ensembl.org
* **NCBI annotation:** GCF_003668045.1, downloaded from NCBI Genome

Both annotations are publicly available; they are included here so the
analysis can be reproduced without external downloads.

## Usage notes

* The variant calling pipeline (folder 01) uses the **NCBI GFF3** for
  variant annotation (interval-tree intersection with CDS / exon / gene
  records).
* Gene-symbol harmonisation in the integration pipeline (folder 04) maps
  isoform-suffixed symbols (e.g. `Sptan1_1`) back to base gene symbols
  before three-way intersection.

## Decompression

```
gunzip -k CriGri-PICR_ensembl_v105.gtf.gz
gunzip -k CriGri-PICR_ncbi.gff.gz
```

(The `-k` flag keeps the compressed copy.)
