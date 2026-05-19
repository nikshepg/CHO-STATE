# 01 — Genomic Variants

CHO-K1 assembly (CriGri_1.0) compared against the wild-type Chinese hamster
reference (CriGri-PICR). 2,102,522 filtered variants were identified.

## Files

| File | Description |
| --- | --- |
| `variant_summary_statistics.csv` | Counts and percentages by variant class and genomic location |
| `gene_variant_counts.csv` | Per-gene variant counts (10,744 genes) with SNP / Insertion / Deletion / CDS / exonic / total / variants-per-kb columns |
| `top30_genes_by_variant_count.csv` | Top 30 genes ranked by raw total variant count |
| `top25_genes_by_variant_density.csv` | Top 25 genes ranked by variants per kb (gene length >= 1 kb only) |
| `cho_k1_vs_picr_filtered_variants.vcf.gz` | Filtered VCF (QUAL >= 40, non-missing ALT), all scaffolds concatenated |
| `cho_k1_vs_picr_assembly_alignment.paf.gz` | Sorted minimap2 PAF alignment (asm5 preset) |
| `per_scaffold_vcf/` | 51 per-scaffold VCF files (one per CriGri-PICR scaffold with detected variants) |

## Column definitions — `gene_variant_counts.csv`

| Column | Meaning |
| --- | --- |
| `Gene` | Gene symbol from CriGri-PICR NCBI annotation |
| `SNP_count` | Number of single-nucleotide polymorphisms in this gene's coordinates |
| `Insertion_count` | Number of insertion variants |
| `Deletion_count` | Number of deletion variants |
| `Total_variants` | Sum of SNPs + insertions + deletions |
| `CDS_variants` | Number of variants falling within annotated coding sequence |
| `Exonic_variants` | Number of variants in any exon (CDS + UTR) |
| `Biotype` | Ensembl biotype (protein_coding, lncRNA, etc.) |
| `Gene_length_bp` | Gene length in base pairs |
| `Variants_per_kb` | Total_variants / Gene_length_bp * 1000 |

## Methods

* Aligner: minimap2 v2.28, preset `asm5`, `--cs` flag
* Variant caller: `paftools.js` with minimum alignment length 10 kb, minimum
  confident alignment length 50 kb, minimum mapping quality 60
* Filter: QUAL >= 40 and non-missing ALT alleles
* Annotation: interval-tree intersection against
  NCBI GFF3 GCF_003668045.1 (provided in folder `05_reference_annotations/`)
