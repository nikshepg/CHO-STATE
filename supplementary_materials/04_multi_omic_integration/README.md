# 04 — Multi-omic Integration

Three-way integration of genomic variants, differential expression, and
alternative splicing. 203 genes are altered at all three regulatory layers
("triple-hit"); 13 of these reach the priority cut-off (score >= 9).

## Files

| File | Description |
| --- | --- |
| `integration_summary_statistics.csv` | Top-line counts across all three regulatory layers and their pairwise overlaps |
| `gene_counts_by_layer_combination.csv` | Number of genes by which subset of {Variant, DEG, DAS} they hit |
| `multi_omic_gene_table.csv` | All 4,072 genes hit in >= 2 omic layers (per-gene flags) |
| `triple_hit_genes_203_scored.csv` | All 203 triple-hit genes with priority scores |
| `top_13_priority_genes.csv` | Subset of triple-hits with priority score >= 9 (the 13 priority candidates) |
| `functional_categorization_203_triple_hits.csv` | Manual curation of the 203 into functional categories |
| `fisher_test_cds_variant_in_DEG.csv` | Fisher's exact test result for CDS-variant enrichment in DEG genes (OR = 0.530, p = 6.6e-62) |
| `pathway_enrichment_203_triple_hits.csv` | g:Profiler enrichment for the 203 triple-hit genes |
| `pathway_enrichment_13_priority_genes.csv` | g:Profiler enrichment for the 13 priority genes |
| `h3k9_silencing_gene_set.csv` | Curated H3K9 silencing gene set used for the focused test |
| `h3k9_silencing_hypergeom.csv` | Focused hypergeometric test for H3K9 silencing overlap |
| `pathway_enrichment_summary.md` | Markdown summary of pathway enrichment outputs |

## Column definitions — `triple_hit_genes_203_scored.csv`

| Column | Meaning |
| --- | --- |
| `Gene` | Gene symbol |
| `Biotype` | All 203 are protein_coding |
| `Total_variants` | Number of variants in this gene |
| `CDS_variants` | Number of variants in coding sequence |
| `DEG_subset_IDs` | Comma-separated lineage IDs where this gene is DEG (1=CHO-S, 2=CHO-K1/S, 3=CHO-K1/DXB11, 4=DG44) |
| `DEG_category` | DEG classification: reduced (and/or lost) |
| `DAS_subset_IDs` | Lineage IDs where this gene is DAS |
| `N_DEG_lineages` | Number of lineages in which the gene is DEG (1-4) |
| `N_DAS_lineages` | Number of lineages in which the gene is DAS (1-4) |
| `Priority_score` | N_DEG_lineages + N_DAS_lineages + 2 * has_CDS_variant (range 0-10) |

## Functional categorization

| Category | Gene count |
| --- | --- |
| Cytoskeleton / Cell adhesion | 29 |
| Chromatin / Transcription | 22 |
| Membrane trafficking | 15 |
| Autophagy / Protein QC | 10 |
| Rho/Ras signalling | 9 |
| Glycosylation | 3 |
| Other / Unclassified | 115 |
| **Total** | **203** |

## Fisher's exact test (CDS variant enrichment in DEG genes)

| Cell | Count |
| --- | --- |
| DEG genes with CDS variant | 1,481 |
| DEG genes without CDS variant | 6,045 |
| Non-DEG genes with CDS variant | 2,250 |
| Non-DEG genes without CDS variant | 4,865 |
| **Odds ratio** | **0.530** |
| **Fisher exact p-value** | **6.64e-62** |

CDS variants are significantly *depleted* in DEG genes. This is the
layer-independence caveat discussed in the thesis: the three regulatory
layers are not fully independent, and the triple-hit set should be
interpreted as anti-correlation residuals rather than as a pure
convergence signal.

## Priority score and the top 13 candidates

* `Sptan1`, `Tns1`, `Dennd1a`, `Mprip` — score 10 (cytoskeleton-adhesion module)
* `Tnrc18`, `Mroh1`, `Znf644`, `Ubox5`, `March8`, `Stx18`, `Zdhhc1`, `Sec16a`, `Srcap` — score 9

These form three functionally coherent groups:
* H3K9 chromatin silencing axis: `Tnrc18`, `Znf644`, `Srcap`
* Cytoskeleton-adhesion-contractility: `Sptan1`, `Tns1`, `Mprip`
* Secretory pathway: `Sec16a`, `Stx18`, `Dennd1a`
