"""
Consolidate and clean all analysis outputs into supplementary_materials/ for thesis submission.
Subset name mapping: Subset1=CHO-S, Subset2=CHO-K1/S, Subset3=CHO-K1/DXB11, Subset4=DG44.
"""
import pandas as pd
import numpy as np
from pathlib import Path

ROOT = Path('/Users/shivtayal/Documents/CHovsTissue')
SUPP = ROOT / 'supplementary_materials'


def build_genomic_variants():
    out = SUPP / '01_genomic_variants'

    summary = pd.DataFrame([
        ('Total filtered variants', 2102522),
        ('SNPs', 1557232),
        ('Insertions', 245728),
        ('Deletions', 299562),
        ('Variants in gene body', 784502),
        ('Variants in CDS', 11128),
        ('Variants in exons (CDS+UTR)', 31290),
        ('Genes with at least one variant', 10744),
        ('Genes with CDS variants', 3731),
        ('Protein-coding genes with variants', 9177),
    ], columns=['Metric', 'Count'])
    summary['Percent_of_total_variants'] = (summary['Count'] / 2102522 * 100).round(3)
    summary.loc[summary.index >= 7, 'Percent_of_total_variants'] = np.nan
    summary.to_csv(out / 'variant_summary_statistics.csv', index=False)

    gvc = pd.read_csv(ROOT / 'results' / 'gene_variant_counts_full.csv')
    gvc = gvc.rename(columns={
        'gene': 'Gene', 'snp': 'SNP_count', 'ins': 'Insertion_count',
        'del': 'Deletion_count', 'total': 'Total_variants', 'cds': 'CDS_variants',
        'exonic': 'Exonic_variants', 'biotype': 'Biotype',
        'gene_length': 'Gene_length_bp', 'variants_per_kb': 'Variants_per_kb',
    })
    gvc = gvc.sort_values('Total_variants', ascending=False).reset_index(drop=True)
    gvc.to_csv(out / 'gene_variant_counts.csv', index=False)
    gvc.head(30).to_csv(out / 'top30_genes_by_variant_count.csv', index=False)
    dens = gvc[gvc['Gene_length_bp'] >= 1000].sort_values(
        'Variants_per_kb', ascending=False).head(25)
    dens.to_csv(out / 'top25_genes_by_variant_density.csv', index=False)
    print(f"[01] Wrote variant summary + gene counts ({len(gvc)} genes)")


def build_deg():
    out = SUPP / '02_differential_expression'
    src = ROOT / 'CHO_G_L_R subsets.xlsx'

    per_subset = pd.DataFrame([
        ('CHO-S',         12, 1957, 5081, 5872),
        ('CHO-K1/S',      19, 1357, 4167, 4795),
        ('CHO-K1/DXB11',  58, 1418, 5132, 5778),
        ('DG44',          60,  619, 4411, 4721),
    ], columns=['CHO_lineage', 'Gained_vs_tissue', 'Lost_vs_tissue',
                'Reduced_vs_tissue', 'Total_DEG'])
    per_subset.to_csv(out / 'deg_summary_per_subset.csv', index=False)

    pd.read_excel(src, sheet_name='Gained_Common in all four subse').rename(
        columns={'Common_Genes': 'Gene'}).to_csv(
        out / 'common_gained_genes_all_4_subsets.csv', index=False)
    pd.read_excel(src, sheet_name='Loss_Common in all four subsets').rename(
        columns={'Common_Genes': 'Gene'}).to_csv(
        out / 'common_lost_genes_all_4_subsets.csv', index=False)
    pd.read_excel(src, sheet_name='Reduced_common in all four subs').rename(
        columns={'Common_Genes': 'Gene'}).to_csv(
        out / 'common_reduced_genes_all_4_subsets.csv', index=False)
    pd.read_excel(src, sheet_name='Gained_Unique in all four subse').rename(
        columns={'Unique_Gene': 'Gene'}).to_csv(
        out / 'unique_gained_genes.csv', index=False)
    pd.read_excel(src, sheet_name='Loss_Unique in all four subsets').rename(
        columns={'Unique_Gene': 'Gene'}).to_csv(
        out / 'unique_lost_genes.csv', index=False)
    pd.read_excel(src, sheet_name='Reduced_Unique in all four subs').rename(
        columns={'Unique_Gene': 'Gene'}).to_csv(
        out / 'unique_reduced_genes.csv', index=False)

    subset_files = [
        ('CHO-S',         'Gained in CHO_ Subset1', 'Lost in subset1',     'Reduced Exp_Subset1'),
        ('CHO-K1/S',      'Gained in CHO_Subset2',  'Loss in CHO_Subset2', 'Reduced Exp_Subset2'),
        ('CHO-K1/DXB11',  'Gained in CHO_Subset3',  'Loss in CHO_Subset3', 'Reduced Exp_Subset3'),
        ('DG44',          'Gained in CHO_Subset4',  'Loss in CHO_Subset4', 'Reduced Exp_Subset4'),
    ]

    readme = pd.DataFrame([
        ['Sheet name', 'Contents'],
        ['README', 'This sheet'],
        ['DEG_Summary_per_lineage', 'Counts of Gained/Lost/Reduced genes per CHO lineage'],
        ['Common_Gained_all_4',  '4 genes gained in all four CHO lineages'],
        ['Common_Lost_all_4',    '464 genes lost in all four CHO lineages'],
        ['Common_Reduced_all_4', '3077 genes reduced in all four CHO lineages'],
        ['Unique_Gained',  'Genes gained uniquely in only one lineage'],
        ['Unique_Lost',    'Genes lost uniquely in only one lineage'],
        ['Unique_Reduced', 'Genes reduced uniquely in only one lineage'],
        ['<lineage>_Gained / Lost / Reduced', 'Per-gene DEG stats vs hamster ovary (logFC, p-value, etc.)'],
        ['', ''],
        ['Methods', ''],
        ['Expression cutoff', '1 (gene considered expressed if mean > 1)'],
        ['Proportion threshold', '0.85 of replicates must agree'],
        ['Statistical test (Reduced category)', 'limma with Benjamini-Hochberg FDR correction'],
        ['Reference tissue', 'Chinese hamster ovary'],
        ['Lineages', 'CHO-S, CHO-K1/S, CHO-K1/DXB11, DG44'],
    ])

    with pd.ExcelWriter(out / 'deg_full_data_per_lineage.xlsx', engine='openpyxl') as w:
        readme.to_excel(w, sheet_name='README', index=False, header=False)
        per_subset.to_excel(w, sheet_name='DEG_Summary_per_lineage', index=False)

        common_gained = pd.read_excel(src, sheet_name='Gained_Common in all four subse').rename(
            columns={'Common_Genes': 'Gene'})
        common_lost = pd.read_excel(src, sheet_name='Loss_Common in all four subsets').rename(
            columns={'Common_Genes': 'Gene'})
        common_reduced = pd.read_excel(src, sheet_name='Reduced_common in all four subs').rename(
            columns={'Common_Genes': 'Gene'})
        common_gained.to_excel(w, sheet_name='Common_Gained_all_4', index=False)
        common_lost.to_excel(w, sheet_name='Common_Lost_all_4', index=False)
        common_reduced.to_excel(w, sheet_name='Common_Reduced_all_4', index=False)

        for sub_name, g_sheet, l_sheet, r_sheet in subset_files:
            sub_clean = sub_name.replace('/', '_')
            for label, sheet in [('Gained', g_sheet), ('Lost', l_sheet), ('Reduced', r_sheet)]:
                df = pd.read_excel(src, sheet_name=sheet)
                df.to_excel(w, sheet_name=f'{sub_clean}_{label}'[:31], index=False)

    meta = pd.read_excel(src, sheet_name='Metadata', header=None)
    meta.to_csv(out / 'rnaseq_sample_metadata_raw.csv', index=False, header=False)
    print(f"[02] Wrote DEG summary + per-lineage data")


def build_das():
    out = SUPP / '03_alternative_splicing'
    src = ROOT / '4_subsets_splice_results.xlsx'

    per_subset = pd.DataFrame([
        ('CHO-S',         816, 615, 143),
        ('CHO-K1/S',      593, 459,  85),
        ('CHO-K1/DXB11',  643, 493, 143),
        ('DG44',          592, 463, 113),
    ], columns=['CHO_lineage', 'DAS_events', 'DAS_genes', 'DEG_DAS_overlap_genes'])
    per_subset.to_csv(out / 'das_summary_per_subset.csv', index=False)

    subset_files = [
        ('CHO-S',         'CHO1vsTissue'),
        ('CHO-K1/S',      'CHO2vsTissue'),
        ('CHO-K1/DXB11',  'CHO3vsTissue'),
        ('DG44',          'CHO4vsTissue'),
    ]

    readme = pd.DataFrame([
        ['Sheet name', 'Contents'],
        ['README', 'This sheet'],
        ['DAS_Summary_per_lineage', 'Counts of DAS events / genes per CHO lineage'],
        ['<lineage>_vs_Tissue', 'Per-event exon-skipping data (junction reads, PSI, FDR, delta PSI)'],
        ['Common_DAS', 'DAS genes shared across subsets'],
        ['DAS_vs_DEG', 'Overlap between DAS and DEG gene sets'],
        ['', ''],
        ['Methods', ''],
        ['Event type', 'Skipped exon (SE) only - rMATS-style junction count analysis'],
        ['Significance', 'FDR <= 0.05 AND |delta_PSI| >= 0.1'],
        ['Reference tissue', 'Chinese hamster ovary'],
        ['Lineages', 'CHO-S (=CHO1), CHO-K1/S (=CHO2), CHO-K1/DXB11 (=CHO3), DG44 (=CHO4)'],
    ])

    with pd.ExcelWriter(out / 'das_full_data_per_lineage.xlsx', engine='openpyxl') as w:
        readme.to_excel(w, sheet_name='README', index=False, header=False)
        per_subset.to_excel(w, sheet_name='DAS_Summary_per_lineage', index=False)
        for sub_name, sheet in subset_files:
            df = pd.read_excel(src, sheet_name=sheet)
            sub_clean = sub_name.replace('/', '_')
            df.to_excel(w, sheet_name=f'{sub_clean}_vs_Tissue'[:31], index=False)
        for sheet in ['Common DAS', 'DAS vs DEG']:
            try:
                df = pd.read_excel(src, sheet_name=sheet)
                df.to_excel(w, sheet_name=sheet.replace(' ', '_')[:31], index=False)
            except Exception as e:
                print(f"   warn: {sheet}: {e}")
    print(f"[03] Wrote DAS summary + per-lineage data")


def build_integration():
    out = SUPP / '04_multi_omic_integration'

    th = pd.read_csv(ROOT / 'results' / 'triple_hit_genes_scored.csv')
    th = th.rename(columns={
        'Total_Variants': 'Total_variants', 'CDS_Variants': 'CDS_variants',
        'DEG_Subsets': 'DEG_subset_IDs', 'DEG_Categories': 'DEG_category',
        'DAS_Subsets': 'DAS_subset_IDs',
        'N_DEG_Subsets': 'N_DEG_lineages', 'N_DAS_Subsets': 'N_DAS_lineages',
        'score': 'Priority_score',
    })
    th = th.sort_values('Priority_score', ascending=False).reset_index(drop=True)
    th.to_csv(out / 'triple_hit_genes_203_scored.csv', index=False)
    th[th['Priority_score'] >= 9].to_csv(out / 'top_13_priority_genes.csv', index=False)

    mo = pd.read_csv(ROOT / 'results' / 'multi_omic_summary.csv')
    mo = mo.rename(columns={
        'N_DEG_Subsets': 'N_DEG_lineages', 'N_DAS_Subsets': 'N_DAS_lineages',
        'DEG_Category': 'DEG_category', 'Layers_Hit': 'N_layers_hit',
    })
    mo.to_csv(out / 'multi_omic_gene_table.csv', index=False)

    summary = pd.DataFrame([
        ('Total filtered variants', 2102522),
        ('Genes with at least one variant', 10744),
        ('Genes with CDS variants', 3731),
        ('DEG genes (any of 4 lineages)', 7526),
        ('DEG genes core (all 4 lineages)', 3279),
        ('Common gained across all 4 lineages', 4),
        ('Common lost across all 4 lineages', 464),
        ('Common reduced across all 4 lineages', 3077),
        ('DAS genes (any of 4 lineages)', 885),
        ('DAS genes core (all 4 lineages)', 207),
        ('DEG + DAS overlap genes', 361),
        ('CDS variant + DEG overlap genes', 1481),
        ('Variant + DAS overlap genes', 488),
        ('Triple-hit genes (Variant + DEG + DAS)', 203),
        ('Genes in >= 2 omic layers', 4072),
        ('Union of any-layer hit (V or D or S)', 14880),
    ], columns=['Metric', 'Count'])
    summary.to_csv(out / 'integration_summary_statistics.csv', index=False)

    layer_combos = pd.DataFrame([
        ('Variant only',        6830),
        ('DEG only',            3739),
        ('DAS only',             239),
        ('Variant + DEG only',  3426),
        ('Variant + DAS only',   285),
        ('DEG + DAS only',       158),
        ('All three layers',     203),
    ], columns=['Combination', 'Gene_count'])
    layer_combos.to_csv(out / 'gene_counts_by_layer_combination.csv', index=False)

    fisher = pd.DataFrame([
        ['Universe (testable genes)', 14641],
        ['DEG genes with CDS variant',     1481],
        ['DEG genes without CDS variant',  6045],
        ['Non-DEG genes with CDS variant', 2250],
        ['Non-DEG genes without CDS variant', 4865],
        ['Odds ratio',           0.530],
        ['Fisher exact p-value', 6.64e-62],
        ['Interpretation', 'CDS variants are significantly DEPLETED in DEG genes'],
    ], columns=['Metric', 'Value'])
    fisher.to_csv(out / 'fisher_test_cds_variant_in_DEG.csv', index=False)

    func = pd.DataFrame([
        ('Cytoskeleton / Cell adhesion',  29),
        ('Rho/Ras signalling',             9),
        ('Membrane trafficking',          15),
        ('Chromatin / Transcription',     22),
        ('Autophagy / Protein QC',        10),
        ('Glycosylation',                  3),
        ('Other / Unclassified',         115),
    ], columns=['Functional_category', 'Gene_count'])
    func.to_csv(out / 'functional_categorization_203_triple_hits.csv', index=False)

    readme = pd.DataFrame([
        ['Sheet name', 'Contents'],
        ['README', 'This sheet'],
        ['Summary_statistics', 'Top-line counts across the three regulatory layers'],
        ['Layer_combination_counts', 'Genes by which subset of {Variant, DEG, DAS} they hit (Figure 5 data)'],
        ['Triple_hit_genes_203', 'All 203 genes hit in all three layers, with priority scores'],
        ['Top_13_priority_genes', 'Subset of triple-hits with priority score >= 9'],
        ['Multi_omic_gene_table', 'All 4072 genes hit in >= 2 layers'],
        ['Fisher_test_CDS_in_DEG', 'Enrichment test result (OR = 0.530, p = 6.6e-62)'],
        ['Functional_categories_203', 'Manual curation of the 203 triple-hits'],
        ['', ''],
        ['Methods', ''],
        ['Priority score formula', 'N_DEG_lineages + N_DAS_lineages + 2 * has_CDS_variant'],
        ['Score range', '0 to 10'],
        ['Top-13 cutoff', 'Priority score >= 9'],
    ])

    with pd.ExcelWriter(out / 'integration_results_complete.xlsx', engine='openpyxl') as w:
        readme.to_excel(w, sheet_name='README', index=False, header=False)
        summary.to_excel(w, sheet_name='Summary_statistics', index=False)
        layer_combos.to_excel(w, sheet_name='Layer_combination_counts', index=False)
        th.to_excel(w, sheet_name='Triple_hit_genes_203', index=False)
        th[th['Priority_score'] >= 9].to_excel(w, sheet_name='Top_13_priority_genes', index=False)
        mo.to_excel(w, sheet_name='Multi_omic_gene_table', index=False)
        fisher.to_excel(w, sheet_name='Fisher_test_CDS_in_DEG', index=False)
        func.to_excel(w, sheet_name='Functional_categories_203', index=False)

    print(f"[04] Wrote integration results")


if __name__ == '__main__':
    build_genomic_variants()
    build_deg()
    build_das()
    build_integration()
    print("\nDone.")
