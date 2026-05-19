"""Regenerate canonical thesis figures from cleaned supplementary tables."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import matplotlib_venn as venn
from pathlib import Path

from cho_state_style import (
    apply_style, COLORS, LINEAGE_COLORS, DEG_COLORS, FIGSIZE,
    annotate_bars, legend_outside, CMAP_SEQUENTIAL,
)

apply_style()

ROOT = Path(__file__).resolve().parents[1]
SUPP = ROOT / 'supplementary_materials'
OUT  = SUPP / 'figures'
THESIS_FIGURES = ROOT / 'thesis' / 'figures'
OUT.mkdir(exist_ok=True)
THESIS_FIGURES.mkdir(parents=True, exist_ok=True)


def save(fig, name):
    for out_dir in (OUT, THESIS_FIGURES):
        fig.savefig(out_dir / f'{name}.png', dpi=300, bbox_inches='tight')
        fig.savefig(out_dir / f'{name}.pdf',          bbox_inches='tight')
    plt.close(fig)


# =============================================================
# Figure 1 — Genomic variant landscape
# =============================================================
def figure_1_variant_landscape():
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.3),
                             gridspec_kw={'width_ratios': [1, 1, 1.5]})

    types = ['SNPs', 'Insertions', 'Deletions']
    counts_t = [1557232, 245728, 299562]
    palette_t = [COLORS['variant'], COLORS['accent'], COLORS['neutral_mid']]
    axes[0].pie(counts_t, labels=types, colors=palette_t,
                autopct='%1.1f%%', pctdistance=0.78, startangle=90,
                wedgeprops=dict(width=0.42, edgecolor='white', linewidth=2),
                textprops=dict(fontsize=9, color=COLORS['text']))
    axes[0].set_title('A   Variant types', loc='left', pad=10)

    cds        = 11128
    intronic   = 784502 - cds
    intergenic = 2102522 - 784502
    locs   = ['Intergenic', 'Intronic / UTR', 'CDS']
    cts_l  = [intergenic, intronic, cds]
    palette_l = [COLORS['neutral_mid'], COLORS['deg'], COLORS['variant']]
    axes[1].pie(cts_l, labels=locs, colors=palette_l,
                autopct='%1.1f%%', pctdistance=0.78, startangle=90,
                wedgeprops=dict(width=0.42, edgecolor='white', linewidth=2),
                textprops=dict(fontsize=9, color=COLORS['text']))
    axes[1].set_title('B   Variant genomic location', loc='left', pad=10)

    dens = pd.read_csv(SUPP / '01_genomic_variants' /
                       'top25_genes_by_variant_density.csv').head(15)
    y = np.arange(len(dens))[::-1]
    axes[2].barh(y, dens['Variants_per_kb'], color=COLORS['variant'], height=0.7)
    axes[2].set_yticks(y)
    axes[2].set_yticklabels(dens['Gene'], fontsize=9)
    axes[2].set_xlabel('Variants per kb')
    axes[2].set_title('C   Top genes by variant density', loc='left', pad=10)
    axes[2].grid(False, axis='y')

    plt.tight_layout()
    save(fig, '01_variant_landscape')


# =============================================================
# Figure 2 — Per-lineage DEG and DAS
# =============================================================
def figure_2_per_lineage():
    deg = pd.read_csv(SUPP / '02_differential_expression' /
                      'deg_summary_per_subset.csv')
    das = pd.read_csv(SUPP / '03_alternative_splicing'    /
                      'das_summary_per_subset.csv')

    fig, axes = plt.subplots(1, 3, figsize=(14, 3.8),
                             gridspec_kw={'width_ratios': [1.35, 1, 1]})

    x = np.arange(len(deg))
    width = 0.6
    axes[0].bar(x, deg['Gained_vs_tissue'], color=DEG_COLORS['Gained'],
                label='Gained',  width=width)
    axes[0].bar(x, deg['Lost_vs_tissue'],   bottom=deg['Gained_vs_tissue'],
                color=DEG_COLORS['Lost'],   label='Lost',    width=width)
    axes[0].bar(x, deg['Reduced_vs_tissue'],
                bottom=deg['Gained_vs_tissue'] + deg['Lost_vs_tissue'],
                color=DEG_COLORS['Reduced'], label='Reduced', width=width)
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(deg['CHO_lineage'], rotation=0, fontsize=9)
    axes[0].set_ylabel('Differentially expressed genes')
    axes[0].set_title('A   Differential expression per CHO lineage',
                      loc='left', pad=10)
    axes[0].legend(loc='upper right', frameon=False, fontsize=9)
    for xi, tot in zip(x, deg['Total_DEG']):
        axes[0].text(xi, tot + 70, f'{tot:,}', ha='center', va='bottom',
                     fontsize=9, color=COLORS['neutral_dark'])
    axes[0].set_ylim(0, max(deg['Total_DEG']) * 1.12)

    x2 = np.arange(len(das))
    w  = 0.38
    bars_e = axes[1].bar(x2 - w/2, das['DAS_events'], width=w,
                         color=COLORS['das'],         label='Events')
    bars_g = axes[1].bar(x2 + w/2, das['DAS_genes'],  width=w,
                         color=COLORS['neutral_mid'], label='Genes')
    axes[1].set_xticks(x2)
    axes[1].set_xticklabels(das['CHO_lineage'], rotation=0, fontsize=9)
    axes[1].set_ylabel('Exon-skipping count')
    axes[1].set_title('B   Exon-skipping events per CHO lineage',
                      loc='left', pad=10)
    axes[1].legend(loc='upper right', frameon=False, fontsize=9)
    annotate_bars(axes[1], bars_e, das['DAS_events'])
    annotate_bars(axes[1], bars_g, das['DAS_genes'])
    axes[1].set_ylim(0, das['DAS_events'].max() * 1.18)

    direction = pd.read_csv(SUPP / '03_alternative_splicing' /
                            'splicing_direction_per_subset.csv')
    x3 = np.arange(len(direction))
    w3 = 0.38
    bars_excl = axes[2].bar(x3 - w3/2, direction['Exclusion_in_CHO'],
                            width=w3, color=COLORS['das'],
                            label='Exclusion in CHO')
    bars_incl = axes[2].bar(x3 + w3/2, direction['Inclusion_in_CHO'],
                            width=w3, color=COLORS['accent'],
                            label='Inclusion in CHO')
    axes[2].set_xticks(x3)
    axes[2].set_xticklabels(direction['CHO_lineage'], rotation=0, fontsize=9)
    axes[2].set_ylabel('Significant exon-skipping events')
    axes[2].set_title('C   Splicing direction', loc='left', pad=10)
    axes[2].legend(loc='upper right', frameon=False, fontsize=9)
    annotate_bars(axes[2], bars_excl, direction['Exclusion_in_CHO'])
    annotate_bars(axes[2], bars_incl, direction['Inclusion_in_CHO'])
    axes[2].set_ylim(0, direction[['Exclusion_in_CHO', 'Inclusion_in_CHO']].to_numpy().max() * 1.18)

    plt.tight_layout()
    save(fig, '02_expression_and_exon_skipping')


# =============================================================
# Figure 3 — Three-way integration Venn
# =============================================================
def figure_3_three_way_venn():
    lc = pd.read_csv(SUPP / '04_multi_omic_integration' /
                     'gene_counts_by_layer_combination.csv')
    d  = dict(zip(lc['Combination'], lc['Gene_count']))

    subsets = (
        d['Variant only'],
        d['DEG only'],
        d['Variant + DEG only'],
        d['DAS only'],
        d['Variant + DAS only'],
        d['DEG + DAS only'],
        d['All three layers'],
    )

    fig, ax = plt.subplots(figsize=(7.2, 5.6))
    v = venn.venn3(subsets=subsets,
                   set_labels=('Genomic\nvariants', 'Differential\nexpression',
                               'Alternative\nsplicing'),
                   ax=ax)
    region_palette = {
        '100': COLORS['variant'], '010': COLORS['deg'],
        '001': COLORS['das'],     '110': COLORS['neutral_mid'],
        '101': COLORS['neutral_mid'], '011': COLORS['neutral_mid'],
        '111': COLORS['triple'],
    }
    for region_id, color in region_palette.items():
        patch = v.get_patch_by_id(region_id)
        if patch is not None:
            patch.set_color(color)
            patch.set_alpha(0.85 if region_id == '111' else 0.5)
            patch.set_edgecolor('white')
            patch.set_linewidth(1.5)
    for label in v.subset_labels:
        if label is not None:
            label.set_fontsize(10)
            label.set_color(COLORS['text'])
    for label in v.set_labels:
        if label is not None:
            label.set_fontsize(11)
            label.set_color(COLORS['text'])

    ax.set_title('Three-axis regulatory consensus collapses to 203 triple-hit genes',
                 loc='left', pad=14, fontsize=12)
    save(fig, '03_three_axis_consensus_venn')


# =============================================================
# Figure 4 — Filtering structure (layer combination bars)
# =============================================================
def figure_4_layer_combinations():
    lc = pd.read_csv(SUPP / '04_multi_omic_integration' /
                     'gene_counts_by_layer_combination.csv')
    order = ['Variant only', 'DEG only', 'DAS only',
             'Variant + DEG only', 'Variant + DAS only', 'DEG + DAS only',
             'All three layers']
    lc = lc.set_index('Combination').loc[order].reset_index()

    palette = [COLORS['variant'], COLORS['deg'], COLORS['das'],
               COLORS['neutral_mid'], COLORS['neutral_mid'], COLORS['neutral_mid'],
               COLORS['triple']]

    fig, ax = plt.subplots(figsize=(8, 4.2))
    x = np.arange(len(lc))
    bars = ax.bar(x, lc['Gene_count'], color=palette, width=0.7)
    ax.set_xticks(x)
    ax.set_xticklabels(lc['Combination'], rotation=20, ha='right', fontsize=9)
    ax.set_ylabel('Number of genes')
    ax.set_title('Filtering power of cross-axis consensus', loc='left', pad=12)
    annotate_bars(ax, bars, lc['Gene_count'])
    ax.set_ylim(0, lc['Gene_count'].max() * 1.12)
    plt.tight_layout()
    save(fig, '04_layer_combination_counts')


# =============================================================
# Figure 5 — Pathway enrichment + curated pathway groups
# =============================================================
def figure_5_pathway_enrichment():
    enrich = pd.read_csv(SUPP / '04_multi_omic_integration' /
                         'pathway_enrichment_203_triple_hits.csv')
    selected_terms = [
        'cell-substrate junction',
        'cytoskeleton',
        'cell junction',
        'focal adhesion',
        'anchoring junction',
        'actin binding',
        'Adherens junction',
        'actin cytoskeleton',
        'vesicle-mediated transport',
        'Golgi apparatus',
        'chromatin organization',
        'Membrane Trafficking',
    ]
    bubble = (enrich[enrich['term_name'].isin(selected_terms)]
              .drop_duplicates('term_name')
              .sort_values('log10_p', ascending=True))

    fig, axes = plt.subplots(1, 2, figsize=(12, 5.3),
                             gridspec_kw={'width_ratios': [1.55, 1]})

    source_colors = {
        'GO:CC': COLORS['triple'],
        'GO:BP': COLORS['das'],
        'GO:MF': COLORS['accent'],
        'KEGG':  COLORS['variant'],
        'REAC':  COLORS['deg'],
        'WP':    COLORS['neutral_mid'],
    }
    y = np.arange(len(bubble))
    sizes = bubble['overlap'] * 18
    colors = [source_colors.get(s, COLORS['neutral_mid'])
              for s in bubble['source']]
    axes[0].scatter(bubble['log10_p'], y, s=sizes, c=colors,
                    alpha=0.86, edgecolor='white', linewidth=0.8)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(bubble['term_name'], fontsize=9)
    axes[0].set_xlabel('-log10(g:SCS adjusted p-value)')
    axes[0].set_title('A   Enriched pathways in 203 triple-hit genes',
                      loc='left', pad=10)
    axes[0].grid(True, axis='x')
    axes[0].grid(False, axis='y')

    for _, row in bubble.iterrows():
        axes[0].text(row['log10_p'] + 0.12,
                     bubble.index.get_loc(row.name),
                     f"{int(row['overlap'])}",
                     va='center', fontsize=8,
                     color=COLORS['neutral_dark'])

    legend_handles = [
        Patch(facecolor=color, label=source)
        for source, color in source_colors.items()
        if source in set(bubble['source'])
    ]
    axes[0].legend(handles=legend_handles, loc='lower right',
                   frameon=False, fontsize=8, title='Database',
                   title_fontsize=8)

    cat = pd.read_csv(SUPP / '04_multi_omic_integration' /
                      'functional_categorization_203_triple_hits.csv')
    cat = cat[cat['Functional_category'] != 'Other / Unclassified'].copy()
    cat = cat.sort_values('Gene_count', ascending=True)
    palette = {
        'Cytoskeleton / Cell adhesion': COLORS['triple'],
        'Chromatin / Transcription':    COLORS['variant'],
        'Membrane trafficking':         COLORS['das'],
        'Autophagy / Protein QC':       COLORS['deg'],
        'Rho/Ras signalling':           COLORS['accent'],
        'Glycosylation':                COLORS['neutral_dark'],
    }
    y2 = np.arange(len(cat))
    bars = axes[1].barh(y2, cat['Gene_count'],
                        color=[palette.get(c, COLORS['neutral_mid'])
                               for c in cat['Functional_category']],
                        height=0.65)
    axes[1].set_yticks(y2)
    axes[1].set_yticklabels(cat['Functional_category'], fontsize=9)
    axes[1].set_xlabel('Number of triple-hit genes')
    axes[1].set_title('B   Curated pathway groups', loc='left', pad=10)
    annotate_bars(axes[1], bars, cat['Gene_count'])
    axes[1].set_xlim(0, cat['Gene_count'].max() * 1.18)
    axes[1].grid(True, axis='x')
    axes[1].grid(False, axis='y')

    plt.tight_layout()
    save(fig, '05_pathway_enrichment_and_groups')


# =============================================================
# Figure 7 — Top 13 priority genes + feature heatmap
# =============================================================
def figure_7_top13_priority():
    th = pd.read_csv(SUPP / '04_multi_omic_integration' /
                     'top_13_priority_genes.csv')
    th = th.sort_values('Priority_score', ascending=True).reset_index(drop=True)

    fig, axes = plt.subplots(1, 2, figsize=(11, 5.5),
                             gridspec_kw={'width_ratios': [1.5, 1.6]})

    has_cds = th['CDS_variants'] > 0
    bar_colors = [COLORS['variant'] if h else COLORS['neutral_mid'] for h in has_cds]
    y = np.arange(len(th))
    bars = axes[0].barh(y, th['Priority_score'], color=bar_colors, height=0.65)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(th['Gene'], fontsize=10)
    axes[0].set_xlabel('Multi-omic priority score')
    axes[0].set_xlim(0, 10.5)
    axes[0].set_title('A   Top 13 priority candidates', loc='left', pad=10)
    for bar, v_score in zip(bars, th['Priority_score']):
        axes[0].text(v_score + 0.1, bar.get_y() + bar.get_height()/2,
                     f'{v_score}', va='center', fontsize=9,
                     color=COLORS['neutral_dark'])
    axes[0].grid(False, axis='y')

    features = th[['N_DEG_lineages', 'N_DAS_lineages',
                   'CDS_variants', 'Total_variants']].copy()
    features.columns = ['DEG lineages\n(of 4)', 'DAS lineages\n(of 4)',
                        'CDS variants', 'Total variants']
    norm = (features - features.min()) / (features.max() - features.min() + 1e-9)
    axes[1].imshow(norm.values, aspect='auto', cmap=CMAP_SEQUENTIAL,
                   vmin=0, vmax=1)
    axes[1].set_yticks(range(len(th)))
    axes[1].set_yticklabels(th['Gene'], fontsize=10)
    axes[1].set_xticks(range(features.shape[1]))
    axes[1].set_xticklabels(features.columns, fontsize=9)
    axes[1].set_title('B   Multi-omic feature profile', loc='left', pad=10)
    for i in range(features.shape[0]):
        for j in range(features.shape[1]):
            value = features.iloc[i, j]
            color = 'white' if norm.iloc[i, j] > 0.5 else COLORS['text']
            axes[1].text(j, i, f'{int(value)}', ha='center', va='center',
                         fontsize=9, color=color)
    axes[1].grid(False)
    axes[1].tick_params(which='minor', length=0)

    plt.tight_layout()
    save(fig, '06_priority_candidates')


if __name__ == '__main__':
    figure_1_variant_landscape()
    figure_2_per_lineage()
    figure_3_three_way_venn()
    figure_4_layer_combinations()
    figure_5_pathway_enrichment()
    figure_7_top13_priority()
    print('All six thesis figures regenerated in', OUT, 'and', THESIS_FIGURES)
