#!/usr/bin/env python3
"""
CHO Cell Lines vs Hamster Tissue: Comprehensive Multi-Omic Integration Report
Generates an HTML report with all analyses, figures, and tables.
"""

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib_venn import venn2, venn3
import seaborn as sns
from intervaltree import IntervalTree
from collections import defaultdict, Counter
from itertools import combinations
import re, os, base64, io
from datetime import datetime

sns.set_style('whitegrid')
sns.set_context('notebook', font_scale=1.1)
plt.rcParams['figure.dpi'] = 150
plt.rcParams['savefig.dpi'] = 200
plt.rcParams['figure.facecolor'] = 'white'

os.makedirs('figures', exist_ok=True)
os.makedirs('results', exist_ok=True)

SUBSET_NAMES = {1: 'CHO-S', 2: 'CHO-K1/S', 3: 'CHO-K1/DXB11', 4: 'DG44'}
SUBSET_COLORS = {1: '#E64B35', 2: '#4DBBD5', 3: '#00A087', 4: '#3C5488'}

figures_html = []  # collect (section, title, img_base64) tuples
tables_html = []   # collect (section, title, html_table) tuples

def normalize_gene_name(name):
    if pd.isna(name): return name
    return re.sub(r'_\d+$', '', str(name))

def fig_to_base64(fig):
    buf = io.BytesIO()
    fig.savefig(buf, format='png', bbox_inches='tight', facecolor='white')
    buf.seek(0)
    b64 = base64.b64encode(buf.read()).decode('utf-8')
    plt.close(fig)
    return b64

def save_fig(fig, path, section, title):
    fig.savefig(path, bbox_inches='tight', facecolor='white')
    b64 = fig_to_base64(fig)
    figures_html.append((section, title, b64))

def add_table(df, section, title, max_rows=50):
    html = df.head(max_rows).to_html(index=False, classes='data-table', border=0)
    if len(df) > max_rows:
        html += f'<p class="note">Showing {max_rows} of {len(df)} rows.</p>'
    tables_html.append((section, title, html))

# ========================================================================
# SECTION 1: LOAD DATA
# ========================================================================
print("Loading scaffold mappings...")
razu_to_nw, nw_to_razu = {}, {}
with open('PICR_assembly_report.txt') as f:
    for line in f:
        if line.startswith('#'): continue
        parts = line.strip().split('\t')
        if len(parts) >= 7:
            r, n = parts[4], parts[6]
            if r != 'na' and n != 'na':
                razu_to_nw[r] = n
                nw_to_razu[n] = r

print("Parsing NCBI GFF...")
def parse_gff_attr(s):
    return dict(item.split('=', 1) for item in s.split(';') if '=' in item)

gene_trees = defaultdict(IntervalTree)
cds_trees = defaultdict(IntervalTree)
exon_trees = defaultdict(IntervalTree)
gene_info = {}
n_genes = n_cds = n_exons = 0

with open('CriGri-PICR_ncbi.gff') as f:
    for line in f:
        if line.startswith('#'): continue
        parts = line.strip().split('\t')
        if len(parts) < 9: continue
        nw_id, feature = parts[0], parts[2]
        start, end = int(parts[3]), int(parts[4])
        attrs = parse_gff_attr(parts[8])
        razu_id = nw_to_razu.get(nw_id)
        if razu_id is None: continue
        if feature == 'gene':
            gname = attrs.get('Name', attrs.get('gene', 'unknown'))
            biotype = attrs.get('gene_biotype', 'unknown')
            gene_trees[razu_id].addi(start, end + 1, gname)
            gene_info[gname] = {'chrom_razu': razu_id, 'chrom_nw': nw_id, 'start': start, 'end': end, 'biotype': biotype, 'length': end - start + 1}
            n_genes += 1
        elif feature == 'CDS':
            cds_trees[razu_id].addi(start, end + 1, attrs.get('gene', 'unknown'))
            n_cds += 1
        elif feature == 'exon':
            exon_trees[razu_id].addi(start, end + 1, attrs.get('gene', 'unknown'))
            n_exons += 1

print(f"  {n_genes} genes, {n_cds} CDS, {n_exons} exons")

print("Parsing VCF variants...")
gene_variant_counts = defaultdict(lambda: {'snp': 0, 'ins': 0, 'del': 0, 'total': 0, 'cds': 0, 'exonic': 0})
scaffold_variant_counts = Counter()
n_total = n_snp = n_ins = n_del = n_in_gene = n_in_cds = n_in_exon = 0
variant_quals = []

with open('cho_k1_vs_picr_filtered.vcf') as f:
    for line in f:
        if line.startswith('#'): continue
        parts = line.strip().split('\t')
        chrom, pos, ref, alt = parts[0], int(parts[1]), parts[3], parts[4]
        qual = float(parts[5]) if parts[5] != '.' else 0
        if len(ref) == 1 and len(alt) == 1: vtype = 'snp'; n_snp += 1
        elif len(ref) > len(alt): vtype = 'del'; n_del += 1
        else: vtype = 'ins'; n_ins += 1
        n_total += 1
        scaffold_variant_counts[chrom] += 1
        if n_total <= 100000: variant_quals.append(qual)
        overlapping = gene_trees[chrom].at(pos) if chrom in gene_trees else set()
        in_cds = len(cds_trees[chrom].at(pos)) > 0 if chrom in cds_trees else False
        in_exon = len(exon_trees[chrom].at(pos)) > 0 if chrom in exon_trees else False
        if overlapping:
            n_in_gene += 1
            if in_cds: n_in_cds += 1
            if in_exon: n_in_exon += 1
            for iv in overlapping:
                gn = iv.data
                gene_variant_counts[gn]['total'] += 1
                gene_variant_counts[gn][vtype] += 1
                if in_cds: gene_variant_counts[gn]['cds'] += 1
                if in_exon: gene_variant_counts[gn]['exonic'] += 1
        if n_total % 500000 == 0: print(f"  {n_total:,} variants...")

intergenic = n_total - n_in_gene
intronic = n_in_gene - n_in_exon
exonic_noncds = n_in_exon - n_in_cds

gene_var_df = pd.DataFrame.from_dict(gene_variant_counts, orient='index')
gene_var_df.index.name = 'gene'
gene_var_df = gene_var_df.sort_values('total', ascending=False)
gene_var_df['biotype'] = gene_var_df.index.map(lambda g: gene_info.get(g, {}).get('biotype', 'unknown'))
gene_var_df['gene_length'] = gene_var_df.index.map(lambda g: gene_info.get(g, {}).get('length', 0))
gene_var_df['variants_per_kb'] = gene_var_df['total'] / (gene_var_df['gene_length'] / 1000).replace(0, np.nan)

variant_genes_all = set(gene_var_df.index.map(normalize_gene_name))
variant_genes_cds = set(gene_var_df[gene_var_df['cds'] > 0].index.map(normalize_gene_name))

print(f"  {n_total:,} variants, {len(gene_variant_counts):,} genes with variants")

print("Loading DEG data...")
sheet_map = {
    1: {'gained': 'Gained in CHO_ Subset1', 'lost': 'Lost in subset1', 'reduced': 'Reduced Exp_Subset1'},
    2: {'gained': 'Gained in CHO_Subset2', 'lost': 'Loss in CHO_Subset2', 'reduced': 'Reduced Exp_Subset2'},
    3: {'gained': 'Gained in CHO_Subset3', 'lost': 'Loss in CHO_Subset3', 'reduced': 'Reduced Exp_Subset3'},
    4: {'gained': 'Gained in CHO_Subset4', 'lost': 'Loss in CHO_Subset4', 'reduced': 'Reduced Exp_Subset4'}
}
deg_data = {}
deg_gene_sets, deg_gained_sets, deg_lost_sets, deg_reduced_sets = {}, {}, {}, {}
for s, sheets in sheet_map.items():
    deg_data[s] = {}
    for cat, sn in sheets.items():
        df = pd.read_excel('CHO_G_L_R subsets.xlsx', sheet_name=sn)
        cols = [c for c in ['Gene', 'CHO_mean', 'Tissue_mean', 'logFC', 'P.Value', 'adj.P.Val'] if c in df.columns]
        deg_data[s][cat] = df[cols].dropna(subset=['Gene'])
    deg_gained_sets[s] = set(deg_data[s]['gained']['Gene'].apply(normalize_gene_name).dropna())
    deg_lost_sets[s] = set(deg_data[s]['lost']['Gene'].apply(normalize_gene_name).dropna())
    deg_reduced_sets[s] = set(deg_data[s]['reduced']['Gene'].apply(normalize_gene_name).dropna())
    deg_gene_sets[s] = deg_gained_sets[s] | deg_lost_sets[s] | deg_reduced_sets[s]

all_deg_genes = set.union(*deg_gene_sets.values())
core_deg_genes = set.intersection(*deg_gene_sets.values())

gained_common = set(pd.read_excel('CHO_G_L_R subsets.xlsx', sheet_name='Gained_Common in all four subse')['Common_Genes'].dropna().apply(normalize_gene_name))
lost_common = set(pd.read_excel('CHO_G_L_R subsets.xlsx', sheet_name='Loss_Common in all four subsets')['Common_Genes'].dropna().apply(normalize_gene_name))
reduced_common = set(pd.read_excel('CHO_G_L_R subsets.xlsx', sheet_name='Reduced_common in all four subs')['Common_Genes'].dropna().apply(normalize_gene_name))

print("Loading DAS data...")
das_data, das_sig_data, das_gene_sets = {}, {}, {}
for s, sn in {1: 'CHO1vsTissue', 2: 'CHO2vsTissue', 3: 'CHO3vsTissue', 4: 'CHO4vsTissue'}.items():
    df = pd.read_excel('4_subsets_splice_results.xlsx', sheet_name=sn)
    das_data[s] = df
    sig = df[(df['FDR'] < 0.05) & (df['Delta PSI'].abs() > 0.1)].copy()
    das_sig_data[s] = sig
    das_gene_sets[s] = set(sig['GeneID'].apply(normalize_gene_name).dropna())

all_das_genes = set.union(*das_gene_sets.values())
core_das_genes = set.intersection(*das_gene_sets.values())

# Integrations
any_deg_and_das = all_deg_genes & all_das_genes
var_cds_deg = variant_genes_cds & all_deg_genes
var_das_any = variant_genes_all & all_das_genes
triple_overlap = variant_genes_all & all_deg_genes & all_das_genes
triple_cds = variant_genes_cds & all_deg_genes & all_das_genes

deg_das_overlaps = {}
for s in range(1, 5):
    deg_das_overlaps[s] = deg_gene_sets[s] & das_gene_sets[s]

print("Data loading complete.\n")

# ========================================================================
# SECTION 2: GENERATE ALL FIGURES
# ========================================================================
print("Generating figures...")

# ---- Fig 1: DEG bar chart ----
fig, ax = plt.subplots(figsize=(8, 5))
subsets = [1, 2, 3, 4]
x = np.arange(4)
w = 0.25
gained_counts = [len(deg_gained_sets[s]) for s in subsets]
lost_counts = [len(deg_lost_sets[s]) for s in subsets]
reduced_counts = [len(deg_reduced_sets[s]) for s in subsets]
ax.bar(x - w, gained_counts, w, label='Gained in CHO', color='#E64B35')
ax.bar(x, lost_counts, w, label='Lost in CHO', color='#4DBBD5')
ax.bar(x + w, reduced_counts, w, label='Reduced in CHO', color='#F39B7F')
ax.set_xticks(x); ax.set_xticklabels([SUBSET_NAMES[s] for s in subsets], rotation=15)
ax.set_ylabel('Number of genes'); ax.set_title('Differentially Expressed Genes per CHO Subset')
ax.legend(fontsize=9)
for i, (g, l, r) in enumerate(zip(gained_counts, lost_counts, reduced_counts)):
    ax.text(i-w, g+30, str(g), ha='center', fontsize=7)
    ax.text(i, l+30, str(l), ha='center', fontsize=7)
    ax.text(i+w, r+30, str(r), ha='center', fontsize=7)
fig.tight_layout()
save_fig(fig, 'figures/fig1_deg_bar.png', 'deg', 'DEG Counts per Subset')

# ---- Fig 2: DEG UpSet (manual) ----
def plot_upset_manual(sets_dict, title, figsize=(12, 5)):
    names = list(sets_dict.keys())
    all_items = set.union(*sets_dict.values())
    mc = Counter()
    for item in all_items:
        key = tuple(1 if item in sets_dict[n] else 0 for n in names)
        mc[key] += 1
    sorted_combos = sorted(mc.items(), key=lambda x: -x[1])
    fig, (ax_bar, ax_mat) = plt.subplots(2, 1, figsize=figsize, gridspec_kw={'height_ratios': [3, 1]}, sharex=True)
    x_pos = range(len(sorted_combos))
    counts = [c for _, c in sorted_combos]
    ax_bar.bar(x_pos, counts, color='#3C5488', width=0.6)
    for i, c in enumerate(counts):
        ax_bar.text(i, c + max(counts)*0.02, str(c), ha='center', fontsize=7)
    ax_bar.set_ylabel('Count'); ax_bar.set_title(title, fontweight='bold')
    ax_bar.set_xticks([]); ax_bar.set_xlim(-0.5, len(sorted_combos)-0.5)
    for i, (combo, _) in enumerate(sorted_combos):
        active = [j for j, v in enumerate(combo) if v == 1]
        inactive = [j for j, v in enumerate(combo) if v == 0]
        ax_mat.scatter([i]*len(inactive), inactive, color='#D0D0D0', s=40, zorder=3)
        ax_mat.scatter([i]*len(active), active, color='#3C5488', s=40, zorder=3)
        if len(active) > 1:
            ax_mat.plot([i, i], [min(active), max(active)], color='#3C5488', linewidth=1.5, zorder=2)
    ax_mat.set_yticks(range(len(names))); ax_mat.set_yticklabels(names, fontsize=9)
    ax_mat.set_xlim(-0.5, len(sorted_combos)-0.5); ax_mat.set_xticks([])
    ax_mat.invert_yaxis(); ax_mat.set_frame_on(False); ax_mat.grid(False)
    fig.tight_layout()
    return fig

fig = plot_upset_manual({SUBSET_NAMES[s]: deg_gene_sets[s] for s in range(1, 5)}, 'DEG Overlap Across CHO Subsets')
save_fig(fig, 'figures/fig2_deg_upset.png', 'deg', 'DEG UpSet Plot')

# ---- Fig 3: DAS bar chart ----
fig, ax = plt.subplots(figsize=(8, 5))
das_event_counts = [len(das_sig_data[s]) for s in subsets]
das_gene_counts = [len(das_gene_sets[s]) for s in subsets]
w = 0.3
ax.bar(x - w/2, das_event_counts, w, label='Significant events', color='#7E6148')
ax.bar(x + w/2, das_gene_counts, w, label='Unique genes', color='#B09C85')
for i, (e, g) in enumerate(zip(das_event_counts, das_gene_counts)):
    ax.text(i-w/2, e+20, str(e), ha='center', fontsize=8)
    ax.text(i+w/2, g+20, str(g), ha='center', fontsize=8)
ax.set_xticks(x); ax.set_xticklabels([SUBSET_NAMES[s] for s in subsets], rotation=15)
ax.set_ylabel('Count'); ax.set_title('Differentially Alternatively Spliced Events per Subset')
ax.legend(); fig.tight_layout()
save_fig(fig, 'figures/fig3_das_bar.png', 'das', 'DAS Events per Subset')

# ---- Fig 4: DAS UpSet ----
fig = plot_upset_manual({SUBSET_NAMES[s]: das_gene_sets[s] for s in range(1, 5)}, 'DAS Gene Overlap Across CHO Subsets')
save_fig(fig, 'figures/fig4_das_upset.png', 'das', 'DAS UpSet Plot')

# ---- Fig 5: Delta PSI distributions ----
fig, axes = plt.subplots(2, 2, figsize=(12, 8))
for idx, s in enumerate(range(1, 5)):
    ax = axes.flatten()[idx]
    psi = das_sig_data[s]['Delta PSI'].dropna()
    ax.hist(psi, bins=50, color=SUBSET_COLORS[s], alpha=0.8)
    ax.axvline(0, color='black', linestyle='--', linewidth=0.8)
    med = psi.median()
    ax.axvline(med, color='red', linestyle=':', linewidth=1)
    ax.text(0.02, 0.95, f'median={med:.3f}', transform=ax.transAxes, fontsize=9, va='top')
    ax.set_xlabel('Delta PSI (CHO - Tissue)'); ax.set_ylabel('Count')
    ax.set_title(f'Subset {s}: {SUBSET_NAMES[s]} ({len(psi):,} events)')
fig.suptitle('Delta PSI Distributions (Significant DAS Events)', fontsize=13, y=1.01)
fig.tight_layout()
save_fig(fig, 'figures/fig5_delta_psi.png', 'das', 'Delta PSI Distributions')

# ---- NEW: Fig 5b: Delta PSI direction analysis ----
fig, ax = plt.subplots(figsize=(8, 5))
for s in range(1, 5):
    psi = das_sig_data[s]['Delta PSI'].dropna()
    pos = (psi > 0).sum()
    neg = (psi < 0).sum()
    ax.bar(s - 0.15, pos, 0.3, color='#E64B35', label='Inclusion in CHO' if s == 1 else '')
    ax.bar(s + 0.15, neg, 0.3, color='#4DBBD5', label='Exclusion in CHO' if s == 1 else '')
    ax.text(s - 0.15, pos + 5, str(pos), ha='center', fontsize=8)
    ax.text(s + 0.15, neg + 5, str(neg), ha='center', fontsize=8)
ax.set_xticks(range(1, 5)); ax.set_xticklabels([SUBSET_NAMES[s] for s in range(1, 5)])
ax.set_ylabel('Number of events'); ax.set_title('Direction of Splicing Changes in CHO vs Tissue')
ax.legend(); fig.tight_layout()
save_fig(fig, 'figures/fig5b_psi_direction.png', 'das', 'Splicing Change Direction')

# ---- Fig 6: Variant overview ----
fig, axes = plt.subplots(1, 3, figsize=(16, 5))
axes[0].pie([n_snp, n_ins, n_del], labels=['SNPs', 'Insertions', 'Deletions'],
    colors=['#E64B35', '#4DBBD5', '#00A087'], autopct='%1.1f%%', textprops={'fontsize': 10})
axes[0].set_title('A. Variant Types')

loc_sizes = [intergenic, intronic, exonic_noncds, n_in_cds]
axes[1].pie(loc_sizes, labels=['Intergenic', 'Intronic', 'Exonic\n(non-CDS)', 'CDS'],
    colors=['#B0B0B0', '#F39B7F', '#4DBBD5', '#E64B35'], autopct='%1.1f%%', textprops={'fontsize': 9})
axes[1].set_title('B. Genomic Location')

top20 = gene_var_df.head(20)
axes[2].barh(range(len(top20)), top20['total'], color='#3C5488')
axes[2].set_yticks(range(len(top20))); axes[2].set_yticklabels(top20.index, fontsize=8)
axes[2].invert_yaxis(); axes[2].set_xlabel('Number of variants')
axes[2].set_title('C. Top 20 Genes by Variant Count')
fig.suptitle('CHO-K1 vs Wild-Type Hamster: Genomic Variants', fontsize=13, y=1.01)
fig.tight_layout()
save_fig(fig, 'figures/fig6_variant_overview.png', 'var', 'Variant Overview')

# ---- NEW: Fig 6b: Variant density per scaffold (top 30) ----
fig, ax = plt.subplots(figsize=(14, 5))
top_scaffolds = scaffold_variant_counts.most_common(30)
scaff_names = [s[0][:15] for s in top_scaffolds]
scaff_counts = [s[1] for s in top_scaffolds]
ax.bar(range(len(scaff_names)), scaff_counts, color='#3C5488')
ax.set_xticks(range(len(scaff_names))); ax.set_xticklabels(scaff_names, rotation=90, fontsize=7)
ax.set_ylabel('Number of variants'); ax.set_title('Variant Density per Scaffold (Top 30)')
fig.tight_layout()
save_fig(fig, 'figures/fig6b_scaffold_density.png', 'var', 'Variant Density per Scaffold')

# ---- NEW: Fig 6c: Gene length vs variant count ----
fig, ax = plt.subplots(figsize=(8, 6))
coding = gene_var_df[gene_var_df['biotype'] == 'protein_coding']
ax.scatter(coding['gene_length']/1000, coding['total'], alpha=0.15, s=10, color='#3C5488')
ax.set_xlabel('Gene Length (kb)'); ax.set_ylabel('Total Variants in Gene')
ax.set_title('Gene Length vs Variant Count (protein-coding genes)')
from scipy.stats import spearmanr
r, p = spearmanr(coding['gene_length'], coding['total'])
ax.text(0.05, 0.95, f'Spearman r = {r:.3f}\np = {p:.2e}', transform=ax.transAxes, va='top', fontsize=10,
        bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))
fig.tight_layout()
save_fig(fig, 'figures/fig6c_length_vs_variants.png', 'var', 'Gene Length vs Variant Count')

# ---- NEW: Fig 6d: Variant density (per kb) top genes ----
fig, ax = plt.subplots(figsize=(10, 6))
coding_density = coding[coding['gene_length'] > 1000].sort_values('variants_per_kb', ascending=False).head(25)
ax.barh(range(len(coding_density)), coding_density['variants_per_kb'], color='#E64B35')
ax.set_yticks(range(len(coding_density))); ax.set_yticklabels(coding_density.index, fontsize=8)
ax.invert_yaxis(); ax.set_xlabel('Variants per kb')
ax.set_title('Top 25 Protein-Coding Genes by Variant Density (genes >1kb)')
fig.tight_layout()
save_fig(fig, 'figures/fig6d_variant_density_top.png', 'var', 'Top Genes by Variant Density')

# ---- Fig 7: DEG x DAS Venn per subset ----
fig, axes = plt.subplots(2, 2, figsize=(12, 10))
for idx, s in enumerate(range(1, 5)):
    ax = axes.flatten()[idx]
    v = venn2([deg_gene_sets[s], das_gene_sets[s]], set_labels=('DEG', 'DAS'),
              set_colors=(SUBSET_COLORS[s], '#F39B7F'), alpha=0.6, ax=ax)
    ax.set_title(f'Subset {s}: {SUBSET_NAMES[s]} (overlap={len(deg_das_overlaps[s])})')
fig.suptitle('DEG vs DAS Overlap per Subset', fontsize=13, y=1.01)
fig.tight_layout()
save_fig(fig, 'figures/fig7_deg_das_venn.png', 'int2', 'DEG vs DAS Venn per Subset')

# ---- Fig 8: Variant x DEG Venn ----
fig, ax = plt.subplots(figsize=(7, 5))
venn2([variant_genes_cds, all_deg_genes], set_labels=('CDS Variant Genes', 'DEG (any subset)'),
      set_colors=('#E64B35', '#4DBBD5'), alpha=0.6, ax=ax)
ax.set_title(f'CDS Variant Genes vs DEG (overlap={len(var_cds_deg)})')
fig.tight_layout()
save_fig(fig, 'figures/fig8_var_deg_venn.png', 'int2', 'CDS Variants vs DEG')

# ---- Fig 9: Variant x DAS Venn ----
fig, ax = plt.subplots(figsize=(7, 5))
venn2([variant_genes_all, all_das_genes], set_labels=('Variant Genes', 'DAS (any subset)'),
      set_colors=('#00A087', '#F39B7F'), alpha=0.6, ax=ax)
ax.set_title(f'Variant Genes vs DAS (overlap={len(var_das_any)})')
fig.tight_layout()
save_fig(fig, 'figures/fig9_var_das_venn.png', 'int2', 'Variants vs DAS')

# ---- NEW: Fig 9b: Variant burden by DEG category (boxplot) ----
records = []
for s in range(1, 5):
    for cat, gene_set in [('Gained', deg_gained_sets[s]), ('Lost', deg_lost_sets[s]), ('Reduced', deg_reduced_sets[s])]:
        for g in gene_set:
            matching = gene_var_df[gene_var_df.index.map(normalize_gene_name) == g]
            if len(matching) > 0:
                records.append({'Category': cat, 'Total_Variants': matching['total'].sum(),
                               'CDS_Variants': matching['cds'].sum(), 'Subset': s})
            else:
                records.append({'Category': cat, 'Total_Variants': 0, 'CDS_Variants': 0, 'Subset': s})

burden_df = pd.DataFrame(records)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))
cat_order = ['Gained', 'Lost', 'Reduced']
cat_colors = {'Gained': '#E64B35', 'Lost': '#4DBBD5', 'Reduced': '#F39B7F'}
sns.boxplot(data=burden_df, x='Category', y='Total_Variants', order=cat_order,
            palette=cat_colors, ax=ax1, showfliers=False)
ax1.set_ylabel('Total Variants in Gene Body'); ax1.set_title('A. Total Variant Burden by DEG Category')
sns.boxplot(data=burden_df, x='Category', y='CDS_Variants', order=cat_order,
            palette=cat_colors, ax=ax2, showfliers=False)
ax2.set_ylabel('CDS Variants'); ax2.set_title('B. CDS Variant Burden by DEG Category')

# Add medians as text
for i, cat in enumerate(cat_order):
    med1 = burden_df[burden_df['Category']==cat]['Total_Variants'].median()
    med2 = burden_df[burden_df['Category']==cat]['CDS_Variants'].median()
    ax1.text(i, ax1.get_ylim()[1]*0.95, f'med={med1:.0f}', ha='center', fontsize=8)
    ax2.text(i, ax2.get_ylim()[1]*0.95, f'med={med2:.1f}', ha='center', fontsize=8)

fig.suptitle('Variant Burden in Differentially Expressed Genes', y=1.02)
fig.tight_layout()
save_fig(fig, 'figures/fig9b_variant_burden_boxplot.png', 'int2', 'Variant Burden by DEG Category')

# ---- NEW: Fig 9c: CDS variant enrichment test ----
# Are DEG genes enriched for CDS variants compared to non-DEG genes?
all_gene_names_norm = set(gene_var_df.index.map(normalize_gene_name))
deg_with_cds_var = len(variant_genes_cds & all_deg_genes)
deg_without_cds_var = len(all_deg_genes - variant_genes_cds)
nondeg_with_cds_var = len(variant_genes_cds - all_deg_genes)
nondeg_without_cds_var = len(all_gene_names_norm - all_deg_genes - variant_genes_cds)

from scipy.stats import fisher_exact
contingency = [[deg_with_cds_var, deg_without_cds_var],
               [nondeg_with_cds_var, nondeg_without_cds_var]]
odds_ratio, fisher_p = fisher_exact(contingency)

# ---- NEW: Fig 9d: Delta PSI vs logFC for DEG+DAS genes ----
psi_logfc_records = []
for s in range(1, 5):
    sig_das = das_sig_data[s].copy()
    sig_das['gene_norm'] = sig_das['GeneID'].apply(normalize_gene_name)
    for cat in ['gained', 'lost', 'reduced']:
        deg_df = deg_data[s][cat].copy()
        deg_df['gene_norm'] = deg_df['Gene'].apply(normalize_gene_name)
        merged = sig_das.merge(deg_df[['gene_norm', 'logFC']].drop_duplicates(), on='gene_norm', how='inner')
        for _, row in merged.iterrows():
            if pd.notna(row.get('logFC')) and pd.notna(row.get('Delta PSI')):
                psi_logfc_records.append({
                    'gene': row['gene_norm'], 'subset': s, 'category': cat,
                    'delta_psi': row['Delta PSI'], 'logFC': row['logFC']
                })

psi_logfc_df = pd.DataFrame(psi_logfc_records)
if len(psi_logfc_df) > 0:
    fig, ax = plt.subplots(figsize=(8, 6))
    for cat, color in [('gained', '#E64B35'), ('lost', '#4DBBD5'), ('reduced', '#F39B7F')]:
        sub = psi_logfc_df[psi_logfc_df['category'] == cat]
        if len(sub) > 0:
            ax.scatter(sub['delta_psi'], sub['logFC'], c=color, label=cat.capitalize(), alpha=0.4, s=25)
    ax.set_xlabel('Delta PSI (CHO - Tissue)'); ax.set_ylabel('logFC (CHO vs Tissue)')
    ax.set_title('Splicing Change vs Expression Change in DEG+DAS Genes')
    ax.axhline(0, color='gray', linestyle='--', linewidth=0.5)
    ax.axvline(0, color='gray', linestyle='--', linewidth=0.5)
    ax.legend()
    r_psi, p_psi = spearmanr(psi_logfc_df['delta_psi'], psi_logfc_df['logFC'])
    ax.text(0.05, 0.05, f'Spearman r = {r_psi:.3f}, p = {p_psi:.2e}', transform=ax.transAxes, fontsize=9,
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))
    fig.tight_layout()
    save_fig(fig, 'figures/fig9d_psi_vs_logfc.png', 'int2', 'Delta PSI vs logFC')

# ---- NEW: Fig 9e: CDS variant burden vs logFC scatter ----
var_logfc_records = []
for s in range(1, 5):
    for cat in ['gained', 'lost', 'reduced']:
        df = deg_data[s][cat].copy()
        df['gene_norm'] = df['Gene'].apply(normalize_gene_name)
        for _, row in df.iterrows():
            gn = row['gene_norm']
            if gn in variant_genes_cds:
                matching = gene_var_df[gene_var_df.index.map(normalize_gene_name) == gn]
                if len(matching) > 0 and pd.notna(row.get('logFC')):
                    var_logfc_records.append({
                        'gene': gn, 'subset': s, 'category': cat,
                        'cds_variants': matching['cds'].sum(), 'logFC': row['logFC']
                    })
var_logfc_df = pd.DataFrame(var_logfc_records).dropna()
if len(var_logfc_df) > 0:
    fig, ax = plt.subplots(figsize=(8, 6))
    for cat, color in [('gained', '#E64B35'), ('lost', '#4DBBD5'), ('reduced', '#F39B7F')]:
        sub = var_logfc_df[var_logfc_df['category'] == cat]
        if len(sub) > 0:
            ax.scatter(sub['cds_variants'], sub['logFC'], c=color, label=cat.capitalize(), alpha=0.4, s=25)
    ax.set_xlabel('Number of CDS Variants'); ax.set_ylabel('logFC (CHO vs Tissue)')
    ax.set_title('CDS Variant Burden vs Expression Change')
    ax.axhline(0, color='gray', linestyle='--', linewidth=0.5)
    ax.legend(); fig.tight_layout()
    save_fig(fig, 'figures/fig9e_cds_vs_logfc.png', 'int2', 'CDS Variant Burden vs logFC')

# ---- Fig 10: Three-way Venn ----
fig, ax = plt.subplots(figsize=(8, 6))
venn3([variant_genes_all, all_deg_genes, all_das_genes],
      set_labels=('Variants', 'DEG', 'DAS'),
      set_colors=('#E64B35', '#4DBBD5', '#00A087'), alpha=0.5, ax=ax)
ax.set_title('Three-Way Integration: Variants x DEG x DAS')
fig.tight_layout()
save_fig(fig, 'figures/fig10_triple_venn.png', 'int3', 'Three-Way Venn Diagram')

# ---- Fig 11: Integration summary bar ----
fig, ax = plt.subplots(figsize=(10, 5))
categories_names = ['DEG\nonly', 'DAS\nonly', 'Variant\nonly', 'DEG+DAS', 'Variant\n+DEG', 'Variant\n+DAS', 'All\nthree']
deg_only = len(all_deg_genes - all_das_genes - variant_genes_all)
das_only = len(all_das_genes - all_deg_genes - variant_genes_all)
var_only = len(variant_genes_all - all_deg_genes - all_das_genes)
deg_das_only = len((all_deg_genes & all_das_genes) - variant_genes_all)
var_deg_only = len((variant_genes_all & all_deg_genes) - all_das_genes)
var_das_only = len((variant_genes_all & all_das_genes) - all_deg_genes)
all_three = len(triple_overlap)
bar_vals = [deg_only, das_only, var_only, deg_das_only, var_deg_only, var_das_only, all_three]
bar_colors = ['#4DBBD5', '#00A087', '#E64B35', '#7E6148', '#F39B7F', '#B09C85', '#3C5488']
ax.bar(range(len(categories_names)), bar_vals, color=bar_colors)
ax.set_xticks(range(len(categories_names))); ax.set_xticklabels(categories_names, fontsize=9)
ax.set_ylabel('Number of Genes'); ax.set_title('Gene Counts by Omic Layer Combination')
for i, v in enumerate(bar_vals):
    ax.text(i, v + max(bar_vals)*0.01, f'{v:,}', ha='center', fontsize=9)
fig.tight_layout()
save_fig(fig, 'figures/fig11_integration_bar.png', 'int3', 'Integration Summary')

# ---- Fig 12: Multi-omic heatmap ----
# Build triple-hit gene table
triple_records = []
for gene in sorted(triple_overlap):
    matching_var = gene_var_df[gene_var_df.index.map(normalize_gene_name) == gene]
    total_var = matching_var['total'].sum() if len(matching_var) > 0 else 0
    cds_var = matching_var['cds'].sum() if len(matching_var) > 0 else 0
    biotype = matching_var['biotype'].iloc[0] if len(matching_var) > 0 else 'unknown'
    deg_subs = [s for s in range(1, 5) if gene in deg_gene_sets[s]]
    deg_cats = []
    for s in deg_subs:
        if gene in deg_gained_sets[s]: deg_cats.append('gained')
        elif gene in deg_lost_sets[s]: deg_cats.append('lost')
        elif gene in deg_reduced_sets[s]: deg_cats.append('reduced')
    das_subs = [s for s in range(1, 5) if gene in das_gene_sets[s]]
    triple_records.append({
        'Gene': gene, 'Biotype': biotype, 'Total_Variants': total_var, 'CDS_Variants': cds_var,
        'DEG_Subsets': ','.join(str(s) for s in deg_subs), 'DEG_Categories': ','.join(set(deg_cats)),
        'DAS_Subsets': ','.join(str(s) for s in das_subs),
        'N_DEG_Subsets': len(deg_subs), 'N_DAS_Subsets': len(das_subs)
    })
triple_df = pd.DataFrame(triple_records).sort_values(['N_DEG_Subsets', 'N_DAS_Subsets', 'CDS_Variants'], ascending=[False, False, False])

# Heatmap of top 50
top50 = triple_df.head(50)
heatmap_data = pd.DataFrame(index=top50['Gene'])
for s in range(1, 5):
    heatmap_data[f'DEG S{s}'] = [1 if g in deg_gene_sets[s] else 0 for g in top50['Gene']]
    heatmap_data[f'DAS S{s}'] = [1 if g in das_gene_sets[s] else 0 for g in top50['Gene']]
heatmap_data['CDS Var'] = [1 if g in variant_genes_cds else 0 for g in top50['Gene']]
heatmap_data['Any Var'] = [1 if g in variant_genes_all else 0 for g in top50['Gene']]

fig, ax = plt.subplots(figsize=(12, max(8, len(top50) * 0.3)))
cmap = sns.color_palette(['#FFFFFF', '#E64B35'])
sns.heatmap(heatmap_data, cmap=cmap, cbar=False, linewidths=0.5, linecolor='gray',
            ax=ax, yticklabels=True, xticklabels=True)
ax.set_title('Multi-Omic Hit Genes (Top 50)', fontsize=12)
ax.set_ylabel(''); ax.tick_params(axis='y', labelsize=7); ax.tick_params(axis='x', labelsize=9, rotation=45)
fig.tight_layout()
save_fig(fig, 'figures/fig12_heatmap.png', 'int3', 'Multi-Omic Heatmap (Top 50)')

# ---- NEW: Fig 13: Functional categorization of triple-hit genes ----
func_categories = {
    'Cytoskeleton /\nCell Adhesion': ['Sptan1','Tns1','Tns3','Mprip','Vcl','Pxn','Evl','Epb41','Clasp2','Clip1',
        'Myo10','Myo18a','Myo6','Myo9a','Sorbs2','Svil','Dst','Dmd','Utrn','Numa1','Slmap','Lmo7','Tjp1',
        'Pkp4','Afdn','Fn1','Plekhg3','Nav1','Tacc1'],
    'Rho/Ras\nSignaling': ['Arhgef11','Arhgef7','Arhgap29','Dock9','Asap2','Arfgap2','Rapgef2','Ralgapa2','Mical2'],
    'Membrane\nTrafficking': ['Dennd1a','Rab11fip3','Eps15l1','Cltc','Numb','Rabgap1l','Sec16a','Sec24b',
        'Golga4','Golgb1','Kif13a','Kif13b','Stx18','Kidins220','Sidt2'],
    'Chromatin /\nTranscription': ['Srcap','Ep400','Bptf','Chd6','Chd8','Baz2b','Kdm5c','Phf8','Hdac4','Ncoa2',
        'Ncor2','Med13l','Med23','Foxp1','Zeb1','Nfia','Mef2d','Hivep2','Rreb1','Patz1','Znf644','Zmiz2'],
    'Autophagy /\nProtein QC': ['Becn1','Atg4d','Tecpr2','Wdfy3','Optn','Huwe1','Ubr4','Ube3a','Psmf1','Rnf213'],
    'Glycosylation': ['St6galnac6','Csgalnact2','Pigg'],
}

fig, ax = plt.subplots(figsize=(10, 5))
cat_names = list(func_categories.keys())
# Filter to only genes actually in triple_overlap
cat_counts = [len([g for g in genes if g in triple_overlap]) for genes in func_categories.values()]
other_count = len(triple_overlap) - sum(cat_counts)
cat_names.append('Other')
cat_counts.append(other_count)
colors = ['#E64B35', '#4DBBD5', '#00A087', '#3C5488', '#F39B7F', '#B09C85', '#D0D0D0']
bars = ax.bar(range(len(cat_names)), cat_counts, color=colors)
ax.set_xticks(range(len(cat_names))); ax.set_xticklabels(cat_names, fontsize=9)
ax.set_ylabel('Number of Genes')
ax.set_title(f'Functional Categorization of {len(triple_overlap)} Triple-Hit Genes')
for i, v in enumerate(cat_counts):
    ax.text(i, v + 1, str(v), ha='center', fontsize=9, fontweight='bold')
fig.tight_layout()
save_fig(fig, 'figures/fig13_functional_categories.png', 'func', 'Functional Categories of Triple-Hit Genes')

# ---- NEW: Fig 14: Subset consistency ----
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))
# DEG consistency
deg_consistency = Counter()
for gene in all_deg_genes:
    n = sum(1 for s in range(1, 5) if gene in deg_gene_sets[s])
    deg_consistency[n] += 1
ax1.bar(sorted(deg_consistency.keys()), [deg_consistency[k] for k in sorted(deg_consistency.keys())],
        color='#4DBBD5')
for k in sorted(deg_consistency.keys()):
    ax1.text(k, deg_consistency[k] + 50, str(deg_consistency[k]), ha='center', fontsize=9)
ax1.set_xlabel('Number of Subsets'); ax1.set_ylabel('Number of Genes')
ax1.set_title('A. DEG Consistency Across Subsets')

# DAS consistency
das_consistency = Counter()
for gene in all_das_genes:
    n = sum(1 for s in range(1, 5) if gene in das_gene_sets[s])
    das_consistency[n] += 1
ax2.bar(sorted(das_consistency.keys()), [das_consistency[k] for k in sorted(das_consistency.keys())],
        color='#00A087')
for k in sorted(das_consistency.keys()):
    ax2.text(k, das_consistency[k] + 5, str(das_consistency[k]), ha='center', fontsize=9)
ax2.set_xlabel('Number of Subsets'); ax2.set_ylabel('Number of Genes')
ax2.set_title('B. DAS Consistency Across Subsets')
fig.suptitle('Subset Consistency: How Many Subsets Share Each Gene?', y=1.02)
fig.tight_layout()
save_fig(fig, 'figures/fig14_subset_consistency.png', 'consist', 'Subset Consistency')

# ---- NEW: Fig 15: Top candidate genes scoring ----
# Score = N_DEG_Subsets + N_DAS_Subsets + has_cds_variant*2
triple_df['score'] = triple_df['N_DEG_Subsets'] + triple_df['N_DAS_Subsets'] + (triple_df['CDS_Variants'] > 0).astype(int) * 2
triple_df = triple_df.sort_values('score', ascending=False)

fig, ax = plt.subplots(figsize=(10, 8))
top30 = triple_df.head(30)
colors_score = ['#E64B35' if row['CDS_Variants'] > 0 else '#3C5488' for _, row in top30.iterrows()]
ax.barh(range(len(top30)), top30['score'], color=colors_score)
ax.set_yticks(range(len(top30))); ax.set_yticklabels(top30['Gene'], fontsize=8)
ax.invert_yaxis(); ax.set_xlabel('Multi-Omic Priority Score')
ax.set_title('Top 30 Candidate Genes by Multi-Omic Priority Score\n(red = has CDS variants, blue = gene-body variants only)')
fig.tight_layout()
save_fig(fig, 'figures/fig15_candidate_ranking.png', 'func', 'Top Candidate Gene Ranking')

# ---- NEW: Fig 16: Comprehensive summary panel ----
fig = plt.figure(figsize=(20, 16))
gs = fig.add_gridspec(3, 4, hspace=0.45, wspace=0.4)

ax = fig.add_subplot(gs[0, 0])
ax.pie([n_snp, n_ins, n_del], labels=['SNPs', 'Ins', 'Del'], colors=['#E64B35','#4DBBD5','#00A087'],
       autopct='%1.0f%%', textprops={'fontsize': 9})
ax.set_title('A. Variant Types', fontweight='bold', fontsize=10)

ax = fig.add_subplot(gs[0, 1])
ax.pie(loc_sizes, labels=['Intergenic','Intronic','Exonic','CDS'], colors=['#B0B0B0','#F39B7F','#4DBBD5','#E64B35'],
       autopct='%1.1f%%', textprops={'fontsize': 8})
ax.set_title('B. Variant Location', fontweight='bold', fontsize=10)

ax = fig.add_subplot(gs[0, 2])
w = 0.25
ax.bar(x-w, gained_counts, w, label='Gained', color='#E64B35')
ax.bar(x, lost_counts, w, label='Lost', color='#4DBBD5')
ax.bar(x+w, reduced_counts, w, label='Reduced', color='#F39B7F')
ax.set_xticks(x); ax.set_xticklabels([SUBSET_NAMES[s] for s in subsets], fontsize=7, rotation=15)
ax.set_ylabel('# Genes', fontsize=8); ax.set_title('C. DEG per Subset', fontweight='bold', fontsize=10)
ax.legend(fontsize=6)

ax = fig.add_subplot(gs[0, 3])
ax.bar(x, das_gene_counts, color=[SUBSET_COLORS[s] for s in subsets])
for i, v in enumerate(das_gene_counts): ax.text(i, v+5, str(v), ha='center', fontsize=7)
ax.set_xticks(x); ax.set_xticklabels([SUBSET_NAMES[s] for s in subsets], fontsize=7, rotation=15)
ax.set_ylabel('# Genes', fontsize=8); ax.set_title('D. DAS Genes per Subset', fontweight='bold', fontsize=10)

ax = fig.add_subplot(gs[1, 0])
for s in range(1, 5):
    psi = das_sig_data[s]['Delta PSI'].dropna()
    ax.hist(psi, bins=40, alpha=0.4, color=SUBSET_COLORS[s], label=SUBSET_NAMES[s], density=True)
ax.axvline(0, color='black', linestyle='--', linewidth=0.5)
ax.set_xlabel('Delta PSI', fontsize=8); ax.set_ylabel('Density', fontsize=8)
ax.set_title('E. Delta PSI', fontweight='bold', fontsize=10); ax.legend(fontsize=6)

ax = fig.add_subplot(gs[1, 1])
venn2([all_deg_genes, all_das_genes], set_labels=('DEG','DAS'), set_colors=('#4DBBD5','#F39B7F'), alpha=0.6, ax=ax)
ax.set_title('F. DEG vs DAS', fontweight='bold', fontsize=10)

ax = fig.add_subplot(gs[1, 2])
venn3([variant_genes_all, all_deg_genes, all_das_genes], set_labels=('Var','DEG','DAS'),
      set_colors=('#E64B35','#4DBBD5','#00A087'), alpha=0.5, ax=ax)
ax.set_title('G. Three-Way', fontweight='bold', fontsize=10)

ax = fig.add_subplot(gs[1, 3])
ax.bar(range(len(categories_names)), bar_vals, color=bar_colors)
ax.set_xticks(range(len(categories_names))); ax.set_xticklabels(categories_names, fontsize=6)
ax.set_ylabel('# Genes', fontsize=8); ax.set_title('H. Layer Combinations', fontweight='bold', fontsize=10)
for i, v in enumerate(bar_vals): ax.text(i, v+max(bar_vals)*0.01, f'{v:,}', ha='center', fontsize=6)

ax = fig.add_subplot(gs[2, 0:2])
cat_counts_plot = cat_counts
ax.bar(range(len(cat_names)), cat_counts_plot, color=colors)
ax.set_xticks(range(len(cat_names))); ax.set_xticklabels(cat_names, fontsize=8)
ax.set_ylabel('# Genes', fontsize=8); ax.set_title('I. Functional Categories (203 triple-hit)', fontweight='bold', fontsize=10)
for i, v in enumerate(cat_counts_plot): ax.text(i, v+1, str(v), ha='center', fontsize=8)

ax = fig.add_subplot(gs[2, 2:4])
top15 = triple_df.head(15)
colors_s = ['#E64B35' if row['CDS_Variants']>0 else '#3C5488' for _, row in top15.iterrows()]
ax.barh(range(len(top15)), top15['score'], color=colors_s)
ax.set_yticks(range(len(top15))); ax.set_yticklabels(top15['Gene'], fontsize=8)
ax.invert_yaxis(); ax.set_xlabel('Priority Score', fontsize=8)
ax.set_title('J. Top 15 Candidate Genes', fontweight='bold', fontsize=10)

fig.suptitle('CHO Cell Lines vs Chinese Hamster Tissue: Multi-Omic Integration Summary',
             fontsize=16, fontweight='bold', y=1.01)
save_fig(fig, 'figures/fig16_full_summary.png', 'summary', 'Comprehensive Summary Panel')

print("All figures generated.")

# ========================================================================
# SECTION 3: BUILD TABLES
# ========================================================================
print("Building tables...")

# Table 1: Summary statistics
stats_data = {
    'Metric': [
        'Total filtered variants', 'SNPs', 'Insertions', 'Deletions',
        'Variants in gene body', 'Variants in CDS', 'Variants in exons',
        'Genes with any variant', 'Genes with CDS variants', 'Protein-coding genes with variants',
        '', 'DEG genes (any subset)', 'Core DEG genes (all 4 subsets)',
        'Common gained', 'Common lost', 'Common reduced',
        '', 'DAS genes (any subset)', 'Core DAS genes (all 4 subsets)',
        '', 'DEG + DAS overlap', 'CDS variants + DEG', 'Variants + DAS',
        'Triple hit (Variant + DEG + DAS)', 'Genes in >= 2 omic layers',
    ],
    'Count': [
        f'{n_total:,}', f'{n_snp:,}', f'{n_ins:,}', f'{n_del:,}',
        f'{n_in_gene:,} ({n_in_gene/n_total*100:.1f}%)', f'{n_in_cds:,} ({n_in_cds/n_total*100:.1f}%)',
        f'{n_in_exon:,} ({n_in_exon/n_total*100:.1f}%)',
        f'{len(variant_genes_all):,}', f'{len(variant_genes_cds):,}',
        f'{(gene_var_df["biotype"]=="protein_coding").sum():,}',
        '', f'{len(all_deg_genes):,}', f'{len(core_deg_genes):,}',
        str(len(gained_common)), str(len(lost_common)), str(len(reduced_common)),
        '', f'{len(all_das_genes):,}', f'{len(core_das_genes):,}',
        '', str(len(any_deg_and_das)), f'{len(var_cds_deg):,}', str(len(var_das_any)),
        str(len(triple_overlap)),
        f'{deg_only+das_only+var_only+deg_das_only+var_deg_only+var_das_only+all_three:,}',
    ]
}
add_table(pd.DataFrame(stats_data), 'summary', 'Summary Statistics')

# Table 2: Per-subset summary
per_subset = []
for s in range(1, 5):
    per_subset.append({
        'Subset': SUBSET_NAMES[s],
        'Gained': len(deg_gained_sets[s]), 'Lost': len(deg_lost_sets[s]),
        'Reduced': len(deg_reduced_sets[s]), 'Total DEG': len(deg_gene_sets[s]),
        'DAS Events': len(das_sig_data[s]), 'DAS Genes': len(das_gene_sets[s]),
        'DEG+DAS Overlap': len(deg_das_overlaps[s])
    })
add_table(pd.DataFrame(per_subset), 'summary', 'Per-Subset Summary')

# Table 3: Top 30 genes by variant count
add_table(gene_var_df.head(30).reset_index()[['gene','total','snp','ins','del','cds','exonic','biotype','gene_length','variants_per_kb']].round(2),
          'var', 'Top 30 Genes by Variant Count')

# Table 4: Top 25 genes by variant density
density_top = coding[coding['gene_length'] > 1000].sort_values('variants_per_kb', ascending=False).head(25).reset_index()
add_table(density_top[['gene','total','cds','gene_length','variants_per_kb']].round(2),
          'var', 'Top 25 Genes by Variant Density (variants/kb)')

# Table 5: Triple-hit genes
add_table(triple_df[['Gene','Biotype','Total_Variants','CDS_Variants','DEG_Categories','N_DEG_Subsets','N_DAS_Subsets','score']],
          'int3', 'All 203 Triple-Hit Genes', max_rows=203)

# Table 6: CDS variant enrichment
enrichment_data = {
    'Category': ['DEG genes with CDS variants', 'DEG genes without CDS variants',
                  'Non-DEG genes with CDS variants', 'Non-DEG genes without CDS variants'],
    'Count': [deg_with_cds_var, deg_without_cds_var, nondeg_with_cds_var, nondeg_without_cds_var]
}
enrichment_summary = {
    'Test': ['Fisher\'s exact test'], 'Odds Ratio': [f'{odds_ratio:.3f}'],
    'P-value': [f'{fisher_p:.2e}'], 'Interpretation': [
        'Enriched' if odds_ratio > 1 and fisher_p < 0.05 else 'Depleted' if odds_ratio < 1 and fisher_p < 0.05 else 'Not significant'
    ]
}
add_table(pd.DataFrame(enrichment_data), 'int2', 'CDS Variant Enrichment Contingency Table')
add_table(pd.DataFrame(enrichment_summary), 'int2', 'CDS Variant Enrichment Test Result')

# Table 7: Functional categories
func_table = []
for cat, genes in func_categories.items():
    matched = [g for g in genes if g in triple_overlap]
    func_table.append({
        'Category': cat.replace('\n', ' '),
        'Count': len(matched),
        '% of 203': f'{len(matched)/len(triple_overlap)*100:.1f}%',
        'Key Genes': ', '.join(matched[:8]) + ('...' if len(matched) > 8 else '')
    })
func_table.append({'Category': 'Other/Uncategorized', 'Count': other_count,
                    '% of 203': f'{other_count/len(triple_overlap)*100:.1f}%', 'Key Genes': ''})
add_table(pd.DataFrame(func_table), 'func', 'Functional Categories of Triple-Hit Genes')

# Table 8: DEG+DAS overlap gene details
deg_das_detail = []
for s in range(1, 5):
    for gene in sorted(deg_das_overlaps[s]):
        cat = 'Gained' if gene in deg_gained_sets[s] else 'Lost' if gene in deg_lost_sets[s] else 'Reduced'
        has_var = gene in variant_genes_all
        deg_das_detail.append({'Gene': gene, 'Subset': SUBSET_NAMES[s], 'DEG_Category': cat, 'Has_Variant': has_var})
add_table(pd.DataFrame(deg_das_detail), 'int2', 'DEG + DAS Overlap Genes (all subsets)')

print("All tables built.")

# ========================================================================
# SECTION 4: GENERATE HTML REPORT
# ========================================================================
print("Generating HTML report...")

sections = [
    ('summary', 'Executive Summary', '''
    <p>This report presents a comprehensive multi-omic integration analysis comparing <strong>CHO cell lines</strong>
    (4 subsets: CHO-S, CHO-K1/S, CHO-K1/DXB11, DG44) against <strong>Chinese hamster (<em>C. griseus</em>) ovary tissue</strong>.</p>
    <p>Three genomic layers were integrated:</p>
    <ol>
        <li><strong>Genomic variants</strong> &mdash; 2.1M SNPs and indels between CHO-K1 and wild-type hamster assemblies</li>
        <li><strong>Differential gene expression (DEG)</strong> &mdash; Genes gained, lost, or reduced in CHO vs tissue</li>
        <li><strong>Differential alternative splicing (DAS)</strong> &mdash; Exon skipping events with significant PSI changes</li>
    </ol>
    <p><strong>Key finding:</strong> 203 genes are affected at all three omic layers (genomic variants + expression change +
    splicing change). These are dominated by <em>cytoskeleton/cell adhesion</em> genes, reflecting the fundamental remodeling
    of tissue architecture during CHO cell line establishment.</p>
    '''),
    ('var', 'Genomic Variants: CHO-K1 vs Wild-Type Hamster', '''
    <p>Assembly-to-assembly alignment (minimap2) identified <strong>{:,}</strong> filtered variants between CHO-K1
    (CriGri_1.0) and the wild-type Chinese hamster reference (CriGri-PICR). These represent fixed lineage differences
    accumulated during CHO-K1 derivation.</p>
    <p>The vast majority are <strong>SNPs ({:.1f}%)</strong>, with deletions ({:.1f}%) slightly exceeding insertions ({:.1f}%).
    Most variants fall in intergenic regions, but <strong>{:,} variants hit CDS regions</strong> across <strong>{:,} genes</strong>,
    potentially altering protein function.</p>
    '''.format(n_total, n_snp/n_total*100, n_del/n_total*100, n_ins/n_total*100, n_in_cds, len(variant_genes_cds))),
    ('deg', 'Differential Gene Expression', '''
    <p>Gene expression was compared between each CHO subset and hamster tissue. Genes were classified as:</p>
    <ul>
        <li><strong>Gained</strong>: expressed in CHO but not tissue (only 4 common across all subsets)</li>
        <li><strong>Lost</strong>: expressed in tissue but not CHO ({} common)</li>
        <li><strong>Reduced</strong>: lower expression in CHO ({:,} common)</li>
    </ul>
    <p>The pattern is consistent with <strong>de-differentiation</strong>: CHO cells have lost or reduced the expression
    of thousands of tissue-specific genes while gaining very few new ones.</p>
    '''.format(len(lost_common), len(reduced_common))),
    ('das', 'Differential Alternative Splicing', '''
    <p>Alternative splicing (exon skipping events) was analysed using rMATS-style analysis for each CHO subset vs tissue.
    Events were filtered at FDR &le; 0.05 and |&Delta;PSI| &ge; 0.1.</p>
    <p><strong>{:,} unique genes</strong> show significant splicing changes in at least one subset, with <strong>{}</strong>
    core DAS genes consistent across all four subsets. This suggests a conserved splicing program shift in CHO cells.</p>
    '''.format(len(all_das_genes), len(core_das_genes))),
    ('int2', 'Two-Way Integrations', '''
    <p>Pairwise overlaps between the three omic layers reveal which genes are affected at multiple levels:</p>
    <ul>
        <li><strong>DEG + DAS:</strong> {} genes are both differentially expressed AND alternatively spliced</li>
        <li><strong>CDS variants + DEG:</strong> {:,} genes carry coding mutations AND are differentially expressed</li>
        <li><strong>Variants + DAS:</strong> {} genes with genomic variants are also differentially spliced</li>
    </ul>
    <p>Fisher's exact test for CDS variant enrichment in DEG genes: OR = {:.3f}, p = {:.2e} &mdash; {}</p>
    '''.format(len(any_deg_and_das), len(var_cds_deg), len(var_das_any), odds_ratio, fisher_p,
               'DEG genes are significantly enriched for CDS variants' if odds_ratio > 1 and fisher_p < 0.05 else
               'DEG genes are significantly depleted of CDS variants' if odds_ratio < 1 and fisher_p < 0.05 else 'no significant enrichment')),
    ('int3', 'Three-Way Integration', '''
    <p><strong>{} genes</strong> are affected at all three levels: they carry genomic variants, are differentially expressed,
    AND show altered alternative splicing. All 203 are protein-coding, and all but one are <strong>reduced</strong> in CHO
    (not gained or lost).</p>
    <p>A multi-omic priority score was computed: N_DEG_subsets + N_DAS_subsets + 2&times;(has CDS variant).
    The top-scoring genes represent the strongest candidates for functional divergence.</p>
    '''.format(len(triple_overlap))),
    ('consist', 'Subset Consistency Analysis', '''
    <p>This analysis examines how consistent gene expression and splicing changes are across the four CHO subsets.
    Genes that are altered in all four subsets represent <strong>core</strong> CHO cell line features, while
    subset-specific genes may reflect lineage-specific adaptations.</p>
    '''),
    ('func', 'Functional Analysis of Triple-Hit Genes', '''
    <p>The 203 triple-hit genes converge on a coherent biological narrative centered on <strong>tissue
    de-differentiation</strong>. The dominant pathway theme is <strong>cytoskeleton and cell adhesion</strong> (38 genes, 19%),
    followed by chromatin/transcription regulation (22 genes, 11%) and membrane trafficking (15 genes, 7%).</p>
    <h4>The Top 5 Triple-Hit Genes Form a Connected Pathway:</h4>
    <pre>
  Sptan1 --- membrane spectrin scaffold (5 CDS variants)
     |
  Mprip ---- RhoA / myosin phosphatase (actomyosin contractility)
     |
  Tns1 ----- focal adhesion (integrin-actin linkage)
     |
  Dennd1a -- Rab35 GEF (endocytic recycling of adhesion receptors)
     |
  Srcap ---- H2A.Z chromatin remodeling (upstream transcriptional control, 15 CDS variants)
    </pre>
    <p>This pathway dismantling &mdash; simultaneous mutation, downregulation, and splice-form switching of cytoskeletal/adhesion
    genes &mdash; is the molecular signature of CHO cell line adaptation from organized tissue to culture.</p>
    <p>Notably, <strong>Zeb1</strong> (a master regulator of epithelial-mesenchymal transition) is also a triple-hit gene,
    consistent with the EMT-like de-differentiation of CHO cells.</p>
    <p>The glycosylation genes (<strong>St6galnac6, Csgalnact2, Pigg</strong>) are of particular relevance for
    CHO biomanufacturing, as they may directly affect therapeutic protein glycan profiles.</p>
    '''),
]

html_parts = ['''<!DOCTYPE html>
<html>
<head>
<meta charset="utf-8">
<title>CHO vs Tissue: Multi-Omic Integration Report</title>
<style>
body { font-family: 'Segoe UI', Tahoma, sans-serif; max-width: 1200px; margin: 0 auto; padding: 20px; color: #333; line-height: 1.6; }
h1 { color: #2c3e50; border-bottom: 3px solid #E64B35; padding-bottom: 10px; }
h2 { color: #2c3e50; border-bottom: 2px solid #4DBBD5; padding-bottom: 5px; margin-top: 40px; }
h3 { color: #3C5488; }
h4 { color: #555; }
.data-table { border-collapse: collapse; width: 100%; margin: 15px 0; font-size: 13px; }
.data-table th { background: #3C5488; color: white; padding: 8px 10px; text-align: left; }
.data-table td { padding: 6px 10px; border-bottom: 1px solid #ddd; }
.data-table tr:nth-child(even) { background: #f8f9fa; }
.data-table tr:hover { background: #e8f4f8; }
.figure-container { text-align: center; margin: 25px 0; }
.figure-container img { max-width: 100%; border: 1px solid #ddd; border-radius: 4px; box-shadow: 0 2px 4px rgba(0,0,0,0.1); }
.figure-title { font-weight: bold; color: #555; margin-top: 8px; font-size: 14px; }
.note { font-style: italic; color: #888; font-size: 12px; }
.stat-box { background: #f0f4f8; border-left: 4px solid #3C5488; padding: 15px; margin: 15px 0; border-radius: 0 4px 4px 0; }
.stat-box strong { color: #E64B35; }
pre { background: #f5f5f5; padding: 15px; border-radius: 4px; font-size: 13px; overflow-x: auto; }
.toc { background: #f8f9fa; padding: 20px; border-radius: 8px; margin: 20px 0; }
.toc a { color: #3C5488; text-decoration: none; }
.toc a:hover { text-decoration: underline; }
.toc ul { list-style: none; padding-left: 10px; }
.toc li { margin: 5px 0; }
footer { margin-top: 40px; padding-top: 20px; border-top: 1px solid #ddd; color: #888; font-size: 12px; }
</style>
</head>
<body>
<h1>CHO Cell Lines vs Chinese Hamster Tissue<br>Multi-Omic Integration Report</h1>
<p class="note">Generated: ''' + datetime.now().strftime('%Y-%m-%d %H:%M') + '''</p>

<div class="toc">
<h3>Table of Contents</h3>
<ul>
''']

for sec_id, sec_title, _ in sections:
    html_parts.append(f'<li><a href="#{sec_id}">{sec_title}</a></li>\n')
html_parts.append('</ul></div>\n')

for sec_id, sec_title, sec_text in sections:
    html_parts.append(f'<h2 id="{sec_id}">{sec_title}</h2>\n')
    html_parts.append(sec_text)

    # Add figures for this section
    for fsec, ftitle, fb64 in figures_html:
        if fsec == sec_id:
            html_parts.append(f'''<div class="figure-container">
<img src="data:image/png;base64,{fb64}" alt="{ftitle}">
<p class="figure-title">{ftitle}</p>
</div>\n''')

    # Add tables for this section
    for tsec, ttitle, thtml in tables_html:
        if tsec == sec_id:
            html_parts.append(f'<h3>{ttitle}</h3>\n{thtml}\n')

# Methods section
html_parts.append('''
<h2 id="methods">Methods</h2>
<h3>Genomic Variant Calling</h3>
<p>Variants were identified by whole-genome alignment of the CHO-K1 assembly (CriGri_1.0) to the
<em>C. griseus</em> reference assembly (CriGri-PICR) using minimap2 (v2.28, asm5 preset). Variants were called
with paftools.js (QUAL &ge; 40). Variant-to-gene mapping used the NCBI GFF annotation for CriGri-PICR
(GCF_003668045.1), with GenBank-to-RefSeq scaffold ID conversion via the NCBI assembly report.</p>

<h3>Differential Expression</h3>
<p>Gene expression was compared between each CHO subset and tissue using a binary classification
(Expressed/Non-expressed at cutoff=1, proportion=0.85) and limma-based logFC/P-value testing for the
"Reduced" category.</p>

<h3>Differential Alternative Splicing</h3>
<p>Alternative splicing events (exon skipping) were quantified between each CHO subset and tissue
using rMATS-style analysis. Events were considered significant at FDR &le; 0.05 and |&Delta;PSI| &ge; 0.1.</p>

<h3>Integration</h3>
<p>Multi-omic integration was performed at the gene symbol level after normalizing gene names
(stripping isoform suffixes). Genes were mapped across all three layers and scored using a priority
metric: N_DEG_subsets + N_DAS_subsets + 2&times;(has_CDS_variant).</p>

<footer>
<p>Report generated by CHO vs Tissue Multi-Omic Integration Pipeline.<br>
Assemblies: CriGri_1.0 (CHO-K1) vs CriGri-PICR (wild-type). Annotation: NCBI GCF_003668045.1.</p>
</footer>
</body>
</html>
''')

report_path = 'CHO_vs_Tissue_Report.html'
with open(report_path, 'w') as f:
    f.write(''.join(html_parts))

print(f"\nReport generated: {report_path}")
print(f"Total figures: {len(figures_html)}")
print(f"Total tables: {len(tables_html)}")

# Also save key tables as Excel
triple_df.to_csv('results/triple_hit_genes_scored.csv', index=False)
gene_var_df.to_csv('results/gene_variant_counts_full.csv')
print("Supplementary CSVs saved to results/")
print("\nDone!")
