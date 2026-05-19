#!/usr/bin/env python3
"""
CHO vs Tissue: Multi-Omic Integration PDF Report
Uses fpdf2 to generate a publication-quality PDF with all figures, tables, and methods.
"""

from fpdf import FPDF
import pandas as pd
import os

# ========================================================================
# CONFIG
# ========================================================================
TITLE = "CHO Cell Lines vs Chinese Hamster Tissue"
SUBTITLE = "Multi-Omic Integration Report"

# Figures in order (path, caption, width_mm) - using report-run figures
FIGURES_DIR = "figures"

# Key numbers (from the analysis)
N_TOTAL = 2102522
N_SNP = 1557232
N_INS = 245728
N_DEL = 299562
N_IN_GENE = 784502
N_IN_CDS = 11128
N_IN_EXON = 31290
N_VARIANT_GENES = 10744
N_CDS_GENES = 3731
N_DEG_ALL = 7526
N_DEG_CORE = 3279
N_GAINED_COMMON = 4
N_LOST_COMMON = 464
N_REDUCED_COMMON = 3072
N_DAS_ALL = 885
N_DAS_CORE = 207
N_DEG_DAS = 361
N_VAR_CDS_DEG = 1481
N_VAR_DAS = 488
N_TRIPLE = 203
N_MULTI_OMIC = 4072


class PDFReport(FPDF):
    def header(self):
        if self.page_no() > 1:
            self.set_font("Helvetica", "I", 8)
            self.set_text_color(120, 120, 120)
            self.cell(0, 5, "CHO vs Tissue: Multi-Omic Integration Report", align="L")
            self.ln(8)

    def footer(self):
        self.set_y(-15)
        self.set_font("Helvetica", "I", 8)
        self.set_text_color(120, 120, 120)
        self.cell(0, 10, f"Page {self.page_no()}/{{nb}}", align="C")

    def section_title(self, title, level=1):
        if level == 1:
            self.set_font("Helvetica", "B", 16)
            self.set_text_color(44, 62, 80)
            self.ln(6)
            self.cell(0, 10, title, new_x="LMARGIN", new_y="NEXT")
            self.set_draw_color(230, 75, 53)
            self.set_line_width(0.8)
            self.line(self.l_margin, self.get_y(), self.w - self.r_margin, self.get_y())
            self.ln(4)
        elif level == 2:
            self.set_font("Helvetica", "B", 13)
            self.set_text_color(60, 84, 136)
            self.ln(4)
            self.cell(0, 8, title, new_x="LMARGIN", new_y="NEXT")
            self.set_draw_color(77, 187, 213)
            self.set_line_width(0.4)
            self.line(self.l_margin, self.get_y(), self.w - self.r_margin, self.get_y())
            self.ln(3)
        elif level == 3:
            self.set_font("Helvetica", "B", 11)
            self.set_text_color(60, 84, 136)
            self.ln(3)
            self.cell(0, 7, title, new_x="LMARGIN", new_y="NEXT")
            self.ln(2)

    def body_text(self, text):
        self.set_font("Helvetica", "", 10)
        self.set_text_color(51, 51, 51)
        self.multi_cell(0, 5.5, text)
        self.ln(2)

    def bullet_text(self, text, bold_prefix=""):
        self.set_x(self.l_margin)
        self.set_font("Helvetica", "", 10)
        self.set_text_color(51, 51, 51)
        full_text = f"    - {bold_prefix}{text}"
        self.multi_cell(0, 5.5, full_text)

    def add_figure(self, path, caption, width_pct=0.85):
        if not os.path.exists(path):
            self.body_text(f"[Figure not found: {path}]")
            return
        img_w = (self.w - self.l_margin - self.r_margin) * width_pct
        # Check if we need a new page
        # Estimate image height (approximate from aspect ratio)
        try:
            from PIL import Image
            im = Image.open(path)
            aspect = im.height / im.width
            img_h = img_w * aspect
            im.close()
        except Exception:
            img_h = img_w * 0.6  # fallback

        if self.get_y() + img_h + 15 > self.h - 20:
            self.add_page()

        x_offset = self.l_margin + (self.w - self.l_margin - self.r_margin - img_w) / 2
        self.image(path, x=x_offset, w=img_w)
        self.ln(2)
        self.set_font("Helvetica", "I", 9)
        self.set_text_color(100, 100, 100)
        self.multi_cell(0, 4.5, caption, align="C")
        self.ln(4)

    def add_stat_box(self, items):
        """items: list of (label, value) tuples"""
        self.set_fill_color(240, 244, 248)
        self.set_draw_color(60, 84, 136)
        y_start = self.get_y()
        box_w = self.w - self.l_margin - self.r_margin
        # Calculate height
        line_h = 5.5
        box_h = len(items) * line_h + 8
        if self.get_y() + box_h > self.h - 20:
            self.add_page()
        self.rect(self.l_margin, self.get_y(), box_w, box_h, style="DF")
        self.ln(4)
        for label, value in items:
            self.set_font("Helvetica", "", 9)
            self.set_text_color(80, 80, 80)
            self.cell(90, line_h, f"  {label}", new_x="RIGHT")
            self.set_font("Helvetica", "B", 9)
            self.set_text_color(230, 75, 53)
            self.cell(0, line_h, str(value), new_x="LMARGIN", new_y="NEXT")
        self.ln(4)

    def add_data_table(self, headers, rows, col_widths=None, highlight_col=None):
        if self.get_y() + 10 + len(rows) * 6 > self.h - 20:
            self.add_page()
        table_w = self.w - self.l_margin - self.r_margin
        n_cols = len(headers)
        if col_widths is None:
            col_widths = [table_w / n_cols] * n_cols

        # Header row
        self.set_font("Helvetica", "B", 8)
        self.set_fill_color(60, 84, 136)
        self.set_text_color(255, 255, 255)
        for i, h in enumerate(headers):
            self.cell(col_widths[i], 7, str(h), border=1, fill=True, align="C")
        self.ln()

        # Data rows
        self.set_font("Helvetica", "", 8)
        for r_idx, row in enumerate(rows):
            if r_idx % 2 == 0:
                self.set_fill_color(248, 249, 250)
            else:
                self.set_fill_color(255, 255, 255)

            # Check page break
            if self.get_y() + 6 > self.h - 20:
                self.add_page()
                # Re-draw header
                self.set_font("Helvetica", "B", 8)
                self.set_fill_color(60, 84, 136)
                self.set_text_color(255, 255, 255)
                for i, h in enumerate(headers):
                    self.cell(col_widths[i], 7, str(h), border=1, fill=True, align="C")
                self.ln()
                self.set_font("Helvetica", "", 8)
                if r_idx % 2 == 0:
                    self.set_fill_color(248, 249, 250)
                else:
                    self.set_fill_color(255, 255, 255)

            for i, val in enumerate(row):
                self.set_text_color(51, 51, 51)
                align = "C"
                if i == 0:
                    align = "L"
                    self.set_font("Helvetica", "B", 8)
                else:
                    self.set_font("Helvetica", "", 8)
                if highlight_col is not None and i == highlight_col:
                    self.set_text_color(230, 75, 53)
                    self.set_font("Helvetica", "B", 8)
                self.cell(col_widths[i], 6, str(val), border=1, fill=True, align=align)
            self.ln()
        self.ln(3)


# ========================================================================
# BUILD PDF
# ========================================================================
pdf = PDFReport(orientation="P", unit="mm", format="A4")
pdf.alias_nb_pages()
pdf.set_auto_page_break(auto=True, margin=20)

# --- TITLE PAGE ---
pdf.add_page()
pdf.ln(40)
pdf.set_font("Helvetica", "B", 28)
pdf.set_text_color(44, 62, 80)
pdf.multi_cell(0, 12, TITLE, align="C")
pdf.ln(3)
pdf.set_font("Helvetica", "", 18)
pdf.set_text_color(60, 84, 136)
pdf.multi_cell(0, 10, SUBTITLE, align="C")
pdf.ln(15)

# Key stats box on title page
pdf.set_font("Helvetica", "", 11)
pdf.set_text_color(80, 80, 80)
pdf.multi_cell(0, 6, "Three genomic layers integrated across 4 CHO cell line subsets:", align="C")
pdf.ln(5)

pdf.add_stat_box([
    ("Genomic variants (CHO-K1 vs wild-type hamster)", f"{N_TOTAL:,}"),
    ("Differentially expressed genes (any subset)", f"{N_DEG_ALL:,}"),
    ("Differentially spliced genes (any subset)", f"{N_DAS_ALL:,}"),
    ("", ""),
    ("Triple-hit genes (Variant + DEG + DAS)", f"{N_TRIPLE}"),
    ("Genes in >= 2 omic layers", f"{N_MULTI_OMIC:,}"),
    ("Top priority candidates (score >= 9)", "13"),
])

pdf.ln(10)
pdf.set_font("Helvetica", "I", 10)
pdf.set_text_color(120, 120, 120)
pdf.multi_cell(0, 5, "CHO subsets: Subset 1 (CHO-S), Subset 2 (CHO-K1/S), Subset 3 (CHO-K1/DXB11), Subset 4 (DG44)\n"
               "Assemblies: CriGri_1.0 (CHO-K1) vs CriGri-PICR (wild-type C. griseus)\n"
               "Annotation: NCBI GCF_003668045.1", align="C")

# --- TABLE OF CONTENTS ---
pdf.add_page()
pdf.section_title("Table of Contents")
toc_items = [
    "1. Executive Summary",
    "2. Genomic Variants: CHO-K1 vs Wild-Type Hamster",
    "3. Differential Gene Expression",
    "4. Differential Alternative Splicing",
    "5. Two-Way Integrations",
    "6. Three-Way Integration",
    "7. Subset Consistency Analysis",
    "8. Functional Analysis of Triple-Hit Genes",
    "9. Top Priority Candidate Genes",
    "10. Methods",
    "11. Supplementary Data",
]
for item in toc_items:
    pdf.set_font("Helvetica", "", 11)
    pdf.set_text_color(60, 84, 136)
    pdf.cell(0, 7, item, new_x="LMARGIN", new_y="NEXT")
pdf.ln(5)

# =======================================================================
# SECTION 1: EXECUTIVE SUMMARY
# =======================================================================
pdf.add_page()
pdf.section_title("1. Executive Summary")

pdf.body_text(
    "This report presents a comprehensive multi-omic integration analysis comparing CHO (Chinese Hamster Ovary) "
    "cell lines against Chinese hamster (Cricetulus griseus) ovary tissue. Three genomic layers were integrated:"
)
pdf.bullet_text("Genomic variants: ", "2.1 million SNPs and indels between CHO-K1 and wild-type hamster assemblies")
pdf.bullet_text("Differential expression (DEG): ", "7,526 genes gained, lost, or reduced in CHO vs tissue")
pdf.bullet_text("Differential alternative splicing (DAS): ", "885 genes with significant exon inclusion changes")
pdf.ln(2)

pdf.body_text(
    "203 genes are affected at all three omic layers simultaneously. These triple-hit genes are dominated by "
    "cytoskeleton and cell adhesion genes (19%), chromatin/transcription regulators (11%), and membrane trafficking "
    "genes (7%), reflecting the fundamental remodeling of tissue architecture during CHO cell line establishment."
)
pdf.body_text(
    "The top 5 triple-hit genes (Sptan1, Tns1, Dennd1a, Mprip, Srcap) form an interconnected "
    "cytoskeleton-adhesion-signaling pathway. All 203 genes are protein-coding, and all but one are reduced "
    "(not gained or lost) in CHO, consistent with tissue de-differentiation rather than neoplastic transformation."
)

pdf.add_figure("figures/fig16_full_summary.png",
               "Figure 1. Comprehensive summary panel showing all three omic layers and their integration.", 0.95)

# =======================================================================
# SECTION 2: GENOMIC VARIANTS
# =======================================================================
pdf.add_page()
pdf.section_title("2. Genomic Variants: CHO-K1 vs Wild-Type Hamster")

pdf.body_text(
    f"Assembly-to-assembly alignment (minimap2 asm5) identified {N_TOTAL:,} filtered variants between "
    f"the CHO-K1 genome (CriGri_1.0) and the wild-type Chinese hamster reference (CriGri-PICR). These represent "
    f"fixed lineage differences accumulated during the CHO-K1 derivation history."
)

pdf.add_stat_box([
    ("Total filtered variants", f"{N_TOTAL:,}"),
    ("SNPs", f"{N_SNP:,} ({N_SNP/N_TOTAL*100:.1f}%)"),
    ("Insertions", f"{N_INS:,} ({N_INS/N_TOTAL*100:.1f}%)"),
    ("Deletions", f"{N_DEL:,} ({N_DEL/N_TOTAL*100:.1f}%)"),
    ("Variants in gene body", f"{N_IN_GENE:,} ({N_IN_GENE/N_TOTAL*100:.1f}%)"),
    ("Variants in CDS", f"{N_IN_CDS:,} ({N_IN_CDS/N_TOTAL*100:.1f}%)"),
    ("Genes with any variant", f"{N_VARIANT_GENES:,}"),
    ("Genes with CDS variants", f"{N_CDS_GENES:,}"),
])

pdf.add_figure("figures/fig6_variant_overview.png",
               "Figure 2. Variant overview: (A) type distribution, (B) genomic location, (C) top genes by variant count.", 0.95)

pdf.add_figure("figures/fig6b_scaffold_density.png",
               "Figure 3. Variant density across the top 30 genomic scaffolds.", 0.90)

pdf.add_figure("figures/fig6c_length_vs_variants.png",
               "Figure 4. Gene length vs variant count for protein-coding genes (Spearman correlation).", 0.75)

pdf.add_figure("figures/fig6d_variant_density_top.png",
               "Figure 5. Top 25 protein-coding genes by variant density (variants per kb), normalized for gene length.", 0.80)

# =======================================================================
# SECTION 3: DIFFERENTIAL EXPRESSION
# =======================================================================
pdf.add_page()
pdf.section_title("3. Differential Gene Expression")

pdf.body_text(
    "Gene expression was compared between each of 4 CHO subsets and hamster tissue. Genes were classified as:"
)
pdf.bullet_text("Gained: ", "expressed in CHO but not in tissue")
pdf.bullet_text("Lost: ", "expressed in tissue but not in CHO")
pdf.bullet_text("Reduced: ", "expressed in both but lower in CHO")
pdf.ln(2)

pdf.body_text(
    f"The pattern is overwhelmingly one of loss: only {N_GAINED_COMMON} genes are commonly gained across all 4 subsets, "
    f"while {N_LOST_COMMON} are commonly lost and {N_REDUCED_COMMON:,} are commonly reduced. This is consistent with "
    f"tissue de-differentiation during cell line establishment."
)

# Per-subset table
pdf.section_title("Per-Subset DEG Summary", level=3)
deg_headers = ["Subset", "Gained", "Lost", "Reduced", "Total DEG"]
deg_data = [
    ["CHO-S (S1)", "12", "1,962", "5,090", "7,064"],
    ["CHO-K1/S (S2)", "19", "1,360", "4,174", "5,553"],
    ["CHO-K1/DXB11 (S3)", "58", "1,419", "5,140", "6,617"],
    ["DG44 (S4)", "60", "619", "4,420", "5,099"],
]
pdf.add_data_table(deg_headers, deg_data, col_widths=[38, 28, 28, 28, 28])

pdf.add_figure("figures/fig1_deg_bar.png",
               "Figure 6. Differentially expressed genes per CHO subset.", 0.75)

pdf.add_figure("figures/fig2_deg_upset.png",
               "Figure 7. UpSet plot showing DEG overlap across all 4 CHO subsets.", 0.90)

# =======================================================================
# SECTION 4: DIFFERENTIAL ALTERNATIVE SPLICING
# =======================================================================
pdf.add_page()
pdf.section_title("4. Differential Alternative Splicing")

pdf.body_text(
    f"Alternative splicing (exon skipping) was analysed for each CHO subset vs tissue. Events were considered "
    f"significant at FDR <= 0.05 and |Delta PSI| >= 0.1. A total of {N_DAS_ALL} unique genes show significant "
    f"splicing changes in at least one subset, with {N_DAS_CORE} core DAS genes consistent across all four."
)

pdf.add_figure("figures/fig3_das_bar.png",
               "Figure 8. Significant DAS events and genes per CHO subset.", 0.75)

pdf.add_figure("figures/fig4_das_upset.png",
               "Figure 9. UpSet plot showing DAS gene overlap across subsets.", 0.90)

pdf.add_figure("figures/fig5_delta_psi.png",
               "Figure 10. Delta PSI distributions for significant DAS events in each subset. "
               "Red dashed lines indicate medians.", 0.90)

pdf.add_figure("figures/fig5b_psi_direction.png",
               "Figure 11. Direction of splicing changes: exon inclusion vs exclusion in CHO relative to tissue.", 0.75)

# =======================================================================
# SECTION 5: TWO-WAY INTEGRATIONS
# =======================================================================
pdf.add_page()
pdf.section_title("5. Two-Way Integrations")

pdf.section_title("5.1 DEG x DAS", level=2)
pdf.body_text(
    f"{N_DEG_DAS} genes are both differentially expressed AND alternatively spliced in at least one subset. "
    f"This suggests coordinated transcriptional and post-transcriptional regulation."
)
pdf.add_figure("figures/fig7_deg_das_venn.png",
               "Figure 12. DEG vs DAS overlap per CHO subset (Venn diagrams).", 0.85)

pdf.section_title("5.2 Genomic Variants x DEG", level=2)
pdf.body_text(
    f"{N_VAR_CDS_DEG:,} genes carry CDS variants AND are differentially expressed. This is the largest "
    f"two-way overlap, suggesting that many expression changes may have a genomic basis."
)
pdf.add_figure("figures/fig8_var_deg_venn.png",
               "Figure 13. CDS variant genes vs differentially expressed genes.", 0.65)

pdf.add_figure("figures/fig9b_variant_burden_boxplot.png",
               "Figure 14. Variant burden comparison across DEG categories (Gained/Lost/Reduced). "
               "(A) Total variants in gene body; (B) CDS variants.", 0.90)

pdf.add_figure("figures/fig9e_cds_vs_logfc.png",
               "Figure 15. CDS variant burden vs expression fold change for variant-bearing DEG genes.", 0.75)

pdf.section_title("5.3 Genomic Variants x DAS", level=2)
pdf.body_text(
    f"{N_VAR_DAS} genes carry genomic variants AND are differentially spliced. Variants near splice sites "
    f"could directly cause the observed splicing changes."
)
pdf.add_figure("figures/fig9_var_das_venn.png",
               "Figure 16. Variant genes vs DAS genes.", 0.65)

pdf.section_title("5.4 Delta PSI vs logFC Correlation", level=2)
pdf.body_text(
    "For genes that are both DEG and DAS, the relationship between splicing change magnitude (Delta PSI) "
    "and expression change (logFC) was examined."
)
pdf.add_figure("figures/fig9d_psi_vs_logfc.png",
               "Figure 17. Delta PSI vs logFC for DEG+DAS genes. Spearman correlation shown.", 0.75)

# =======================================================================
# SECTION 6: THREE-WAY INTEGRATION
# =======================================================================
pdf.add_page()
pdf.section_title("6. Three-Way Integration")

pdf.body_text(
    f"{N_TRIPLE} genes are affected at all three omic layers: they carry genomic variants, are differentially "
    f"expressed, AND show altered alternative splicing. All 203 are protein-coding. All but one are classified "
    f"as 'reduced' in CHO (not gained or lost), suggesting these genes retain function but at diminished "
    f"levels - consistent with de-differentiation rather than loss-of-function."
)

pdf.add_figure("figures/triple_hit_venn_with_top13.png",
               "Figure 18. Three-way Venn diagram showing the 203 triple-hit genes at the intersection "
               "of all three omic layers, with the 13 highest-priority genes (score >= 9) detailed below.", 0.80)

pdf.add_figure("figures/fig11_integration_bar.png",
               "Figure 19. Gene counts by omic layer combination.", 0.80)

pdf.add_figure("figures/fig12_heatmap.png",
               "Figure 20. Multi-omic heatmap for the top 50 triple-hit genes showing DEG/DAS status "
               "across subsets and variant presence.", 0.85)

# =======================================================================
# SECTION 7: SUBSET CONSISTENCY
# =======================================================================
pdf.add_page()
pdf.section_title("7. Subset Consistency Analysis")

pdf.body_text(
    "Genes altered in all 4 subsets represent core CHO cell line features, while subset-specific genes "
    "may reflect lineage-specific adaptations (e.g., DG44 has DHFR deletion, DXB11 is radiation-mutagenized)."
)

pdf.add_figure("figures/fig14_subset_consistency.png",
               "Figure 21. Subset consistency: how many of the 4 CHO subsets share each DEG/DAS gene.", 0.90)

# =======================================================================
# SECTION 8: FUNCTIONAL ANALYSIS
# =======================================================================
pdf.add_page()
pdf.section_title("8. Functional Analysis of Triple-Hit Genes")

pdf.body_text(
    "The 203 triple-hit genes were manually curated into functional categories based on known gene functions. "
    "The analysis reveals a coherent biological narrative centered on tissue de-differentiation."
)

pdf.add_figure("figures/fig13_functional_categories.png",
               "Figure 22. Functional categorization of all 203 triple-hit genes.", 0.85)

pdf.section_title("Dominant Pathway: Cytoskeleton-Adhesion-Rho Signaling", level=2)
pdf.body_text(
    "The largest category (38 genes, 19%) encompasses cytoskeletal scaffolding (Sptan1, Epb41, Dst, Dmd, Utrn), "
    "focal adhesion (Tns1, Tns3, Vcl, Pxn, Fn1), cell junctions (Tjp1, Pkp4, Afdn), myosin motors "
    "(Myo6, Myo9a, Myo10, Myo18a), and Rho/Ras GTPase signaling (Arhgef11, Arhgef7, Arhgap29, Dock9). "
    "This pathway maintains tissue-level cell organization - its downregulation, mutation, and splice-form "
    "switching reflect CHO cells no longer needing tissue architecture."
)

pdf.section_title("Chromatin and Transcription (22 genes, 11%)", level=2)
pdf.body_text(
    "Chromatin remodelers (Srcap, Ep400, Bptf, Chd6, Chd8), histone modifiers (Kdm5c, Phf8, Hdac4), "
    "mediator subunits (Med13l, Med23), and key transcription factors (Foxp1, Zeb1, Nfia, Mef2d) are "
    "triple-hit genes. Notably, Zeb1 is a master regulator of epithelial-mesenchymal transition (EMT), "
    "consistent with the EMT-like de-differentiation of CHO cells."
)

pdf.section_title("Membrane Trafficking (15 genes, 7%)", level=2)
pdf.body_text(
    "Endocytic machinery (Dennd1a, Cltc, Eps15l1, Numb), ER-Golgi transport (Sec16a, Sec24b), "
    "Golgi structure (Golga4, Golgb1), and kinesin motors (Kif13a, Kif13b) are affected. These changes "
    "may impact protein secretion capacity - directly relevant for CHO biomanufacturing."
)

pdf.section_title("Autophagy and Protein Quality Control (10 genes, 5%)", level=2)
pdf.body_text(
    "Becn1, Atg4d, Tecpr2, Wdfy3, and Optn (all autophagy components) plus E3 ubiquitin ligases "
    "(Huwe1, Ubr4, Ube3a) are triple-hit genes. Altered autophagy may affect CHO cell line viability "
    "and response to bioreactor stress."
)

pdf.section_title("Glycosylation (3 genes)", level=2)
pdf.body_text(
    "St6galnac6 (sialyltransferase), Csgalnact2 (GalNAc transferase), and Pigg (GPI anchor biosynthesis) "
    "are triple-hit genes. These are of particular relevance for therapeutic protein production, as they "
    "directly affect product glycan profiles and may explain CHO-specific glycosylation patterns."
)

# Functional categories table
func_headers = ["Category", "Genes", "% of 203", "Key Genes"]
func_rows = [
    ["Cytoskeleton / Adhesion", "29", "14.3%", "Sptan1, Tns1, Vcl, Pxn, Dmd, Tjp1, Fn1"],
    ["Rho/Ras Signaling", "9", "4.4%", "Arhgef11, Arhgef7, Dock9, Asap2"],
    ["Membrane Trafficking", "15", "7.4%", "Dennd1a, Cltc, Sec16a, Golga4, Kif13a"],
    ["Chromatin / Transcription", "22", "10.8%", "Srcap, Ep400, Kdm5c, Foxp1, Zeb1"],
    ["Autophagy / Protein QC", "10", "4.9%", "Becn1, Atg4d, Optn, Huwe1, Ubr4"],
    ["Glycosylation", "3", "1.5%", "St6galnac6, Csgalnact2, Pigg"],
    ["Other", "115", "56.7%", ""],
]
pdf.add_data_table(func_headers, func_rows, col_widths=[40, 18, 20, 72])

# =======================================================================
# SECTION 9: TOP CANDIDATE GENES
# =======================================================================
pdf.add_page()
pdf.section_title("9. Top Priority Candidate Genes")

pdf.body_text(
    "A multi-omic priority score was computed for each triple-hit gene: "
    "Score = N_DEG_subsets + N_DAS_subsets + 2 x (has CDS variant). The 13 genes scoring >= 9 "
    "represent the highest-confidence candidates for functional divergence between CHO and hamster tissue."
)

# Top 13 table
top13 = pd.read_csv('results/triple_hit_genes_scored.csv')
top13 = top13[top13['score'] >= 9]
t13_headers = ["Gene", "Total Var", "CDS Var", "DEG Cat.", "DEG Sub.", "DAS Sub.", "Score"]
t13_rows = []
for _, r in top13.iterrows():
    t13_rows.append([
        r['Gene'], str(r['Total_Variants']), str(r['CDS_Variants']),
        r['DEG_Categories'], f"{r['N_DEG_Subsets']}/4", f"{r['N_DAS_Subsets']}/4", str(r['score'])
    ])
pdf.add_data_table(t13_headers, t13_rows, col_widths=[24, 20, 20, 22, 22, 22, 20], highlight_col=6)

pdf.section_title("Top 5 Gene Pathway Connection", level=2)
pdf.body_text(
    "The top 4 scoring genes (score 10) form an interconnected cytoskeleton-adhesion pathway:\n\n"
    "  Sptan1 (spectrin alpha) -- membrane scaffold, 5 CDS variants\n"
    "  Tns1 (tensin 1) -- focal adhesion / integrin-actin link, 2 CDS variants\n"
    "  Mprip -- RhoA / myosin phosphatase / actomyosin contractility, 2 CDS variants\n"
    "  Dennd1a -- Rab35 GEF / endocytic recycling of adhesion receptors, 1 CDS variant\n\n"
    "Srcap (score 9, 15 CDS variants) sits upstream as a chromatin remodeler controlling expression of "
    "these structural genes."
)

pdf.add_figure("figures/fig15_candidate_ranking.png",
               "Figure 23. Top 30 candidate genes ranked by multi-omic priority score. "
               "Red = has CDS variants; blue = gene-body variants only.", 0.80)

pdf.add_figure("figures/triple_hit_score_ge9_detail.png",
               "Figure 24. Detailed multi-omic profiles for all 13 genes with score >= 9. "
               "Panels show variant distribution, expression logFC, and Delta PSI per subset.", 0.95)

# =======================================================================
# SECTION 10: METHODS
# =======================================================================
pdf.add_page()
pdf.section_title("10. Methods")

pdf.section_title("10.1 Genome Assemblies", level=2)
pdf.body_text(
    "Two genome assemblies were compared:\n"
    "  - Query: CHO-K1 cell line genome (CriGri_1.0, Ensembl release 105)\n"
    "  - Reference: Wild-type Chinese hamster (CriGri-PICR, Ensembl release 105)\n\n"
    "CriGri-PICR was selected as the reference because it represents the highest-quality assembly for "
    "C. griseus, with chromosome-level scaffolding."
)

pdf.section_title("10.2 Variant Calling", level=2)
pdf.body_text(
    "Variants were identified by whole-genome assembly alignment using minimap2 v2.28 with the asm5 preset "
    "(designed for assemblies with <5% divergence) and the --cs flag for variant calling. The alignment "
    "produced a PAF (Pairwise mApping Format) file.\n\n"
    "Variant calling was performed with paftools.js (bundled with minimap2) using the following parameters:\n"
    "  - Minimum alignment length: 10,000 bp (-l 10000)\n"
    "  - Minimum alignment length for confident calls: 50,000 bp (-L 50000)\n"
    "  - Minimum mapping quality: 60 (-q 60)\n\n"
    "The resulting VCF was filtered to QUAL >= 40 and non-missing ALT alleles. This approach captures "
    "fixed lineage differences between the assemblies, not heterozygous variants within a CHO-K1 population."
)

pdf.section_title("10.3 Variant Annotation", level=2)
pdf.body_text(
    "Variants were mapped to genes using the NCBI GFF3 annotation for CriGri-PICR (GCF_003668045.1). "
    "GenBank scaffold IDs (RAZU...) in the VCF were converted to RefSeq IDs (NW...) using the NCBI "
    "assembly report.\n\n"
    "For each variant, overlapping gene bodies, exons, and CDS regions were identified using interval "
    "trees (intervaltree library). Variants were classified as intergenic, intronic, exonic (non-CDS), "
    "or CDS based on their overlap with annotated features."
)

pdf.section_title("10.4 Differential Gene Expression", level=2)
pdf.body_text(
    "Gene expression was compared between each of 4 CHO cell line subsets and hamster tissue samples. "
    "Expression categories were defined using a binary classification system:\n"
    "  - Cutoff: 1 (expression threshold)\n"
    "  - Proportion: 0.85 (fraction of samples required)\n\n"
    "Genes were classified as:\n"
    "  - Gained: Expressed in CHO (>= cutoff in >= 85% samples) but Non-expressed in tissue\n"
    "  - Lost: Non-expressed in CHO but Expressed in tissue\n"
    "  - Reduced: Expressed in both but with significantly lower expression in CHO\n\n"
    "Statistical testing for the Reduced category used limma, with logFC and adjusted P-values reported. "
    "The 4 CHO subsets represent different cell line backgrounds:\n"
    "  Subset 1: CHO-S\n"
    "  Subset 2: CHO-K1, CHO-S\n"
    "  Subset 3: CHO-K1, DXB11\n"
    "  Subset 4: DG44"
)

pdf.section_title("10.5 Differential Alternative Splicing", level=2)
pdf.body_text(
    "Alternative splicing events (exon skipping / SE events) were quantified between each CHO subset "
    "and tissue using rMATS-style analysis. For each exon skipping event, junction read counts "
    "(inclusion junction counts IJC and skipping junction counts SJC) were used to calculate "
    "Percent Spliced In (PSI) values.\n\n"
    "Events were considered significant if they met both thresholds:\n"
    "  - FDR <= 0.05 (Benjamini-Hochberg corrected)\n"
    "  - |Delta PSI| >= 0.1 (at least 10% inclusion level difference)\n\n"
    "Delta PSI = PSI(CHO) - PSI(Tissue), where positive values indicate higher exon inclusion "
    "in CHO and negative values indicate higher exon skipping in CHO."
)

pdf.section_title("10.6 Multi-Omic Integration", level=2)
pdf.body_text(
    "Integration was performed at the gene symbol level. Gene names were normalized by stripping "
    "isoform suffixes (e.g., 'Sptan1_1' -> 'Sptan1') to enable matching across datasets.\n\n"
    "Three integration levels were computed:\n"
    "  - Two-way: DEG+DAS, Variant+DEG, Variant+DAS\n"
    "  - Three-way: genes present in all three layers (Variant AND DEG AND DAS)\n\n"
    "A multi-omic priority score was computed for triple-hit genes:\n"
    "  Score = N_DEG_subsets + N_DAS_subsets + 2 x has_CDS_variant\n\n"
    "  where N_DEG_subsets and N_DAS_subsets count the number of CHO subsets (out of 4) in which "
    "the gene is DEG or DAS, and has_CDS_variant is 1 if the gene carries at least one CDS variant.\n\n"
    "Statistical enrichment of CDS variants in DEG genes was tested using Fisher's exact test."
)

pdf.section_title("10.7 Functional Categorization", level=2)
pdf.body_text(
    "Triple-hit genes were manually curated into functional categories based on established gene "
    "functions from UniProt, NCBI Gene, and published literature. Categories were defined by "
    "molecular function and cellular process: cytoskeleton/cell adhesion, Rho/Ras signaling, "
    "membrane trafficking, chromatin/transcription, autophagy/protein quality control, and glycosylation."
)

pdf.section_title("10.8 Software and Tools", level=2)
pdf.body_text(
    "  - minimap2 v2.28: Assembly-to-assembly alignment\n"
    "  - paftools.js: Variant calling from PAF alignments\n"
    "  - Python 3: Data analysis and visualization\n"
    "  - pandas: Data manipulation\n"
    "  - matplotlib / seaborn: Figure generation\n"
    "  - matplotlib-venn: Venn diagrams\n"
    "  - intervaltree: Genomic interval operations\n"
    "  - scipy: Statistical testing (Fisher's exact, Spearman correlation)\n"
    "  - fpdf2: PDF report generation"
)

pdf.section_title("10.9 Caveats and Limitations", level=2)
pdf.body_text(
    "  1. Assembly-based variant calling captures fixed differences between assemblies. It misses "
    "heterozygous variants within CHO-K1 populations and variants in repetitive regions where "
    "assemblies are unreliable.\n\n"
    "  2. Variants are called from CHO-K1 only. Other CHO lineages (DG44, DXB11, CHO-S) may carry "
    "additional or different variants not captured here.\n\n"
    "  3. Gene name matching across datasets relies on NCBI gene symbols. Some genes may be missed "
    "due to naming inconsistencies between annotation versions.\n\n"
    "  4. Variant functional impact was classified by genomic location (CDS/exonic/intronic) only. "
    "Full consequence prediction (missense, synonymous, frameshift, splice-site) would require "
    "VEP (Variant Effect Predictor) annotation, which was not performed in this analysis.\n\n"
    "  5. The DAS analysis covers exon skipping events only. Other splicing types (alternative 5'/3' "
    "splice sites, intron retention, mutually exclusive exons) were not included."
)

# =======================================================================
# SECTION 11: SUPPLEMENTARY DATA
# =======================================================================
pdf.add_page()
pdf.section_title("11. Supplementary Data")

pdf.body_text("The following supplementary files are provided:")
pdf.bullet_text("results/triple_hit_genes_scored.csv: ", "All 203 triple-hit genes with priority scores")
pdf.bullet_text("results/gene_variant_counts_full.csv: ", "Variant counts for all 10,744 genes with variants")
pdf.bullet_text("results/multi_omic_summary.csv: ", "All 4,072 genes affected in >= 2 omic layers")
pdf.bullet_text("results/CHO_vs_Tissue_Integration_Results.xlsx: ", "Multi-sheet Excel with all results")
pdf.bullet_text("CHO_vs_Tissue_Report.html: ", "Interactive HTML version of this report with embedded figures")
pdf.bullet_text("figures/: ", "All 38 publication-quality PNG figures at 200 DPI")

pdf.ln(5)

# Supplementary table: all 203 triple-hit genes (first 50)
pdf.section_title("Table S1: Triple-Hit Genes (top 50 by priority score)", level=2)
triple_all = pd.read_csv('results/triple_hit_genes_scored.csv')
t_headers = ["Gene", "Variants", "CDS", "Category", "DEG", "DAS", "Score"]
t_rows = []
for _, r in triple_all.head(50).iterrows():
    t_rows.append([
        r['Gene'], str(r['Total_Variants']), str(r['CDS_Variants']),
        r['DEG_Categories'], f"{r['N_DEG_Subsets']}/4", f"{r['N_DAS_Subsets']}/4", str(r['score'])
    ])
pdf.add_data_table(t_headers, t_rows, col_widths=[24, 22, 18, 22, 22, 22, 20], highlight_col=6)

# ========================================================================
# SAVE
# ========================================================================
output_path = "CHO_vs_Tissue_Report.pdf"
pdf.output(output_path)
print(f"PDF report saved: {output_path}")
print(f"Pages: {pdf.page_no()}")
