<!--
================================================================
report.md — working manuscript draft for iteration
Source: CHO_Regulatory_Consensus (1).pdf
Last consolidated: 2026-05-19

HOW TO USE
* This file is the editable counterpart of the PDF manuscript.
* Numbers in **bold** are quantitative claims — every one of these is
  cross-referenced to a CSV in supplementary_materials/.
* `<!-- TODO: ... -->` comments mark open issues from the critical review.
* `<!-- FIG: ... -->` markers indicate where figures sit in the final
  layout; figure files live in supplementary_materials/06_figures/.
================================================================
-->

# Regulatory consensus across genome, transcriptome, and splicing reveals convergent disruption of chromatin silencing, tissue architecture, and secretion in CHO cell lines

**Authors:** Nikshep Grampurohit, Deepikka Senthilkumar, Meiyappan Lakshmanan
**Affiliation:** Indian Institute of Technology Madras

---

<!-- OPEN ISSUES (from the critical review pass — fix before submission) -->
<!--
1. Reframe filtering-power claim: under realistic 14,641-gene universe the
   203 are at chance. Move emphasis to pathway-level coherence + the
   anti-correlation residual interpretation.
2. Report the Fisher OR = 0.530, p = 6.6e-62 result in the Results section
   (currently buried — Methods promises the test but never reports it).
3. "All but one are downregulated" — misleading. 202 are `reduced`, 1 is
   `lost,reduced`. All 203 are downregulated. Rewrite as: "202 are
   attenuated; one is fully lost in some lineages."
4. Variant lineage mismatch: CHO-K1-only variants combined with 4-lineage
   DEG/DAS. Either acknowledge upfront or restrict to CHO-K1.
5. DAS is exon-skipping only — disclose in caveats paragraph and rename
   throughout from "alternative splicing" to "exon skipping".
6. No VEP annotation on the 11,128 CDS variants. Stratify by predicted
   impact before final ranking.
7. Figure 4 Venn (V-only = 6,939) disagrees with Figure 5 (V-only = 6,830)
   — regenerate one or the other.
8. Quantify "shifted toward exon exclusion": X of 885 events have dPSI<0.
9. Pathway-enrichment p-value for the H3K9 axis (3 of 13 priority genes).
10. Compute overlap with Raab et al. 2024 (392 targets) and Hefzi et al.
    2016 / Gutierrez et al. 2020 secretory hits.
11. Add length-normalized variant priority score as a robustness check.
-->

## Abstract

Chinese Hamster Ovary (CHO) cell lines underpin the majority of biotherapeutic
production. Systematic comparison between Chinese Hamster Ovary (CHO) cell
lines and their tissue progenitor provides a principled route to identify
evolutionary changes that directly shape biopharmaceutical production
phenotypes, yet these changes remain poorly characterised at the level of
coordinated regulatory remodeling. We introduce a consensus-based regulatory
integration framework that jointly analyses genomic variation, gene
expression, and alternative splicing across four CHO lineages. While
thousands of genes are altered within individual regulatory layers, enforcing
cross-axis agreement collapses this space to **203 genes** simultaneously
perturbed across all three dimensions: we term these "triple-hit" genes. A
composite scoring function prioritising cross-lineage consistency and
coding-sequence disruption further reduces this set to **13 high-confidence
candidates**. These candidates resolve into three functionally coherent
modules with direct implications for biomanufacturing: (1) the
Tnrc18–Znf644–Srcap chromatin axis, where three independent nodes of the H3K9
methylation pathway converge on a single function — endogenous retrovirus
silencing — whose failure drives the RVLP regulatory burden that costs the
industry millions annually; (2) a convergent cytoskeleton–adhesion axis
involving Sptan1, Tns1, and Mprip, where the coordinated dismantling of
tissue architecture offers engineering targets for reducing metabolic burden
in suspension culture; and (3) a secretory pathway module comprising Sec16a,
Stx18, and Dennd1a whose hard-wired remodeling may impose fundamental
constraints on recombinant protein secretion capacity. Together, these
results demonstrate that enforcing cross-axis regulatory consensus provides a
principled mechanism for isolating evolutionarily constrained signals,
yielding actionable targets for rational CHO cell line engineering.

<!-- TODO: rewrite abstract to lead with the methodological contribution
     (cross-axis consensus framework) and acknowledge the
     anti-correlation finding rather than only the convergence story. -->

---

## Introduction

Chinese Hamster Ovary (CHO) cells produce approximately **70%** of all
approved biotherapeutic proteins, including monoclonal antibodies, fusion
proteins, and coagulation factors (Walsh 2018; Tihanyi and Nyitray 2020).
Their dominance rests on a favourable safety profile, human-compatible
glycosylation, and decades of process optimisation (De Jesus and Wurm 2011;
Kim et al. 2012). Despite this centrality, the molecular transformation from
tissue-derived explant to immortalised, suspension-adapted manufacturing
system remains poorly characterised at the level of coordinated regulatory
change. Consequently, the functional impact of gene-level changes on process
performance, product quality, and regulatory compliance remains largely
unresolved. This gap reflects a fundamental limitation: existing analyses
treat regulatory layers independently, despite each representing a partial
and noisy projection of the same underlying cellular state.

The genomic landscape of CHO cells has come into progressively sharper focus
since the first CHO-K1 draft genome (Xu et al. 2011), through the Chinese
hamster nuclear genome (Lewis et al. 2013; Brinkrolf et al. 2013), a
high-quality meta-assembly (Rupp et al. 2018), and the chromosome-scale PICRH
build (Kremkow and Lee 2020). Comparative studies have documented chromosomal
rearrangements, copy number variation, and retroviral element mobilisation
across CHO lineages (Feichtinger et al. 2016; Vcelar et al. 2018; Kaas et al.
2015). Transcriptomic and proteomic studies have separately identified
expression signatures associated with productivity (Kang et al. 2014;
Lakshmanan et al. 2019), and genome-scale metabolic models have integrated
some of these layers (Hefzi et al. 2016; Gutierrez et al. 2020). A
cross-species comparison against plasma cells identified 392 engineering
targets (Raab et al. 2024), and compartmentalised proteomic profiling of
high- versus low-producing clones revealed secretory pathway bottlenecks
(Romero-Garcia et al. 2021).

Despite this wealth of profiling data, most studies examine individual
regulatory layers in isolation and the resulting target lists remain large
and largely unvalidated. Transcriptomics alone cannot distinguish hard-wired
genomic divergence from reversible regulatory plasticity. Variant calling
alone cannot identify which mutations are functional. Alternative splicing,
though a major source of proteomic diversity (Wang et al. 2008; Baralle and
Giudice 2017), has received almost no attention in CHO biology. The result
is an abundance of observational data but a scarcity of mechanistic
insight — what Masson et al. (2023) have characterised as the gap between
observational and actionable biology in biomanufacturing.

Experience from other production systems suggests that the missing
ingredient is not more profiling but regulatory consensus — requiring
agreement across independent dimensions of gene regulation rather than
aggregating signals from unrelated data types. In *Escherichia coli*,
integration over more than two regulatory layers consistently outperformed
individual predictors and reduced false discovery rates, with the critical
insight that performance gains came not from data volume but from
cross-layer concordance (Kim et al. 2016). In *Saccharomyces cerevisiae*,
Design–Build–Test–Learn cycles that enforced agreement between transcriptomic
and metabolomic predictions identified pathway bottlenecks invisible to
either layer alone (Geiselman et al. 2020; Amer and Baidoo 2021). In cancer
genomics, the convergence of mutations, expression changes, and splicing
alterations on individual genes has been the principal method for
distinguishing driver from passenger events — a problem structurally
identical to ours (Vogelstein et al. 2013; Lawrence et al. 2014). The common
lesson is that the power of multi-layer analysis lies not in having many
types of data, but in using their intersection as a filter: a gene altered
at one level may be noise, but a gene altered concordantly at three
independent regulatory levels is almost certainly under genuine selective
pressure.

We apply this regulatory consensus logic to CHO cell biology. Genes
simultaneously altered at the genomic, transcriptomic, and
post-transcriptional levels — carrying coding sequence variants, showing
differential expression versus tissue, and exhibiting altered splicing —
represent the highest-confidence candidates for genuine evolutionary
remodeling during cell line establishment. Here we identify **203** such
triple-hit genes from which **13** highest-priority candidates emerge
(Figure 1, Table 1). Through three case studies with direct manufacturing
relevance — a chromatin silencing axis (Tnrc18, Znf644, Srcap), cytoskeletal
remodeling (Sptan1, Tns1, Mprip), and secretory pathway capacity (Sec16a,
Stx18, Dennd1a) — we demonstrate that enforcing cross-axis regulatory
consensus reveals functionally coherent gene sets that illuminate both the
biology of CHO cell line establishment and actionable engineering targets
for the biopharmaceutical industry.

<!-- TODO: soften the "independent regulatory levels" claim — the Fisher
     test shows DEG and CDS variants are anti-correlated, so the layers
     are NOT independent in this dataset. Either acknowledge upfront or
     reframe as "partially correlated but complementary". -->

---

## Results

### Three-axis regulatory integration reveals 203 triple-hit genes

Assembly-to-assembly alignment of the CHO genome against the wild-type
Chinese hamster reference identified **2,102,522** filtered variants,
predominantly SNPs (**74.1%**), with insertions and deletions comprising the
remainder (Figure 2A–B). Roughly a third fell within gene bodies, but only
**11,128 (0.5%)** landed in coding sequences, affecting **3,731** genes
(Figure 2C).

Differential expression analysis across four CHO lineages versus hamster
ovary tissue identified **7,526** differentially expressed genes (Figure 3),
with an overwhelming pattern of loss: only **4** genes were commonly gained,
while **464** were commonly lost and **3,077** commonly reduced — consistent
with progressive de-differentiation rather than gain-of-function
transformation. Alternative splicing analysis identified a further **885**
genes with significant exon skipping changes, systematically shifted toward
exon exclusion in CHO relative to tissue.

<!-- TODO: replace "3,000 commonly reduced" with exact 3,077; add the
     fraction of 885 events with delta-PSI < 0. -->

Enforcing cross-axis agreement across all three regulatory layers of genomic
variants, differential expression, and altered splicing collapsed this space
to **203** genes simultaneously perturbed in all three dimensions
(Figure 4). All 203 are protein-coding. 202 are attenuated (reduced
expression in CHO) and one is fully lost in some lineages and reduced in
others — none are gained. The distribution of genes across layer
combinations (Figure 5) illustrates the filtering power of the consensus
requirement: the vast majority of genes altered in any single layer do not
survive.

<!-- TODO: replace "all but one are downregulated" with the corrected
     phrasing above. -->

A composite priority score integrating subset consistency and coding-sequence
variant status yielded **13** genes at the top of the ranking (Table 1;
Figures 7–8). The top four (Sptan1, Tns1, Dennd1a, Mprip) form a functionally
interconnected cytoskeleton–adhesion–signalling pathway. The remaining nine
span chromatin regulation (Srcap, Tnrc18, Znf644), membrane trafficking
(Sec16a, Stx18, March8), and diverse structural and signalling functions
(Mroh1, Ubox5, Zdhhc1). That an unbiased quantitative filter independently
converges on functionally connected gene sets — rather than a random scatter
of the genome — is the strongest evidence that the consensus approach
selects for biologically meaningful remodeling.

<!-- TODO: report the Fisher exact test for CDS variant enrichment in DEG
     genes here: OR = 0.530, p = 6.6 × 10⁻⁶² — note that CDS variants are
     significantly DEPLETED in DEG genes. Reframe the 203 as the
     exceptional anti-correlation residual rather than as evidence of
     active selection. -->

<!-- TODO: insert subsection or paragraph reporting null-test results
     (permutation under realistic universe). -->

### Pathway-level coherence of the triple-hit set

Manual curation of all 203 triple-hit genes revealed coordinated pathway
remodeling rather than random gene-level hits (Figure 6). The largest
category was cytoskeleton and cell adhesion (**29** genes), spanning the
full mechanical hierarchy from membrane scaffolding (spectrins, band 4.1)
through extracellular matrix contacts (fibronectin, integrins) and
intercellular junctions (ZO-1, plakophilin) to molecular motors (myosins)
and their upstream Rho/Ras GTPase regulators (**9** additional genes).
This pathway maintains the organised three-dimensional architecture of
tissue — its systematic attenuation reflects the transition from a
structured organ to a free-floating suspension culture.

Chromatin and transcription regulators formed the second largest group
(**22** genes), encompassing ATP-dependent remodelers (Srcap, Ep400, Bptf,
Chd6, Chd8), histone-modifying enzymes (Kdm5c, Phf8, Hdac4), mediator
subunits (Med13l, Med23), and transcription factors including Zeb1, the
master regulator of epithelial-mesenchymal transition (Vandewalle et al.
2009). Membrane trafficking genes (**15**) covered the full
ER-to-Golgi-to-plasma membrane axis. Autophagy and protein quality control
genes (**10**) included core autophagy machinery (Becn1, Atg4d, Wdfy3, Optn)
and E3 ubiquitin ligases (Huwe1, Ubr4, Ube3a). Three glycosylation
genes — St6galnac6, Csgalnact2, and Pigg — are directly relevant to
therapeutic glycoprotein quality and suggest that CHO glycosylation
divergence has a genomic, not merely transcriptional, basis.

---

### Case Study 1: The H3K9 chromatin silencing axis and the endogenous retrovirus problem

The most striking convergence within the 13 priority genes is the presence
of three independent components of the H3K9 methylation pathway: Znf644,
Tnrc18, and Srcap. These genes were identified through an unbiased
quantitative filter applied across all three regulatory layers. That three
of 13 survivors operate in a single chromatin silencing pathway is not an
artefact of the scoring system — it is a biological signal. This convergence
points to a specific, mechanistically coherent defect in CHO cells: the
failure of heterochromatin-mediated proviral silencing.

<!-- TODO: compute hypergeometric p-value for 3/13 H3K9 pathway hits
     against KEGG/Reactome — this would convert the qualitative claim
     into a quantitative one. -->

The pathway operates as follows. Znf644 recruits the G9a/GLP
methyltransferase complex to specific genomic loci, guiding the deposition
of H3K9me2 — the substrate from which H3K9me3 is subsequently generated by
SETDB1 and SUV39H enzymes (Bian et al. 2015; Olsen et al. 2016). Without
ZNF644, G9a/GLP loses locus-specific targeting and H3K9me2 levels drop at
regulated promoters. Tnrc18 operates downstream: its BAH domain reads the
resulting H3K9me3 mark and recruits co-repressor complexes to enforce
transcriptional silencing, with particular specificity for ERV class I
elements (Zhao et al. 2023). Srcap deposits the histone variant H2A.Z into
nucleosomes at regulatory regions, modulating chromatin accessibility and
the boundary between active and repressed domains (Ruhl et al. 2006; Wong
et al. 2007). All three genes are triple-hit (Figure 8). The CHO genome
has accumulated multi-level disruption at every node — from mark deposition
guidance (Znf644), through mark reading and enforcement (Tnrc18), to
chromatin accessibility regulation (Srcap).

This matters because CHO cells constitutively produce type-C retrovirus-like
particles (RVLPs) from endogenous proviral sequences, and RVLP clearance is
a central regulatory requirement for every CHO-derived biotherapeutic
(Anderson et al. 1991; Lie et al. 1994; ICH 2024). The proviral sequences
responsible are normally silenced by H3K9me3-dependent heterochromatin (Rowe
et al. 2010; Yang et al. 2015). The practical question of why this silencing
fails in CHO cells has persisted for decades. Our data provide a concrete
mechanistic answer: the chromatin machinery responsible for establishing,
reading, and enforcing H3K9-mediated proviral silencing is compromised at
three independent nodes.

The Zhao et al. 2023 discovery that TNRC18 is the primary H3K9me3 reader
for ERV1 silencing — the very class that includes CHO proviral
sequences — transforms this from an abstract chromatin observation into a
testable hypothesis with direct regulatory relevance. When TNRC18 function
was disrupted in mouse models, ERVs were derepressed and viral mimicry was
activated. Canonical H3K9me3 readers such as HP1 and MPP8 could not
compensate (Maksakova et al. 2011; Zhao et al. 2023). But the problem
extends beyond Tnrc18 alone: even if Tnrc18 were restored, the upstream
delivery of H3K9me2 is itself compromised through Znf644 disruption,
potentially reducing the substrate available for conversion to the H3K9me3
mark that Tnrc18 needs to read.

Current strategies for managing RVLP burden focus on downstream clearance
validation or direct disruption of proviral sequences by CRISPR or shRNA
(Stuible et al. 2025). The latter is technically challenging given hundreds
of similar proviral sequences and IP uncertainty around CRISPR-modified
production lines (Storz 2024). Our findings suggest an alternative: restore
the chromatin silencing machinery that evolution designed to keep proviral
sequences quiet. Overexpression or variant correction of Tnrc18 and Znf644
could re-establish H3K9-mediated silencing across multiple proviral loci
simultaneously, addressing the root cause rather than treating symptoms.
Such a strategy could simplify viral clearance validation under ICH Q5A(R2)
and reduce the regulatory burden that adds millions in cost and months in
timeline to every CHO-derived biologic.

This case study exemplifies the power of regulatory consensus integration.
A single-layer analysis would note that these genes are reduced — but so
are thousands of others. Only the three-axis filter, requiring concordant
genomic, transcriptomic, and post-transcriptional evidence, compresses the
search space enough for the independent emergence of three nodes of a
single pathway to become visible as a convergent signal.

<!-- TODO: in light of the OR = 0.53 anti-correlation finding, soften
     "concordant" to "co-occurring against the genome-wide anti-correlation
     trend" — that framing is honest and still rhetorically strong. -->

---

### Case Study 2: Dismantling tissue architecture — engineering opportunities in suspension culture

Three of the four top-scoring triple-hit genes — Sptan1, Tns1, and Mprip —
form a functionally interconnected cytoskeleton–adhesion–contractility
pathway (Figure 8). Rather than independent mutational events, these
constitute the coordinated dismantling of a tissue-architecture module
whose reduction has both enabled suspension growth and imposed residual
metabolic costs amenable to further engineering.

Sptan1 encodes alpha-II spectrin, the major non-erythroid spectrin forming
a sub-membranous scaffold linking the plasma membrane to the actin
cytoskeleton (Machnicka et al. 2014). Tns1 bridges integrins to actin at
focal adhesions, regulating integrin turnover and mechanotransduction (Lo
2004; Liao and Lo 2021). Mprip connects RhoA-ROCK signalling to myosin
phosphatase, providing spatial control of contractility (Muranyi et al.
2001). Together, these span the complete tissue-organisation pathway from
membrane scaffold through integrin-actin link to contractile machinery.

The broader triple-hit set reinforces this picture: vinculin, paxillin,
fibronectin, ZO-1, dystrophin, utrophin, and band 4.1 are all triple-hit
genes. Upstream Rho/Ras GTPase regulators (Arhgef11, Arhgef7, Arhgap29,
Dock9, Asap2) are co-remodeled with structural effectors. This is not random
drift but systematic disassembly of a tissue-architecture program that
became dispensable once cells transitioned to suspension culture.

From a biomanufacturing perspective, the key observation is that these genes
are downregulated rather than deleted. CHO cells continue to express
attenuated adhesion machinery that serves no function in a bioreactor but
consumes metabolic resources. Genome-scale metabolic modeling has shown
that highly secretory CHO cells adaptively reduce costly host cell proteins
to accommodate recombinant protein production (Gutierrez et al. 2020). The
residual adhesion program represents an unoptimised cost center that
natural selection in culture has only partially addressed. Targeted further
reduction of dispensable adhesion components could redirect resources
toward product synthesis — conceptually similar to genome minimisation
approaches successful in microbial manufacturing (Hashimoto et al. 2005),
adapted to the mammalian context through targeted removal of tissue-specific
programs. Understanding which adhesion components carry coding sequence
variants that alter binding properties could inform strategies for
controlling aggregation behaviour.

---

### Case Study 3: Hard-wired constraints on the secretory pathway

The third case study addresses the secretory pathway module — Sec16a, Stx18,
Dennd1a — which bears most directly on what CHO cells are used for:
secreting recombinant proteins at industrial scale.

Sec16a encodes the scaffold protein defining endoplasmic reticulum exit
sites (ERES), the domains from which COPII-coated vesicles bud to transport
secretory cargo to the Golgi (Connerly et al. 2005; Watson et al. 2006).
Its abundance determines ERES number and activity (Tillmann et al. 2015).
In yeast, moderate SEC16 overexpression increases protein secretion by
generating additional ERES (Budnik and Stephens 2009), while its loss
blocks vesicular transport entirely (Novick et al. 1980). The reduction
and coding sequence alteration of Sec16a in CHO cells suggests a
fundamental change in ER export capacity relative to tissue.

Stx18 mediates retrograde Golgi-to-ER transport, recycling chaperones and
coat components from post-ER compartments (Hatsuzawa et al. 2000; Hirose
et al. 2004). Its reduction implies diminished retrograde recycling — a
potential bottleneck since ER folding capacity depends on efficient
chaperone retrieval.

Dennd1a controls endocytic recycling through Rab35 activation, directing
membrane component return to the plasma membrane (Allaire et al. 2010;
Marat and McPherson 2010; Kouranti et al. 2006). Its reduction may
constrain membrane lipid recycling needed for vesicle biogenesis — linking
endocytic and secretory pathways in a shared bottleneck.

The practical implication is that the secretory infrastructure has been
remodelled through hard-wired genomic changes that predated and may
constrain engineering efforts. When scientists overexpress a recombinant
antibody, the resulting ER stress may reflect not only foreign protein
burden but reduced baseline capacity encoded in these triple-hit genes.
Genome-scale secretory pathway models (Gutierrez et al. 2020; Lund et al.
2017) assume wild-type pathway components. Our data suggest CHO cells work
with compromised versions of key secretory machinery — and rational
engineering may need to address underlying coding sequence variants, not
just expression levels.

The three glycosylation-related triple-hit genes — St6galnac6, Csgalnact2,
and Pigg — extend this into product quality. These enzymes directly
determine glycan profiles on therapeutic proteins, and CHO glycosylation
differences from human cells are a persistent challenge (Stanley 2011;
Amann et al. 2019). Finding them in the triple-hit set suggests CHO
glycosylation divergence has a multi-level genomic basis — not merely
differential expression of intact enzymes, but enzymes that are themselves
mutated and alternatively spliced.

---

## Discussion

The consensus-based regulatory integration framework yields a qualitatively
different kind of target list from single- or two-layer analyses. Any
individual regulatory layer contains substantial noise. Requiring
simultaneous presence across all three layers reduces thousands of
candidates to **203** triple-hit genes and further to **13** priority
candidates. The biological coherence of the result — chromatin/ERV
silencing, cytoskeleton/adhesion, secretory pathway — validates the
approach: these are not random genes but functionally connected components
of the pathways most relevant to the transition from tissue to cell line
and to the manufacturing applications that follow.

The most compelling validation comes from Case Study 1, where three of 13
priority genes independently converge on the H3K9 methylation pathway. No
prior knowledge of this pathway was used in the scoring; the filter
operates purely on quantitative criteria. That it recovers a mechanistically
coherent chromatin silencing axis with a direct connection to the
decades-old RVLP problem demonstrates that regulatory consensus integration
can surface biology invisible to existing approaches.

A critical finding is that nearly all triple-hit genes are downregulated
rather than deleted. CHO cells have attenuated tissue-specific programs
without removing them, leaving these genes available as engineering
targets. The three case studies suggest distinct strategies: restoring
chromatin silencing to address RVLP regulatory burden; further reducing
dispensable adhesion components to relieve metabolic costs; and correcting
or enhancing secretory pathway components to increase baseline capacity.
Each addresses a different manufacturing challenge (safety, efficiency,
productivity) through the same principle: using regulatory consensus
evidence to distinguish genes that are merely differentially expressed
from those genuinely remodelled across all regulatory dimensions.

<!-- TODO: add a paragraph on the anti-correlation finding (OR = 0.53)
     and what it implies for interpretation: the 203 are not consensus
     winners in a pure sense but the exceptional residual where the
     dominant "variants XOR expression-change" pattern is violated. -->

Several caveats should be noted. The variant layer captures fixed lineage
differences in CHO-K1 only; other lineages may carry additional variants
not represented here. Variant classification was by genomic location
rather than predicted functional consequence; full VEP annotation is a
natural next step. The splicing analysis was limited to exon skipping
events, and the expression framework uses a categorical
classification — both of which mean the triple-hit set is likely
conservative.

<!-- TODO: add the universe-sensitivity / null-test caveat here:
     "Under a permutation null restricted to the 14,641-gene testable
     universe, the 203 are at chance for total enrichment. The
     pathway-level convergence within the priority set is the load-bearing
     finding, not the gene-count headline." -->

Looking forward, the 203 triple-hit genes constitute a focused CRISPR
target list with specific testable hypotheses: (1) restoring Tnrc18 and
Znf644 function may reduce proviral transcription and RVLP production;
(2) systematic knockout of residual adhesion genes may reveal metabolic
savings redirectable toward product titer; and (3) Sec16a overexpression
or variant correction may increase ERES density and relieve ER-to-Golgi
bottlenecks. More broadly, the consensus-based regulatory integration
framework is generalisable to any system where genomic, transcriptomic,
and splicing data are available — other industrial cell lines, cancer
evolution, or developmental transitions could benefit from the same
intersection logic.

While genomic variation can in principle drive downstream changes in
expression and splicing, these relationships are neither necessary nor
sufficient. The majority of genomic variants are functionally silent, and
many expression and splicing changes arise independently of DNA sequence
alteration. Requiring concordance across all three regulatory layers
therefore acts as a stringent filter for genes under genuine selective
pressure, rather than reflecting redundancy across dependent signals.

<!-- TODO: replace this final paragraph with the honest version: under
     the testable-gene universe the layers are anti-correlated (Fisher
     OR = 0.53), so the triple-hit residual specifically captures genes
     where both attenuation and coding-sequence drift co-occurred,
     against the dominant genome-wide pattern. -->

---

## Methods

### Genome assemblies and variant calling

The CHO-K1 genome assembly CriGri_1.0 (Xu et al. 2011) was aligned to the
wild-type Chinese hamster reference CriGri-PICR (Rupp et al. 2018) using
**minimap2 v2.28** with the **asm5** preset and **--cs** flag. Variant
calling was performed with **paftools.js** (minimum alignment length
10,000 bp, minimum confident alignment length 50,000 bp, minimum mapping
quality 60). The VCF was filtered to **QUAL ≥ 40** and non-missing ALT
alleles. Variants were annotated against the NCBI GFF3 annotation for
CriGri-PICR (**GCF_003668045.1**) using interval trees.

### Differential gene expression

Gene expression was compared between each of four CHO cell line subsets
(CHO-S, CHO-K1/S, CHO-K1/DXB11, DG44) and hamster ovary tissue using an
expression cutoff of **1** with a proportion threshold of **0.85**. Genes
were classified as Gained, Lost, or Reduced. Statistical testing for the
Reduced category used **limma** with **Benjamini-Hochberg** correction.

### Differential alternative splicing

Exon skipping events were quantified between each CHO subset and tissue
using rMATS-style junction count analysis, with significance at
**FDR ≤ 0.05** and **|ΔPSI| ≥ 0.1**.

<!-- TODO: clarify whether this used actual rMATS or custom code;
     state the version; list other AS event classes as out-of-scope. -->

### Integration and priority scoring

Integration was performed at the gene symbol level after normalisation of
isoform suffixes. Priority score:

> **Priority score = N_DEG_subsets + N_DAS_subsets + 2 × has_CDS_variant**

(range 0–10). Enrichment of CDS variants among DEG genes was tested by
Fisher's exact test. Functional categorisation was performed by manual
curation using UniProt, NCBI Gene, and published literature.

<!-- TODO: report the Fisher result in-line: OR = 0.530,
     p = 6.64 × 10⁻⁶² in a testable-gene universe of 14,641. State the
     interpretation (CDS variants depleted in DEGs). -->

---

## Figures (current set in supplementary_materials/06_figures/)

| # | Source PNG | What it shows | Manuscript role |
| --- | --- | --- | --- |
| 1 | `fig10_summary_panel.png` / `fig16_full_summary.png` | Comprehensive multi-omic summary panel: variant types, variant location, DEG/DAS per subset, ΔPSI distribution, DEG-vs-DAS, layer combinations, functional categories, top-13 ranking | Headline overview |
| 2 | `fig4_variant_overview.png` / `fig6_variant_overview.png` | Variant type pie (SNP / Insertion / Deletion), variant location pie (intergenic / intron / CDS), top 20 genes by variant count | Variant landscape |
| 3 | `fig1_deg_bar.png` / `fig1a_deg_bar.png` | Per-subset DEG bars (Gained / Lost / Reduced) | DEG overview |
| 4 | `fig8_triple_venn.png` / `triple_hit_venn_with_top13.png` | Three-way Venn (V × D × S) with the 13 priority gene table | Integration headline |
| 5 | `fig11_integration_bar.png` | Gene counts by layer combination (V-only, D-only, S-only, pairwise, triple) | Filtering power |
| 6 | `fig13_functional_categories.png` | Functional categorisation of 203 triple-hit genes | Pathway-level coherence |
| 7 | `fig15_candidate_ranking.png` | Top 30 candidates by multi-omic priority score | Priority ranking |
| 8 | `triple_hit_score_ge9_detail.png` / `fig12_heatmap.png` | Detailed regulatory profile per priority gene | Per-gene evidence |

<!-- TODO: redraw all figures with cho_state_style.py applied so the
     palette is consistent (variants=#E63946, DEG=#4ECDC4, DAS=#2A9D8F,
     triple=#1D3557, lineage colors from LINEAGE_COLORS). -->

---

## References

<!-- Full reference list preserved from the source manuscript. Spot-check
     before final submission; a few entries have inline "verify" notes
     (Geiselman, Stuible) that need confirmation. -->

* Allaire PD, Marat AL, Dall'Armi C, Di Paolo G, McPherson PS, Ritter B. The connecdenn DENN domain: a GEF for Rab35 mediating cargo-specific exit from early endosomes. *Mol Cell* 2010; 37: 370–382.
* Amann T, Schmieder V, Faustrup Kildegaard H, Borth N, Andersen MR. Genetic engineering approaches to improve posttranslational modification of biopharmaceuticals in different production platforms. *Biotechnol Bioeng* 2019; 116: 2778–2796.
* Amer B, Baidoo EEK. Omics-driven biotechnology for industrial applications. *Front Bioeng Biotechnol* 2021; 9: 613307.
* Anderson KP, Low MA, Lie YS, Keller GA, Dinowitz M. Endogenous origin of defective retroviruslike particles from a recombinant Chinese hamster ovary cell line. *Virology* 1991; 181: 305–311.
* Baralle FE, Giudice J. Alternative splicing as a regulator of development and tissue identity. *Nat Rev Mol Cell Biol* 2017; 18: 437–451.
* Bian C, Chen Q, Yu X. The zinc finger proteins ZNF644 and WIZ regulate the G9a/GLP complex for gene repression. *eLife* 2015; 4: e05606.
* Brinkrolf K, Rupp O, Laux H, Kollin F, Ernst W, Linke B, et al. Chinese hamster genome sequenced from sorted chromosomes. *Nat Biotechnol* 2013; 31: 694–695.
* Budnik A, Stephens DJ. ER exit sites – localization and control of COPII vesicle formation. *FEBS Lett* 2009; 583: 3796–3803.
* Connerly PL, Esaki M, Montegna EA, Strongin DE, Levi S, Soderholm J, Glick BS. Sec16 is a determinant of transitional ER organization. *Curr Biol* 2005; 15: 1439–1447.
* De Jesus M, Wurm FM. Manufacturing recombinant proteins in kg-ton quantities using animal cells in bioreactors. *Eur J Pharm Biopharm* 2011; 78: 184–188.
* Duroy PO, Bosshard S, Schmid-Siegert E, et al. Characterization and mutagenesis of Chinese hamster ovary cells endogenous retroviruses to inactivate viral particle release. *Biotechnol Bioeng* 2020; 117: 466–485.
* Feichtinger J, Hernandez I, Fischer C, Jackson E, Wurm FM, Borth N. Comprehensive genome and epigenome characterization of CHO cells in response to evolutionary pressures and over time. *Biotechnol Bioeng* 2016; 113: 2241–2253.
* Geiselman GM, Zhuang X, Kirby J, et al. Production of ent-kaurene from lignocellulosic hydrolysate in *Rhodosporidium toruloides*. *Microb Cell Fact* 2020; 19: 24. <!-- verify exact title -->
* Gutierrez JM, Feizi A, Li S, et al. Genome-scale reconstructions of the mammalian secretory pathway predict metabolic costs and limitations of protein secretion. *Nat Commun* 2020; 11: 68.
* Hashimoto M, Ichimura T, Mizoguchi H, et al. Cell size and nucleoid organization of engineered *Escherichia coli* cells with a reduced genome. *Mol Microbiol* 2005; 55: 137–149.
* Hatsuzawa K, Hirose H, Tani K, Yamamoto A, Scheller RH, Tagaya M. Syntaxin 18, a SNAP receptor that functions in the endoplasmic reticulum, intermediate compartment, and cis-Golgi vesicle trafficking. *J Biol Chem* 2000; 275: 13713–13720.
* Hefzi H, Ang KS, Hanscho M, et al. A consensus genome-scale reconstruction of Chinese hamster ovary cell metabolism. *Cell Syst* 2016; 3: 434–443.
* Hirose H, Arasaki K, Dohmae N, et al. Implication of ZW10 in membrane trafficking between the endoplasmic reticulum and Golgi. *EMBO J* 2004; 23: 1267–1278.
* ICH. ICH Q5A(R2): Viral safety evaluation of biotechnology products derived from cell lines of human or animal origin. International Council for Harmonisation; 2024.
* Kaas CS, Kristensen C, Betenbaugh MJ, Andersen MR. Sequencing the CHO DXB11 genome reveals regional variations in genomic stability and haploidy. *BMC Genomics* 2015; 16: 160.
* Kang S, Ren D, Xiao G, et al. Cell line profiling to improve monoclonal antibody production. *Biotechnol Bioeng* 2014; 111: 748–760.
* Kim JY, Kim YG, Lee GM. CHO cells in biotechnology for production of recombinant proteins: current state and further potential. *Appl Microbiol Biotechnol* 2012; 93: 917–930.
* Kim M, Rai N, Zorraquino V, et al. Multi-omics integration accurately predicts cellular state in unexplored conditions for *Escherichia coli*. *Nat Commun* 2016; 7: 13090.
* Kouranti I, Sachse M, Arouche N, Goud B, Echard A. Rab35 regulates an endocytic recycling pathway essential for the terminal steps of cytokinesis. *Curr Biol* 2006; 16: 1719–1725.
* Kremkow BG, Lee KH. Chromosome-scale scaffolds for the Chinese hamster reference genome assembly to facilitate the study of the CHO epigenome. *Biotechnol Bioeng* 2020; 117: 2344–2352.
* Lakshmanan M, Kok YJ, Lee AP, et al. Multi-omics profiling of CHO parental hosts reveals cell line-specific variations in bioprocessing traits. *Biotechnol Bioeng* 2019; 116: 2117–2129.
* Lawrence MS, Stojanov P, Mermel CH, et al. Discovery and saturation analysis of cancer genes across 21 tumour types. *Nature* 2014; 505: 495–501.
* Lewis NE, Liu X, Li Y, et al. Genomic landscapes of Chinese hamster ovary cell lines as revealed by the *Cricetulus griseus* draft genome. *Nat Biotechnol* 2013; 31: 759–765.
* Liao YC, Lo SH. Tensins – a key family of proteins in the regulation of cell adhesion and migration. *Biochim Biophys Acta Mol Cell Res* 2021; 1868: 118889.
* Lie YS, Penuel EM, Low MA, et al. Chinese hamster ovary cells contain transcriptionally active full-length type C proviruses. *J Virol* 1994; 68: 7840–7849.
* Lo SH. Tensin. *Int J Biochem Cell Biol* 2004; 36: 31–44.
* Lund AM, Kaas CS, Brandl J, et al. Network reconstruction of the mouse secretory pathway applied on CHO cell transcriptome data. *BMC Syst Biol* 2017; 11: 34.
* Machnicka B, Czogalla A, Hryniewicz-Jankowska A, et al. Spectrins: a structural platform for stabilization and activation of membrane channels, receptors and transporters. *Biochim Biophys Acta* 2014; 1838: 620–634.
* Maksakova IA, Goyal P, Bullwinkel J, et al. H3K9me3-binding proteins are dispensable for SETDB1/H3K9me3-dependent retroviral silencing. *Epigenetics Chromatin* 2011; 4: 12.
* Marat AL, McPherson PS. The connecdenn family, Rab35 guanine nucleotide exchange factors interfacing with the clathrin machinery. *J Biol Chem* 2010; 285: 10627–10637.
* Masson HO, Karottki KJC, Tat J, Hefzi H, Lewis NE. From observational to actionable: rethinking omics in biologics production. *Trends Biotechnol* 2023; 41: 1127–1138.
* Murányi A, MacDonald JA, Deng JT, et al. Phosphorylation of the myosin phosphatase target subunit by integrin-linked kinase. *Biochem J* 2002; 366: 211–216.
* Novick P, Field C, Schekman R. Identification of 23 complementation groups required for post-translational events in the yeast secretory pathway. *Cell* 1980; 21: 205–215.
* Olsen JB, Wong L, Deimling S, et al. G9a and ZNF644 physically associate to suppress progenitor gene expression during neurogenesis. *Stem Cell Reports* 2016; 7: 454–470.
* Raab N, Zeh N, Kretz R, et al. Nature as blueprint: Global phenotype engineering of CHO production cells based on a multi-omics comparison with plasma cells. *Metab Eng* 2024; 83: 110–122.
* Pérez-Rodriguez S, Wulff T, Voldborg BG, et al. Compartmentalized proteomic profiling outlines the crucial role of the classical secretory pathway during recombinant protein production in Chinese hamster ovary cells. *ACS Omega* 2021; 6: 12439–12458.
* Rowe HM, Jakobsson J, Mesnard D, et al. KAP1 controls endogenous retroviruses in embryonic stem cells. *Nature* 2010; 463: 237–240.
* Ruhl DD, Jin J, Cai Y, et al. Purification of a human SRCAP complex that remodels chromatin by incorporating the histone variant H2A.Z into nucleosomes. *Biochemistry* 2006; 45: 5671–5677.
* Rupp O, MacDonald ML, Li S, et al. A reference genome of the Chinese hamster based on a hybrid assembly strategy. *Biotechnol Bioeng* 2018; 115: 2087–2100.
* Stanley P. Golgi glycosylation. *Cold Spring Harb Perspect Biol* 2011; 3: a005199.
* Storz U. The CRISPR Cas patent files, part 1: Cas9 – where do we stand at the 10 year halftime? *J Biotechnol* 2024; 379: 46–52.
* Stuible M, et al. Endogenous retrovirus-like particle-deficient CHO cells can be generated by CRISPR or shRNA and enriched based on cell-surface expression of retroviral envelope protein. *Biotechnol Bioeng* 2025; in press. <!-- verify full author list -->
* Tihanyi B, Nyitray L. Recent advances in CHO cell line engineering for recombinant protein production. *Drug Discov Today* 2020; 25: 976–991.
* Tillmann KD, Reiterer V, Baschieri F, Farhan H. Regulation of Sec16 levels and dynamics links proliferation and secretion. *J Cell Sci* 2015; 128: 670–682.
* Vandewalle C, Van Roy F, Berx G. The role of the ZEB family of transcription factors in development and disease. *Cell Mol Life Sci* 2009; 66: 773–787.
* Vcelar S, Jadhav V, Melcher M, et al. Karyotype variation of CHO host cell lines over time in culture characterized by chromosome counting and chromosome painting. *Biotechnol Bioeng* 2018; 115: 165–173.
* Vogelstein B, Papadopoulos N, Velculescu VE, Zhou S, Diaz LA Jr, Kinzler KW. Cancer genome landscapes. *Science* 2013; 339: 1546–1558.
* Walsh G. Biopharmaceutical benchmarks 2018. *Nat Biotechnol* 2018; 36: 1136–1145.
* Wang ET, Sandberg R, Luo S, et al. Alternative isoform regulation in human tissue transcriptomes. *Nature* 2008; 456: 470–476.
* Watson P, Townley AK, Koka P, Palmer KJ, Stephens DJ. Sec16 defines endoplasmic reticulum exit sites and is required for secretory cargo export in mammalian cells. *Traffic* 2006; 7: 1678–1687.
* Wong MM, Cox LK, Chrivia JC. The chromatin remodeling protein, SRCAP, is critical for deposition of the histone variant H2A.Z at promoters. *J Biol Chem* 2007; 282: 26132–26139.
* Xu X, Nagarajan H, Lewis NE, et al. The genomic sequence of the Chinese hamster ovary (CHO)-K1 cell line. *Nat Biotechnol* 2011; 29: 735–741.
* Yang P, Wang Y, Macfarlan TS. The role of KRAB-ZFPs in transposable element repression and mammalian evolution. *Trends Genet* 2015; 31: 564–575.
* Zhao S, Lu J, Pan B, et al. TNRC18 engages H3K9me3 to mediate silencing of endogenous retrotransposons. *Nature* 2023; 623: 633–642.

---

## Working notes (delete before submission)

* **Reframe direction (agreed):** lead with the methodological contribution
  (cross-axis consensus filter); demote the headline "203 / 13" numbers from
  primary findings to "outputs of the method". The robust claim is the
  pathway-level coherence; the gene-level enrichment claim does not survive
  the universe-sensitivity null test.
* **Anti-correlation paragraph (must add):** somewhere between Results and
  Discussion, explicitly report the OR = 0.530, p = 6.64e-62 Fisher result
  and interpret the 203 as the anti-correlation residual rather than as
  pure convergence evidence.
* **Length-bias caveat (must add):** top-variant genes by raw count are
  almost all long neural genes (Lsamp, Cdh13, Gpc6 etc.). The priority
  score's `Total_Variants` is length-biased. Run variants-per-kb-normalised
  ranking as a robustness check and report whether the top 13 changes.
* **Pathway enrichment (should add):** hypergeometric for H3K9 axis 3/13
  hits against KEGG/Reactome — currently the strongest case-study claim
  has no p-value.
* **Overlap with prior CHO target lists (should add):** Raab et al. 2024
  (392), Hefzi/Gutierrez secretory hits. A Venn or table makes either a
  validation or a novelty argument concrete.
* **VEP annotation (should add):** stratify the 11,128 CDS variants by
  predicted impact (synonymous / missense / nonsense / splice / frameshift)
  and rerank.
* **DAS scope (must disclose):** rename "alternative splicing" → "exon
  skipping" where literally applicable; explicitly say the other rMATS
  event classes are out of scope.
* **Methods reproducibility (must add):** RNA-seq aligner + version, exact
  rMATS version (or what "rMATS-style" means in custom code), Python/R
  package versions, SRA accessions list, batch-effect handling, QC
  thresholds. Add a code-repo / DOI line.
