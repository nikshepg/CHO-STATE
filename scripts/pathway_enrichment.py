"""Run pathway enrichment for CHO-STATE candidate gene sets.

The g:Profiler calls require network access. Outputs are written into
``supplementary_materials/04_multi_omic_integration`` so downstream figures
and manuscript text do not depend on transient local ``results`` folders.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import pandas as pd
import requests
from scipy.stats import hypergeom


ROOT = Path(__file__).resolve().parents[1]
SUPP = ROOT / "supplementary_materials"
INTEGRATION = SUPP / "04_multi_omic_integration"
VARIANTS = SUPP / "01_genomic_variants"
GPROFILER_URL = "https://biit.cs.ut.ee/gprofiler/api/gost/profile/"


def run_gprofiler(query_genes: list[str], background_genes: list[str] | None = None) -> pd.DataFrame:
    """Return significant g:Profiler terms for a query gene list."""
    payload = {
        "organism": "mmusculus",
        "query": query_genes,
        "sources": ["KEGG", "REAC", "WP", "GO:BP", "GO:MF", "GO:CC"],
        "user_threshold": 0.05,
        "significance_threshold_method": "g_SCS",
        "all_results": False,
        "ordered": False,
        "no_iea": False,
        "combined": False,
        "measure_underrepresentation": False,
        "no_evidences": False,
        "domain_scope": "custom" if background_genes is not None else "annotated",
    }
    if background_genes is not None:
        payload["background"] = background_genes

    response = requests.post(
        GPROFILER_URL,
        headers={
            "User-Agent": "CHO-STATE pathway enrichment",
            "Content-Type": "application/json",
        },
        data=json.dumps(payload),
        timeout=60,
    )
    response.raise_for_status()

    rows = []
    for result in response.json().get("result", []):
        intersections = result.get("intersections", [])
        overlap_genes = [
            query_genes[index]
            for index, evidence in enumerate(intersections)
            if evidence
        ]
        p_value = result["p_value"]
        rows.append(
            {
                "source": result["source"],
                "term_id": result["native"],
                "term_name": result["name"],
                "p_adjusted_gSCS": p_value,
                "pathway_size": result["term_size"],
                "query_size": result["query_size"],
                "overlap": result["intersection_size"],
                "background_size": result["effective_domain_size"],
                "precision": result.get("precision"),
                "recall": result.get("recall"),
                "genes_in_overlap": ",".join(sorted(overlap_genes)),
                "log10_p": 0 if p_value == 0 else -math.log10(p_value),
            }
        )

    if not rows:
        return pd.DataFrame()
    return pd.DataFrame(rows).sort_values("p_adjusted_gSCS").reset_index(drop=True)


def focused_hypergeom(
    query_sets: dict[str, set[str]],
    universe: set[str],
    pathway_name: str,
    pathway_genes: set[str],
) -> pd.DataFrame:
    """One-sided hypergeometric enrichment for a curated pathway set."""
    pathway_in_universe = pathway_genes & universe
    rows = []
    for label, genes in query_sets.items():
        overlap = pathway_genes & genes
        p_value = hypergeom.sf(
            len(overlap) - 1,
            len(universe),
            len(pathway_in_universe),
            len(genes),
        )
        rows.append(
            {
                "query": label,
                "pathway": pathway_name,
                "universe_N": len(universe),
                "pathway_K": len(pathway_in_universe),
                "query_size_n": len(genes),
                "overlap_k": len(overlap),
                "p_value": p_value,
                "overlap_genes": ",".join(sorted(overlap)),
            }
        )
    return pd.DataFrame(rows)


def write_summary(enrichment_results: dict[str, pd.DataFrame], h3k9: pd.DataFrame) -> None:
    lines = [
        "# Pathway Enrichment Summary",
        "",
        "g:Profiler organism: `mmusculus`; sources: KEGG, Reactome, WikiPathways, GO BP/MF/CC.",
        "Multiple-testing correction: g:Profiler g:SCS.",
        "",
        "## Significant Term Counts",
        "",
        "| Query | Significant terms |",
        "| --- | ---: |",
    ]
    for label, df in enrichment_results.items():
        lines.append(f"| {label} | {len(df)} |")

    lines.extend(["", "## Top Terms", ""])
    for label, df in enrichment_results.items():
        lines.append(f"### {label}")
        if df.empty:
            lines.append("_No terms survived correction._\n")
            continue
        lines.extend(["| Source | Term | p (g:SCS) | Overlap |", "| --- | --- | ---: | ---: |"])
        for _, row in df.head(15).iterrows():
            lines.append(
                f"| {row['source']} | {row['term_name']} | "
                f"{row['p_adjusted_gSCS']:.2e} | "
                f"{int(row['overlap'])}/{int(row['pathway_size'])} |"
            )
        lines.append("")

    lines.extend(["## Focused H3K9 Silencing Test", ""])
    lines.extend(["| Query | Overlap | p-value | Genes |", "| --- | ---: | ---: | --- |"])
    for _, row in h3k9.iterrows():
        lines.append(
            f"| {row['query']} | {int(row['overlap_k'])}/{int(row['query_size_n'])} | "
            f"{row['p_value']:.3g} | {row['overlap_genes']} |"
        )
    (INTEGRATION / "pathway_enrichment_summary.md").write_text("\n".join(lines))


def main() -> None:
    triple = pd.read_csv(INTEGRATION / "triple_hit_genes_203_scored.csv")
    priority = pd.read_csv(INTEGRATION / "top_13_priority_genes.csv")
    background = pd.read_csv(VARIANTS / "gene_variant_counts.csv")["Gene"].astype(str).tolist()
    h3k9_genes = set(
        pd.read_csv(INTEGRATION / "h3k9_silencing_gene_set.csv")["Gene"].astype(str)
    )

    configs = {
        "203 triple-hit genes / whole genome": (
            triple["Gene"].astype(str).tolist(),
            None,
            "pathway_enrichment_203_triple_hits.csv",
        ),
        "203 triple-hit genes / variant background": (
            triple["Gene"].astype(str).tolist(),
            background,
            "pathway_enrichment_203_triple_hits_variant_background.csv",
        ),
        "13 priority genes / whole genome": (
            priority["Gene"].astype(str).tolist(),
            None,
            "pathway_enrichment_13_priority_genes.csv",
        ),
        "13 priority genes / variant background": (
            priority["Gene"].astype(str).tolist(),
            background,
            "pathway_enrichment_13_priority_genes_variant_background.csv",
        ),
    }

    enrichment_results: dict[str, pd.DataFrame] = {}
    for label, (query, background_genes, filename) in configs.items():
        print(f"Running {label}")
        df = run_gprofiler(query, background_genes)
        df.to_csv(INTEGRATION / filename, index=False)
        enrichment_results[label] = df
        time.sleep(1)

    triple_set = set(triple["Gene"].astype(str))
    priority_set = set(priority["Gene"].astype(str))
    universe = set(background) | triple_set | priority_set
    h3k9 = focused_hypergeom(
        {
            "13 priority genes": priority_set,
            "203 triple-hit genes": triple_set,
        },
        universe,
        "H3K9 silencing",
        h3k9_genes,
    )
    h3k9.to_csv(INTEGRATION / "h3k9_silencing_hypergeom.csv", index=False)
    write_summary(enrichment_results, h3k9)
    print(f"Pathway outputs written to {INTEGRATION}")


if __name__ == "__main__":
    main()
