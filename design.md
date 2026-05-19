# CHO-STATE Figure Design System

A single source of truth for every figure in the thesis. Every plot must
conform to this spec so the manuscript reads as one consistent visual
language.

---

## Design principles

1. **Semantic color.** A color always means the same thing across the
   thesis. Red = variants. Teal = expression. Forest = splicing. Navy =
   integration / triple-hit. Pick a color once, never repurpose it.
2. **Hierarchy through size, not color.** Titles, axes, and ticks differ
   in weight and size — not in hue. Color is reserved for data.
3. **Less ink.** No top/right spines. No 3D effects. No background
   gradients. No drop shadows. No legends inside the plot area unless
   the data requires it.
4. **Whitespace is structural.** Generous padding, room to breathe. A
   crowded figure reads as a noisy figure.
5. **Print-safe.** Every color in the palette is distinguishable in
   grayscale. Every chart is legible at 50% scale.

---

## Color tokens

### Primary semantic palette (use these for layer-specific plots)

| Token | Hex | Use |
| --- | --- | --- |
| `variant` | `#E63946` | Genomic variants / SNPs / indels |
| `deg` | `#4ECDC4` | Differential gene expression |
| `das` | `#2A9D8F` | Differential alternative splicing |
| `triple` | `#1D3557` | Three-way integration / triple-hit |
| `accent` | `#F4A261` | Highlights, callouts, top-ranked items |
| `neutral_dark` | `#264653` | Secondary text, axis labels |
| `neutral_mid` | `#8D99AE` | De-emphasized data, comparators |
| `neutral_light` | `#E5E5E5` | Gridlines, borders |
| `background` | `#FFFFFF` | Plot background |
| `text` | `#1A1A1A` | Titles, main text |

### CHO lineage palette (use whenever splitting by lineage)

| Lineage | Hex | Notes |
| --- | --- | --- |
| CHO-S | `#E63946` | Coral red |
| CHO-K1/S | `#F4A261` | Sand |
| CHO-K1/DXB11 | `#2A9D8F` | Forest teal |
| DG44 | `#6A4C93` | Plum |

### DEG category palette

| Category | Hex | Rationale |
| --- | --- | --- |
| Gained | `#2A9D8F` | Forest — additive, positive |
| Lost | `#264653` | Dark teal — gravitas, loss |
| Reduced | `#E63946` | Coral — attenuation warning |

### Sequential ramps (for heatmaps, density plots)

| Direction | Stops |
| --- | --- |
| Diverging (logFC, ΔPSI) | `#1D3557` → `#FFFFFF` → `#E63946` |
| Sequential (counts, density) | `#FFFFFF` → `#4ECDC4` → `#1D3557` |

### Accessibility

The palette is checked against the Coblis colorblind simulator for
deuteranopia and protanopia. The four-lineage palette and the
three-layer palette remain distinguishable in both. When in doubt, also
use **shape** (markers, hatches) as a redundant channel.

---

## Typography

| Element | Family | Size | Weight |
| --- | --- | --- | --- |
| Figure title | Inter, Helvetica Neue, Arial, sans-serif | 14 pt | 600 (semibold) |
| Subtitle / panel label | same | 12 pt | 500 (medium) |
| Axis label | same | 11 pt | 500 |
| Tick label | same | 10 pt | 400 (regular) |
| Annotation / value label | same | 9 pt | 400 |
| Legend | same | 10 pt | 400 |
| Caption (in LaTeX, not the figure) | Times / serif | 10 pt | italic |

All in-figure text is `text` (`#1A1A1A`) or `neutral_dark` (`#264653`).
Avoid pure black (`#000000`) — it visually overpowers data.

---

## Layout and spines

* **Background:** `#FFFFFF`. No tint, no border.
* **Spines:** Bottom and left only. Color `neutral_dark`, width 0.8 pt.
* **Ticks:** Outward, 4 pt long, 0.8 pt wide, color `neutral_dark`.
* **Gridlines:** Horizontal only (or none, depending on chart type).
  Color `neutral_light`, width 0.5 pt, drawn beneath data.
* **Title:** Left-aligned to the y-axis, 12 pt above the plot.
* **Axis labels:** 8 pt offset from ticks.
* **Legend:** Outside the plot area (right side or below), no frame.

---

## Figure sizes (inches)

| Use case | Width | Aspect | Example |
| --- | --- | --- | --- |
| Single-column manuscript | 3.5" | 1:0.7 | Per-subset bar |
| 1.5-column | 5.0" | 1:0.7 | Functional categories |
| Double-column / full page | 7.2" | 1:0.6 | Three-way Venn + table |
| Tall multi-panel | 7.2" | 1:1.2 | Triple-hit per-gene detail |

Always export at **300 dpi PNG** for figures included in the report and
**vector PDF/SVG** for figures included in the manuscript LaTeX.

---

## Chart-type specifications

### Bar charts
- Horizontal bars when category labels are long (gene names, pathway
  names). Vertical bars when comparing across ≤ 5 short labels.
- Bar color: single semantic color from the palette. Multi-series bars
  use the lineage palette.
- No bar outline. Spacing between bars = 30% of bar width.
- Value labels at the end of each bar (9 pt, `neutral_dark`).
- Sort bars by value, descending, unless ordinal.

### Pie / donut
- **Avoid pies for > 3 slices.** Use horizontal bars instead.
- If used, no labels inside slices. Labels outside with leader lines.
- Donut hole = 50% of outer radius if used. No 3D, no explosion.

### Venn diagrams
- Two-set: use `variant` and `deg`, or any two semantic tokens.
- Three-set: `variant`, `deg`, `das`, all at α = 0.55. The intersection
  becomes naturally darker through additive blending.
- Counts in 11 pt, centered in each region. Set labels in 12 pt,
  outside the circles.

### Scatter
- Marker size: 20 pt² default, scale by 1/sqrt(n) for n > 500 points.
- Marker color: `neutral_mid` for background mass, semantic accent for
  highlighted subsets. Opacity 0.7 default.
- Add a reference line (1:1, y=0, etc.) in `neutral_mid` dashed, 0.7 pt.

### Heatmaps
- Diverging ramp for signed quantities (logFC, ΔPSI). Sequential ramp
  for non-negative quantities (counts, density).
- Always include a colorbar. Colorbar label = unit.
- Row/column labels: 9 pt. Cluster rows by hierarchical clustering only
  when biologically meaningful; otherwise sort by value.
- Cell border: none, or `neutral_light` 0.3 pt.

### UpSet plots
- Bar color: `variant` for the variant intersections, `deg` for DEG-only
  comparisons, `triple` for combined-set intersections. Stay consistent
  with semantic color.

---

## Matplotlib drop-in

Save this as `cho_state_style.py` in the repository root and import at
the top of every figure-producing notebook or script:

```python
import matplotlib as mpl
import matplotlib.pyplot as plt
from cycler import cycler

# ---- CHO-STATE design tokens ----
COLORS = {
    "variant":       "#E63946",
    "deg":           "#4ECDC4",
    "das":           "#2A9D8F",
    "triple":        "#1D3557",
    "accent":        "#F4A261",
    "neutral_dark":  "#264653",
    "neutral_mid":   "#8D99AE",
    "neutral_light": "#E5E5E5",
    "background":    "#FFFFFF",
    "text":          "#1A1A1A",
}

LINEAGE_COLORS = {
    "CHO-S":         "#E63946",
    "CHO-K1/S":      "#F4A261",
    "CHO-K1/DXB11":  "#2A9D8F",
    "DG44":          "#6A4C93",
}

DEG_COLORS = {
    "Gained":  "#2A9D8F",
    "Lost":    "#264653",
    "Reduced": "#E63946",
}

# Default cycle uses semantic order: variant, deg, das, triple, accent, plum
_CYCLE = [
    COLORS["variant"], COLORS["deg"], COLORS["das"],
    COLORS["triple"], COLORS["accent"], "#6A4C93",
]


def apply_style():
    """Apply CHO-STATE design system to matplotlib globally."""
    mpl.rcParams.update({
        # Font
        "font.family":            "sans-serif",
        "font.sans-serif":        ["Inter", "Helvetica Neue", "Arial", "DejaVu Sans"],
        "font.size":              10,
        "text.color":             COLORS["text"],

        # Figure
        "figure.facecolor":       COLORS["background"],
        "figure.edgecolor":       COLORS["background"],
        "figure.dpi":             100,
        "savefig.dpi":            300,
        "savefig.bbox":           "tight",
        "savefig.facecolor":      COLORS["background"],
        "savefig.edgecolor":      COLORS["background"],
        "savefig.transparent":    False,

        # Axes
        "axes.facecolor":         COLORS["background"],
        "axes.edgecolor":         COLORS["neutral_dark"],
        "axes.linewidth":         0.8,
        "axes.labelcolor":        COLORS["text"],
        "axes.labelsize":         11,
        "axes.labelweight":       500,
        "axes.titlesize":         14,
        "axes.titleweight":       600,
        "axes.titlecolor":        COLORS["text"],
        "axes.titlelocation":     "left",
        "axes.titlepad":          12,
        "axes.spines.top":        False,
        "axes.spines.right":      False,
        "axes.spines.left":       True,
        "axes.spines.bottom":     True,
        "axes.prop_cycle":        cycler(color=_CYCLE),
        "axes.axisbelow":         True,

        # Ticks
        "xtick.color":            COLORS["neutral_dark"],
        "ytick.color":             COLORS["neutral_dark"],
        "xtick.labelsize":        10,
        "ytick.labelsize":        10,
        "xtick.direction":        "out",
        "ytick.direction":        "out",
        "xtick.major.size":       4,
        "ytick.major.size":       4,
        "xtick.major.width":      0.8,
        "ytick.major.width":      0.8,

        # Grid
        "grid.color":             COLORS["neutral_light"],
        "grid.linewidth":         0.5,
        "grid.linestyle":         "-",
        "axes.grid":              True,
        "axes.grid.axis":         "y",

        # Legend
        "legend.frameon":         False,
        "legend.fontsize":        10,
        "legend.title_fontsize":  11,
        "legend.loc":             "best",

        # Lines / patches
        "lines.linewidth":        1.5,
        "lines.markersize":       6,
        "patch.linewidth":        0,
        "patch.edgecolor":        "none",
    })


# Convenience: standard figure sizes
FIGSIZE = {
    "single":      (3.5, 2.5),
    "single_tall": (3.5, 4.0),
    "wide":        (5.0, 3.0),
    "double":      (7.2, 4.3),
    "tall":        (7.2, 8.5),
}
```

### Usage

```python
from cho_state_style import apply_style, COLORS, LINEAGE_COLORS, FIGSIZE
apply_style()

import matplotlib.pyplot as plt
fig, ax = plt.subplots(figsize=FIGSIZE["wide"])
ax.bar(lineages, counts, color=[LINEAGE_COLORS[l] for l in lineages])
ax.set_title("Differentially expressed genes per CHO lineage")
ax.set_ylabel("Number of genes")
ax.set_xlabel("Cell lineage")
fig.savefig("figures/deg_per_lineage.png")
```

### Per-axis tweaks (when the global style needs an override)

```python
# Hide y-axis grid for a specific chart type
ax.grid(False, axis="y")

# Move legend outside the plot
ax.legend(loc="center left", bbox_to_anchor=(1.02, 0.5), frameon=False)

# Annotate bar values
for bar, value in zip(bars, values):
    ax.text(bar.get_x() + bar.get_width() / 2, value, f"{value:,}",
            ha="center", va="bottom", fontsize=9, color=COLORS["neutral_dark"])
```

---

## Naming and labeling conventions

* **Titles** are sentence case, no trailing period. Example: "Genomic
  variants in CHO-K1 versus wild-type hamster." Not "GENOMIC VARIANTS".
* **Axis labels** include units in parentheses when applicable.
  Examples: "Gene length (bp)", "Variants per kb", "log₂ fold change".
* **Cell-line names** always written as `CHO-S`, `CHO-K1/S`,
  `CHO-K1/DXB11`, `DG44` — never as `Subset1` through `Subset4` and
  never as `CHO1` through `CHO4` in any final figure.
* **Gene names** in mouse/hamster style (`Sptan1`, not `SPTAN1`) since
  the reference is hamster.
* **Layer names** always written as `Genomic variants`, `Differential
  expression`, `Alternative splicing` — not as `V`, `DEG`, `DAS` in
  reader-facing labels. The short forms are fine inside compound labels
  (e.g. `V ∩ D ∩ S`).
* **Counts** formatted with thousands separators (`2,102,522` not
  `2102522`).
* **Percentages** to one decimal place (`74.1%` not `74%` or `74.07%`).
* **p-values** in scientific notation when below 1e-3 (`p = 6.6 × 10⁻⁶²`).

---

## Quality checklist (run through this before exporting any figure)

- [ ] Title written in sentence case, no trailing period
- [ ] X and Y axes both labeled with units
- [ ] Color use is semantic — same concept gets the same color elsewhere
- [ ] No top or right spines
- [ ] Gridlines (if any) are light and behind the data
- [ ] Legend has no frame and sits outside the plot area
- [ ] All in-figure text uses the design typeface
- [ ] Figure reads in grayscale (print test)
- [ ] Exported at 300 dpi PNG and as vector PDF/SVG
- [ ] Filename uses snake_case and a leading sort prefix
      (e.g. `02_deg_per_lineage.png`)

---

## Where to apply this

Every figure in:

* `supplementary_materials/06_figures/`
* `supplementary_materials/07_reports/` (HTML and PDF reports)
* The thesis LaTeX source (`CHO_State_DDP/`)
* Any future analysis notebooks (`*.ipynb`)

The existing figures in the repository were generated before this
design system. They should be regenerated using `apply_style()` before
the thesis is submitted. The regeneration is a one-line addition at the
top of each notebook — the underlying data is unchanged.
