"""CHO-STATE design system for matplotlib.

Import and call apply_style() once at the top of any figure-producing
notebook or script. See design.md for the full design specification.

Usage:
    from cho_state_style import apply_style, COLORS, LINEAGE_COLORS, FIGSIZE
    apply_style()

    fig, ax = plt.subplots(figsize=FIGSIZE["wide"])
    ax.bar(x, y, color=COLORS["variant"])
"""
import matplotlib as mpl
from cycler import cycler

# ---------------------------------------------------------------------
# Color tokens — semantic, never repurposed across charts
# ---------------------------------------------------------------------
COLORS = {
    "variant":       "#E63946",  # genomic variants / SNPs / indels
    "deg":           "#4ECDC4",  # differential expression
    "das":           "#2A9D8F",  # alternative splicing
    "triple":        "#1D3557",  # three-way integration / triple-hit
    "accent":        "#F4A261",  # highlights / top-ranked items
    "neutral_dark":  "#264653",  # axis spines, secondary text
    "neutral_mid":   "#8D99AE",  # de-emphasized data, comparators
    "neutral_light": "#E5E5E5",  # gridlines, soft borders
    "background":    "#FFFFFF",  # plot background
    "text":          "#1A1A1A",  # primary text (titles, labels)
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

# Diverging colormap for signed quantities (logFC, delta PSI)
CMAP_DIVERGING = mpl.colors.LinearSegmentedColormap.from_list(
    "cho_diverging", ["#1D3557", "#FFFFFF", "#E63946"]
)
# Sequential colormap for non-negative quantities (counts, density)
CMAP_SEQUENTIAL = mpl.colors.LinearSegmentedColormap.from_list(
    "cho_sequential", ["#FFFFFF", "#4ECDC4", "#1D3557"]
)

# Default prop-cycle (used when color isn't passed explicitly)
_CYCLE = [
    COLORS["variant"], COLORS["deg"], COLORS["das"],
    COLORS["triple"], COLORS["accent"], "#6A4C93",
]

# Standard figure sizes in inches
FIGSIZE = {
    "single":      (3.5, 2.5),
    "single_tall": (3.5, 4.0),
    "wide":        (5.0, 3.0),
    "double":      (7.2, 4.3),
    "tall":        (7.2, 8.5),
}


def apply_style():
    """Apply the CHO-STATE design system to matplotlib globally."""
    mpl.rcParams.update({
        # Font
        "font.family":           "sans-serif",
        "font.sans-serif":       ["Inter", "Helvetica Neue", "Arial", "DejaVu Sans"],
        "font.size":             10,
        "text.color":            COLORS["text"],

        # Figure
        "figure.facecolor":      COLORS["background"],
        "figure.edgecolor":      COLORS["background"],
        "figure.dpi":            100,
        "savefig.dpi":           300,
        "savefig.bbox":          "tight",
        "savefig.facecolor":     COLORS["background"],
        "savefig.edgecolor":     COLORS["background"],
        "savefig.transparent":   False,

        # Axes
        "axes.facecolor":        COLORS["background"],
        "axes.edgecolor":        COLORS["neutral_dark"],
        "axes.linewidth":        0.8,
        "axes.labelcolor":       COLORS["text"],
        "axes.labelsize":        11,
        "axes.labelweight":      500,
        "axes.titlesize":        14,
        "axes.titleweight":      600,
        "axes.titlecolor":       COLORS["text"],
        "axes.titlelocation":    "left",
        "axes.titlepad":         12,
        "axes.spines.top":       False,
        "axes.spines.right":     False,
        "axes.spines.left":      True,
        "axes.spines.bottom":    True,
        "axes.prop_cycle":       cycler(color=_CYCLE),
        "axes.axisbelow":        True,

        # Ticks
        "xtick.color":           COLORS["neutral_dark"],
        "ytick.color":           COLORS["neutral_dark"],
        "xtick.labelsize":       10,
        "ytick.labelsize":       10,
        "xtick.direction":       "out",
        "ytick.direction":       "out",
        "xtick.major.size":      4,
        "ytick.major.size":      4,
        "xtick.major.width":     0.8,
        "ytick.major.width":     0.8,

        # Grid (horizontal only by default)
        "grid.color":            COLORS["neutral_light"],
        "grid.linewidth":        0.5,
        "grid.linestyle":        "-",
        "axes.grid":             True,
        "axes.grid.axis":        "y",

        # Legend
        "legend.frameon":        False,
        "legend.fontsize":       10,
        "legend.title_fontsize": 11,
        "legend.loc":            "best",

        # Lines / patches
        "lines.linewidth":       1.5,
        "lines.markersize":      6,
        "patch.linewidth":       0,
        "patch.edgecolor":       "none",
    })


def annotate_bars(ax, bars, values, fmt="{:,}", offset=0):
    """Add value labels to the end of bar patches.

    Works for both vertical and horizontal bars (auto-detected from
    bar geometry).
    """
    for bar, value in zip(bars, values):
        if bar.get_height() >= bar.get_width():  # vertical
            x = bar.get_x() + bar.get_width() / 2
            y = bar.get_height() + offset
            ha, va = "center", "bottom"
        else:  # horizontal
            x = bar.get_width() + offset
            y = bar.get_y() + bar.get_height() / 2
            ha, va = "left", "center"
        ax.text(x, y, fmt.format(value),
                ha=ha, va=va, fontsize=9, color=COLORS["neutral_dark"])


def legend_outside(ax, loc="right"):
    """Place a frame-less legend outside the axes."""
    if loc == "right":
        ax.legend(loc="center left", bbox_to_anchor=(1.02, 0.5), frameon=False)
    elif loc == "bottom":
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15),
                  frameon=False, ncol=4)


def despine(ax, keep=("left", "bottom")):
    """Remove spines except those named in keep."""
    for side in ("top", "right", "left", "bottom"):
        ax.spines[side].set_visible(side in keep)
