"""
plot_esx_systems.py — Stacked bar chart + heatmap for ESX/T7SS components
across 12 MABC isolates (from HMMER + BLASTP scans).

Reads summary TSVs from esx_analysis/ and produces publication-quality figures.
"""

import os
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import seaborn as sns

ESX_DIR = "esx_analysis"
FIG_DIR = os.path.join(ESX_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

SUBSP_COLORS = {"abscessus": "#E74C3C", "bolletii": "#3498DB", "massiliense": "#2ECC71"}

ISOLATE_ORDER = [
    "ATCC_19977", "FLAC004", "FLAC045", "FLAC054", "FLAC055",
    "BD", "GD91", "50594",
    "JCM_15300", "GD68A", "GD68B", "T8763",
]

SUBSPECIES = {
    "ATCC_19977": "abscessus", "FLAC055": "abscessus", "FLAC054": "abscessus",
    "FLAC004": "abscessus", "FLAC045": "abscessus",
    "BD": "bolletii", "GD91": "bolletii", "50594": "bolletii",
    "JCM_15300": "massiliense", "GD68A": "massiliense",
    "GD68B": "massiliense", "T8763": "massiliense",
}

DOMAIN_COLORS = {
    "WXG100 (ESX substrates)": "#E74C3C",
    "Peptidase_S8 (MycP-like)": "#3498DB",
    "FtsK_SpoIIIE (EccC-like)": "#2ECC71",
}


def plot_hmmer_barplot():
    """Grouped bar plot of HMMER Pfam domain hits per isolate."""
    tsv = os.path.join(ESX_DIR, "hmmer_esx_summary.tsv")
    if not os.path.isfile(tsv):
        print("  No HMMER summary found, skipping barplot.")
        return

    df = pd.read_csv(tsv, sep="\t")
    sys_cols = [c for c in df.columns if c not in ("Isolate", "Subspecies")]
    if not sys_cols or df[sys_cols].sum().sum() == 0:
        return

    df = df.set_index("Isolate")
    ordered = [i for i in ISOLATE_ORDER if i in df.index]
    df = df.loc[ordered]

    fig, ax = plt.subplots(figsize=(max(12, len(ordered) * 1.1), 6), dpi=150)
    x = np.arange(len(ordered))
    width = 0.8 / len(sys_cols)

    for i, col in enumerate(sys_cols):
        offset = (i - len(sys_cols) / 2 + 0.5) * width
        color = DOMAIN_COLORS.get(col, "#AAAAAA")
        ax.bar(x + offset, df[col].values, width=width, label=col,
               color=color, edgecolor="black", linewidth=0.5)

    ax.set_xticks(x)
    ax.set_xticklabels(ordered, rotation=45, ha="right", fontsize=10)
    ax.set_ylabel("Number of hits", fontsize=12, fontweight="bold")
    ax.set_title("ESX/T7SS — HMMER Pfam Domain Hits per Isolate",
                 fontsize=14, fontweight="bold")
    ax.legend(title="Pfam Domain", bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=8)
    ax.yaxis.set_major_locator(plt.MaxNLocator(integer=True))

    # Subspecies color bar
    for idx, iso in enumerate(ordered):
        ax.axvspan(idx - 0.42, idx + 0.42, ymin=-0.06, ymax=-0.02,
                   color=SUBSP_COLORS.get(SUBSPECIES.get(iso, ""), "#999"),
                   clip_on=False)

    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(os.path.join(FIG_DIR, "esx_hmmer_barplot.png"), bbox_inches="tight")
    fig.savefig(os.path.join(FIG_DIR, "esx_hmmer_barplot.pdf"), bbox_inches="tight")
    plt.close()
    print(f"  Saved: {FIG_DIR}/esx_hmmer_barplot.png")


def plot_hmmer_heatmap():
    """Heatmap of HMMER Pfam domain hits per isolate."""
    tsv = os.path.join(ESX_DIR, "hmmer_esx_summary.tsv")
    if not os.path.isfile(tsv):
        return

    df = pd.read_csv(tsv, sep="\t")
    sys_cols = [c for c in df.columns if c not in ("Isolate", "Subspecies")]
    if not sys_cols or df[sys_cols].sum().sum() == 0:
        return

    df = df.set_index("Isolate")
    ordered = [i for i in ISOLATE_ORDER if i in df.index]
    df = df.loc[ordered]

    mat = df[sys_cols].fillna(0).astype(int)
    row_colors = df["Subspecies"].map(SUBSP_COLORS)

    g = sns.clustermap(
        mat, cmap="YlOrRd", annot=True, fmt="d", linewidths=0.5,
        row_colors=row_colors, col_cluster=False, row_cluster=False,
        figsize=(max(10, len(sys_cols) * 2.5), max(6, len(mat) * 0.55)),
        cbar_kws={"label": "Hit count"},
    )
    g.ax_heatmap.set_ylabel("")
    g.ax_heatmap.set_xlabel("")
    g.fig.suptitle("ESX/T7SS Components — HMMER Pfam Domain Hits", y=1.02,
                   fontsize=14, fontweight="bold")

    handles = [mpatches.Patch(color=c, label=s) for s, c in SUBSP_COLORS.items()]
    g.ax_heatmap.legend(handles=handles, title="Subspecies",
                        bbox_to_anchor=(1.4, 1), loc="upper left")

    g.savefig(os.path.join(FIG_DIR, "esx_hmmer_heatmap.png"), dpi=200, bbox_inches="tight")
    g.savefig(os.path.join(FIG_DIR, "esx_hmmer_heatmap.pdf"), dpi=200, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {FIG_DIR}/esx_hmmer_heatmap.png")


def plot_blastp_heatmap():
    """Heatmap of BLASTP ESX component hits per isolate."""
    tsv = os.path.join(ESX_DIR, "blastp_esx_summary.tsv")
    if not os.path.isfile(tsv):
        return

    df = pd.read_csv(tsv, sep="\t")
    sys_cols = [c for c in df.columns if c not in ("Isolate", "Subspecies")]
    if not sys_cols or df[sys_cols].sum().sum() == 0:
        return

    df = df.set_index("Isolate")
    ordered = [i for i in ISOLATE_ORDER if i in df.index]
    df = df.loc[ordered]

    mat = df[sys_cols].fillna(0).astype(int)
    row_colors = df["Subspecies"].map(SUBSP_COLORS)

    g = sns.clustermap(
        mat, cmap="viridis", annot=True, fmt="d", linewidths=0.5,
        row_colors=row_colors, col_cluster=False, row_cluster=False,
        figsize=(max(10, len(sys_cols) * 1.5), max(6, len(mat) * 0.55)),
        cbar_kws={"label": "Hit count"},
    )
    g.ax_heatmap.set_ylabel("")
    g.fig.suptitle("ESX/T7SS Components — BLASTP vs H37Rv Reference", y=1.02,
                   fontsize=14, fontweight="bold")

    handles = [mpatches.Patch(color=c, label=s) for s, c in SUBSP_COLORS.items()]
    g.ax_heatmap.legend(handles=handles, title="Subspecies",
                        bbox_to_anchor=(1.4, 1), loc="upper left")

    g.savefig(os.path.join(FIG_DIR, "esx_blastp_heatmap.png"), dpi=200, bbox_inches="tight")
    g.savefig(os.path.join(FIG_DIR, "esx_blastp_heatmap.pdf"), dpi=200, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {FIG_DIR}/esx_blastp_heatmap.png")


if __name__ == "__main__":
    print("Generating ESX/T7SS figures...")
    plot_hmmer_barplot()
    plot_hmmer_heatmap()
    plot_blastp_heatmap()
    print("Done.")
