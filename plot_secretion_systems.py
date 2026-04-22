"""
plot_secretion_systems.py — Stacked bar chart of bacterial secretion systems
across 12 MABC isolates.

Reads all_systems.tsv from MacSyFinder output directories for each model pack,
applies quality filters, and produces stacked bar charts grouped by system type.

Generates one plot per model pack + one combined plot.
"""

import os
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

# ──────────────────────────────────────────────────────────────────────────────
# CONFIG
# ──────────────────────────────────────────────────────────────────────────────
RESULTS_DIR = "results"
FIG_DIR = os.path.join(RESULTS_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

MODELS = ["TXSScan", "TFFscan", "CONJScan", "CasFinder"]

# Isolate order grouped by subspecies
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

SUBSP_COLORS = {"abscessus": "#E74C3C", "bolletii": "#3498DB", "massiliense": "#2ECC71"}

# Quality filters (set to None to disable a filter)
FILTERS = {
    "sys_wholeness":   ("==", 1.0),
    "hit_profile_cov": (">=", 0.8),
    "hit_seq_cov":     (">=", 0.8),
    "hit_score":       (">=", 150),
    "hit_i_eval":      ("<=", 1e-10),
}

# ──────────────────────────────────────────────────────────────────────────────
# COLOUR PALETTES — grouped by system type
# ──────────────────────────────────────────────────────────────────────────────
SYSTEM_GENE_COLORS = {
    "T1SS": {"abc": "#E64B35", "omf": "#F39B7F", "mfp": "#DC0000"},
    "T2SS": {
        "gspC": "#FFDC91", "gspD": "#B5D39B", "gspE": "#8DD3C7",
        "gspF": "#BEBADA", "gspG": "#FB8072", "gspH": "#80B1D3",
        "gspI": "#FDB462", "gspJ": "#FCCDE5", "gspK": "#D9D9D9",
        "gspL": "#BC80BD", "gspM": "#CCEBC5",
    },
    "T3SS": {"sctC": "#E64B35", "sctD": "#4DBBD5", "sctJ": "#00A087",
             "sctN": "#3C5488", "sctQ": "#F39B7F", "sctR": "#8491B4",
             "sctS": "#91D1C2", "sctT": "#B09C85", "sctU": "#7E6148",
             "sctV": "#DC0000"},
    "T4SS": {"virB1": "#E64B35", "virB2": "#4DBBD5", "virB3": "#00A087",
             "virB4": "#3C5488", "virB5": "#F39B7F", "virB6": "#8491B4",
             "virB8": "#91D1C2", "virB9": "#B09C85", "virB10": "#7E6148",
             "virB11": "#DC0000", "virD4": "#00A087"},
    "T5SS": {"t5aSS": "#E64B35", "t5bSS": "#4DBBD5", "t5cSS": "#00A087",
             "t5dSS": "#3C5488", "t5eSS": "#F39B7F"},
    "T6SSi":   {"tssB": "#4DBBD5", "tssC": "#00A087", "tssD": "#3C5488",
                "tssE": "#F39B7F", "tssF": "#8491B4", "tssG": "#91D1C2",
                "tssH": "#B09C85", "tssI": "#E64B35", "tssK": "#7E6148",
                "tssL": "#DC0000", "tssM": "#00A087"},
    "T6SSii":  {"tssB": "#4DBBD5", "tssC": "#00A087", "tssD": "#3C5488"},
    "T6SSiii": {
        "tssB": "#4DBBD5", "tssC": "#00A087", "tssD": "#3C5488",
        "tssE": "#F39B7F", "tssF": "#8491B4", "tssG": "#91D1C2",
        "tssH": "#B09C85", "tssI": "#E64B35", "tssK": "#7E6148",
        "tssN": "#DC0000", "tssO": "#00A087", "tssQ": "#3C5488",
        "tssR": "#4DBBD5",
    },
    "T9SS": {"porV": "#E64B35", "sprA": "#4DBBD5", "sprE": "#00A087",
             "sprT": "#3C5488", "gldJ": "#F39B7F", "gldK": "#8491B4",
             "gldL": "#91D1C2", "gldM": "#B09C85", "gldN": "#7E6148"},
    "Flagellum": {"flgB": "#E64B35", "flgC": "#4DBBD5", "fliE": "#00A087",
                  "fliF": "#3C5488", "fliG": "#F39B7F", "fliH": "#8491B4",
                  "fliI": "#91D1C2", "fliM": "#B09C85", "fliN": "#7E6148"},
}

# Flatten to gene -> color lookup
FLAT_COLORS = {}
for sys, genes in SYSTEM_GENE_COLORS.items():
    FLAT_COLORS.update(genes)


# ──────────────────────────────────────────────────────────────────────────────
# DATA LOADING & FILTERING
# ──────────────────────────────────────────────────────────────────────────────
def load_and_filter(tsv_path, label):
    """Read one all_systems.tsv, apply quality filters, return cleaned DataFrame."""
    if not os.path.isfile(tsv_path):
        return pd.DataFrame()

    try:
        df = pd.read_csv(tsv_path, sep="\t", comment="#")
    except Exception:
        return pd.DataFrame()

    if df.empty or len(df.columns) < 3:
        return pd.DataFrame()

    df.columns = df.columns.str.strip()
    df["label"] = label

    for col, (op, val) in FILTERS.items():
        if col not in df.columns:
            continue
        if op == ">=":
            df = df[df[col] >= val]
        elif op == "<=":
            df = df[df[col] <= val]
        elif op == "==":
            df = df[df[col] == val]
    return df


def parse_system_and_gene(gene_name):
    """Extract (system_type, short_gene) from gene names like 'T1SS_omf'."""
    parts = str(gene_name).split("_", 1)
    if len(parts) == 2:
        return parts[0], parts[1]
    return "Other", str(gene_name)


def plot_model(model):
    """Generate stacked bar chart for one model pack across all 12 isolates."""
    frames = []
    for strain in ISOLATE_ORDER:
        tsv = os.path.join(RESULTS_DIR, strain, model, "all_systems.tsv")
        df = load_and_filter(tsv, strain)
        if not df.empty:
            frames.append(df)

    if not frames:
        # No systems found — save placeholder
        fig, ax = plt.subplots(figsize=(10, 5), dpi=150)
        ax.text(0.5, 0.5, f"No {model} systems detected in any isolate",
                ha="center", va="center", fontsize=14, color="#666")
        ax.set_axis_off()
        ax.set_title(f"{model} — MABC Secretion Systems", fontsize=14, fontweight="bold")
        fig.savefig(os.path.join(FIG_DIR, f"{model.lower()}_barplot.png"), bbox_inches="tight")
        fig.savefig(os.path.join(FIG_DIR, f"{model.lower()}_barplot.pdf"), bbox_inches="tight")
        plt.close()
        print(f"  {model}: no systems detected → placeholder saved")
        return

    data = pd.concat(frames, ignore_index=True)

    # Parse system and gene
    if "gene_name" not in data.columns:
        # Try alternate column names
        for col in ["hit_gene_ref", "gene", "gene_name"]:
            if col in data.columns:
                data["gene_name"] = data[col]
                break
        else:
            print(f"  {model}: no gene_name column found")
            return

    data[["system_type", "short_gene"]] = data["gene_name"].apply(
        lambda g: pd.Series(parse_system_and_gene(g))
    )

    # Build pivot: rows = isolate label, columns = short_gene, values = count
    counts = data.groupby(["label", "system_type", "short_gene"]).size().reset_index(name="count")
    pivot = counts.pivot_table(index="label", columns="short_gene", values="count", fill_value=0)

    # Reorder isolates
    label_order = [s for s in ISOLATE_ORDER if s in pivot.index]
    pivot = pivot.loc[label_order]

    # Gene order grouped by system type
    gene_info = counts[["system_type", "short_gene"]].drop_duplicates()
    gene_info = gene_info.sort_values(["system_type", "short_gene"])
    ordered_genes = [g for g in gene_info["short_gene"].tolist() if g in pivot.columns]
    pivot = pivot[ordered_genes]

    bar_colors = [FLAT_COLORS.get(g, "#AAAAAA") for g in ordered_genes]

    # Plot
    n_genomes = len(pivot)
    fig_width = max(8, n_genomes * 0.9 + 4)
    fig, ax = plt.subplots(figsize=(fig_width, 6), dpi=150)

    x = np.arange(n_genomes)
    bar_width = 0.6
    bottoms = np.zeros(n_genomes)

    for gene, color in zip(ordered_genes, bar_colors):
        vals = pivot[gene].values
        ax.bar(x, vals, bar_width, bottom=bottoms, color=color,
               edgecolor="black", linewidth=0.5, label=gene)
        bottoms += vals

    # X-axis with subspecies coloring
    ax.set_xticks(x)
    ax.set_xticklabels(pivot.index, rotation=45, ha="right", fontsize=10)

    # Subspecies color bar under x-axis
    for idx, iso in enumerate(label_order):
        ax.axvspan(idx - 0.35, idx + 0.35, ymin=-0.06, ymax=-0.02,
                   color=SUBSP_COLORS.get(SUBSPECIES.get(iso, ""), "#999"),
                   clip_on=False)

    ax.set_ylabel("Gene count", fontsize=12, fontweight="bold")
    ax.yaxis.set_major_locator(plt.MaxNLocator(integer=True))
    ax.set_title(f"{model} — Secretion Systems across MABC Isolates",
                 fontsize=14, fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)

    # Legend grouped by system type
    legend_handles = []
    system_order = gene_info["system_type"].unique()
    for sys in system_order:
        legend_handles.append(
            mpatches.Patch(facecolor="none", edgecolor="none", label=f"$\\bf{{{sys}}}$")
        )
        genes_in_sys = gene_info[gene_info["system_type"] == sys]["short_gene"]
        for g in genes_in_sys:
            if g in ordered_genes:
                c = FLAT_COLORS.get(g, "#AAAAAA")
                legend_handles.append(
                    mpatches.Patch(facecolor=c, edgecolor="black", linewidth=0.5, label=g)
                )

    ax.legend(handles=legend_handles, loc="upper left", bbox_to_anchor=(1.01, 1),
              fontsize=9, frameon=True, framealpha=0.9, edgecolor="#cccccc",
              handlelength=1.2, handleheight=1.2)

    plt.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, f"{model.lower()}_barplot.png"), bbox_inches="tight")
    fig.savefig(os.path.join(FIG_DIR, f"{model.lower()}_barplot.pdf"), bbox_inches="tight")
    plt.close()
    print(f"  {model}: saved barplot")


def plot_combined():
    """Combined stacked bar chart — all model packs merged."""
    frames = []
    for strain in ISOLATE_ORDER:
        for model in MODELS:
            tsv = os.path.join(RESULTS_DIR, strain, model, "all_systems.tsv")
            df = load_and_filter(tsv, strain)
            if not df.empty:
                df["model_pack"] = model
                frames.append(df)

    if not frames:
        fig, ax = plt.subplots(figsize=(10, 5), dpi=150)
        ax.text(0.5, 0.5, "No systems detected across any model pack",
                ha="center", va="center", fontsize=14, color="#666")
        ax.set_axis_off()
        ax.set_title("Combined — MABC Secretion Systems", fontsize=14, fontweight="bold")
        fig.savefig(os.path.join(FIG_DIR, "combined_barplot.png"), bbox_inches="tight")
        fig.savefig(os.path.join(FIG_DIR, "combined_barplot.pdf"), bbox_inches="tight")
        plt.close()
        print("  Combined: no systems detected → placeholder saved")
        return

    data = pd.concat(frames, ignore_index=True)

    if "gene_name" not in data.columns:
        for col in ["hit_gene_ref", "gene"]:
            if col in data.columns:
                data["gene_name"] = data[col]
                break

    data[["system_type", "short_gene"]] = data["gene_name"].apply(
        lambda g: pd.Series(parse_system_and_gene(g))
    )

    counts = data.groupby(["label", "system_type", "short_gene"]).size().reset_index(name="count")
    pivot = counts.pivot_table(index="label", columns="short_gene", values="count", fill_value=0)

    label_order = [s for s in ISOLATE_ORDER if s in pivot.index]
    pivot = pivot.loc[label_order]

    gene_info = counts[["system_type", "short_gene"]].drop_duplicates()
    gene_info = gene_info.sort_values(["system_type", "short_gene"])
    ordered_genes = [g for g in gene_info["short_gene"].tolist() if g in pivot.columns]
    pivot = pivot[ordered_genes]
    bar_colors = [FLAT_COLORS.get(g, "#AAAAAA") for g in ordered_genes]

    n_genomes = len(pivot)
    fig_width = max(8, n_genomes * 0.9 + 4)
    fig, ax = plt.subplots(figsize=(fig_width, 6), dpi=150)

    x = np.arange(n_genomes)
    bar_width = 0.6
    bottoms = np.zeros(n_genomes)

    for gene, color in zip(ordered_genes, bar_colors):
        vals = pivot[gene].values
        ax.bar(x, vals, bar_width, bottom=bottoms, color=color,
               edgecolor="black", linewidth=0.5, label=gene)
        bottoms += vals

    ax.set_xticks(x)
    ax.set_xticklabels(pivot.index, rotation=45, ha="right", fontsize=10)

    for idx, iso in enumerate(label_order):
        ax.axvspan(idx - 0.35, idx + 0.35, ymin=-0.06, ymax=-0.02,
                   color=SUBSP_COLORS.get(SUBSPECIES.get(iso, ""), "#999"),
                   clip_on=False)

    ax.set_ylabel("Gene count", fontsize=12, fontweight="bold")
    ax.yaxis.set_major_locator(plt.MaxNLocator(integer=True))
    ax.set_title("Combined — All Model Packs across MABC Isolates",
                 fontsize=14, fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)

    legend_handles = []
    for sys in gene_info["system_type"].unique():
        legend_handles.append(
            mpatches.Patch(facecolor="none", edgecolor="none", label=f"$\\bf{{{sys}}}$")
        )
        for g in gene_info[gene_info["system_type"] == sys]["short_gene"]:
            if g in ordered_genes:
                legend_handles.append(
                    mpatches.Patch(facecolor=FLAT_COLORS.get(g, "#AAAAAA"),
                                  edgecolor="black", linewidth=0.5, label=g)
                )

    ax.legend(handles=legend_handles, loc="upper left", bbox_to_anchor=(1.01, 1),
              fontsize=9, frameon=True, framealpha=0.9, edgecolor="#cccccc",
              handlelength=1.2, handleheight=1.2)

    plt.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "combined_barplot.png"), bbox_inches="tight")
    fig.savefig(os.path.join(FIG_DIR, "combined_barplot.pdf"), bbox_inches="tight")
    plt.close()
    print("  Combined: saved barplot")


if __name__ == "__main__":
    print("Generating secretion system bar plots...")
    for model in MODELS:
        plot_model(model)
    plot_combined()
    print("Done.")
