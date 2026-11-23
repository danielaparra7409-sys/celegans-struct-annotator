"""Generate Maryam's three CeMbio proteome annotation figures.

Outputs (docs/figures/maryam_figures/):
  protein_length_distribution.png
  taxonomic_distribution.png
  isolation_context_distribution.png
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
REPO = Path.home() / "code" / "celegans-struct-annotator"
BASE = Path(
    "/mnt/c/Users/Daniela/OneDrive - Universidad Nacional de Colombia"
    "/Escritorio/Tareas/Trabajo C.elegans/CeMbio"
)

MASTER_TSV  = BASE  / "tables" / "cembio_master_table_minimal_no_sequence.tsv"
TAX_TSV     = REPO  / "docs"   / "tables" / "taxonomy_annotation.tsv"
ECO_TSV     = REPO  / "docs"   / "tables" / "organism_ecology_annotation.tsv"
FIG_DIR     = REPO  / "docs"   / "figures" / "maryam_figures"

FIG_DIR.mkdir(parents=True, exist_ok=True)
DPI = 300

# ---------------------------------------------------------------------------
# Load master table once
# ---------------------------------------------------------------------------
print("Cargando tabla maestra…")
master = pd.read_csv(MASTER_TSV, sep="\t", usecols=["organism_guess", "sequence_length"],
                     dtype={"organism_guess": str, "sequence_length": "Int64"})
master = master.dropna(subset=["sequence_length"])
print(f"  {len(master):,} filas cargadas")

# ---------------------------------------------------------------------------
# Helper
# ---------------------------------------------------------------------------
PHYLUM_COLORS = {
    "Pseudomonadota": "#1565C0",
    "Bacteroidota":   "#E65100",
}
PHYLUM_DEFAULT = "#78909C"

def _phylum_color(p):
    return PHYLUM_COLORS.get(p, PHYLUM_DEFAULT)

def _org_label(name: str) -> str:
    """Replace _ with space for display."""
    return name.replace("_", " ")

def _fmt(n: int) -> str:
    return f"{n:,}".replace(",", ".")


# ===========================================================================
# FIGURA 1 — protein_length_distribution.png
# ===========================================================================
def fig_protein_lengths():
    print("Figura 1: boxplot de longitudes…")

    # Compute per-organism stats for sorting
    grouped = master.groupby("organism_guess")["sequence_length"]
    medians = grouped.median().sort_values(ascending=False)
    organisms_sorted = medians.index.tolist()

    data_by_org = [master.loc[master["organism_guess"] == org, "sequence_length"].values
                   for org in organisms_sorted]

    global_median = master["sequence_length"].median()
    n_total = len(master)

    fig, ax = plt.subplots(figsize=(11, 7))

    bp = ax.boxplot(
        data_by_org,
        vert=False,
        patch_artist=True,
        medianprops=dict(color="#D32F2F", linewidth=2),
        boxprops=dict(facecolor="#BBDEFB", color="#1565C0"),
        whiskerprops=dict(color="#1565C0"),
        capprops=dict(color="#1565C0"),
        flierprops=dict(marker=".", color="#90A4AE", markersize=2, alpha=0.4),
        widths=0.6,
    )

    ax.axvline(global_median, color="#388E3C", linestyle="--", linewidth=1.4,
               label=f"Mediana global = {int(global_median)} aa")

    ytick_labels = [_org_label(o) for o in organisms_sorted]
    ax.set_yticks(range(1, len(organisms_sorted) + 1))
    ax.set_yticklabels(ytick_labels, fontstyle="italic", fontsize=9)
    ax.set_xlabel("Longitud de proteína (aa)", fontsize=10)
    ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"{int(x):,}".replace(",", ".")))
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(fontsize=9, loc="lower right")

    ax.set_title(
        f"Distribución de longitudes de proteína por organismo (N={_fmt(n_total)})",
        fontsize=11, fontweight="bold", pad=10,
    )
    ax.text(0.5, -0.08,
            "Fuente: cembio_master_table_minimal_no_sequence.tsv, columna sequence_length",
            transform=ax.transAxes, ha="center", fontsize=7.5, color="#555555")

    fig.tight_layout()
    out = FIG_DIR / "protein_length_distribution.png"
    fig.savefig(out, dpi=DPI, bbox_inches="tight")
    plt.close(fig)
    print(f"  [OK] {out.name}")
    return out


# ===========================================================================
# FIGURA 2 — taxonomic_distribution.png
# ===========================================================================
def fig_taxonomic_distribution():
    print("Figura 2: distribución taxonómica…")

    tax = pd.read_csv(TAX_TSV, sep="\t", dtype=str)
    merged = master.merge(tax[["organism_guess", "family", "phylum"]],
                          on="organism_guess", how="left")

    # --- Panel A: by family ---
    fam_counts = merged.groupby(["family", "phylum"]).size().reset_index(name="count")
    fam_counts = fam_counts.sort_values("count", ascending=False).reset_index(drop=True)

    # --- Panel B: by phylum ---
    phy_counts = merged.groupby("phylum").size().reset_index(name="count")
    phy_counts = phy_counts.sort_values("count", ascending=False).reset_index(drop=True)

    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(14, 6),
                                      gridspec_kw={"width_ratios": [2.2, 1]})

    # Panel A
    fam_colors = [_phylum_color(p) for p in fam_counts["phylum"]]
    bars_a = ax_a.bar(
        range(len(fam_counts)), fam_counts["count"],
        color=fam_colors, edgecolor="white", width=0.7,
    )
    for bar, val in zip(bars_a, fam_counts["count"]):
        ax_a.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 80,
                  _fmt(val), ha="center", va="bottom", fontsize=8)

    ax_a.set_xticks(range(len(fam_counts)))
    ax_a.set_xticklabels(fam_counts["family"], rotation=35, ha="right",
                         fontstyle="italic", fontsize=8.5)
    ax_a.set_ylabel("Número de proteínas", fontsize=9)
    ax_a.yaxis.set_major_formatter(
        mticker.FuncFormatter(lambda x, _: f"{int(x):,}".replace(",", ".")))
    ax_a.spines[["top", "right"]].set_visible(False)
    ax_a.set_title("Por familia", fontsize=10, fontweight="bold")

    # Panel B
    phy_colors = [_phylum_color(p) for p in phy_counts["phylum"]]
    bars_b = ax_b.bar(
        range(len(phy_counts)), phy_counts["count"],
        color=phy_colors, edgecolor="white", width=0.55,
    )
    for bar, val in zip(bars_b, phy_counts["count"]):
        ax_b.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 80,
                  _fmt(val), ha="center", va="bottom", fontsize=9)

    ax_b.set_xticks(range(len(phy_counts)))
    ax_b.set_xticklabels(phy_counts["phylum"], rotation=25, ha="right", fontsize=9)
    ax_b.set_ylabel("Número de proteínas", fontsize=9)
    ax_b.yaxis.set_major_formatter(
        mticker.FuncFormatter(lambda x, _: f"{int(x):,}".replace(",", ".")))
    ax_b.spines[["top", "right"]].set_visible(False)
    ax_b.set_title("Por filo", fontsize=10, fontweight="bold")

    # Shared legend
    legend_patches = [mpatches.Patch(color=c, label=p)
                      for p, c in PHYLUM_COLORS.items()]
    fig.legend(handles=legend_patches, loc="upper center",
               bbox_to_anchor=(0.5, 1.0), ncol=2, fontsize=9,
               frameon=False)

    fig.suptitle(f"Distribución taxonómica del proteoma CeMbio (N={_fmt(len(merged))})",
                 fontsize=11, fontweight="bold", y=1.04)
    fig.text(0.5, -0.04,
             "Fuente: taxonomy_annotation.tsv + tabla maestra CeMbio",
             ha="center", fontsize=7.5, color="#555555")

    fig.tight_layout()
    out = FIG_DIR / "taxonomic_distribution.png"
    fig.savefig(out, dpi=DPI, bbox_inches="tight")
    plt.close(fig)
    print(f"  [OK] {out.name}")
    return out


# ===========================================================================
# FIGURA 3 — isolation_context_distribution.png
# ===========================================================================
def fig_isolation_context():
    print("Figura 3: contexto de aislamiento…")

    eco = pd.read_csv(ECO_TSV, sep="\t", dtype=str,
                      usecols=["organism_guess", "original_isolation_context"])
    merged = master.merge(eco, on="organism_guess", how="left")

    CONTEXT_ORDER = ["environmental", "plant_associated",
                     "animal_associated", "clinical", "unknown"]
    CONTEXT_COLORS = {
        "environmental":   "#388E3C",
        "plant_associated":"#8BC34A",
        "animal_associated":"#1976D2",
        "clinical":        "#C62828",
        "unknown":         "#9E9E9E",
    }
    CONTEXT_LABELS = {
        "environmental":    "Environmental",
        "plant_associated": "Plant-associated",
        "animal_associated":"Animal-associated",
        "clinical":         "Clinical",
        "unknown":          "Unknown",
    }

    prot_counts  = merged.groupby("original_isolation_context").size()
    species_counts = eco.groupby("original_isolation_context").size()

    fig, ax = plt.subplots(figsize=(10, 6))

    x_pos = range(len(CONTEXT_ORDER))
    for i, ctx in enumerate(CONTEXT_ORDER):
        n_prot = int(prot_counts.get(ctx, 0))
        n_sp   = int(species_counts.get(ctx, 0))
        bar = ax.bar(i, n_prot, color=CONTEXT_COLORS[ctx],
                     edgecolor="white", width=0.6)
        ax.text(i, n_prot + 120,
                f"{_fmt(n_prot)}\n(N={n_sp} sp.)",
                ha="center", va="bottom", fontsize=9, fontweight="bold")

    ax.set_xticks(list(x_pos))
    ax.set_xticklabels([CONTEXT_LABELS[c] for c in CONTEXT_ORDER], fontsize=10)
    ax.set_ylabel("Número de proteínas", fontsize=10)
    ax.yaxis.set_major_formatter(
        mticker.FuncFormatter(lambda x, _: f"{int(x):,}".replace(",", ".")))
    ax.spines[["top", "right"]].set_visible(False)

    ax.set_title(
        f"Contexto original de aislamiento — proteínas CeMbio por fuente de descripción (N={_fmt(len(merged))})",
        fontsize=11, fontweight="bold", pad=10,
    )
    fig.text(
        0.5, -0.04,
        "Clasificación basada en fuente de aislamiento de la descripción original de la especie.\n"
        "No implica adaptación ecológica obligada.",
        ha="center", fontsize=8, color="#555555",
    )

    fig.tight_layout()
    out = FIG_DIR / "isolation_context_distribution.png"
    fig.savefig(out, dpi=DPI, bbox_inches="tight")
    plt.close(fig)
    print(f"  [OK] {out.name}")
    return out


# ===========================================================================
# Run & collect stats for handoff
# ===========================================================================
if __name__ == "__main__":
    out1 = fig_protein_lengths()
    out2 = fig_taxonomic_distribution()
    out3 = fig_isolation_context()

    # ---- stats for handoff text ----
    print("\n=== STATS PARA HANDOFF ===")

    # Fig 1 stats
    grouped = master.groupby("organism_guess")["sequence_length"]
    medians = grouped.median().sort_values(ascending=False)
    global_median = int(master["sequence_length"].median())
    global_min    = int(master["sequence_length"].min())
    global_max    = int(master["sequence_length"].max())
    longest_org   = medians.index[0].replace("_", " ")
    shortest_org  = medians.index[-1].replace("_", " ")
    print(f"Fig1 global_median={global_median} min={global_min} max={global_max}")
    print(f"Fig1 longest_org={longest_org} (median={int(medians.iloc[0])})")
    print(f"Fig1 shortest_org={shortest_org} (median={int(medians.iloc[-1])})")

    # Fig 2 stats
    tax = pd.read_csv(TAX_TSV, sep="\t", dtype=str)
    merged_tax = master.merge(tax[["organism_guess", "family", "phylum"]],
                              on="organism_guess", how="left")
    fam_counts = merged_tax.groupby(["family","phylum"]).size().sort_values(ascending=False)
    phy_counts = merged_tax.groupby("phylum").size().sort_values(ascending=False)
    print("Fig2 families:", fam_counts.to_dict())
    print("Fig2 phyla:", phy_counts.to_dict())

    # Fig 3 stats
    eco = pd.read_csv(ECO_TSV, sep="\t", dtype=str,
                      usecols=["organism_guess", "original_isolation_context"])
    merged_eco = master.merge(eco, on="organism_guess", how="left")
    ctx_counts = merged_eco.groupby("original_isolation_context").size().sort_values(ascending=False)
    sp_counts  = eco.groupby("original_isolation_context").size()
    total = len(merged_eco)
    print("Fig3 contexts:", ctx_counts.to_dict())
    print("Fig3 species per context:", sp_counts.to_dict())
    for ctx, cnt in ctx_counts.items():
        print(f"  {ctx}: {cnt:,} prot ({100*cnt/total:.1f}%), {sp_counts.get(ctx,0)} sp.")

    print("\nDone.")
