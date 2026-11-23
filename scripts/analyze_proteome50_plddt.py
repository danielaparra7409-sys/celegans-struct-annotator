"""
Extract pLDDT values from AlphaFold .cif files (pilot 986 structures),
cross-reference with SwissProt hit metadata, and produce quality figures.

pLDDT is stored in the B_iso_or_equiv field (column index 14) of ATOM records.
One value per residue is extracted using CA atoms only.
"""

import os
import sys
import glob
import statistics
import csv
from pathlib import Path
from datetime import datetime

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
BASE = "/mnt/c/Users/Daniela/OneDrive - Universidad Nacional de Colombia/Escritorio/Tareas/Trabajo C.elegans/CeMbio"
REPO = Path(__file__).resolve().parent.parent

STRUCT_DIR   = Path(BASE) / "structures" / "alphafold" / "proteome50"
LOG_TSV      = Path(BASE) / "tables" / "proteome50_alphafold_download_log.tsv"
HITS_TSV     = REPO / "docs" / "tables" / "proteome50_vs_swissprot_best_hits.tsv"
OUT_SUMMARY  = Path(BASE) / "tables" / "proteome50_alphafold_plddt_summary.tsv"
OUT_ANNOT    = Path(BASE) / "tables" / "proteome50_alphafold_plddt_annotated.tsv"
OUT_COUNTS   = REPO / "docs" / "tables" / "proteome50_alphafold_plddt_category_counts.tsv"
OUT_NOTES    = Path(BASE) / "notes" / "proteome50_alphafold_plddt_summary.txt"
FIGS_DIR     = REPO / "docs" / "figures" / "alphafold_quality"
FIGS_DIR.mkdir(parents=True, exist_ok=True)

# pLDDT category thresholds
def plddt_category(mean_val):
    if mean_val >= 90:
        return "very_high"
    elif mean_val >= 70:
        return "confident"
    elif mean_val >= 50:
        return "low"
    else:
        return "very_low"

CATEGORY_ORDER  = ["very_high", "confident", "low", "very_low"]
CATEGORY_COLORS = {
    "very_high":    "#1a7a2e",
    "confident":    "#2166ac",
    "low":          "#f4a224",
    "very_low":     "#c0392b",
}

# ---------------------------------------------------------------------------
# PASO 1 — inventario (ya verificado externamente; reportamos aquí)
# ---------------------------------------------------------------------------
all_folders = sorted([d for d in STRUCT_DIR.iterdir() if d.is_dir()])
print(f"[PASO 1] Carpetas encontradas: {len(all_folders)}")
cif_count  = sum(1 for d in all_folders if list(d.glob("*.cif")))
pdb_count  = sum(1 for d in all_folders if list(d.glob("*.pdb")))
empty_count = sum(1 for d in all_folders if not any(d.iterdir()))
print(f"         Con .cif : {cif_count}")
print(f"         Con .pdb : {pdb_count}")
print(f"         Vacías   : {empty_count}")

# ---------------------------------------------------------------------------
# PASO 2 — extraer pLDDT de cada .cif
# ---------------------------------------------------------------------------
print("\n[PASO 2] Extrayendo pLDDT de archivos .cif …")

rows_summary = []
errors       = []

for folder in all_folders:
    cif_files = list(folder.glob("*.cif"))
    if not cif_files:
        errors.append((folder.name, "no_cif_found"))
        continue

    cif_path = cif_files[0]
    plddt_values = []

    try:
        with open(cif_path, "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if not line.startswith("ATOM"):
                    continue
                parts = line.split()
                # Need at least 15 fields; column 3 = atom name; column 14 = B_iso_or_equiv
                if len(parts) < 15:
                    continue
                atom_name = parts[3]
                if atom_name != "CA":
                    continue
                try:
                    bfactor = float(parts[14])
                except ValueError:
                    continue
                plddt_values.append(bfactor)

        if not plddt_values:
            errors.append((folder.name, "no_CA_atoms_found"))
            continue

        mean_val   = statistics.mean(plddt_values)
        median_val = statistics.median(plddt_values)
        min_val    = min(plddt_values)
        max_val    = max(plddt_values)
        n_res      = len(plddt_values)
        cat        = plddt_category(mean_val)

        rows_summary.append({
            "accession":     folder.name,
            "plddt_mean":    round(mean_val, 3),
            "plddt_median":  round(median_val, 3),
            "plddt_min":     round(min_val, 3),
            "plddt_max":     round(max_val, 3),
            "n_residues":    n_res,
            "plddt_category": cat,
            "cif_path":      str(cif_path),
        })

    except Exception as exc:
        errors.append((folder.name, f"read_error: {exc}"))

print(f"         Estructuras analizadas con éxito: {len(rows_summary)}")
if errors:
    print(f"         Errores: {len(errors)}")
    for acc, msg in errors[:5]:
        print(f"           {acc}: {msg}")

# Write pLDDT summary table
SUMMARY_COLS = ["accession", "plddt_mean", "plddt_median", "plddt_min",
                "plddt_max", "n_residues", "plddt_category", "cif_path"]
with open(OUT_SUMMARY, "w", newline="", encoding="utf-8") as fh:
    writer = csv.DictWriter(fh, fieldnames=SUMMARY_COLS, delimiter="\t")
    writer.writeheader()
    writer.writerows(rows_summary)
print(f"         Guardado: {OUT_SUMMARY}")

# ---------------------------------------------------------------------------
# PASO 3 — cruzar con metadatos
# ---------------------------------------------------------------------------
print("\n[PASO 3] Cruzando con metadatos …")

# Load download log → dict accession → status
log_by_acc = {}
with open(LOG_TSV, "r", encoding="utf-8") as fh:
    reader = csv.DictReader(fh, delimiter="\t")
    for row in reader:
        log_by_acc[row["accession"]] = row["status"]

# Load hits table → best hit per swissprot_accession
# "Best" = highest bits score; keep pident, evalue, bits, confidence
hits_by_acc = {}
with open(HITS_TSV, "r", encoding="utf-8") as fh:
    reader = csv.DictReader(fh, delimiter="\t")
    for row in reader:
        acc = row["swissprot_accession"]
        if not acc:
            continue
        try:
            bits = float(row["bits"])
        except (ValueError, KeyError):
            bits = 0.0
        if acc not in hits_by_acc or bits > hits_by_acc[acc]["_bits"]:
            hits_by_acc[acc] = {
                "_bits":       bits,
                "hit_category": row.get("confidence", ""),
                "pident":       row.get("pident", ""),
                "evalue":       row.get("evalue", ""),
                "bits":         row.get("bits", ""),
            }

# Build annotated rows
rows_annot = []
for r in rows_summary:
    acc  = r["accession"]
    hit  = hits_by_acc.get(acc, {})
    annot = dict(r)
    annot["download_status"] = log_by_acc.get(acc, "not_in_log")
    annot["hit_category"]    = hit.get("hit_category", "")
    annot["pident"]          = hit.get("pident", "")
    annot["evalue"]          = hit.get("evalue", "")
    annot["bits"]            = hit.get("bits", "")
    rows_annot.append(annot)

ANNOT_COLS = ["accession", "plddt_mean", "plddt_median", "plddt_min",
              "plddt_max", "n_residues", "plddt_category",
              "download_status", "hit_category", "pident", "evalue", "bits",
              "cif_path"]
with open(OUT_ANNOT, "w", newline="", encoding="utf-8") as fh:
    writer = csv.DictWriter(fh, fieldnames=ANNOT_COLS, delimiter="\t",
                            extrasaction="ignore")
    writer.writeheader()
    writer.writerows(rows_annot)
print(f"         Guardado: {OUT_ANNOT}")

# ---------------------------------------------------------------------------
# PASO 4 — figuras
# ---------------------------------------------------------------------------
print("\n[PASO 4] Generando figuras …")

plddt_means     = [r["plddt_mean"]    for r in rows_summary]
categories      = [r["plddt_category"] for r in rows_summary]
plddt_means_arr = np.array(plddt_means)

# Category counts
cat_counts = {c: categories.count(c) for c in CATEGORY_ORDER}
N = len(rows_summary)

# ---- Figura 1: distribución por categoría ----
fig, ax = plt.subplots(figsize=(7, 5))
x_pos = range(len(CATEGORY_ORDER))
bars = ax.bar(
    x_pos,
    [cat_counts[c] for c in CATEGORY_ORDER],
    color=[CATEGORY_COLORS[c] for c in CATEGORY_ORDER],
    edgecolor="black", linewidth=0.6, width=0.55
)
for bar, cat in zip(bars, CATEGORY_ORDER):
    cnt = cat_counts[cat]
    pct = cnt / N * 100
    ax.text(bar.get_x() + bar.get_width() / 2,
            bar.get_height() + 3,
            f"{cnt}\n({pct:.1f}%)",
            ha="center", va="bottom", fontsize=9)

ax.set_xticks(list(x_pos))
ax.set_xticklabels(CATEGORY_ORDER, fontsize=10)
ax.set_ylabel("Número de estructuras", fontsize=11)
ax.set_title(f"Distribución de calidad pLDDT — piloto AlphaFold (N={N})", fontsize=11)
ax.set_ylim(0, max(cat_counts.values()) * 1.2)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
fig.text(0.5, 0.01,
         "pLDDT medio por estructura. Umbrales: very_high≥90, confident 70–89, low 50–69, very_low<50",
         ha="center", fontsize=7.5, color="gray")
plt.tight_layout(rect=[0, 0.04, 1, 1])
fig.savefig(FIGS_DIR / "plddt_category_distribution.png", dpi=300)
plt.close(fig)
print(f"         Fig 1: {FIGS_DIR}/plddt_category_distribution.png")

# ---- Figura 2: histograma de pLDDT medio ----
fig, ax = plt.subplots(figsize=(7, 5))
ax.hist(plddt_means_arr, bins=30, color="#1d3557", edgecolor="white", linewidth=0.4)
for thresh, lbl in [(50, "50"), (70, "70"), (90, "90")]:
    ax.axvline(thresh, color="black", linestyle="--", linewidth=1.0,
               label=f"pLDDT = {lbl}")
ax.set_xlabel("pLDDT medio por estructura", fontsize=11)
ax.set_ylabel("Número de estructuras", fontsize=11)
ax.set_title(f"Distribución de pLDDT medio por estructura (N={N})", fontsize=11)
ax.legend(fontsize=9)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
plt.tight_layout()
fig.savefig(FIGS_DIR / "plddt_histogram.png", dpi=300)
plt.close(fig)
print(f"         Fig 2: {FIGS_DIR}/plddt_histogram.png")

# ---- Figura 3: pLDDT vs pident ----
# Subset rows with pident available
HCAT_COLORS = {
    "strong_sequence_hit":   "#1a7a2e",
    "moderate_sequence_hit": "#2166ac",
    "weak_but_possible_hit": "#f4a224",
    "low_confidence_hit":    "#c0392b",
}
fig, ax = plt.subplots(figsize=(7, 5))
plotted = 0
for cat_name, color in HCAT_COLORS.items():
    xs, ys = [], []
    for r in rows_annot:
        if r.get("hit_category") == cat_name and r["pident"] != "":
            try:
                xs.append(float(r["pident"]))
                ys.append(r["plddt_mean"])
            except ValueError:
                pass
    if xs:
        label = cat_name.replace("_sequence_hit", "").replace("_but_possible_hit", " (weak)")
        ax.scatter(xs, ys, c=color, alpha=0.5, s=18, label=label, edgecolors="none")
        plotted += len(xs)

ax.set_xlabel("Identidad de secuencia con SwissProt — pident (%)", fontsize=11)
ax.set_ylabel("pLDDT medio", fontsize=11)
ax.set_title(f"pLDDT medio vs identidad de secuencia con SwissProt (N={plotted})", fontsize=11)
ax.legend(fontsize=9, framealpha=0.7)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
fig.text(0.5, 0.01,
         "Cada punto es una estructura AlphaFold de un homólogo SwissProt. "
         "pLDDT y pident son del homólogo, no de la proteína CeMbio.",
         ha="center", fontsize=7.5, color="gray")
plt.tight_layout(rect=[0, 0.04, 1, 1])
fig.savefig(FIGS_DIR / "plddt_vs_pident.png", dpi=300)
plt.close(fig)
print(f"         Fig 3: {FIGS_DIR}/plddt_vs_pident.png")

# ---- Figura 4: boxplot pLDDT por hit_category ----
HCAT_ORDER = ["strong_sequence_hit", "moderate_sequence_hit",
              "weak_but_possible_hit", "low_confidence_hit"]
HCAT_LABELS = ["strong", "moderate", "weak", "low_confidence"]

groups = []
for cat_name in HCAT_ORDER:
    vals = [r["plddt_mean"] for r in rows_annot if r.get("hit_category") == cat_name]
    groups.append(vals)

fig, ax = plt.subplots(figsize=(8, 5))
colors_list = [HCAT_COLORS[c] for c in HCAT_ORDER]
bp = ax.boxplot(
    groups, patch_artist=True, notch=False,
    medianprops=dict(color="black", linewidth=1.5),
    whiskerprops=dict(linewidth=1.0),
    capprops=dict(linewidth=1.0),
    flierprops=dict(marker="o", markersize=3, alpha=0.4),
)
for patch, color in zip(bp["boxes"], colors_list):
    patch.set_facecolor(color)
    patch.set_alpha(0.75)

ax.set_xticks(range(1, len(HCAT_ORDER) + 1))
ax.set_xticklabels(
    [f"{lbl}\n(n={len(groups[i])})" for i, lbl in enumerate(HCAT_LABELS)],
    fontsize=10
)
ax.set_ylabel("pLDDT medio por estructura", fontsize=11)
ax.set_title(f"Distribución de pLDDT por categoría de hit SwissProt (N={N})", fontsize=11)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
plt.tight_layout()
fig.savefig(FIGS_DIR / "plddt_by_hit_category.png", dpi=300)
plt.close(fig)
print(f"         Fig 4: {FIGS_DIR}/plddt_by_hit_category.png")

# ---------------------------------------------------------------------------
# PASO 5 — resumen y archivos de texto
# ---------------------------------------------------------------------------
print("\n[PASO 5] Calculando estadísticas globales …")

global_mean   = statistics.mean(plddt_means)
global_median = statistics.median(plddt_means)

top_row    = max(rows_summary, key=lambda r: r["plddt_mean"])
bottom_row = min(rows_summary, key=lambda r: r["plddt_mean"])

# Correlation pLDDT vs pident
pident_vals, plddt_paired = [], []
for r in rows_annot:
    if r["pident"] != "":
        try:
            pident_vals.append(float(r["pident"]))
            plddt_paired.append(r["plddt_mean"])
        except ValueError:
            pass

if len(pident_vals) >= 2:
    corr = np.corrcoef(pident_vals, plddt_paired)[0, 1]
    corr_str = f"{corr:.3f} (n={len(pident_vals)})"
else:
    corr_str = "no calculable (datos insuficientes)"

# Build summary text
lines = [
    f"Resumen pLDDT — AlphaFold proteome50 piloto",
    f"Generado: {datetime.now().strftime('%Y-%m-%d %H:%M')}",
    "",
    f"Total estructuras analizadas : {N}",
    "",
    "Distribución por categoría pLDDT:",
]
for cat in CATEGORY_ORDER:
    cnt = cat_counts[cat]
    pct = cnt / N * 100
    lines.append(f"  {cat:<15}: {cnt:>4}  ({pct:.1f}%)")

lines += [
    "",
    f"pLDDT medio global    : {global_mean:.2f}",
    f"pLDDT mediano global  : {global_median:.2f}",
    "",
    f"Estructura con pLDDT más ALTO:",
    f"  {top_row['accession']}  pLDDT_mean={top_row['plddt_mean']}  residuos={top_row['n_residues']}",
    f"Estructura con pLDDT más BAJO:",
    f"  {bottom_row['accession']}  pLDDT_mean={bottom_row['plddt_mean']}  residuos={bottom_row['n_residues']}",
    "",
    f"Correlación pLDDT vs pident: {corr_str}",
    "",
    "Nota: Las estructuras son modelos AlphaFold de homólogos SwissProt,",
    "no de las proteínas CeMbio originales. pLDDT alto indica confianza",
    "en el modelo del homólogo, no función confirmada de la proteína CeMbio.",
]
if errors:
    lines += ["", f"Errores de lectura ({len(errors)} estructuras):"]
    for acc, msg in errors:
        lines.append(f"  {acc}: {msg}")

summary_text = "\n".join(lines)
print("\n" + "="*60)
print(summary_text)
print("="*60)

OUT_NOTES.parent.mkdir(parents=True, exist_ok=True)
with open(OUT_NOTES, "w", encoding="utf-8") as fh:
    fh.write(summary_text + "\n")
print(f"\n         Guardado: {OUT_NOTES}")

# Category counts TSV
with open(OUT_COUNTS, "w", newline="", encoding="utf-8") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["plddt_category", "count", "percentage"])
    for cat in CATEGORY_ORDER:
        cnt = cat_counts[cat]
        writer.writerow([cat, cnt, round(cnt / N * 100, 2)])
print(f"         Guardado: {OUT_COUNTS}")

print("\n[DONE] Análisis completo.")
