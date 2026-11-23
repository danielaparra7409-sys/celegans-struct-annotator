"""Generate proteome50 structural retrieval summary figures and thesis draft.

Outputs
-------
docs/figures/proteome50_summary/
    funnel_pipeline.png
    swissprot_hit_categories.png
    pident_distribution.png
    alphafold_pilot_results.png
    plddt_distribution.png  (only if pLDDT column present in log)

docs/cembio_checkpoints/
    proteome50_structural_retrieval_results_draft.md
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import pandas as pd

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
REPO = Path.home() / "code" / "celegans-struct-annotator"
BASE = Path(
    "/mnt/c/Users/Daniela/OneDrive - Universidad Nacional de Colombia"
    "/Escritorio/Tareas/Trabajo C.elegans/CeMbio"
)

HITS_TSV   = REPO / "docs" / "tables" / "proteome50_vs_swissprot_best_hits.tsv"
AF_LOG     = BASE / "tables" / "proteome50_alphafold_download_log.tsv"
FIG_DIR    = REPO / "docs" / "figures" / "proteome50_summary"
DRAFT_FILE = REPO / "docs" / "cembio_checkpoints" / "proteome50_structural_retrieval_results_draft.md"

FIG_DIR.mkdir(parents=True, exist_ok=True)
DRAFT_FILE.parent.mkdir(parents=True, exist_ok=True)

DPI = 300

# ---------------------------------------------------------------------------
# Confirmed numbers (do not recalculate)
# ---------------------------------------------------------------------------
N_TOTAL          = 55_534
N_UNIQUE         = 55_174
N_REPS50         = 36_488
N_WITH_HIT       = 23_252
N_STRONG_MOD     = 16_980
N_AF_ELIGIBLE    = 11_382
N_PILOT          = 1_000
N_FOUND          = 986

N_STRONG         = 8_972
N_MODERATE       = 8_008
N_WEAK           = 5_454
N_LOW            = 818
N_NO_HIT         = 13_236

N_NOT_FOUND      = 13
N_ERROR          = 1

created_figures = []


# ---------------------------------------------------------------------------
# Helper
# ---------------------------------------------------------------------------
def _save(fig, path: Path) -> None:
    fig.savefig(path, dpi=DPI, bbox_inches="tight")
    plt.close(fig)
    created_figures.append(path)
    print(f"  [OK] {path.name}")


def _fmt(n: int) -> str:
    return f"{n:,}".replace(",", ".")


# ---------------------------------------------------------------------------
# Figure 1 — funnel_pipeline.png
# ---------------------------------------------------------------------------
def fig_funnel():
    steps = [
        ("Proteínas CeMbio totales",          N_TOTAL),
        ("Secuencias únicas",                  N_UNIQUE),
        ("Representantes 50% (MMseqs2)",       N_REPS50),
        ("Reps con hit SwissProt",             N_WITH_HIT),
        ("Strong + moderate hits",             N_STRONG_MOD),
        ("Accesiones únicas para AlphaFold",   N_AF_ELIGIBLE),
        ("Piloto AlphaFold (accesiones)",       N_PILOT),
        ("Estructuras recuperadas (found)",    N_FOUND),
    ]

    labels = [f"{name}\n(N = {_fmt(n)})" for name, n in steps]
    values = [n for _, n in steps]
    max_v  = values[0]

    fig, ax = plt.subplots(figsize=(10, 7))
    colors = plt.cm.Blues([0.35 + 0.65 * (1 - i / (len(steps) - 1))
                           for i in range(len(steps))])

    y_pos = range(len(steps) - 1, -1, -1)
    bars  = ax.barh(list(y_pos), values, color=colors, height=0.65, edgecolor="white")

    for bar, label, val in zip(bars, labels, values):
        pct = 100 * val / max_v
        ax.text(bar.get_width() + max_v * 0.01, bar.get_y() + bar.get_height() / 2,
                f"{_fmt(val)}  ({pct:.1f}%)", va="center", ha="left", fontsize=8.5)

    ax.set_yticks(list(y_pos))
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.set_xlabel("Número de entidades", fontsize=10)
    ax.set_xlim(0, max_v * 1.32)
    ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"{int(x):,}".replace(",", ".")))
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title(
        "Pipeline de reducción y recuperación estructural (CeMbio proteome50)",
        fontsize=11, fontweight="bold", pad=12,
    )
    fig.tight_layout()
    _save(fig, FIG_DIR / "funnel_pipeline.png")


# ---------------------------------------------------------------------------
# Figure 2 — swissprot_hit_categories.png
# ---------------------------------------------------------------------------
def fig_hit_categories():
    categories = [
        ("no_hit",           "Sin hit SwissProt", N_NO_HIT,   "#9E9E9E"),
        ("strong",           "Strong",            N_STRONG,   "#388E3C"),
        ("moderate",         "Moderate",          N_MODERATE, "#1565C0"),
        ("weak",             "Weak",              N_WEAK,     "#E65100"),
        ("low_confidence",   "Low confidence",    N_LOW,      "#C62828"),
    ]
    categories.sort(key=lambda x: -x[2])

    labels = [f"{lab}\n({_fmt(n)})" for _, lab, n, _ in categories]
    values = [n for _, _, n, _ in categories]
    colors = [c for _, _, _, c in categories]

    fig, ax = plt.subplots(figsize=(9, 5))
    bars = ax.bar(labels, values, color=colors, edgecolor="white", width=0.6)

    for bar, val in zip(bars, values):
        ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 120,
                _fmt(val), ha="center", va="bottom", fontsize=9)

    ax.set_ylabel("Número de representantes", fontsize=10)
    ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"{int(x):,}".replace(",", ".")))
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title(
        "Distribución de categorías de confianza — hits SwissProt (N=36.488)",
        fontsize=11, fontweight="bold", pad=10,
    )
    fig.tight_layout()
    _save(fig, FIG_DIR / "swissprot_hit_categories.png")


# ---------------------------------------------------------------------------
# Figure 3 — pident_distribution.png
# ---------------------------------------------------------------------------
def fig_pident():
    print("  Cargando hits TSV para pident…")
    df = pd.read_csv(HITS_TSV, sep="\t", usecols=["pident", "confidence"], dtype=str)
    valid = {"strong_sequence_hit", "moderate_sequence_hit",
             "weak_but_possible_hit", "low_confidence_hit"}
    df = df[df["confidence"].isin(valid)].copy()
    df["pident"] = pd.to_numeric(df["pident"], errors="coerce")
    df = df.dropna(subset=["pident"])

    n = len(df)
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.hist(df["pident"], bins=40, color="#1A3C6B", edgecolor="white", linewidth=0.4)

    for thresh, lbl in [(30, "30%"), (50, "50%")]:
        ax.axvline(thresh, color="#D32F2F", linestyle="--", linewidth=1.3,
                   label=f"pident = {lbl}")

    ax.set_xlabel("Identidad de secuencia (% pident)", fontsize=10)
    ax.set_ylabel("Número de representantes", fontsize=10)
    ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"{int(x):,}".replace(",", ".")))
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(fontsize=9)
    ax.set_title(
        f"Distribución de identidad de secuencia — mejor hit SwissProt (N={_fmt(n)})",
        fontsize=11, fontweight="bold", pad=10,
    )
    fig.tight_layout()
    _save(fig, FIG_DIR / "pident_distribution.png")


# ---------------------------------------------------------------------------
# Figure 4 — alphafold_pilot_results.png
# ---------------------------------------------------------------------------
def fig_af_pilot():
    total = N_FOUND + N_NOT_FOUND + N_ERROR
    data  = [
        ("Found",     N_FOUND,     "#388E3C"),
        ("Not found", N_NOT_FOUND, "#EF6C00"),
        ("Error",     N_ERROR,     "#C62828"),
    ]

    labels = [f"{lab}\n{_fmt(n)}  ({100*n/total:.1f}%)" for lab, n, _ in data]
    values = [n for _, n, _ in data]
    colors = [c for _, _, c in data]

    fig, ax = plt.subplots(figsize=(7, 5))
    bars = ax.bar(labels, values, color=colors, edgecolor="white", width=0.5)

    for bar, val in zip(bars, values):
        ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 3,
                _fmt(val), ha="center", va="bottom", fontsize=10, fontweight="bold")

    ax.set_ylabel("Número de accesiones", fontsize=10)
    ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"{int(x):,}".replace(",", ".")))
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title(
        "Recuperación de estructuras AlphaFold — piloto 1.000 accesiones",
        fontsize=11, fontweight="bold", pad=10,
    )
    fig.tight_layout()
    _save(fig, FIG_DIR / "alphafold_pilot_results.png")


# ---------------------------------------------------------------------------
# Figure 5 — plddt_distribution.png (conditional)
# ---------------------------------------------------------------------------
def fig_plddt():
    if not AF_LOG.exists():
        print("  pLDDT no disponible en log. Figura 5 omitida.")
        return

    df = pd.read_csv(AF_LOG, sep="\t", dtype=str)
    if "pLDDT" not in df.columns and "plddt" not in df.columns:
        print("  pLDDT no disponible en log. Figura 5 omitida.")
        return

    col = "pLDDT" if "pLDDT" in df.columns else "plddt"
    df[col] = pd.to_numeric(df[col], errors="coerce")
    df = df.dropna(subset=[col])

    if df.empty:
        print("  pLDDT no disponible en log. Figura 5 omitida.")
        return

    n = len(df)
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.hist(df[col], bins=40, color="#1565C0", edgecolor="white", linewidth=0.4)
    ax.set_xlabel("pLDDT", fontsize=10)
    ax.set_ylabel("Número de estructuras", fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title(
        f"Distribución pLDDT — estructuras recuperadas (N={_fmt(n)})",
        fontsize=11, fontweight="bold", pad=10,
    )
    fig.tight_layout()
    _save(fig, FIG_DIR / "plddt_distribution.png")


# ---------------------------------------------------------------------------
# Thesis draft
# ---------------------------------------------------------------------------
METHODS_TEXT = """\
Las proteínas representativas al 50% de identidad de secuencia (n = 36.488) fueron obtenidas
mediante agrupamiento con MMseqs2 (--min-seq-id 0.50 --cluster-mode 0) a partir del proteoma
completo del microbioma intestinal de *C. elegans* (CeMbio; n = 55.534 proteínas). Para cada
representante se realizó una búsqueda de similitud de secuencia contra la base de datos SwissProt
(574.627 registros) utilizando MMseqs2 en modo búsqueda con parámetros equivalentes a BLASTp.
Los mejores hits fueron categorizados en cuatro niveles de confianza según umbrales heurísticos
de identidad de secuencia (pident) y valor E: *strong_sequence_hit*, *moderate_sequence_hit*,
*weak_but_possible_hit* y *low_confidence_hit*. Las accesiones SwissProt correspondientes a hits
de confianza strong o moderate (n = 11.382 accesiones únicas) fueron consultadas en AlphaFold
Protein Structure Database (AF DB) a través de su API REST. Las estructuras descargadas
corresponden a modelos tridimensionales de los homólogos SwissProt, no de las proteínas CeMbio
originales, y deben interpretarse como evidencia estructural indirecta sujeta a validación
experimental.
"""

RESULTS_TEXT = """\
A partir de las 55.534 proteínas del proteoma CeMbio, el proceso de eliminación de redundancia
resultó en 55.174 secuencias únicas y 36.488 representantes al 50% de identidad de secuencia.
La búsqueda contra SwissProt identificó hits para 23.252 representantes (63,7% del total),
de los cuales 8.972 fueron clasificados como *strong_sequence_hit* y 8.008 como
*moderate_sequence_hit*, sumando 16.980 hits de alta o moderada confianza. Sobre las 11.382
accesiones SwissProt únicas elegibles, se realizó un piloto de recuperación estructural con
1.000 accesiones: el 98,6% resultó en descarga exitosa (found = 986), el 1,3% no tenía
estructura disponible en AF DB (not_found = 13) y el 0,1% presentó error de red (error = 1).
De proyectarse esta tasa al total, se esperaría recuperar estructuras para aproximadamente
11.220 accesiones. No obstante, debe enfatizarse que estas estructuras son modelos AlphaFold
de los homólogos SwissProt identificados, no predicciones estructurales de las proteínas CeMbio;
la inferencia funcional requiere análisis comparativo adicional.
"""

LIMITATIONS_TEXT = """\
## Limitaciones para Maryam

1. **Estructuras de homólogos, no de proteínas CeMbio**: Los modelos AlphaFold corresponden a
   proteínas SwissProt identificadas por similitud de secuencia. No son estructuras de las
   proteínas bacterianas del microbioma intestinal de *C. elegans*.

2. **Categorías de confianza son heurísticas**: Los umbrales de pident/evalue usados para
   strong/moderate/weak/low son criterios computacionales exploratorios, no validación biológica.

3. **36% sin hit SwissProt**: 13.236 representantes no tienen homólogo conocido en SwissProt.
   Sus funciones son desconocidas y no están incluidos en la recuperación estructural actual.

4. **Piloto ≠ resultado confirmado para las 11.382**: La tasa del 98,6% es preliminar sobre
   1.000 accesiones. El run completo podría revelar variaciones en disponibilidad o errores.

5. **Predicción de NLS ≠ localización nuclear demostrada**: Las candidatas NLS identificadas
   provienen de predicción computacional y requieren validación experimental.
"""

def write_draft():
    text = f"""# Borrador — Resultados de recuperación estructural proteome50 (CeMbio)

**Fecha de generación:** 2026-06-10
**Estado:** Borrador para revisión con Maryam

---

## Sección A — Métodos

{METHODS_TEXT}
---

## Sección B — Resultados

{RESULTS_TEXT}
---

{LIMITATIONS_TEXT}
"""
    DRAFT_FILE.write_text(text, encoding="utf-8")
    print(f"  [OK] {DRAFT_FILE.name}")


# ---------------------------------------------------------------------------
# Console summary
# ---------------------------------------------------------------------------
def print_summary():
    methods_lines = [l for l in METHODS_TEXT.strip().splitlines() if l.strip()][:3]
    results_lines = [l for l in RESULTS_TEXT.strip().splitlines() if l.strip()][:3]

    print()
    print("=" * 70)
    print("  RESUMEN FINAL")
    print("=" * 70)

    print("\n  Figuras creadas:")
    for p in created_figures:
        print(f"    {p}")

    print("\n  Datos fuente por figura:")
    print("    funnel_pipeline.png        — números confirmados (hardcoded)")
    print("    swissprot_hit_categories.png — números confirmados (hardcoded)")
    print(f"    pident_distribution.png    — {HITS_TSV.name}")
    print("    alphafold_pilot_results.png  — números confirmados (hardcoded)")
    if any("plddt" in str(p) for p in created_figures):
        print(f"    plddt_distribution.png     — {AF_LOG.name}")

    print("\n  Primeras 3 líneas — Métodos:")
    for line in methods_lines:
        print(f"    {line}")

    print("\n  Primeras 3 líneas — Resultados:")
    for line in results_lines:
        print(f"    {line}")

    print()
    lim_lines = [l for l in LIMITATIONS_TEXT.strip().splitlines()
                 if l.strip() and not l.startswith("#")]
    print("  Limitaciones para Maryam:")
    for line in lim_lines:
        if line.startswith(tuple("12345")):
            print(f"    {line}")
    print("=" * 70)


# ---------------------------------------------------------------------------
# Run
# ---------------------------------------------------------------------------
if __name__ == "__main__":
    print("Generando figuras…")
    fig_funnel()
    fig_hit_categories()
    fig_pident()
    fig_af_pilot()
    fig_plddt()

    print("\nEscribiendo borrador de tesis…")
    write_draft()

    print_summary()
