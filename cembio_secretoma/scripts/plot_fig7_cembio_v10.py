#!/usr/bin/env python3
"""
Figura 7 (paneles A y B) al estilo de Tagirdzhanova et al. 2025, con datos CeMbio.  v6 (dominios + curacion manual)

Como en el paper: arbol estructural LDDT de FoldTree, dividido en clusters
estructurales; clusters de interes sombreados y etiquetados; triangulos en las hojas.
  Panel A: clusters de interes para interaccion con el hospedero
           (secrecion/toxinas, flagelo/pili, adhesion) + candidatos por palabras clave.
  Panel B: clusters de hidrolasas (glicosil hidrolasas, proteasas, lipasas/esterasas,
           pared celular), con la familia (GHxx, Mxx...) cuando se puede extraer.

Uso:
    python plot_fig7_cembio_v7.py ARBOL.nwk anotacion_hojas.tsv prefijo [--umbral 0.6] [--curado curacion_clusters.xlsx]
  --curado: usa la columna cluster_curado (hoja 'Hojas') y nombre_curado / categoria_curada
            (hoja 'Clusters') del Excel de curacion en lugar de los clusters automaticos.
Salidas:
    prefijo_A.png/.pdf, prefijo_B.png/.pdf, prefijo_clusters.tsv (equivalente a Data S4)

Clusters: el paper los curo A MANO sobre el arbol LDDT. Aqui se definen de forma
automatica y reproducible: el clado mas grande (>= 2 hojas) cuyo diametro
(maxima distancia hoja-hoja sumando longitudes de rama) es <= umbral.
Solo requiere numpy, pandas, matplotlib.
"""
import re, argparse, collections, textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge, Patch
from matplotlib.lines import Line2D

# ======================= arbol =======================
class Node:
    def __init__(self):
        self.name = ""; self.length = 0.0; self.children = []; self.parent = None
        self.leaves = []; self.angle = 0.0; self.r = 0.0; self.depth = 0.0
        self.h = 0.0; self.diam = 0.0

def parse_newick(s):
    s = s.strip().rstrip(";"); root = Node(); cur = root; buf = ""
    def flush(n, t):
        t = t.strip()
        if not t: return
        if ":" in t:
            nm, ln = t.rsplit(":", 1); n.name = nm.strip("'\" ")
            try: n.length = max(float(ln), 0.0)
            except ValueError: n.length = 0.0
        else: n.name = t.strip("'\" ")
    for c in s:
        if c == "(":
            ch = Node(); ch.parent = cur; cur.children.append(ch); cur = ch
        elif c == ",":
            flush(cur, buf); buf = ""; cur = cur.parent
            ch = Node(); ch.parent = cur; cur.children.append(ch); cur = ch
        elif c == ")":
            flush(cur, buf); buf = ""; cur = cur.parent
        else: buf += c
    flush(cur, buf); return root

def collect(n):
    n.leaves = [n] if not n.children else [l for c in n.children for l in collect(c)]
    return n.leaves

def ladderize(n):
    for c in n.children: ladderize(c)
    n.children.sort(key=lambda c: len(c.leaves))

def depths(n, d=0.0):
    n.depth = d
    for c in n.children: depths(c, d + c.length)

def heights(n):
    if not n.children: n.h = 0.0; n.diam = 0.0; return
    hs = []
    for c in n.children: heights(c); hs.append(c.h + c.length)
    n.h = max(hs); n.diam = sum(sorted(hs)[-2:])

R_LEAF = 0.80     # hojas alineadas en este radio; raiz en el centro
CLADO = False     # True: ignora longitudes de rama (como iTOL "ignore branch lengths")
LADDER = True
SINID = False
INV = False        # True: raiz afuera, hojas en anillo interior, etiquetas dentro (como el paper)
R_IN, R_OUT = 0.55, 1.0
MINLAB = 4
GRUESA = False    # True: bloque de color grueso y opaco, como en el paper

def layout(root):
    collect(root)
    if LADDER: ladderize(root); collect(root)
    depths(root); heights(root)
    L = root.leaves; nl = len(L)
    for k, lf in enumerate(L): lf.angle = 2 * np.pi * (k + 0.5) / nl
    def ang(n):
        if n.children:
            for c in n.children: ang(c)
            n.angle = float(np.mean([c.angle for c in n.children]))
    ang(root)
    dmax = max(l.depth for l in L) or 1.0
    if CLADO:
        def eh(n):
            n.eh = 0 if not n.children else 1 + max(eh(c) for c in n.children); return n.eh
        H = eh(root)
        def rad(n):
            if INV: n.r = (R_IN + (R_OUT - R_IN) * n.eh / H) if n.children else R_IN
            else: n.r = R_LEAF * (1 - n.eh / H) if n.children else R_LEAF
            for c in n.children: rad(c)
    else:
        def rad(n):
            n.r = R_LEAF * n.depth / dmax
            for c in n.children: rad(c)
    rad(root)
    return L

def xy(theta, r):          # theta en radianes, horario desde el norte
    return r * np.sin(theta), r * np.cos(theta)

def mdeg(theta):           # a grados matematicos (antihorario desde el eje x)
    return 90.0 - np.degrees(theta)

def draw_tree(ax, n, col="#8c8c8c", lw=0.45):
    for c in n.children:
        x, y = xy(np.array([c.angle, c.angle]), np.array([n.r, c.r]))
        ax.plot(x, y, color=col, lw=lw, solid_capstyle="butt", zorder=2)
        draw_tree(ax, c, col, lw)
    if n.children:
        a = [c.angle for c in n.children]
        th = np.linspace(min(a), max(a), max(4, int(80 * (max(a) - min(a)))))
        x, y = xy(th, np.full_like(th, n.r)); ax.plot(x, y, color=col, lw=lw, zorder=2)

# ======================= clusters =======================
def find_clusters(root, umbral):
    out = []
    def w(n):
        if n.children and n.diam <= umbral and len(n.leaves) >= 2:
            out.append(n); return
        for c in n.children: w(c)
    w(root)
    out.sort(key=lambda n: n.leaves[0].angle)
    return out

class Group:
    """Cluster curado: conjunto de hojas (no necesariamente un clado)."""
    def __init__(self, cid, leaves, root):
        self.cid = cid; self.leaves = sorted(leaves, key=lambda l: l.angle)
        self.angle = float(np.mean([l.angle for l in self.leaves]))
        ids = {id(l) for l in self.leaves}; n = self.leaves[0]
        while n.parent is not None and not ids <= {id(x) for x in n.leaves}: n = n.parent
        self.r = n.r; self.diam = n.diam; self.mrca_n = len(n.leaves)

def curated_groups(root, L, xlsx):
    h = pd.read_excel(xlsx, sheet_name="Hojas")
    m = dict(zip(h["accesion"].astype(str), h["cluster_curado"].astype(str).str.strip()))
    by = collections.defaultdict(list)
    for l in L:
        c = m.get(l.name, "singleton")
        if c and c.lower() not in ("singleton", "nan", ""): by[c].append(l)
    gs = [Group(c, v, root) for c, v in by.items() if len(v) >= 1]
    gs.sort(key=lambda g: g.leaves[0].angle)
    cs = pd.read_excel(xlsx, sheet_name="Clusters").set_index("cluster")
    return gs, cs

def runs(leaves, L):
    """Tramos contiguos (en el orden del arbol) de un grupo de hojas."""
    pos = {id(l): i for i, l in enumerate(L)}; idx = sorted(pos[id(l)] for l in leaves)
    out = [[idx[0]]]
    for i in idx[1:]:
        if i == out[-1][-1] + 1: out[-1].append(i)
        else: out.append([i])
    return [[L[i] for i in r] for r in out]

def short_name(desc):
    m = re.search(r"glycosyl hydrolases? (?:family )?(\d+)", desc, re.I) or re.search(r"Glyco_hydro_(\d+)", desc)
    if m: return f"GH{m.group(1)}"
    m = re.search(r"Peptidase (?:family )?([A-Z]\d+[A-Z]?)", desc)
    if m: return f"Peptidasa {m.group(1)}"
    m = re.search(r"\((DUF\d+)\)", desc)
    if m: return m.group(1)
    d = re.sub(r"[\s,]*(domain|family|region|protein)$", "", desc.strip(), flags=re.I).strip(" ,")
    return d if len(d) <= 30 else d[:28].rstrip() + "..."

CLASES_B = [   # (categoria, patron) - se evalua en orden; aplicado a la funcion dominante del cluster
    ("Nucleasas", r"^(?!.*\b[NC]-terminal)(?=.*(nuclease|DNase|RNase))"),   # sin dominios N/C-terminales no cataliticos
    ("Pared celular (transglicosilasas, PBP)", r"transglycosylase|transglycolase|\bSLT\b|penicillin|(?<!glutamyl)transpeptidase|D-alanyl-D-alanine|amidase|peptidoglycan|\bSPOR\b|LysM|"
                                               r"NlpC/P60|\bCHAP\b|polysaccharide deacetylase|endo-beta-N-acetylglucosaminidase"),
    ("Proteasas / peptidasas", r"peptidase|protease|proteinase|fungalysin|serralysin|matrixin|subtilisin|trypsin|collagenase|Csd3|M23|gamma-glutamyltranspeptidase|subtilase|TAP-like|pregnancy-associated plasma protein-A"),
    ("Lipasas / esterasas", r"lipase|(?<!pectin)(?<!phosphodi)esterase|phospholipase|alpha/beta hydrolase|BD-FAE|PHB depolymerase|3HB-oligomer hydrolase|PGAP1|patatin|SGNH|GDSL"),
    ("Glicosil hidrolasas / carbohidratos", r"glycosyl|glycoside|glyco_hydro|amylase|chitin|lysozyme|pectin|pectate|arabinofuranosidase|"
                                            r"cellulase|xylanase|glucanase|carbohydrate.binding|\bCBM|polysaccharide mono-?oxygenase|"
                                            r"galactosidase|glucosidase|mannosidase|sialidase|fucosidase|levanase|inulinase|glucosaminidase|chondroitinase"),
    ("Fosfatasas / otras hidrolasas", r"^(?!.*\b[NC]-terminal)(?=.*(phosphatase|phosphodiesterase|sulfatase(?!-modifying)|sulphohydrolase|beta-lactamase|"
                                      r"glutaminase|deiminase|lactonase))"),
]
def clase_enzima(desc):
    for cat, pat in CLASES_B:
        if re.search(pat, desc, re.I): return cat
    return "No hidrolasa"

def top_item(counter):
    return sorted(counter.items(), key=lambda kv: (-kv[1], kv[0]))[0] if counter else ("", 0)

def annotate_clusters(clusters, ann):
    rows = []
    for i, n in enumerate(clusters, 1):
        acc = [l.name for l in n.leaves]; got = [a for a in acc if a in ann.index]
        fun = collections.Counter(x for a in got for x in set(str(ann.loc[a, "funciones"]).split("; ")))
        top, k = top_item(fun) if got else ("sin anotacion", 0)
        frac = k / len(got) if got else 0.0
        cA = top_item(collections.Counter(ann.loc[a, "categoria_A"] for a in got))[0]
        cB = top_item(collections.Counter(ann.loc[a, "categoria_B"] for a in got))[0]
        orgs = sorted({o.strip() for a in got for o in str(ann.loc[a, "organismos"]).split(";") if o.strip()})
        rows.append(dict(cluster=getattr(n, "cid", f"cl{i:02d}"), n_hojas=len(acc), n_anotadas=len(got),
                         funcion_dominante=top, frac_funcion=round(frac, 2),
                         nombre_corto=short_name(top) if frac >= 0.5 else "funcion mixta",
                         categoria_A=cA, categoria_B_hojas=cB,
                         categoria_B=clase_enzima(top) if frac >= 0.5 else "No hidrolasa",
                         n_cand_hospedero=int(sum(bool(ann.loc[a, "cand_hospedero"]) for a in got)),
                         n_cand_ADN=int(sum(bool(ann.loc[a, "cand_ADN"]) for a in got)),
                         diametro_LDDT=round(n.diam, 3), organismos=";".join(orgs),
                         accesiones=";".join(acc)))
    return pd.DataFrame(rows)

def unidad(L):
    """'dominios' si las hojas son dominios (ACC_inicio_fin), si no 'proteinas'."""
    return "dominios" if "_" in L[0].name else "proteinas"

# ======================= paletas =======================
PAL_A = {
    "Nucleasas (ADN/ARN)": "#17becf",
    "Secrecion / toxinas (RHS, T6SS, RTX, autotransp.)": "#d62728",
    "Flagelo / pili / fimbrias": "#1f77b4",
    "Adhesion / repeticiones de union": "#9467bd",
}
PAL_B = {
    "Glicosil hidrolasas / carbohidratos": "#1f77b4",
    "Proteasas / peptidasas": "#d62728",
    "Lipasas / esterasas": "#8c564b",
    "Pared celular (transglicosilasas, PBP)": "#2ca02c",
    "Nucleasas": "#17becf",
    "Fosfatasas / otras hidrolasas": "#e377c2",
}
GRIS_CAND = "#7f7f7f"

def darker(hexc, f=0.62):
    h = hexc.lstrip("#"); r, g, b = (int(h[i:i + 2], 16) for i in (0, 2, 4))
    return "#%02x%02x%02x" % (int(r * f), int(g * f), int(b * f))

# ======================= etiquetas =======================
def spread_angles(thetas, gap):
    """Separa angulos ordenados para que haya al menos `gap` rad entre etiquetas."""
    t = list(thetas)
    for _ in range(200):
        moved = False
        for i in range(1, len(t)):
            d = t[i] - t[i - 1]
            if d < gap:
                push = (gap - d) / 2; t[i - 1] -= push; t[i] += push; moved = True
        if not moved: break
    return t

# ======================= panel =======================
def panel(root, L, ann, df, clusters, which, pref, umbral, curado=False):
    pal = PAL_A if which == "A" else PAL_B
    col_cat = "categoria_A" if which == "A" else "categoria_B"
    w = 2 * np.pi / len(L)
    R_MARK, R_BAR0, R_BAR1, R_LAB = R_LEAF + 0.025, R_LEAF + 0.055, R_LEAF + 0.075, R_LEAF + 0.105
    if GRUESA: R_MARK, R_BAR0, R_BAR1, R_LAB = R_LEAF + 0.025, R_LEAF + 0.05, R_LEAF + 0.15, R_LEAF + 0.18

    fig = plt.figure(figsize=(14.5, 11.5))
    ax = fig.add_axes([0.02, 0.05, 0.68, 0.90]); ax.set_aspect("equal"); ax.axis("off")
    ax.set_xlim(-1.5, 1.5); ax.set_ylim(-1.45, 1.45)

    if INV:
        return panel_inv(root, L, ann, df, clusters, which, pref, umbral, curado)
    # 1) clusters destacados: sombreado desde el nodo hasta las hojas + barra exterior
    labels = []
    for n, row in zip(clusters, df.itertuples()):
        cat = getattr(row, col_cat)
        ncand = row.n_cand_hospedero + row.n_cand_ADN
        if cat in pal: col = pal[cat]
        elif which == "A" and ncand > 0: col = GRIS_CAND
        else: continue
        r0 = max(n.r - 0.02, 0)
        for run in runs(n.leaves, L):
            t0 = run[0].angle - w / 2; t1 = run[-1].angle + w / 2
            ax.add_patch(Wedge((0, 0), R_LEAF + 0.01, mdeg(t1), mdeg(t0), width=R_LEAF + 0.01 - r0,
                               facecolor=col, alpha=(0.35 if GRUESA else 0.22), edgecolor="none", zorder=0))
            ax.add_patch(Wedge((0, 0), R_BAR1, mdeg(t1), mdeg(t0), width=R_BAR1 - R_BAR0,
                               facecolor=col, alpha=(1.0 if GRUESA else 0.9), edgecolor="white", lw=0.3, zorder=3))
        cur = bool(getattr(row, "curado", False))
        if row.nombre_corto != "funcion mixta" and (cat in pal or ncand >= 2):
            if which == "A" and cat in pal and row.n_hojas < 3 and ncand == 0 and not cur:
                continue
            labels.append([n.angle, row.cluster, row.nombre_corto, darker(col)])

    # 2) arbol y guias hasta el radio de las hojas
    for lf in L:
        if lf.r < R_LEAF - 1e-6:
            x, y = xy(np.array([lf.angle] * 2), np.array([lf.r, R_LEAF]))
            ax.plot(x, y, color="#dddddd", lw=0.3, zorder=1)
    draw_tree(ax, root)

    # 3) triangulos en las hojas (equivalente a los DEGs del paper)
    for lf in L:
        if lf.name not in ann.index: continue
        r = ann.loc[lf.name]
        if which == "A" and bool(r.cand_hospedero):
            x, y = xy(lf.angle, R_MARK)
            ax.plot(x, y, marker=(3, 0, 180 - np.degrees(lf.angle)), ms=4.5, color="#e8554e", mec="none", zorder=4)
        if which == "A" and bool(r.cand_ADN):
            x, y = xy(lf.angle, R_MARK)
            ax.plot(x, y, marker=(3, 0, -np.degrees(lf.angle)), ms=5.0, color="#1f9fd8", mec="none", zorder=4)

    # 4) etiquetas radiales por fuera (fusionando clusters vecinos con el mismo nombre)
    merged = []
    for it in sorted(labels):
        if merged and merged[-1][2] == it[2] and it[0] - merged[-1][0][-1] < 0.35:
            merged[-1][0].append(it[0]); merged[-1][1].append(it[1])
        else:
            merged.append([[it[0]], [it[1]], it[2], it[3]])
    fs = 7.4 if which == "A" else 7.0
    true_t = [float(np.mean(m[0])) for m in merged]
    lab_t = spread_angles(true_t, gap=0.052)
    for (angs, ids, name, col), tt, tl in zip(merged, true_t, lab_t):
        idtxt = ids[0] + "".join(", " + x[2:] for x in ids[1:])
        x0, y0 = xy(tt, R_BAR1 + 0.005); x1, y1 = xy(tl, R_LAB - 0.012)
        ax.plot([x0, x1], [y0, y1], color=col, lw=0.5, zorder=3)
        xt, yt = xy(tl, R_LAB)
        deg = mdeg(tl) % 360
        right = np.sin(tl) >= 0
        ax.text(xt, yt, f"{idtxt}: {name}", fontsize=fs, color=col,
                rotation=deg if right else deg - 180, rotation_mode="anchor",
                ha="left" if right else "right", va="center", zorder=5)

    # 5) leyenda, titulo y nota
    W = lambda s: "\n".join(textwrap.wrap(s, 34))
    hs = [Patch(facecolor=c, alpha=0.8, label=W(k)) for k, c in pal.items()]
    if which == "A":
        hs += [Patch(facecolor=GRIS_CAND, alpha=0.8, label=W("Otro cluster con candidatos")),
               Line2D([0], [0], marker="v", ls="", ms=7, color="#e8554e", label=W("Candidato hospedero/efector (palabras clave)")),
               Line2D([0], [0], marker="^", ls="", ms=7, color="#1f9fd8", label=W("Candidato ADN (palabras clave)"))]
        title = "Clusters de interes (hospedero)"
    else:
        title = "Clusters de hidrolasas"
    fig.legend(handles=hs, loc="center left", bbox_to_anchor=(0.70, 0.55), frameon=False,
               fontsize=9, title=title, title_fontsize=10, alignment="left")
    nin = int(df.n_hojas.sum())
    fig.text(0.02, 0.975, which, fontsize=18, weight="bold", va="top")
    fig.text(0.05, 0.970, f"Arbol estructural (FoldTree, LDDT) del secretoma CeMbio: {len(L)} estructuras, "
             f"{len(df)} clusters ({nin} {unidad(L)}) y {len(L) - nin} singletons", fontsize=10.5, va="top")
    nota = (("Hojas = DOMINIOS Pfam (recortados de modelos AlphaFold DB de homologos SwissProt) de proteinas secretadas CeMbio. " if "_" in L[0].name else "Hojas = estructuras AlphaFold DB de homologos SwissProt de proteinas secretadas CeMbio (sin filtro pTM). ")
            + ("Clusters automaticos (diametro LDDT <= %s) con fusiones de clados homogeneos y un cluster de efector (curacion parcial). " % umbral if curado else
               f"Clusters automaticos: clado con diametro LDDT <= {umbral} (en el paper se curaron a mano). ")
            + ("Nombre = nombre curado o, si falta, " if curado else "Nombre del cluster = ") + "funcion Pfam mas frecuente (>= 50 % de sus hojas); en B, la clase de enzima se asigna a partir de ese nombre. "
            "Categorias y candidatos por palabras clave (heuristico).")
    fig.text(0.02, 0.02, "\n".join(textwrap.wrap(nota, 190)), fontsize=7.5, color="#555", va="bottom")
    for ext in ("png", "pdf"):
        fig.savefig(f"{pref}_{which}.{ext}", dpi=300)
    plt.close(fig)
    return len(merged)

def relax(ys, gaps, lo, hi):
    """Separa etiquetas en vertical respetando huecos minimos."""
    order = sorted(range(len(ys)), key=lambda i: -ys[i]); out = list(ys)
    for a, b in zip(order, order[1:]):
        out[b] = min(out[b], out[a] - (gaps[a] + gaps[b]) / 2)
    if out[order[-1]] < lo:
        out[order[-1]] = lo
        for a, b in zip(reversed(order[1:]), reversed(order[:-1])):
            out[b] = max(out[b], out[a] + (gaps[a] + gaps[b]) / 2)
    return out

def panel_inv(root, L, ann, df, clusters, which, pref, umbral, curado=False):
    pal = PAL_A if which == "A" else PAL_B
    col_cat = "categoria_A" if which == "A" else "categoria_B"
    w = 2 * np.pi / len(L)
    fig = plt.figure(figsize=(10.5, 10.5))
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0]); ax.set_aspect("equal"); ax.axis("off")
    ax.set_xlim(-1.04, 1.04); ax.set_ylim(-1.04, 1.04)
    th = np.linspace(0, 2 * np.pi, 600)
    ax.plot(R_OUT * np.sin(th), R_OUT * np.cos(th), color="#8c8c8c", lw=0.6, zorder=2)   # circulo exterior (raiz)
    labels = []
    for n, row in zip(clusters, df.itertuples()):
        cat = getattr(row, col_cat); ncand = row.n_cand_hospedero + row.n_cand_ADN
        if cat in pal: col = pal[cat]
        elif which == "A" and ncand > 0: col = GRIS_CAND
        else: continue
        for run in runs(n.leaves, L):
            t0 = run[0].angle - w / 2; t1 = run[-1].angle + w / 2
            ro = n.r + 0.012; ri = R_IN - 0.012
            ax.add_patch(Wedge((0, 0), ro, mdeg(t1), mdeg(t0), width=ro - ri, facecolor=col, alpha=0.92,
                               edgecolor="none", zorder=0))
        cur = bool(getattr(row, "curado", False))
        if row.nombre_corto != "funcion mixta" and (cat in pal or ncand >= 2):
            if which == "A" and row.n_hojas < MINLAB and not cur and not str(cat).startswith("Nucleasas"): continue
            labels.append([n.angle, row.cluster, row.nombre_corto, darker(col)])
    draw_tree(ax, root, col="#6e6e6e", lw=0.5)
    R_MARK = R_IN - 0.028
    for lf in L:
        if lf.name not in ann.index: continue
        r = ann.loc[lf.name]
        if which == "A" and bool(r.cand_hospedero):
            x, y = xy(lf.angle, R_MARK)
            ax.plot(x, y, marker=(3, 0, -np.degrees(lf.angle)), ms=4.5, color="#e8554e", mec="none", zorder=4)
        if which == "A" and bool(r.cand_ADN):
            x, y = xy(lf.angle, R_MARK)
            ax.plot(x, y, marker=(3, 0, 180 - np.degrees(lf.angle)), ms=5.0, color="#1f9fd8", mec="none", zorder=4)
    # etiquetas dentro del anillo (horizontales, color del cluster)
    merged = []
    for it in sorted(labels):
        if merged and merged[-1][2] == it[2] and it[0] - merged[-1][0][-1] < 0.35:
            merged[-1][0].append(it[0]); merged[-1][1].append(it[1])
        else: merged.append([[it[0]], [it[1]], it[2], it[3]])
    fs = 7.0 if which == "A" else 6.2
    wrap = 24 if which == "A" else 22
    items = []
    for angs, ids, name, col in merged:
        tt = float(np.mean(angs)); idtxt = ids[0] + "".join("," + x[2:] for x in ids[1:])
        txt = "\n".join(textwrap.wrap((name if (SINID and which == "B") else f"{idtxt}: {name}"), wrap))
        items.append((tt, txt, col))
    RL = R_IN - 0.085
    cw = 0.0156 * fs / 7.2            # ancho aprox. por caracter (unidades de eje)
    lh = 0.0215 * fs / 7.2            # alto aprox. por linea
    placed = []                       # cajas (x0, x1, y0, y1)
    def libre(x0, x1, y0, y1):
        return all(x1 < b0 or x0 > b1 or y1 < c0 or y0 > c1 for b0, b1, c0, c1 in placed)
    placed = []
    def libre(x0, x1, y0, y1):
        return all(x1 < b0 or x0 > b1 or y1 < c0 or y0 > c1 for b0, b1, c0, c1 in placed)
    for tt, txt, col in sorted(items, key=lambda it: it[0]):
        side = 1 if np.sin(tt) >= 0 else -1
        nl = txt.count("\n") + 1; Wt = cw * max(len(t) for t in txt.split("\n")); h = lh * nl + 0.006
        px, py = xy(tt, R_IN - 0.045); best = None
        for r in (RL, RL - 0.07, RL - 0.14):
            for y in np.linspace(-r * 0.97, r * 0.97, 260):
                x = side * np.sqrt(max(r ** 2 - y ** 2, 1e-4))
                xs = sorted((x - side * 0.012, x - side * (0.012 + Wt)))
                if not libre(xs[0], xs[1], y - h / 2, y + h / 2): continue
                d = np.hypot(x - px, y - py) + (0.6 if side * x < 0.1 else 0)
                if best is None or d < best[0]: best = (d, x, y, xs)
        if best is None:
            r = RL; y = r * np.cos(tt); x = side * np.sqrt(max(r ** 2 - y ** 2, 1e-4)); xs = sorted((x - side * 0.012, x - side * (0.012 + Wt)))
            best = (0, x, y, xs)
        _, x, y, xs = best; placed.append((xs[0], xs[1], y - h / 2, y + h / 2))
        ax.plot([px, x], [py, y], color=col, lw=0.6, zorder=3)
        ax.text(x - side * 0.012, y, txt, fontsize=fs, color=col, weight="bold", ha="right" if side > 0 else "left",
                va="center", linespacing=0.95, zorder=5)
    W = lambda s_: "\n".join(textwrap.wrap(s_, 30))
    hs = [Patch(facecolor=c, alpha=0.9, label=W(k)) for k, c in pal.items()]
    if which == "A":
        hs += [Patch(facecolor=GRIS_CAND, alpha=0.9, label=W("Otro cluster con candidatos")),
               Line2D([0], [0], marker="v", ls="", ms=6, color="#e8554e", label=W("Candidato hospedero/efector (palabras clave)")),
               Line2D([0], [0], marker="^", ls="", ms=6, color="#1f9fd8", label=W("Candidato ADN (palabras clave)"))]
        title = "Clusters de interes:"
    else: title = "Clusters de hidrolasas:"
    ax.legend(handles=hs, loc="lower right", bbox_to_anchor=(1.0, 0.0), frameon=False, fontsize=7, title=title,
              title_fontsize=7.5, alignment="left", labelspacing=0.5)
    ax.text(-1.03, 1.02, which, fontsize=20, weight="bold", va="top", ha="left")
    for ext in ("png", "pdf"): fig.savefig(f"{pref}_{which}.{ext}", dpi=400)
    plt.close(fig)
    return len(items)

def main():
    p = argparse.ArgumentParser()
    p.add_argument("arbol"); p.add_argument("anotacion"); p.add_argument("prefijo")
    p.add_argument("--umbral", type=float, default=0.6)
    p.add_argument("--curado", default=None)
    p.add_argument("--cladograma", action="store_true"); p.add_argument("--gruesa", action="store_true"); p.add_argument("--invertido", action="store_true"); p.add_argument("--sin-ladderize", action="store_true"); p.add_argument("--sin-id-B", action="store_true")
    a = p.parse_args()
    global CLADO, GRUESA, INV, LADDER, SINID; LADDER = not a.sin_ladderize; SINID = a.sin_id_B; CLADO, GRUESA, INV = a.cladograma or a.invertido, a.gruesa, a.invertido
    root = parse_newick(open(a.arbol).read()); L = layout(root)
    ann = pd.read_csv(a.anotacion, sep="\t").set_index("accession")
    if a.curado:
        clusters, cs = curated_groups(root, L, a.curado)
        df = annotate_clusters(clusters, ann)
        df["curado"] = False
        for i, r in df.iterrows():
            if r.cluster in cs.index:
                c = cs.loc[r.cluster]
                nom, cat = str(c.get("nombre_curado", "") or ""), str(c.get("categoria_curada", "") or "")
                if nom and nom != "nan": df.at[i, "nombre_corto"] = nom; df.at[i, "curado"] = True
                if cat and cat != "nan":
                    df.at[i, "curado"] = True
                    if cat in PAL_A: df.at[i, "categoria_A"] = cat; df.at[i, "categoria_B"] = ("Nucleasas" if cat.startswith("Nucleasas") else "No hidrolasa")
                    elif cat in PAL_B: df.at[i, "categoria_B"] = cat; df.at[i, "categoria_A"] = "Enzimas hidroliticas"
                    else: df.at[i, "categoria_A"] = cat; df.at[i, "categoria_B"] = "No hidrolasa"
        df["no_monofiletico"] = [g.mrca_n != len(g.leaves) for g in clusters]
        bad = df[df.no_monofiletico].cluster.tolist()
        if bad: print("AVISO: clusters curados que no forman un clado (revisalos):", bad)
    else:
        clusters = find_clusters(root, a.umbral)
        df = annotate_clusters(clusters, ann)
    df.to_csv(f"{a.prefijo}_clusters.tsv", sep="\t", index=False)
    sin = [l.name for l in L if l.name not in ann.index]
    print(f"Hojas: {len(L)} | anotadas: {len(L) - len(sin)} | sin anotacion: {sin}")
    print(("Clusters curados" if a.curado else f"Clusters (diametro <= {a.umbral})") + f": {len(df)} con {df.n_hojas.sum()} {unidad(L)}; "
          f"singletons: {len(L) - df.n_hojas.sum()}")
    for w in ("A", "B"):
        nl = panel(root, L, ann, df, clusters, w, a.prefijo, a.umbral, curado=bool(a.curado))
        print(f"Panel {w}: {a.prefijo}_{w}.png/.pdf  ({nl} etiquetas)")
    print(f"Tabla: {a.prefijo}_clusters.tsv")

if __name__ == "__main__":
    main()
