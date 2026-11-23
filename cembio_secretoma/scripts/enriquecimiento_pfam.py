#!/usr/bin/env python3
"""Enriquecimiento de dominios Pfam: secretoma vs. resto del proteoma (Fisher exacto + Benjamini-Hochberg).

Uso:
  python enriquecimiento_pfam.py proteoma_hmmscan_pfam.domtblout secretoma_2592_combinado.fasta salida_prefijo
Entradas:
  - domtblout de hmmscan sobre proteoma_completo_12sp.fasta (55.534 proteinas)
  - FASTA del secretoma (para saber cuales proteinas son secretadas)
Metodo: por cada dominio Pfam, tabla 2x2 (proteinas con/sin el dominio x secretadas/no secretadas),
una proteina cuenta una sola vez por dominio (presencia), i-Evalue <= 0.001. Fisher exacto una cola
(enriquecimiento) y BH sobre los dominios con >= MIN proteinas con el dominio.
"""
import sys, collections
import numpy as np, pandas as pd
from math import lgamma, exp, log

def lc(n, k): return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1)
def fisher_greater(a, b, c, d):
    """P(X >= a) hipergeometrica (equivale a Fisher exacto de una cola, sin scipy)."""
    K, n, N = a + b, a + c, a + b + c + d
    tot = lc(N, n)
    return min(1.0, sum(exp(lc(K, k) + lc(N - K, n - k) - tot) for k in range(a, min(K, n) + 1)))

IEVAL, MIN = 1e-3, 3
dom, fasta, pref = sys.argv[1], sys.argv[2], sys.argv[3]

sec = {l[1:].strip().split("|")[0] for l in open(fasta) if l.startswith(">")}
prot_dom = collections.defaultdict(set); desc = {}; allprot = set()
for l in open(dom):
    if l.startswith("#"): continue
    f = l.split(None, 22)
    name, acc, qid, ie = f[0], f[1].split(".")[0], f[3].split("|")[0], float(f[12])
    allprot.add(qid)
    if ie <= IEVAL:
        prot_dom[acc].add(qid); desc[acc] = (name, f[22].strip() if len(f) > 22 else "")

# el denominador es el proteoma completo anotado; incluye proteinas sin dominio (no aparecen en domtblout)
N = int(sys.argv[4]) if len(sys.argv) > 4 else 55534
S = len(sec); R = N - S
rows = []
for acc, ps in prot_dom.items():
    a = len(ps & sec); b = len(ps) - a
    if len(ps) < MIN: continue
    c, d = S - a, R - b
    p = fisher_greater(a, b, c, d)
    rows.append(dict(pfam=acc, nombre=desc[acc][0], descripcion=desc[acc][1], n_secretoma=a, n_resto=b,
                     pct_secretoma=round(100 * a / S, 2), pct_resto=round(100 * b / R, 2),
                     razon_pct=round((a / S) / max(b / R, 1e-9), 2), p=p))
df = pd.DataFrame(rows).sort_values("p")
m = len(df); df["rank"] = np.arange(1, m + 1)
q = (df.p.values * m / df["rank"].values)
df["q_BH"] = np.minimum.accumulate(q[::-1])[::-1].clip(max=1)
df = df.drop(columns="rank")
df.to_csv(f"{pref}_enriquecimiento_pfam.tsv", sep="\t", index=False)
sig = df[(df.q_BH < 0.05) & (df.n_secretoma >= 3)]
print(f"Dominios probados: {m} | enriquecidos (q<0.05): {len(sig)} | secretoma={S} | resto={R}")

import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
top = sig.sort_values("razon_pct", ascending=False).head(25).iloc[::-1]
if len(top):
    fig, ax = plt.subplots(figsize=(8, 0.28 * len(top) + 1.5))
    ax.barh(top.nombre, np.log2(top.razon_pct.clip(lower=1e-3)), color="#3a7ca5")
    ax.set_xlabel("log2 (% en secretoma / % en resto del proteoma)")
    ax.set_title("Dominios Pfam enriquecidos en el secretoma (Fisher, q < 0.05)", fontsize=10)
    for y, (n, q_) in enumerate(zip(top.n_secretoma, top.q_BH)): ax.text(0.02, y, f"n={n}", va="center", color="white", fontsize=7)
    plt.tight_layout(); fig.savefig(f"{pref}_enriquecimiento_pfam.png", dpi=250)
print("Archivos:", f"{pref}_enriquecimiento_pfam.tsv/.png")
