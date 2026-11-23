"""
Analiza los resultados de Foldseek (proteinas CeMbio vs PfamSDB) siguiendo
la metodologia de Mirzavand Borujeni & Salavati (2024, NAR Genomics and
Bioinformatics): normaliza el score por longitud del alineamiento
(bits/alnlen) para no penalizar dominios cortos, aplica un umbral, y separa
hits solapados quedandonos con el mejor no-solapado por proteina.

USO (despues de correr foldseek en tu WSL, ver comandos_dominios_pfamsdb.txt):
    python analizar_dominios_pfamsdb.py foldseek_output.tsv salida_dominios.tsv

Formato esperado de foldseek_output.tsv (columnas, sin encabezado, separadas
por tab -- es el que se genera con el --format-output del comando sugerido):
    query, target, pident, alnlen, bits, evalue, qstart, qend, tstart, tend, qlen, tlen
"""

import sys
import pandas as pd

COLS = ["query", "target", "pident", "alnlen", "bits", "evalue",
        "qstart", "qend", "tstart", "tend", "qlen", "tlen"]

# Umbral tomado directamente del paper (promedio de los optimos FS_cut=0.84
# y PDB_cut=0.88). Ajustalo si quieres ser mas o menos estricta.
BITS_ALNLEN_THRESHOLD = 0.86


def cargar_resultados(path):
    df = pd.read_csv(path, sep="\t", header=None, names=COLS)
    df["bits_alnlen"] = df["bits"] / df["alnlen"]
    return df


def filtrar_y_rankear(df, umbral=BITS_ALNLEN_THRESHOLD):
    """Se queda solo con hits que pasan el umbral, y por cada proteina
    query se queda con hits no solapados, empezando por el de mayor
    bits/alnlen (igual que hace el paper con los 'non-overlapping hits')."""
    pasan = df[df["bits_alnlen"] >= umbral].copy()
    pasan = pasan.sort_values("bits_alnlen", ascending=False)

    seleccionados = []
    ocupado = {}  # query -> lista de (qstart, qend) ya cubiertos

    for _, fila in pasan.iterrows():
        q = fila["query"]
        rango_nuevo = (fila["qstart"], fila["qend"])
        rangos_previos = ocupado.get(q, [])

        solapa = any(
            not (rango_nuevo[1] < r0 or rango_nuevo[0] > r1)
            for r0, r1 in rangos_previos
        )
        if not solapa:
            seleccionados.append(fila)
            ocupado.setdefault(q, []).append(rango_nuevo)

    return pd.DataFrame(seleccionados)


def resumen(df_original, df_filtrado):
    proteinas_totales = df_original["query"].nunique()
    proteinas_con_dominio = df_filtrado["query"].nunique() if not df_filtrado.empty else 0
    print(f"Proteinas analizadas: {proteinas_totales}")
    print(f"Proteinas con al menos un dominio asignado (bits/alnlen >= {BITS_ALNLEN_THRESHOLD}): {proteinas_con_dominio}")
    print(f"Total de dominios anotados (no solapados): {len(df_filtrado)}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Uso: python analizar_dominios_pfamsdb.py <foldseek_output.tsv> <salida.tsv>")
        sys.exit(1)

    entrada, salida = sys.argv[1], sys.argv[2]
    df = cargar_resultados(entrada)
    df_filtrado = filtrar_y_rankear(df)
    df_filtrado.to_csv(salida, sep="\t", index=False)
    resumen(df, df_filtrado)
    print(f"\nGuardado en: {salida}")
