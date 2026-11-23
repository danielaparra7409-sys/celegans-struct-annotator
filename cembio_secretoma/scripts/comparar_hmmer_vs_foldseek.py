"""
Cruza los resultados de HMMER3 (secuencia, gold standard) contra los resultados
de Foldseek/PfamSDB (estructura), enfocado en la pregunta de Maryam:
¿el pico de dominios cortos (<60 aa) que encontramos por estructura es real,
o es un artefacto del método?

Uso (correr desde la raiz del proyecto CeMbio, despues de tener
secretoma_hmmscan_pfam.domtblout en la carpeta):

    python3 comparar_hmmer_vs_foldseek.py
"""
import pandas as pd

# ---------------------------------------------------------------
# 1. Cargar resultados de Foldseek (con categoria de confianza ya calculada)
# ---------------------------------------------------------------
fold = pd.read_csv("tables/secretoma_dominios_categoria_confianza.tsv", sep="\t")
fold["accession"] = fold["query"].str.replace("AF-", "", regex=False).str.replace("-F1-model", "", regex=False)
# el target tiene formato Accession_start_end_PFxxxxx -> extraemos el Pfam ID
fold["pfam_id_foldseek"] = fold["target"].str.extract(r"(PF\d+)")

print(f"Dominios Foldseek cargados: {len(fold)} (sobre {fold['accession'].nunique()} proteinas unicas)")

# ---------------------------------------------------------------
# 2. Cargar y parsear el domtblout de HMMER3
# ---------------------------------------------------------------
cols = [
    "target_name", "target_accession", "tlen", "query_name", "query_accession", "qlen",
    "seq_evalue", "seq_score", "seq_bias", "dom_num", "dom_of", "c_evalue", "i_evalue",
    "dom_score", "dom_bias", "hmm_from", "hmm_to", "ali_from", "ali_to", "env_from", "env_to",
    "acc", "description",
]

rows = []
with open("secretoma_hmmscan_pfam.domtblout") as f:
    for line in f:
        if line.startswith("#") or not line.strip():
            continue
        parts = line.split(None, 22)  # las primeras 22 columnas separadas por espacio, el resto es descripcion
        if len(parts) < 22:
            continue
        rows.append(parts[:22] + [parts[22] if len(parts) > 22 else ""])

hmmer = pd.DataFrame(rows, columns=cols)
numeric_cols = ["tlen", "qlen", "seq_evalue", "seq_score", "seq_bias", "dom_num", "dom_of",
                 "c_evalue", "i_evalue", "dom_score", "dom_bias", "hmm_from", "hmm_to",
                 "ali_from", "ali_to", "env_from", "env_to"]
for c in numeric_cols:
    hmmer[c] = pd.to_numeric(hmmer[c], errors="coerce")

# query_name tiene formato canonical_id|organismo -> separar
hmmer["canonical_id"] = hmmer["query_name"].str.split("|").str[0]
hmmer["pfam_id_hmmer"] = hmmer["target_accession"].str.extract(r"(PF\d+)")
hmmer["domain_length_hmmer"] = hmmer["env_to"] - hmmer["env_from"] + 1

# quedarnos solo con hits que pasan el umbral (independent E-value <= 0.001, ya filtrado en el comando,
# pero lo repetimos aqui por seguridad)
hmmer_pass = hmmer[hmmer["i_evalue"] <= 0.001].copy()

print(f"Dominios HMMER3 (tras filtro E<=0.001): {len(hmmer_pass)} sobre {hmmer_pass['canonical_id'].nunique()} proteinas")

hmmer_pass.to_csv("tables/secretoma_hmmer3_parsed.tsv", sep="\t", index=False)

# ---------------------------------------------------------------
# 3. Necesitamos el mapeo canonical_id -> swissprot_accession para cruzar
#    (Foldseek quedo indexado por swissprot_accession heredado del cluster,
#     HMMER3 corrio sobre las proteinas reales del secretoma)
# ---------------------------------------------------------------
final = pd.read_csv("tables/secretoma_estructuras_final_para_foldseek.tsv", sep="\t")
# canonical_id -> swissprot_accession (el que se uso como query en Foldseek)
map_acc = final.drop_duplicates("canonical_id").set_index("canonical_id")["swissprot_accession"]

hmmer_pass["accession"] = hmmer_pass["canonical_id"].map(map_acc)
sin_mapeo = hmmer_pass["accession"].isna().sum()
if sin_mapeo:
    print(f"Aviso: {sin_mapeo} filas de HMMER3 no tienen proteina correspondiente en el set de Foldseek (quedan fuera del cruce).")

# ---------------------------------------------------------------
# 4. Comparacion por PROTEINA: tiene dominio por secuencia (HMMER3)?
#    tiene dominio por estructura (Foldseek)? coinciden en el Pfam ID?
# ---------------------------------------------------------------
proteinas_fold = set(fold["accession"].unique())
proteinas_hmmer = set(hmmer_pass["accession"].dropna().unique())

print()
print("=== Comparacion a nivel de proteina ===")
print(f"Con dominio por Foldseek (estructura): {len(proteinas_fold)}")
print(f"Con dominio por HMMER3 (secuencia):     {len(proteinas_hmmer)}")
print(f"En ambos metodos:                       {len(proteinas_fold & proteinas_hmmer)}")
print(f"Solo Foldseek (nuevo, no visto por HMMER3): {len(proteinas_fold - proteinas_hmmer)}")
print(f"Solo HMMER3 (Foldseek no lo encontro):      {len(proteinas_hmmer - proteinas_fold)}")

# ---------------------------------------------------------------
# 5. LO IMPORTANTE PARA MARYAM: enfocar en los dominios CORTOS (<60 aa)
# ---------------------------------------------------------------
cortos = fold[fold["categoria_confianza_longitud"].str.startswith("corto")]
print()
print(f"=== Dominios CORTOS de Foldseek (<60 aa): {len(cortos)} filas, {cortos['accession'].nunique()} proteinas ===")

acc_cortos = set(cortos["accession"].unique())
confirmados_por_hmmer = acc_cortos & proteinas_hmmer
no_confirmados = acc_cortos - proteinas_hmmer

print(f"De esas, HMMER3 tambien encuentra un dominio en la misma proteina: {len(confirmados_por_hmmer)} ({100*len(confirmados_por_hmmer)/max(len(acc_cortos),1):.1f}%)")
print(f"HMMER3 NO encuentra nada ahi (posible falso positivo de Foldseek o dominio real que solo estructura detecta): {len(no_confirmados)}")

# comparar tambien si el PFAM ID coincide, no solo si "hay algo"
detalle = []
for _, row in cortos.iterrows():
    acc = row["accession"]
    pfam_fs = row["pfam_id_foldseek"]
    hits_hmmer = hmmer_pass[hmmer_pass["accession"] == acc]
    mismo_pfam = pfam_fs in set(hits_hmmer["pfam_id_hmmer"].dropna())
    algun_hit_hmmer = len(hits_hmmer) > 0
    detalle.append({
        "accession": acc,
        "pfam_foldseek": pfam_fs,
        "domain_length_foldseek": row["domain_length"],
        "hmmer_encuentra_algo": algun_hit_hmmer,
        "hmmer_mismo_pfam": mismo_pfam,
        "pfam_ids_hmmer": ";".join(hits_hmmer["pfam_id_hmmer"].dropna().unique()) if algun_hit_hmmer else "",
    })

detalle_df = pd.DataFrame(detalle)
detalle_df.to_csv("tables/validacion_dominios_cortos_vs_hmmer3.tsv", sep="\t", index=False)

print()
print(f"Coinciden en el MISMO Pfam ID (estructura y secuencia de acuerdo): {detalle_df['hmmer_mismo_pfam'].sum()} / {len(detalle_df)}")
print()
print("Guardado: tables/secretoma_hmmer3_parsed.tsv")
print("Guardado: tables/validacion_dominios_cortos_vs_hmmer3.tsv  <- este es el que responde la pregunta de Maryam")
