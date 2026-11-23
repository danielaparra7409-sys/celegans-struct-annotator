# Contexto del proyecto (pegar al iniciar un chat nuevo)

**Quién:** Daniela Ardila, bióloga (UNAL). Asesora: Maryam Chaib De Mares. Colaborador: José (dueño del dataset/secretoma).
**Proyecto (posterior a la tesis, no confundir):** anotación funcional del secretoma de la microbiota de *C. elegans* (CeMbio, 12 especies, 55.534 proteínas, 2.592 secretadas). La tesis defendida fue con 22 proteínas.
**Plantilla:** réplica de la Fig. 7 (A–D) de Tagirdzhanova et al. 2025, *Current Biology* 35:799.

## Reglas
- Los modelos AlphaFold son de homólogos SwissProt, nunca "estructuras de proteínas CeMbio".
- "*P. berkeleyensis*" y "*P. nemavictus*" no son nombres válidos: van entre comillas.
- Maryam quiere que Daniela escriba el texto ella misma; la IA ayuda con análisis y figuras.
- Commits solo con instrucción explícita.

## Estado (23/11/2026)
- Hecho: árbol FoldTree de 601 dominios, 96 clusters curados (umbral 0,6), paneles A–D, Foldseek de dominios "ADN", enriquecimiento secretoma vs proteoma (215 dominios), por especie, por longitud, búsqueda de dominios de unión a ADN tipo FT (agotados en el secretoma), cruce con 14 candidatas NLS de José.
- Siguiente: outline (ver OUTLINE_articulo.md), reunión con Maryam el 2 de diciembre.
- Pendiente: análisis estructural de las 14 candidatas NLS; árbol final en iTOL; hablar con José (fuente de datos, NLS, revista); Snakemake (consejo de Aurelia: esquema → partir de la lista de IDs → videos).

## Versiones
MMseqs2 f3792e36 · HMMER 3.4 · Pfam-A (jul. 2025) · Foldseek v8.ef4e960 · PfamSDB (Pfam 35.0, AFDB v4; Zenodo 10246381) · AlphaFold DB v6 · FoldTree v1.1.1 · ChimeraX 1.12 · Python 3.13.13 · Swiss-Prot [pendiente]

## Archivos clave (carpeta CeMbio/figura7_cembio)
Resultados_Fig7_CeMbio.md · OUTLINE_articulo.md · Guia_completa_del_proyecto.md · Leyenda_Figura7_CeMbio.md · enriquecimiento/ · dominios/corrida/final_AB/ · paneles_CD/ · curacion/curacion_dominios.xlsx · plot_fig7_cembio_v10.py · ../scripts/enriquecimiento_pfam.py · ../snakemake_clinica/
