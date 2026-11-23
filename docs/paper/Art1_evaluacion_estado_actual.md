# Estado actual del proyecto — Evaluación para artículo científico
## Fecha: 2026-06-15
## Proyecto: celegans-struct-annotator

---

### 1. Inventario de resultados disponibles

#### Scripts activos (scripts/, sin legacy_workflow/)

| Archivo | Tamaño | Descripción |
|---|---|---|
| `annotate_nls50_swissprot_best_hits.py` | 5.5K | Anota mejores hits SwissProt para representantes NLS al 50% |
| `build_mmseqs_cluster_membership_strategy.py` | 3.4K | Construye tabla de membresía de clusters MMseqs2 por nivel de identidad |
| `build_nls50_alphafold_accession_list.py` | 4.0K | Extrae lista de accesiones SwissProt elegibles para búsqueda AlphaFold (NLS) |
| `build_nls_candidate_evidence_matrix.py` | 18K | Construye matriz de evidencia multi-criterio para las 51 candidatas NLS |
| `build_nls_structure_search_representatives_50.py` | 4.9K | Selecciona representantes NLS al 50% de identidad para búsqueda estructural |
| `build_structure_search_representatives_50.py` | 4.3K | Selecciona representantes proteome-wide al 50% de identidad |
| `build_unique_sequence_representatives.py` | 3.3K | Reduce proteoma a secuencias únicas (55.174 de 55.534) |
| `export_nls_unique_candidates_fasta.py` | 2.9K | Exporta FASTA de candidatas NLS únicas para MMseqs2 |
| `fetch_nls50_alphafold_pilot.py` | 6.9K | Fetch AlphaFold para las 9 accesiones SwissProt de prioridad NLS (piloto) |
| `fetch_proteome50_alphafold.py` | 14K | Fetch AlphaFold proteome50 — versión de producción actual |
| `fetch_proteome50_alphafold_structures.py` | 14K | Fetch AlphaFold proteome50 — versión alternativa (desarrollo previo) |
| `generate_maryam_figures.py` | 13K | Genera 3 figuras descriptivas del proteoma para Maryam |
| `generate_proteome50_summary_figures.py` | 16K | Genera 4 figuras del pipeline de recuperación estructural proteome50 |
| `plot_nls_core_figures.py` | 4.9K | Genera 7 figuras exploratorias del análisis NLS |
| `run_proteome50_vs_swissprot.sh` | 1.6K | Ejecuta búsqueda MMseqs2 proteome50 vs SwissProt en bash |
| `select_proteome50_alphafold_accessions.py` | 7.9K | Filtra y selecciona 11.382 accesiones SwissProt elegibles (strong + moderate) |
| `summarize_mmseqs_cluster_reduction.py` | 3.5K | Resumen estadístico de la reducción por clustering MMseqs2 |
| `summarize_nls50_vs_swissprot.py` | 5.7K | Resume resultados de búsqueda NLS50 vs SwissProt |
| `summarize_proteome50_vs_swissprot.py` | 7.6K | Resume resultados de búsqueda proteome50 vs SwissProt y categoriza hits |
| `summarize_proteome_structure_strategy.py` | 2.6K | Resume la estrategia de recuperación estructural adoptada |
| `summarize_structure_search_representatives_50.py` | 4.2K | Resume tabla de representantes al 50% de identidad |

#### Tablas (docs/tables/)

| Archivo | Tamaño | Descripción |
|---|---|---|
| `taxonomy_annotation.tsv` | 2.6K | Anotación taxonómica manual de 12 organismos (familia / orden / clase / filo) |
| `organism_ecology_annotation.tsv` | 5.7K | Contexto de aislamiento original de 12 organismos con fuente bibliográfica |
| `proteome_mmseqs_cluster_reduction_summary.tsv` | 650B | Resumen de reducción por clustering: 55.534 → 55.174 → 36.488 representantes al 50% |
| `proteome_cluster_membership_strategy.tsv` | 89MB | Membresía completa de clusters (con secuencia) — uso interno |
| `proteome_cluster_membership_strategy_no_sequence.tsv` | 72MB | Ídem sin secuencia — versión publicable |
| `proteome_structure_search_representatives_50.tsv` | 62MB | 36.488 representantes al 50% con secuencia — uso interno |
| `proteome_structure_search_representatives_50_no_sequence.tsv` | 51MB | Ídem sin secuencia — versión publicable |
| `proteome50_vs_swissprot_best_hits.tsv` | 9.6MB | 23.252 mejores hits SwissProt del proteome50 con categorías de confianza |
| `proteome50_alphafold_accession_selection_summary.tsv` | 126B | Resumen de las 11.382 accesiones únicas elegibles (strong: 7.578 + moderate: 3.804) |
| `proteome50_alphafold_fetch_progress.tsv` | 190B | Progreso del piloto AlphaFold (1.000 accesiones, run 2026-06-10) |
| `proteome50_alphafold_fetch_summary.tsv` | 141B | Resumen del piloto: 986 found, 13 not_found, 1 error de 1.000 intentadas |
| `nls_functional_categories_review_table.tsv` | 23K | Tabla de revisión de 51 candidatas NLS por categoría funcional (con secuencia) |
| `nls_functional_categories_review_table_no_sequence.tsv` | 23K | Ídem sin secuencia |
| `nls_candidate_evidence_matrix_summary.tsv` | 23K | Matriz de evidencia multi-criterio: 51 candidatas × scores + prioridad de revisión |
| `nls_high_priority_manual_review_summary.tsv` | 8.3K | Resumen de revisión de las 10 candidatas NLS de prioridad alta |
| `nls50_alphafold_pilot_results.tsv` | 1.8K | Resultados del piloto AlphaFold NLS (9 accesiones SwissProt, prioridades NLS) |

#### Figuras (docs/figures/)

**maryam_figures/** — figuras descriptivas del proteoma:

| Archivo | Tamaño | Descripción |
|---|---|---|
| `protein_length_distribution.png` | 317K | Boxplot de longitud proteica por organismo (N = 55.534; mediana global 279 aa) |
| `taxonomic_distribution.png` | 342K | Distribución taxonómica por familia y filo (Pseudomonadota 82,7% / Bacteroidota 17,3%) |
| `isolation_context_distribution.png` | 180K | Distribución por contexto de aislamiento original de la especie (5 categorías) |

**nls_summary/** — figuras exploratorias NLS (pipeline):

| Archivo | Tamaño | Descripción |
|---|---|---|
| `01_master_proteins_per_organism.png` | 322K | Proteínas totales por organismo |
| `02_nls_candidates_per_organism.png` | 314K | Candidatas NLS por organismo (51 total) |
| `03_functional_category_counts.png` | 222K | Conteo por categoría funcional (9 categorías) |
| `04_heatmap_organism_by_category.png` | 409K | Heatmap organismo × categoría funcional |
| `05_extracellular_score_distribution.png` | 66K | Distribución de scores extracelulares en candidatas NLS |
| `06_nls_score_distribution.png` | 61K | Distribución de scores NLS en candidatas |
| `07_extracellular_vs_nls_scatter.png` | 116K | Scatter score extracelular vs score NLS |

**nls_evidence/** — figuras de la matriz de evidencia:

| Archivo | Tamaño | Descripción |
|---|---|---|
| `extracellular_vs_nls_by_priority.png` | 75K | Scatter extracelular vs NLS coloreado por prioridad de revisión |
| `functional_category_by_alphafold_status.png` | 97K | Categoría funcional según estado de estructura AlphaFold |
| `review_priority_counts.png` | 37K | Conteo de candidatas por prioridad de revisión (10 high / 11 medium / 30 needs_broader) |
| `swissprot_confidence_counts.png` | 41K | Conteo por nivel de confianza del hit SwissProt |

**proteome50_summary/** — figuras del pipeline de recuperación estructural:

| Archivo | Tamaño | Descripción |
|---|---|---|
| `funnel_pipeline.png` | 255K | Embudo: 55.534 → 36.488 → 23.252 → 16.980 → 11.382 → piloto 1.000 |
| `swissprot_hit_categories.png` | 136K | Distribución de hits por categoría (strong/moderate/weak/low_confidence) |
| `pident_distribution.png` | 125K | Distribución de identidad de secuencia (pident) en hits SwissProt |
| `alphafold_pilot_results.png` | 96K | Resultados piloto AlphaFold: 986 found / 13 not_found / 1 error |

#### Documentos de texto (docs/paper/ y docs/cembio_checkpoints/)

| Archivo | Tamaño | Descripción |
|---|---|---|
| `docs/paper/paper_results_handoff.md` | 7.6K | Párrafos de métodos, resultados y pies de figura para las 3 figuras de Maryam |
| `docs/cembio_checkpoints/proteome50_structural_retrieval_results_draft.md` | 3.5K | Borrador de sección métodos + resultados estructurales (proteome50) |
| `docs/cembio_checkpoints/nls50_alphafold_pilot_summary.txt` | 3.7K | Resumen del piloto AlphaFold para las 9 accesiones NLS |
| `docs/cembio_checkpoints/nls_functional_category_summary.txt` | 4.8K | Resumen de categorías funcionales NLS |
| `docs/cembio_checkpoints/nls_unique_candidates_with_jose_nls_annotations_summary.txt` | 6.2K | Candidatas NLS con anotaciones de José (51 únicas, 100% match con tabla maestra) |
| `docs/cembio_checkpoints/proteome_mmseqs_cluster_reduction_summary.txt` | 2.3K | Resumen de reducción MMseqs2 |
| `docs/cembio_checkpoints/proteome_structure_retrieval_strategy_summary.txt` | 1.7K | Estrategia de recuperación estructural |

---

### 2. Veredicto

**suficiente para resultados preliminares / reporte de avance**

El proyecto tiene resultados computacionales completos y verificados para la caracterización del proteoma CeMbio: tabla maestra, clustering, búsqueda de similitud contra SwissProt, selección de accesiones elegibles para AlphaFold, figuras descriptivas del proteoma y anotación taxonómica y ecológica. Sin embargo, el eje central del artículo — la recuperación y el análisis de estructuras tridimensionales — está en estado de piloto (986 estructuras de 11.382 accesiones elegibles), sin ningún análisis de calidad (pLDDT), funcional (GO, Foldseek) ni de microdominios sobre las estructuras descargadas. El análisis NLS tampoco está integrado narrativamente con el análisis proteome50. Falta la sección de Discusión, la Introducción completa y las referencias. El material actual es suficiente para un reporte de avance o capítulo de tesis, pero no para un artículo completo.

---

### 3. Resultados publicables ahora

Estos resultados están completos, verificados y tienen figura o tabla de respaldo.

1. **Tabla maestra CeMbio** — 55.534 proteínas, 12 organismos, sin duplicados.
   Ruta tabla: `$BASE/tables/cembio_master_table_minimal_no_sequence.tsv`

2. **Reducción por clustering MMseqs2 al 50%** — 36.488 representantes.
   Ruta tabla: `docs/tables/proteome_mmseqs_cluster_reduction_summary.tsv`
   Ruta tabla completa: `docs/tables/proteome_structure_search_representatives_50_no_sequence.tsv`

3. **Búsqueda proteome50 vs SwissProt** — 23.252 hits (63,7%); 8.972 strong + 8.008 moderate.
   Ruta tabla: `docs/tables/proteome50_vs_swissprot_best_hits.tsv`
   Figuras: `docs/figures/proteome50_summary/swissprot_hit_categories.png`, `pident_distribution.png`

4. **Selección de accesiones AlphaFold** — 11.382 accesiones únicas (strong + moderate).
   Ruta tabla: `docs/tables/proteome50_alphafold_accession_selection_summary.tsv`
   Figura: `docs/figures/proteome50_summary/funnel_pipeline.png`

5. **Piloto AlphaFold proteome50** — 986/1.000 accesiones con estructura disponible (98,6%).
   Ruta tabla: `docs/tables/proteome50_alphafold_fetch_progress.tsv`
   Figura: `docs/figures/proteome50_summary/alphafold_pilot_results.png`

6. **Candidatas NLS** — 51 únicas, 49 clusters al 50%, matriz de evidencia (10 high / 11 medium / 30 needs_broader_search).
   Ruta tabla: `docs/tables/nls_candidate_evidence_matrix_summary.tsv`
   Figuras: `docs/figures/nls_evidence/` (4 figuras), `docs/figures/nls_summary/` (7 figuras)

7. **Anotación taxonómica** — 12 organismos, familia / orden / clase / filo con fuentes verificadas.
   Ruta tabla: `docs/tables/taxonomy_annotation.tsv`
   Figura: `docs/figures/maryam_figures/taxonomic_distribution.png`

8. **Anotación de contexto de aislamiento** — 12 organismos, 5 categorías con caveats documentados.
   Ruta tabla: `docs/tables/organism_ecology_annotation.tsv`
   Figura: `docs/figures/maryam_figures/isolation_context_distribution.png`

9. **Distribución de longitudes proteicas** — mediana global 279 aa; rango 29–6.017 aa.
   Figura: `docs/figures/maryam_figures/protein_length_distribution.png`

10. **Párrafos de métodos y resultados** para los puntos 7–9.
    Ruta: `docs/paper/paper_results_handoff.md`

---

### 4. Resultados preliminares

Resultados reales pero incompletos o sin análisis suficiente para publicar como resultado final.

1. **Piloto AlphaFold proteome50 (1.000 de 11.382 accesiones)**
   - Qué falta: correr el fetch completo; analizar pLDDT de las estructuras descargadas.
   - Las 986 estructuras del piloto existen en `$BASE/structures/` pero no se han analizado.

2. **Figuras del pipeline proteome50** (`docs/figures/proteome50_summary/`)
   - Correctas para el pipeline actual, pero los números definitivos dependen del fetch completo.
   - `alphafold_pilot_results.png` reporta solo 1.000 de 11.382 accesiones.

3. **Candidatas NLS high_priority (10 proteínas)**
   - La tabla `nls_high_priority_manual_review_summary.tsv` existe pero no hay revisión biológica validada.
   - No hay estructura AlphaFold analizada para ninguna candidata NLS.
   - El piloto NLS (`nls50_alphafold_pilot_results.tsv`) existe pero solo para 9 accesiones SwissProt.

4. **Marco narrativo NLS + proteome50**
   - Los dos análisis (candidatas NLS al 50% y proteome-wide al 50%) son paralelos pero no están integrados en una sola narrativa.
   - Falta demostrar qué fracción de las candidatas NLS tiene estructura recuperable y qué implica eso.

---

### 5. Análisis pendientes para artículo completo

Listado por prioridad decreciente:

1. **[ALTA] Fetch AlphaFold completo — 11.382 accesiones** (esfuerzo estimado: 1–2 días de cómputo)
   Necesario para cualquier resultado estructural definitivo. Sin esto, el artículo no tiene análisis estructural.

2. **[ALTA] Análisis de pLDDT de las estructuras descargadas** (esfuerzo estimado: 1 día de análisis)
   Informa la calidad y cobertura de los modelos obtenidos. Es el primer análisis sobre las estructuras.

3. **[ALTA] Integración narrativa NLS + proteome50** (esfuerzo estimado: 1–2 días de escritura)
   Conectar los dos ejes del artículo: proteoma-wide y candidatas NLS. Sin esto, el paper tiene dos partes desconectadas.

4. **[MEDIA] Revisión manual de candidatas NLS high_priority** (esfuerzo estimado: 1–2 días)
   Las 10 candidatas high_priority deben ser evaluadas biológicamente (literatura, dominios, función predicha).

5. **[MEDIA] Al menos un análisis funcional o estructural sobre las estructuras descargadas** (esfuerzo estimado: 2–3 días)
   Opciones: análisis de GO enrichment de los homólogos SwissProt; comparación por Foldseek; anotación de microdominios (Prosite/InterPro). Sin esto, el paper no tiene resultado estructural interpretable.

6. **[MEDIA] Análisis de las 13.236 proteínas sin hit SwissProt** (esfuerzo estimado: 1–2 días)
   36% del proteome50 no tiene homólogo conocido. Su discusión es necesaria para un artículo completo.

7. **[BAJA] Validación nomenclatural de _Pseudomonas berkeleyensis_ y _Pantoea nemavictus_ con Maryam** (esfuerzo estimado: horas)
   Dos nombres con estado nomenclatural incierto bajo ICNP. Requiere decisión editorial antes de enviar.

8. **[BAJA] Sección de Discusión** (esfuerzo estimado: 3–5 días de escritura)
   No hay borrador de Discusión. Es el componente de mayor carga interpretativa.

9. **[BAJA] Introducción completa y referencias en formato adecuado** (esfuerzo estimado: 2–3 días)
   Solo existen párrafos de Resultados y Métodos parciales; no hay Introducción ni lista de referencias.

10. **[BAJA] Figuras de resultados estructurales** (prerrequisito: puntos 1 y 2)
    Aún no existen figuras de análisis estructural (pLDDT, cobertura, microdominios). Son necesarias para la sección de Resultados estructurales.

---

### 6. Métodos confirmados (para sección de Métodos del artículo)

Solo se incluye lo que realmente se hizo y está verificado:

- **Construcción de la tabla maestra CeMbio**: Secuencias de proteomas FASTA de 12 bacterias del microbioma intestinal de *C. elegans* (fuente: J. Contreras-Moreira). Ensamblaje en tabla con metadatos mínimos: `cembio_master_table_minimal_no_sequence.tsv`. Total: 55.534 proteínas, 55.174 únicas.

- **Clustering con MMseqs2 al 50% de identidad de secuencia**: Herramienta MMseqs2 v15-6f452 (`--min-seq-id 0.50 --cluster-mode 0`). Resultado: 36.488 representantes. Tabla de membresía completa disponible.

- **Búsqueda de similitud de secuencia contra SwissProt con MMseqs2**: Base de datos SwissProt (574.627 registros). Búsqueda con MMseqs2 en modo `easy-search`. Resultado: 23.252 representantes con hit (63,7%); 13.236 sin hit (36,3%).

- **Criterios de categorización de hits** (heurísticos, no validación biológica):
  - `strong_sequence_hit`: pident ≥ 50% y evalue ≤ 1e-20
  - `moderate_sequence_hit`: pident ≥ 30% y evalue ≤ 1e-10
  - `weak_but_possible_hit`: pident ≥ 20% y evalue ≤ 1e-3
  - `low_confidence_hit`: cualquier hit restante
  - Resultado: 8.972 strong + 8.008 moderate + 5.454 weak + 818 low_confidence

- **Selección de candidatas para recuperación estructural**: Hits de categoría strong o moderate → 16.980 hits → 11.382 accesiones SwissProt únicas elegibles.

- **Consulta a AlphaFold Protein Structure Database (AF DB)**: Acceso por API REST usando accesión UniProt (SwissProt). Piloto con 1.000 accesiones: 986 found (98,6%), 13 not_found, 1 error. Run completo (11.382) pendiente.

- **Naturaleza de las estructuras**: Los modelos AlphaFold recuperados son predicciones tridimensionales de los homólogos SwissProt identificados por MMseqs2, NO estructuras experimentales ni modelos de las proteínas CeMbio originales. Su uso requiere inferencia comparativa.

- **Selección de candidatas NLS**: 51 candidatas únicas identificadas por J. Contreras-Moreira mediante predicción computacional de señales de localización nuclear. Integradas con anotaciones funcionales (9 categorías) y clasificadas en clusters MMseqs2 al 50% (49 clusters). Búsqueda vs SwissProt: 19/49 representantes con hit; 9 accesiones de prioridad (strong + moderate). Matriz de evidencia multi-criterio con prioridades de revisión.

- **Anotación taxonómica**: Asignación manual de familia, orden, clase y filo para 12 organismos según NCBI Taxonomy y literatura primaria (accedida junio 2026). Caveats nomenclaturales documentados.

- **Clasificación de contexto de aislamiento**: Basada en la fuente de aislamiento descrita en la publicación original de la especie (tipo). No equivale a lifestyle ecológico confirmado ni a capacidad de colonizar *C. elegans*.

---

### 7. Figuras disponibles

| Figura | Ruta verificada | Descripción | Fuente de datos |
|---|---|---|---|
| Distribución de longitudes | `docs/figures/maryam_figures/protein_length_distribution.png` | Boxplot longitud por organismo; N = 55.534; mediana global 279 aa | Tabla maestra CeMbio |
| Distribución taxonómica | `docs/figures/maryam_figures/taxonomic_distribution.png` | Barras por familia y filo (Pseudomonadota 82,7% / Bacteroidota 17,3%) | `taxonomy_annotation.tsv` + tabla maestra |
| Contexto de aislamiento | `docs/figures/maryam_figures/isolation_context_distribution.png` | Barras por categoría de aislamiento original (5 categorías, 12 spp) | `organism_ecology_annotation.tsv` + tabla maestra |
| Embudo del pipeline | `docs/figures/proteome50_summary/funnel_pipeline.png` | 55.534 → 36.488 → 23.252 → 11.382 → piloto 1.000 | Tablas del pipeline |
| Categorías SwissProt | `docs/figures/proteome50_summary/swissprot_hit_categories.png` | Conteo strong / moderate / weak / low_confidence | `proteome50_vs_swissprot_best_hits.tsv` |
| Distribución pident | `docs/figures/proteome50_summary/pident_distribution.png` | Distribución de identidad de secuencia en hits SwissProt | `proteome50_vs_swissprot_best_hits.tsv` |
| Piloto AlphaFold | `docs/figures/proteome50_summary/alphafold_pilot_results.png` | 986 found / 13 not_found / 1 error de 1.000 accesiones | `proteome50_alphafold_fetch_progress.tsv` |
| Candidatas NLS por organismo | `docs/figures/nls_summary/02_nls_candidates_per_organism.png` | 51 candidatas NLS distribuidas por organismo | Tabla candidatas NLS |
| Categorías funcionales NLS | `docs/figures/nls_summary/03_functional_category_counts.png` | Conteo de candidatas por categoría funcional (9 categorías) | Tabla candidatas NLS |
| Heatmap organismo × categoría | `docs/figures/nls_summary/04_heatmap_organism_by_category.png` | Distribución de candidatas NLS por organismo y categoría funcional | Tabla candidatas NLS |
| Scatter NLS por prioridad | `docs/figures/nls_evidence/extracellular_vs_nls_by_priority.png` | Score extracelular vs score NLS coloreado por prioridad de revisión | Matriz de evidencia NLS |
| Prioridades de revisión NLS | `docs/figures/nls_evidence/review_priority_counts.png` | 10 high / 11 medium / 30 needs_broader_search | Matriz de evidencia NLS |

---

### 8. Tablas disponibles

| Tabla | Ruta verificada | Descripción |
|---|---|---|
| Anotación taxonómica | `docs/tables/taxonomy_annotation.tsv` | 12 organismos × familia / orden / clase / filo |
| Anotación ecológica | `docs/tables/organism_ecology_annotation.tsv` | 12 organismos × contexto de aislamiento original + fuente |
| Resumen clustering | `docs/tables/proteome_mmseqs_cluster_reduction_summary.tsv` | Reducción por nivel de identidad (90/70/50%) |
| Hits SwissProt proteome50 | `docs/tables/proteome50_vs_swissprot_best_hits.tsv` | 23.252 mejores hits con pident, evalue, categoría de confianza |
| Accesiones AlphaFold | `docs/tables/proteome50_alphafold_accession_selection_summary.tsv` | 11.382 accesiones únicas elegibles (strong + moderate) |
| Piloto AlphaFold | `docs/tables/proteome50_alphafold_fetch_progress.tsv` | Resultado por accesión: found / not_found / error (1.000 procesadas) |
| Matriz de evidencia NLS | `docs/tables/nls_candidate_evidence_matrix_summary.tsv` | 51 candidatas × scores + hit SwissProt + prioridad de revisión |
| Revisión NLS high_priority | `docs/tables/nls_high_priority_manual_review_summary.tsv` | 10 candidatas high_priority con contexto de revisión |

---

### 9. Limitaciones del estudio

Las siguientes limitaciones son obligatorias de declarar en el artículo:

1. **Las estructuras AlphaFold son modelos de homólogos SwissProt, no estructuras experimentales ni de las proteínas CeMbio exactas.** La inferencia funcional es indirecta y requiere validación.

2. **La búsqueda de similitud se realizó con MMseqs2, no con BLASTp.** La sensibilidad y los criterios de categorización son distintos; los umbrales de confianza (strong/moderate/weak/low) son heurísticos exploratorios.

3. **El 36,3% del proteome50 (13.236 representantes) no tiene homólogo en SwissProt** y queda excluido del análisis estructural actual.

4. **La clasificación de contexto de aislamiento no equivale a lifestyle ecológico confirmado.** Refleja el origen del tipo nomenclatural y no implica exclusividad ni capacidad de colonizar *C. elegans*.

5. **Dos especies tienen estado nomenclatural incierto bajo ICNP:** *Pseudomonas berkeleyensis* y *Pantoea nemavictus*. Su inclusión en figuras y tablas requiere caveats explícitos.

6. **El análisis estructural profundo (pLDDT, microdominios, función) aún no se ha realizado.** El piloto de 986 estructuras existe en disco pero no ha sido analizado.

7. **La predicción de NLS no equivale a localización nuclear demostrada.** Las 51 candidatas son hipótesis computacionales sin validación experimental.

---

### 10. Checklist para enviar borrador a Maryam

- [ ] Figuras revisadas y aprobadas por Maryam
- [ ] Métodos completos y verificados (incluyendo parámetros MMseqs2 exactos)
- [ ] Resultados del fetch AlphaFold completo (11.382 accesiones)
- [ ] Análisis de pLDDT de las estructuras descargadas
- [ ] Al menos un análisis funcional o estructural sobre las estructuras descargadas
- [ ] Figuras de resultados estructurales (dependen del análisis de estructuras)
- [ ] Sección de Discusión redactada
- [ ] Introducción completa
- [ ] Referencias en formato adecuado
- [ ] Revisión y decisión editorial sobre alertas nomenclaturales (*Pseudomonas berkeleyensis*, *Pantoea nemavictus*)
- [ ] Integración NLS + proteome50 en un solo marco narrativo coherente

---

### 11. Siguiente paso recomendado

**Correr el fetch AlphaFold completo (11.382 accesiones)** usando `scripts/fetch_proteome50_alphafold.py` con el archivo de accesiones elegibles. Este es el paso desbloqueador: sin las estructuras descargadas no es posible hacer ningún análisis estructural, no se pueden generar figuras de resultados estructurales y la sección central del artículo permanece vacía. Estimado de tiempo: 1–2 días de cómputo en red. Una vez completo, el siguiente análisis inmediato es la distribución de pLDDT de las estructuras obtenidas.
