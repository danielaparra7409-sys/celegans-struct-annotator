# Paper Results Handoff — CeMbio Proteome Annotation

**Generado:** 2026-06-10
**Estado:** Listo para revisión con Maryam

---

## TABLAS NUEVAS CREADAS (verificadas)

| Tabla | Ruta | Filas |
|---|---|---|
| Anotación taxonómica | `docs/tables/taxonomy_annotation.tsv` | 12 |
| Anotación ecológica | `docs/tables/organism_ecology_annotation.tsv` | 12 |

**Validación organism_guess:** 12/12 matches exactos con `cembio_master_table_minimal_no_sequence.tsv`.
Sin discrepancias. Sin nombres inventados.

---

## FIGURAS NUEVAS CREADAS (verificadas)

### Fig. 1 — protein_length_distribution.png
- **Ruta:** `docs/figures/maryam_figures/protein_length_distribution.png`
- **Fuente:** `$BASE/tables/cembio_master_table_minimal_no_sequence.tsv`, columna `sequence_length`
- **Descripción:** Boxplot horizontal con un box por organismo (ordenados por mediana descendente), con línea de mediana global.

### Fig. 2 — taxonomic_distribution.png
- **Ruta:** `docs/figures/maryam_figures/taxonomic_distribution.png`
- **Fuente:** `docs/tables/taxonomy_annotation.tsv` + tabla maestra (join por `organism_guess`)
- **Descripción:** Dos paneles — Panel A: conteo de proteínas por familia bacteriana; Panel B: conteo por filo. Coloreado por phylum (azul = Pseudomonadota, naranja = Bacteroidota).

### Fig. 3 — isolation_context_distribution.png
- **Ruta:** `docs/figures/maryam_figures/isolation_context_distribution.png`
- **Fuente:** `docs/tables/organism_ecology_annotation.tsv` + tabla maestra (join por `organism_guess`)
- **Descripción:** Barras verticales con número de proteínas por categoría de contexto original de aislamiento de la especie. Cada barra indica también el número de especies en esa categoría.

---

## PÁRRAFO DE MÉTODOS — para insertar en paper

Protein sequences for the 12 CeMbio bacterial species were obtained from FASTA proteome files provided by J. Contreras-Moreira, and protein lengths were derived directly from the sequence records assembled into the master table (`cembio_master_table_minimal_no_sequence.tsv`; N = 55,534 proteins). Taxonomic classification at the levels of family, order, class, and phylum was assigned manually for each species based on NCBI Taxonomy records and primary taxonomic literature (accessed June 2026); nomenclatural caveats were noted where applicable (see `taxonomy_annotation.tsv`). The original isolation context of each species (environmental, plant-associated, animal-associated, clinical, or unknown) was defined according to the source material described in the original species description, not according to the species' capacity to colonise *Caenorhabditis elegans* or to its pathogenic potential. It should be noted that assignment to a single isolation context reflects the historical source of the type strain and does not imply an exclusive ecological lifestyle; several species have since been reported from multiple habitats.

---

## PÁRRAFO DE RESULTADOS — Figura 1 (longitudes)

Protein lengths across the 12 CeMbio bacterial proteomes (N = 55,534 proteins) ranged from 29 to 6,017 amino acids, with a global median of 279 aa. Per-organism median lengths were broadly comparable, ranging from 257 aa in *Acinetobacter guillouiae* to 296 aa in *Comamonas piscis*, indicating that no single proteome is systematically biased toward unusually short or long proteins. Variability within each organism, as reflected by the interquartile ranges and whisker extents in the boxplot (Fig. 1), was similar across species, with the bulk of proteins falling below ~600 aa and a sparse tail of long proteins present in all organisms.

---

## PÁRRAFO DE RESULTADOS — Figura 2 (taxonomía)

The 12 CeMbio bacterial species span two phyla: Pseudomonadota (10 species, 45,933 proteins; 82.7% of the proteome) and Bacteroidota (2 species, 9,601 proteins; 17.3%). Within Pseudomonadota, proteins are distributed across seven families: Pseudomonadaceae (10,621 proteins), Enterobacteriaceae (8,679 proteins), Brucellaceae (5,197 proteins), Erwiniaceae (4,673 proteins), Comamonadaceae (4,598 proteins), Moraxellaceae (4,245 proteins), Lysobacteraceae (4,090 proteins), and Sphingomonadaceae (3,830 proteins). The two Bacteroidota families are Sphingobacteriaceae (5,397 proteins) and Weeksellaceae (4,204 proteins). The dominance of Pseudomonadota reflects the composition of the CeMbio consortium as characterised by Dirksen et al. (2020) and does not represent an unbiased environmental survey.

---

## PÁRRAFO DE RESULTADOS — Figura 3 (contexto de aislamiento)

Based on the original isolation source described in each species' primary taxonomic publication, the 55,534 CeMbio proteins are distributed across five isolation context categories (Fig. 3). The largest fraction derives from species with unknown original isolation context (15,029 proteins, 27.1%; 3 species), reflecting incomplete nomenclatural information for some CeMbio strains. Proteins from species originally described from animal-associated sources account for 12,632 proteins (22.7%; 3 species: *Comamonas piscis*, *Chryseobacterium scophthalmum*, *Sphingomonas molluscorum*), while environmental sources contribute 12,553 proteins (22.6%; 3 species). Clinical sources account for 9,858 proteins (17.8%; 2 species: *Sphingobacterium multivorum*, *Enterobacter hormaechei*), and plant-associated sources for 5,462 proteins (9.8%; 1 species: *Pseudomonas lurida*). It is important to emphasise that this classification is based solely on the original isolation context as reported in species descriptions, not on demonstrated ecological adaptation, host specificity, or pathogenic capacity in any system, including *C. elegans*.

---

## PIES DE FIGURA — para insertar junto a cada figura

**Fig. 1.** Distribution of protein lengths across the 12 CeMbio bacterial proteomes (N = 55,534 proteins). Boxplots show median (red line), interquartile range, and Tukey whiskers per organism, ordered by decreasing median length. Green dashed line: global median (279 aa). Individual outliers shown as points. Source: `cembio_master_table_minimal_no_sequence.tsv`, column `sequence_length`.

**Fig. 2.** Taxonomic distribution of the CeMbio proteome (N = 55,534 proteins). (A) Protein counts by bacterial family; (B) protein counts by phylum. Bars coloured by phylum: blue, Pseudomonadota; orange, Bacteroidota. Source: `taxonomy_annotation.tsv` joined with master table by `organism_guess`. Taxonomy assigned from NCBI Taxonomy records and primary literature (accessed June 2026).

**Fig. 3.** Original isolation context of CeMbio species by protein count (N = 55,534 proteins). Bars indicate the number of proteins contributed by species originally described from each isolation source. Numbers above bars: total proteins; parenthetical N: number of species in that category. Classification based on the isolation source of the type strain as reported in the original species description; it does not imply ecological exclusivity or confirmed host adaptation. Source: `organism_ecology_annotation.tsv` joined with master table by `organism_guess`.

---

## INSTRUCCIONES PARA CLAUDE COWORK

- Insertar las tres figuras en la sección de Resultados del paper.
- Verificar que las rutas existan antes de insertar:
  - `docs/figures/maryam_figures/protein_length_distribution.png`
  - `docs/figures/maryam_figures/taxonomic_distribution.png`
  - `docs/figures/maryam_figures/isolation_context_distribution.png`
- No modificar los valores numéricos del texto.
- No cambiar los nombres de los organismos.
- Añadir el párrafo de Métodos en la sección correspondiente del paper.
- Las tablas de anotación se encuentran en `docs/tables/`:
  - `taxonomy_annotation.tsv`
  - `organism_ecology_annotation.tsv`
