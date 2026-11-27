# Réplica de la Fig. 7 (Tagirdzhanova et al. 2025) con el secretoma CeMbio

## 1. Objetivo

Reproducir los paneles A–D de la Fig. 7 del paper (*Current Biology* 35:799) con el secretoma de CeMbio: un árbol estructural con clusters funcionales (A), un árbol de hidrolasas (B) y superposiciones de estructuras predichas sobre efectores conocidos (C, D). Los paneles se construyen con **dominios Pfam** (decisión de Maryam, "por ahora"), sin recortar péptidos señal.

## 2. Metodología

| Paso | Herramienta | Detalle |
|----|----|----|
| Dominios | Pfam (Foldseek/HMMER3) | 601 dominios recortados (`ACC_inicio_fin.pdb`) de modelos AlphaFold DB de homólogos SwissProt; pLDDT en la columna B-factor |
| Árbol | FoldTree v1.1.1 (LDDT, `--custom-structs`) | 601 estructuras; árbol `lddt_struct_tree.PP.nwk.rooted.final` |
| Clusters | Script `plot_fig7_cembio_v7.py` | Clado más grande (≥2 hojas) con diámetro LDDT ≤ umbral. El paper curó los clusters a mano |
| Superposición | ChimeraX 1.12 (`matchmaker`) | Modelo AlphaFold del homólogo vs. estructura cristalográfica; se eliminan regiones con pLDDT \< 55, como en el paper |
| Búsqueda de efectores | Foldseek integrado en ChimeraX 1.12, base `pdb100`, 22/10/2026 | Criterio del paper: E-value \< 0,001 |

## 3. Umbral de clusters

| Umbral            | Clusters | Dominios agrupados | \% agrupado | Singletons |
|-------------------|----------|--------------------|-------------|------------|
| 0,4               | 85       | 312                | 51,9 %      | 289        |
| **0,6 (elegido)** | **104**  | **389**            | **64,7 %**  | **212**    |
| 0,8               | 122      | 468                | 77,9 %      | 133        |

Referencia del paper: 84 clusters y 79 % agrupado. Ningún umbral iguala ambos valores a la vez.

Los números de la tabla son el resultado **automático** a cada umbral, antes de curar. Tras la curación manual a umbral 0,6 (fusiones de la sección de curación, ver abajo), el resultado final y vigente es **96 clusters, 400 dominios agrupados, 201 singletons**. Este es el número que aparece en el Panel A y en el resto del documento.

**Por qué 0,6.** Con 0,8 aparecen 48 clusters extra (223 dominios). De ellos, 9 son homogéneos (por ejemplo GH43, subtilasa, SPOR, SLT, alfa-amilasa) y unos 25 son pares de dominios con funciones distintas (por ejemplo la DNasa de colicina junto a una NTPasa de ADN polimerasa III), probablemente agrupaciones espurias. Con 0,6 el diámetro máximo real es 0,597. La curación manual debe fusionar solo los 9 homogéneos.

## 4. Resultados

### Panel A: clusters funcionales

![Panel A](dominios/corrida/final_AB/Fig7_CeMbio_A.png)

-   96 clusters (400 dominios agrupados) y 201 singletons, tras la curación manual (sección 3).
-   Los tres dominios Endonuclease I (P25736_28_230, Q03091_74_283, O32150_72_280) quedan juntos en un solo cluster (cl07, diámetro 0,527).
-   La DNasa de colicina (P09882_121_200) queda como singleton, como el cl42 del paper (cluster de una proteína justificado por similitud con el efector).
-   Se destacan los clusters de secreción/toxinas (RHS, T6SS, RTX), flagelo/fimbrias y adhesión.

### Panel B: hidrolasas

![Panel B](dominios/corrida/final_AB/Fig7_CeMbio_B.png)

-   Clases: glicosil hidrolasas, proteasas, lipasas/esterasas, pared celular, y dos clases nuevas: **Nucleasas** (Endonuclease I, DNA/RNA endonucleasa, DNasa de colicina) y **Fosfatasas / otras hidrolasas**.
-   38 celdas de `categoria_B` cambiaron respecto de la anotación original (copias de seguridad guardadas).
-   Pendiente de decidir: 7 dominios (CdiA-CT, Cytotoxic, S-type pyocin, Pirin, 2 right-handed β-helix, un dominio de 32 aa) quedan como "No enzima".

### Panel C: DNasa tipo colicina

![Panel C](paneles_CD/panel_C_final.png)

Dominio DNasa de CP059139.1_1228 (*P. berkeleyensis*), representado por el modelo AlphaFold del homólogo P09882 (colicina E8; 59 % de identidad en el dominio), superpuesto a la DNasa de colicina E9 (PDB 1BXI, cadena B). RMSD 0,42 Å sobre 80 pares Cα.

### Panel D: Endonucleasa I

![Panel D](paneles_CD/panel_D_final.png)

Dominio Endonuclease I de JACAWY010000001.1_1127 (*P. nemavictus*), representado por el modelo AlphaFold de P25736 (dominio 28–230), superpuesto a la endonucleasa Vvn de *Vibrio vulnificus* (PDB 1OUO, cadena A). RMSD 0,67 Å sobre 196 pares podados (1,17 Å sobre los 203 pares).

### Dominios "de ADN" pedidos por Maryam (Foldseek vs. PDB, E \< 0,001)

| Dominio | Mejor hit | E-value | RMSD | Conclusión |
|----|----|----|----|----|
| Sigma-54, unión a ADN (P28615_333_492, 160 aa) | 8F1J cadena M (RNAP σ54, *E. coli*) | 1,7e-17 | 1,06 Å (150 de 153 pares) | Soporte fuerte, pero es un factor sigma intracelular (no secretado) |
| Sigma-54, unión al núcleo (P28615_127_320, 194 aa) | 2XUB_A (RPC62 humano) | 5,2 | – | Sin soporte (42 hits, todos E \> 5) |
| Sigma-54, AID (P28615_4_49, 46 aa) | – | – | – | 0 hits |
| "Rrn7" en FlgG (P0ABX5_116_138, 23 aa) | 7NVG_I2 (base flagelar de *Salmonella*) | 0,097 | – | Sin soporte; probable falso positivo de dominio corto |
| Cytotoxic (P00646_465_548, 84 aa) | 2B5U cadena C (colicina E3, *E. coli*) | 8,1e-14 | 0,24 Å (84 pares) | Es el dominio citotóxico RNasa de la colicina E3, es decir una **nucleasa de ARN**, no de ADN. El hit es casi la misma proteína (100 % de identidad con el query de SwissProt) |
| S-type pyocin (P00646_172_286, 115 aa) | 2B5U cadena C (colicina E3) | 8,6e-16 | – | Pertenece a la misma colicina E3; es una región de translocación, no el dominio catalítico |
| CdiA-CT (Q5L7M8_34_66, 33 aa) | 7AHI_2A (mejor de 7 hits) | 7 | – | Sin soporte (todos E \> 7; dominio muy corto) |

![Sigma-54, dominio de unión a ADN (P28615_333_492) sobre 8F1J](paneles_CD/ADN_1_sigma54_DBD.png)

![Dominio citotóxico de colicina E3 (P00646_465_548) sobre 2B5U](paneles_CD/ADN_5_colicinaE3_RNasa.png)

## 5. Interpretación

-   El árbol de dominios recupera agrupaciones funcionales coherentes a umbral 0,6 (flagelo, fimbrias, RHS, T6SS, GH, peptidasas), y agrupa las tres Endonuclease I.
-   Los efectores con actividad nucleasa del secretoma CeMbio son la DNasa tipo colicina (C) y la Endonucleasa I (D). Ambos superponen sobre sus efectores cristalizados con RMSD \< 0,7 Å.
-   Los dominios sigma-54 y "Rrn7" no son efectores secretados: el único con soporte estructural (sigma-54 DBD) es un factor sigma intracelular, y "Rrn7" en FlgG no tiene soporte.
-   El dominio "Cytotoxic" de P00646 es una RNasa (colicina E3). Esto aporta un candidato nucleasa de ARN al panel B (clase Nucleasas).

## 6. Limitaciones (decir a Maryam)

1.  En C y D se superpone el modelo AlphaFold del **homólogo SwissProt** del dominio, no una predicción de la proteína CeMbio. Una predicción con ColabFold de CP059139.1_1228 y JACAWY010000001.1_1127 es opcional y está pendiente.
2.  Los 134 dominios de menos de 40 aa pueden ubicarse mal en el árbol (lista en `dominios/corrida/final/`).
3.  Los clusters son automáticos con curación parcial (9 fusiones homogéneas y un cluster de efector); el paper los curó a mano (84 clusters).
4.  Versión de Foldseek: la integrada en ChimeraX 1.12; base `pdb100` consultada el 22/10/2026.
5.  El TM-score no se reporta en la tabla de ChimeraX.

## 7. Pendiente

-   [x] Foldseek de CdiA-CT (Q5L7M8_34_66): sin soporte.
-   [x] Curación: 9 fusiones homogéneas de 0,8 y cluster clDNasa (`curacion/curacion_dominios.xlsx`). Resultado final: 96 clusters, 400 dominios, 201 singletons.
-   [ ] Decidir los 7 dominios "por revisar" del panel B.
-   [x] Lámina A–D (borrador): `Figura7_CeMbio_lamina_AD.png/.pdf`. Falta ajustar leyenda y tamaños.

![Lámina A–D (borrador)](Figura7_CeMbio_lamina_AD.png) - [ ] Enriquecimiento (hipergeométrica/Fisher + BH): secretoma vs. proteoma completo. - [ ] Opcional: ColabFold de las dos proteínas CeMbio.

Leyenda de la figura (inglés, estilo paper): `Leyenda_Figura7_CeMbio.md`.

## 9. Enriquecimiento: secretoma vs resto del proteoma

hmmscan (Pfam-A, -E 0,001) sobre las 55.534 proteínas de las 12 especies (48.946 con al menos un dominio; \~4 h en 4 procesos). Prueba hipergeométrica de una cola (= Fisher exacto) por dominio y por clase funcional, corrección BH. Secretoma = 2.592 proteínas; resto = 52.942.

-   Dominios: 4.752 probados (≥ 3 proteínas), **215 enriquecidos (q \< 0,05)**. Los más fuertes: Por_Secre_tail (89 vs 3), Fimbrial (69 vs 0), SCPU, T6SS (Phage_base_V, Hcp), Teneurin YD-shell, Flagellin_N, RHS_repeat, Phage_GPD, fn3.
-   Nucleasas específicas: **Endonuclease_1 (8 vs 2, q = 6,6e-8)** y **Endonuclease_NS (6 vs 1, q = 3,5e-6)** enriquecidas. La DNasa de colicina aparece en 1 sola proteína en todo el proteoma (no se puede probar; respalda el cluster de un dominio).
-   Clases (`enriquecimiento/enriquecimiento_categorias.png`): flagelo/pili/fimbrias OR 13,8; adhesión 9,1; secreción/toxinas 6,9; glicosil hidrolasas 5,8; lipasas/esterasas 2,7; proteasas 1,6 (todas q \< 1e-6). Nucleasas como clase global: **no enriquecidas** (OR 0,9), porque la mayoría son de reparación de ADN intracelular; solo las nucleasas extracelulares específicas lo están.
-   Cuidado (circularidad): el secretoma se predijo con herramientas que usan señales de secreción; dominios como Por_Secre_tail (señal del T9SS) o IPTL-CTERM son en parte señales de exportación, así que su enriquecimiento es en parte esperado por construcción.
-   Figuras: `enriquecimiento/enriquecimiento_categorias.png`, `enriquecimiento/enriquecimiento_top25_dominios.png`. Tabla: `enriquecimiento/enriquecimiento_enriquecimiento_pfam.tsv`.

![Enriquecimiento por clase funcional](enriquecimiento/enriquecimiento_categorias.png)

![25 dominios Pfam más significativos](enriquecimiento/enriquecimiento_top25_dominios.png)

## 10. Por especie y por longitud

**Por especie** (`enriquecimiento/familias_por_especie_secretoma.png`, tabla `.tsv`): proteínas secretadas con cada familia enriquecida.

![Familias enriquecidas por especie](enriquecimiento/familias_por_especie_secretoma.png)

-   Endonucleasa I en 5 especies (*Chryseobacterium* 3, "*P. berkeleyensis*" 2, "*P. nemavictus*" 1, *P. lurida* 1, *Stenotrophomonas* 1); endonucleasa no específica en 5 (*Acinetobacter*, *Comamonas* 2, *P. lurida*, *Sphingobacterium*, *Stenotrophomonas*). DNasa tipo colicina solo en "*P. berkeleyensis*".
-   Señal T9SS (Por_Secre_tail) casi exclusiva de *Chryseobacterium* (88): esperado, el T9SS es propio de Bacteroidetes (control de coherencia). IPTL-CTERM solo en *Comamonas* (21).
-   Fimbrias concentradas en Enterobacterales (*Lelliottia* 30, *Enterobacter* 24, "*P. nemavictus*" 4) y *Acinetobacter* (7).
-   Sistema tipo VI en 8 especies (máx. *Lelliottia* 13, *Enterobacter* 10); toxinas RHS en *Comamonas*, *Acinetobacter*, *P. lurida*, *Stenotrophomonas* y *Enterobacter*.
-   *Ochrobactrum* y *Sphingomonas*: casi sin armas de competencia ni nucleasas secretadas.

![Longitud de dominio por clase funcional](enriquecimiento/longitud_por_clase.png)

**Por longitud.** De los 601 dominios, 181 (30 %) son cortos (menos de 60 aminoácidos). Se comparó, clase por clase, si hay más o menos dominios cortos que ese 30 % (prueba exacta de Fisher de dos colas, corrección BH).

-   Secreción/toxinas: 69 % cortos (q = 1e-16). Adhesión: 61 % cortos (q = 0,002). Los cortos son sobre todo repeticiones: RHS (44), Sel1 (17), RTX (12), varilla flagelar, LRR, TPR, curli.
-   Enzimas casi siempre largas: glicosil hidrolasas 5 % cortos (q = 1e-6), proteasas 3 %, lipasas/esterasas 0 %, fosfatasas 0 %, nucleasas 0 %.
-   Lectura: los dominios cortos son piezas repetidas de proteínas secretadas grandes (toxinas y adhesinas); los catalíticos son plegamientos largos y compactos.

## 11. Tabla completa y dominios de unión a ADN (pedido de Maryam, nov. 2026)

**Tabla de los 215 dominios enriquecidos:** `enriquecimiento/tabla_215_dominios_enriquecidos.xlsx` (hojas: Leeme, 215_enriquecidos, Resumen_por_clase, Union_ADN_en_secretoma). Clases: secreción/toxinas 31, flagelo/pili/fimbrias 28, adhesión 19, glicosil hidrolasas 15, proteasas 15, lipasas/esterasas 10, nucleasas 2, otras/sin clasificar 95 (revisar a mano).

**Dominios tipo factor de transcripción (unión a ADN).** Se buscaron en las 55.534 proteínas 194 familias Pfam de unión a ADN (HTH, dedos de zinc, homeodominio, HMG, AT-hook, bZIP, MerR, TetR, LysR, sigma, etc.). Están en 4.381 proteínas del resto del proteoma (8,3 %) pero solo en **3 del secretoma (0,12 %)**; se esperaban \~205 (agotamiento, p ≈ 3e-89). Las 3 son reguladores bacterianos típicos (HTH_18 en *Ochrobactrum*, MerR en *Stenotrophomonas*, sigma-54 en *Comamonas*), probablemente mal predichos como secretados. Ningún dominio de unión a ADN de tipo eucariota (homeodominio, HMG, AT-hook, C2H2, bZIP) aparece en el secretoma. Lectura: los dominios clásicos de factor de transcripción no explican una posible acción del secretoma sobre la expresión génica del hospedero; habría que buscar otras señales (regiones desordenadas, señales de localización nuclear, parecido estructural a factores eucariotas). Referencia conceptual: Schuh y Brickman (2026), *EMBO Reports*, <doi:10.1038/s44319-026-00893-3>.

**Resumen por clase (215 dominios enriquecidos):**

| Clase                               | Dominios | Proteínas en el secretoma |
|-------------------------------------|----------|---------------------------|
| Otra / sin clasificar               | 95       | 595                       |
| Secreción / toxinas                 | 31       | 411                       |
| Flagelo / pili / fimbrias           | 28       | 346                       |
| Adhesión / repeticiones de unión    | 19       | 181                       |
| Proteasas / peptidasas              | 15       | 99                        |
| Glicosil hidrolasas / carbohidratos | 15       | 91                        |
| Lipasas / esterasas                 | 10       | 104                       |
| Nucleasas                           | 2        | 14                        |

**Los 20 más significativos** (la lista completa está en el Excel):

| Dominio | Clase | Secretoma | Resto | OR | q |
|----|----|----|----|----|----|
| Por_Secre_tail | Secreción / toxinas | 89 | 3 | 540.7 | 4.3e-111 |
| Fimbrial | Flagelo / pili / fimbrias | 69 | 0 | 2916.2 | 1.5e-89 |
| SCPU | Flagelo / pili / fimbrias | 33 | 0 | 1385.9 | 1.6e-41 |
| Phage_base_V | Secreción / toxinas | 29 | 6 | 93.7 | 3.2e-30 |
| T6SS_HCP | Secreción / toxinas | 22 | 0 | 926.8 | 3.3e-27 |
| TEN_YD-shell | Secreción / toxinas | 22 | 0 | 926.8 | 3.3e-27 |
| Flagellin_N | Flagelo / pili / fimbrias | 22 | 0 | 926.8 | 3.3e-27 |
| RHS_repeat | Secreción / toxinas | 21 | 0 | 885.3 | 6.2e-26 |
| Phage_GPD | Secreción / toxinas | 26 | 8 | 64.3 | 1.5e-25 |
| IPTL-CTERM | Adhesión / repeticiones de unión | 21 | 1 | 295.1 | 8.9e-25 |
| fn3 | Adhesión / repeticiones de unión | 20 | 0 | 843.8 | 8.9e-25 |
| PTL_trimer | Secreción / toxinas | 20 | 0 | 843.8 | 8.9e-25 |
| Flg_bbr_C | Flagelo / pili / fimbrias | 27 | 18 | 30.7 | 2.8e-22 |
| Flg_bb_rod | Flagelo / pili / fimbrias | 28 | 23 | 25.0 | 1.1e-21 |
| DUF6531 | Secreción / toxinas | 17 | 0 | 719.5 | 7.1e-21 |
| Big_13 | Adhesión / repeticiones de unión | 18 | 2 | 152.2 | 5.4e-20 |
| RHS | Secreción / toxinas | 16 | 0 | 678.1 | 1.4e-19 |
| X-Tfes_XVIPCD | Otra / sin clasificar | 15 | 0 | 636.7 | 2.8e-18 |
| CHU_C | Secreción / toxinas | 15 | 1 | 212.2 | 3.8e-17 |
| FIDD | Otra / sin clasificar | 15 | 1 | 212.2 | 3.8e-17 |

**Proteínas candidatas de José (secretadas con señal de localización nuclear, NLS).** Las 14 están en nuestro secretoma. Siete no tienen ningún dominio Pfam: son proteínas "oscuras", ideales para el análisis por estructura.

| Proteína | Especie | Score extracelular | Score NLS | Sistema de secreción (BastionX) | Dominio Pfam |
|----|----|----|----|----|----|
| CP058272.1_2140 | Acinetobacter guillouiae | 0.99 | 0.98 | VI, IV | **ninguno** |
| JAFBBF010000001.1_1941 | Chryseobacterium scophthalmum | 0.96 | 0.83 | VI, III | **ninguno** |
| JAFBBF010000001.1_1965 | Chryseobacterium scophthalmum | 0.76 | 0.92 | VI, I | AHH (nucleasa) |
| CP058554.1_3501 | Comamonas piscis | 0.80 | 0.89 | II, VI | Endonuclease_NS |
| PCOC01000002.1_696 | Ochrobactrum vermis | 0.87 | 0.78 | VI, III | **ninguno** |
| JACAWY010000001.1_971 | Pantoea nemavictus | 0.63 | 0.66 | \- | DDE_Tnp_1 (transposasa) |
| CP058555.1_949 | Sphingobacterium multivorum | 0.32 | 0.68 | VI, I | **ninguno** |
| JACAWX010000001.1_287 | Stenotrophomonas indicatrix | 0.54 | 0.92 | VI, III | Toxin-deaminase |
| CP058554.1_3997 | Comamonas piscis | 0.90 | 0.90 | III, VI | **ninguno** |
| CP058553.1_3778 | Enterobacter hormaechei | 0.78 | 0.88 | VI | **ninguno** |
| JACAWY010000001.1_2931 | Pantoea nemavictus | 0.67 | 0.63 | VI | T6SS_Tle1 (lipasa efectora T6SS) |
| CP059139.1_4175 | Pseudomonas berkeleyensis | 0.52 | 0.85 | VI, III | ArfA |
| CP058555.1_4481 | Sphingobacterium multivorum | 0.59 | 0.70 | VI, IV | DUF6266 |
| NZ_SLYP02000002.1_201 | Sphingomonas molluscorum | 0.55 | 0.94 | \- | **ninguno** |
