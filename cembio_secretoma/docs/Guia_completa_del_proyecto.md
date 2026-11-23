# Guía completa del proyecto: Figura 7 con el secretoma CeMbio

Última actualización: 25/10/2026. Para entender qué hicimos, cómo, qué tenemos y qué falta.

## 1. De qué va todo
CeMbio es la microbiota de referencia de *C. elegans* (12 especies bacterianas). Anotamos con ayuda de la estructura 3D las proteínas que esas bacterias secretan, y replicamos la **Figura 7 (A–D)** de un paper que hizo algo parecido con hongos de líquenes. Maryam pidió seguir ese paper como plantilla (introducción, métodos y figuras).

## 2. Los dos papers (no confundirlos)
**Paper plantilla: Tagirdzhanova et al. 2025, *Current Biology* 35:799.** Estudia el hongo del liquen *Xanthoria parietina*. Predijeron las estructuras de su secretoma con ColabFold, las compararon con Foldseek contra PDB y AlphaFold DB (solo hits con E < 0,001), quitaron péptidos señal y regiones desordenadas (pLDDT ≤ 0,55), hicieron un árbol estructural con FoldTree, lo dividieron en **84 clusters que curaron a mano** (umbral 0,5; un cluster, el cl42, tiene una sola proteína porque se parece a un efector conocido) y dibujaron el árbol en iTOL. La **Fig. 7**: A = clusters de interés, B = clusters de hidrolasas, C y D = estructuras superpuestas sobre efectores conocidos (de *Zymoseptoria* y de *Trichoderma*), E = mapa de calor de expresión (esa no la hacemos).

**Paper del método: Mirzavand Borujeni y Salavati (PfamSDB).** Anotar dominios comparando estructuras 3D con Foldseek contra una biblioteca de dominios Pfam recortados de modelos AlphaFold. Es lo que usamos para dar función a nuestras proteínas, y de ahí salen nuestras Figuras 1 y 2 (confianza de los modelos y dominios rescatados por estructura donde la secuencia no alcanza).

## 3. Cómo lo hicimos, paso a paso
1. **Datos.** Proteomas de las 12 especies (55.534 proteínas) y el secretoma (2.592 proteínas extracelulares).
2. **Estructuras y dominios.** Para las proteínas del secretoma usamos modelos AlphaFold de sus homólogos en SwissProt (no predijimos estructuras nuevas). Anotamos dominios Pfam con Foldseek contra PfamSDB y lo cruzamos con HMMER3/Pfam-A. De ahí salieron **601 dominios**, que recortamos como archivos PDB (`ACC_inicio_fin.pdb`). El pLDDT está en la columna B-factor. Por indicación de Maryam, el árbol se hace con dominios, sin recortar péptidos señal.
3. **Árbol estructural.** FoldTree (comparación LDDT) en WSL, corrido con Claude Code sobre los 601 dominios.
4. **Clusters automáticos.** Un cluster es el clado más grande, de 2 o más hojas, con diámetro LDDT ≤ umbral. Probamos 0,4 (85 clusters, 52 % agrupado), **0,6 (104 clusters, 65 %)** y 0,8 (122 clusters, 78 %). El paper tuvo 84 clusters y 79 %. Elegimos 0,6 porque con 0,8 se unen funciones distintas (por ejemplo, la DNasa de colicina con una NTPasa de ADN polimerasa III).
5. **Curación parcial.** Fusionamos a mano los clusters homogéneos y dejamos la DNasa de colicina como cluster propio (como el cl42 del paper). Quedaron **96 clusters** que agrupan 400 dominios, con 201 singletons. Todo está en `curacion/curacion_dominios.xlsx`.
6. **Clasificación.** Categorías por palabras clave (secreción/toxinas, flagelo/fimbrias, adhesión, etc.) para el panel A y clases de enzima (glicosil hidrolasas, proteasas, lipasas, pared celular, nucleasas, fosfatasas) para el B.
7. **Figuras A y B.** Las dibujamos con un script (`plot_fig7_cembio_v10.py`) imitando el estilo del paper: anillo de hojas, raíz afuera, bloques de color, etiquetas dentro.
8. **Figuras C y D.** En ChimeraX: modelo AlphaFold del dominio superpuesto (`matchmaker`) sobre el efector cristalizado.
9. **Dominios "de ADN" pedidos por Maryam.** Foldseek contra PDB (E < 0,001) para 7 dominios.
10. **Enriquecimiento (en curso).** Falta anotar con Pfam el proteoma completo para comparar con el secretoma.

## 4. Qué tenemos y dónde está (carpeta `CeMbio/figura7_cembio`)
- **Paneles A y B:** `dominios/corrida/final_AB/Fig7_CeMbio_A.png` y `_B.png` (400 dpi, y PDF).
- **Paneles C y D:** `paneles_CD/panel_C_final.png` y `panel_D_final.png`.
- **Lámina A–D (borrador):** `Figura7_CeMbio_lamina_AD.png`.
- **Resultados y metodología:** `Resultados_Fig7_CeMbio.md`.
- **Leyenda en inglés:** `Leyenda_Figura7_CeMbio.md`.
- **Curación:** `curacion/curacion_dominios.xlsx` (hoja `Propuestas_fusion` con los pares por decidir).
- **Enriquecimiento:** `scripts/enriquecimiento_pfam.py` y `proteoma_completo_12sp.fasta`.

## 5. Resultados principales
- **Árbol y clusters.** El árbol de dominios agrupa funciones coherentes (flagelo, fimbrias, RHS, T6SS, glicosil hidrolasas, peptidasas) y reúne los tres dominios Endonuclease I en un solo cluster (diámetro 0,527).
- **Panel C (DNasa tipo colicina).** Modelo del homólogo P09882 (colicina E8; 59 % de identidad con la proteína CeMbio CP059139.1_1228 de *P. berkeleyensis*) sobre la colicina E9 (PDB 1BXI): **RMSD 0,42 Å** sobre 80 pares.
- **Panel D (Endonucleasa I).** Modelo de P25736 (homólogo de JACAWY010000001.1_1127 de *P. nemavictus*) sobre la endonucleasa Vvn de *Vibrio* (PDB 1OUO): **RMSD 0,67 Å** sobre 196 pares.
- **Dominios de ADN y toxina (Foldseek, E < 0,001):**
  - Sigma-54, unión a ADN: soporte fuerte (8F1J, E = 1,7e-17), pero es un factor intracelular, no un efector secretado.
  - Sigma-54, dominio de núcleo y AID: sin soporte. "Rrn7" en FlgG: sin soporte (probable falso positivo de dominio corto).
  - Dominio "Cytotoxic" de P00646: es la **RNasa de la colicina E3** (2B5U, E = 8e-14), una nucleasa de ARN, no de ADN.
  - S-type pyocin: parte de la misma colicina E3 (región de translocación). CdiA-CT: sin soporte (dominio de 33 aa).
- **Lectura global.** Los candidatos secretados que actúan sobre ácidos nucleicos son la DNasa tipo colicina y la Endonucleasa I (ADN) y el dominio citotóxico de la colicina E3 (ARN).

## 6. Limitaciones que debes conocer (y decir a Maryam)
1. En C y D se superpone el modelo del **homólogo SwissProt**, no una predicción de la proteína CeMbio. El ColabFold de CP059139.1_1228 y JACAWY010000001.1_1127 es un paso opcional que lo resolvería (Maryam ofreció Colab Pro).
2. Los clusters son automáticos con curación parcial. El paper curó 84 a mano.
3. 134 dominios de menos de 40 aa pueden quedar mal ubicados en el árbol (lista guardada).
4. Los triángulos de la figura son candidatos por palabras clave, no genes expresados diferencialmente, porque no hay datos de expresión.
5. Foldseek: versión integrada en ChimeraX 1.12, base pdb100 consultada el 22/10/2026. ChimeraX no da TM-score.

## 7. Lo que falta
1. **Enriquecimiento** (corriendo en tu WSL, termina hacia las 17:15): dominios Pfam enriquecidos en el secretoma frente al resto del proteoma (Fisher/hipergeométrica con corrección BH).
2. **Verificar en ChimeraX** las 4 fusiones de clusters que apliqué (flagelo, PBP, SLT, esterasas) y decidir los pares por revisar.
3. **Ajustes finales de A y B** según tu comparación con el paper.
4. Opcional: ColabFold de las dos proteínas CeMbio para C y D.
5. Después: introducción y referencias (plantilla del paper: simbiosis intestinal) y búsqueda de revistas.

## 8. Mientras corre el hmmscan
Tu configuración de energía está bien: pantalla y suspensión en "Nunca", tanto con batería como enchufada. Además: deja el cargador conectado, no cierres la tapa (revisa en "Configuración adicional de energía" que cerrar la tapa no haga nada), no cierres la ventana de Ubuntu/Claude Code y evita reiniciar por actualizaciones de Windows.
