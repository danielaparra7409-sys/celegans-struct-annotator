# Outline del artículo — secretoma CeMbio (estructura para escribir)

Formato pedido por Maryam: pregunta → método → resultado → una frase de conclusión. Escribe tú el texto; esto es solo el esqueleto.

## Objetivos (tesis)
- General: validar anotaciones funcionales de proteínas secretadas de la microbiota de *C. elegans* integrando secuencia, estructura y ML, con énfasis en microdominios en proteínas cortas vs largas.
- (i) Curar un conjunto de proteínas secretadas (anotadas y no caracterizadas).
- (ii) Modelo integrativo con ML — **pendiente / decidir con Maryam si va en este artículo.**
- (iii) Comparar funciones según longitud y proponer hipótesis de interacción simbiótica.

## Pregunta
- ¿Qué funciones tiene el secretoma de CeMbio, cuáles podrían interactuar con el hospedero (incluido su ADN / expresión génica) y cómo cambian según la longitud del dominio?

## Antecedente
- Tesis (22 proteínas con evidencia experimental): cortas = adhesión/repeticiones; largas = hidrolíticas; muchos microdominios sin GO.

## Métodos → resultado → conclusión

1. **Proteomas y secretoma** — [fuente y predicción: preguntar a José]
   - R: 12 especies, 55.534 proteínas; 2.592 secretadas (4,7 %).
2. **MMseqs2** (build f3792e36) — agrupamiento al 90/70/50 % de identidad; se usó 50 %.
   - R: 36.488 representantes (−33,9 %).
3. **UniProtKB/Swiss-Prot** (sección revisada; [release/fecha de descarga]) — búsqueda con `mmseqs search`.
   - R: 23.252 con homólogo (63,7 %); 11.382 accesiones únicas.
4. **AlphaFold DB v6** — modelos de los homólogos (no de las proteínas CeMbio).
   - R: 527 modelos del secretoma; dominios con pLDDT alto (fig. pLDDT/tamaño).
   - (Piloto de 1.000 accesiones: solo una frase en métodos.)
5. **Foldseek v8.ef4e960 vs PfamSDB** (Pfam 35.0 + AFDB v4; Zenodo 10246381; Mirzavand Borujeni y Salavati 2024, NARGAB) + **HMMER 3.4 / Pfam-A** (jul. 2025) como comparación.
   - R: 601 dominios; la estructura asigna dominio con baja identidad de secuencia.
6. **FoldTree v1.1.1** (LDDT) — 601 dominios, sin recortar péptidos señal.
   - R: árbol de 601 hojas.
7. **Clusters** — umbral de diámetro 0,4 / 0,6 / 0,8; elegido 0,6 + curación manual.
   - R: 96 clusters, 400 dominios, 201 singletons; Endonucleasa I agrupada (Fig. 7A–B).
   - C: el árbol agrupa por función; 0,8 mezcla funciones.
8. **Efectores** — Foldseek (ChimeraX 1.12, pdb100, 22/10/2026, E < 0,001) + `matchmaker`.
   - R: DNasa colicina vs 1BXI, RMSD 0,42 Å; Endonucleasa I vs 1OUO, 0,67 Å; candidatos "ADN" por palabras clave descartados (Fig. 7C–D).
   - C: nucleasas secretadas con forma de armas conocidas.
9. **Enriquecimiento secretoma vs proteoma** — HMMER 3.4, hipergeométrica + BH, OR Haldane.
   - R: 215 dominios enriquecidos; fimbrias/flagelo OR 13,8; adhesión 9,1; toxinas/secreción 6,9; GH 5,8; nucleasas en conjunto no, Endonucleasa I sí.
   - C: secretoma de adhesión, competencia y degradación. ⚠ circularidad.
10. **Por especie**
    - R: Enterobacterales = fimbrias + T6SS; T9SS solo *Chryseobacterium* (control); nucleasas en 5 especies.
11. **Por longitud** (corte 60 aa por dominio) — Fisher + BH.
    - R: toxinas 69 % cortos, adhesión 61 %; enzimas 0–5 %.
    - C: confirma a escala de comunidad el patrón de la tesis. ⚠ tesis usó 100 aa por proteína: unificar.
12. **Unión a ADN tipo factor de transcripción** (Schuh y Brickman 2026)
    - R: 8,3 % del proteoma vs 0,12 % del secretoma (3 proteínas); ninguno eucariota.
    - C: el secretoma no usa dominios clásicos de FT.
13. **Candidatas con NLS de José** — [método NLS: preguntar a José]
    - R: 14 en el secretoma; 7 sin dominio Pfam.
14. **Pendiente:** análisis estructural de las 14 candidatas (modelos, Foldseek, desorden por pLDDT, árbol, segunda herramienta).

## Figuras
1. Pipeline · 2. Árbol A–B (iTOL) · 3. Superposiciones C–D · 4. Enriquecimiento + especies · 5. Longitud · 6. Candidatas NLS

## Discusión (ideas)
- Continuidad tesis → comunidad; ecología (fruta en descomposición); interacción con ADN por vías no clásicas; limitaciones (homólogos, curación parcial, circularidad, sin validación experimental).

## Pendientes antes de escribir
- José: fuente de proteomas, predicción del secretoma, cálculo NLS, revista elegida.
- Release de Swiss-Prot; número de versión de Pfam-A.
- Decidir: objetivo (ii) ML; corte de longitud (60 vs 100 aa).
