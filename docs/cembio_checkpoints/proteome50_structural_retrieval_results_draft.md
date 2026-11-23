# Borrador — Resultados de recuperación estructural proteome50 (CeMbio)

**Fecha de generación:** 2026-06-10
**Estado:** Borrador para revisión con Maryam

---

## Sección A — Métodos

Las proteínas representativas al 50% de identidad de secuencia (n = 36.488) fueron obtenidas
mediante agrupamiento con MMseqs2 (--min-seq-id 0.50 --cluster-mode 0) a partir del proteoma
completo del microbioma intestinal de *C. elegans* (CeMbio; n = 55.534 proteínas). Para cada
representante se realizó una búsqueda de similitud de secuencia contra la base de datos SwissProt
(574.627 registros) utilizando MMseqs2 en modo búsqueda con parámetros equivalentes a BLASTp.
Los mejores hits fueron categorizados en cuatro niveles de confianza según umbrales heurísticos
de identidad de secuencia (pident) y valor E: *strong_sequence_hit*, *moderate_sequence_hit*,
*weak_but_possible_hit* y *low_confidence_hit*. Las accesiones SwissProt correspondientes a hits
de confianza strong o moderate (n = 11.382 accesiones únicas) fueron consultadas en AlphaFold
Protein Structure Database (AF DB) a través de su API REST. Las estructuras descargadas
corresponden a modelos tridimensionales de los homólogos SwissProt, no de las proteínas CeMbio
originales, y deben interpretarse como evidencia estructural indirecta sujeta a validación
experimental.

---

## Sección B — Resultados

A partir de las 55.534 proteínas del proteoma CeMbio, el proceso de eliminación de redundancia
resultó en 55.174 secuencias únicas y 36.488 representantes al 50% de identidad de secuencia.
La búsqueda contra SwissProt identificó hits para 23.252 representantes (63,7% del total),
de los cuales 8.972 fueron clasificados como *strong_sequence_hit* y 8.008 como
*moderate_sequence_hit*, sumando 16.980 hits de alta o moderada confianza. Sobre las 11.382
accesiones SwissProt únicas elegibles, se realizó un piloto de recuperación estructural con
1.000 accesiones: el 98,6% resultó en descarga exitosa (found = 986), el 1,3% no tenía
estructura disponible en AF DB (not_found = 13) y el 0,1% presentó error de red (error = 1).
De proyectarse esta tasa al total, se esperaría recuperar estructuras para aproximadamente
11.220 accesiones. No obstante, debe enfatizarse que estas estructuras son modelos AlphaFold
de los homólogos SwissProt identificados, no predicciones estructurales de las proteínas CeMbio;
la inferencia funcional requiere análisis comparativo adicional.

---

## Limitaciones para Maryam

1. **Estructuras de homólogos, no de proteínas CeMbio**: Los modelos AlphaFold corresponden a
   proteínas SwissProt identificadas por similitud de secuencia. No son estructuras de las
   proteínas bacterianas del microbioma intestinal de *C. elegans*.

2. **Categorías de confianza son heurísticas**: Los umbrales de pident/evalue usados para
   strong/moderate/weak/low son criterios computacionales exploratorios, no validación biológica.

3. **36% sin hit SwissProt**: 13.236 representantes no tienen homólogo conocido en SwissProt.
   Sus funciones son desconocidas y no están incluidos en la recuperación estructural actual.

4. **Piloto ≠ resultado confirmado para las 11.382**: La tasa del 98,6% es preliminar sobre
   1.000 accesiones. El run completo podría revelar variaciones en disponibilidad o errores.

5. **Predicción de NLS ≠ localización nuclear demostrada**: Las candidatas NLS identificadas
   provienen de predicción computacional y requieren validación experimental.

