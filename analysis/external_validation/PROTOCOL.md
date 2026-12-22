# Protocolo — Validación fuera de TCGA

**Fijado:** 2026-12-15, antes de descargar la expresión. Solo se han visto conteos de
pacientes. Todo cambio se anota en "Desviaciones".

## Datos

Abiertos en el GDC, mismo proceso de cómputo que TCGA pero otros pacientes, hospitales y
laboratorios: **CPTAC-3** (pulmón adenocarcinoma y escamoso, riñón, endometrio, cabeza y
cuello, estómago, páncreas, melanoma) y **REBC-THYR** (tiroides). Páncreas y melanoma son
órganos nuevos para este proyecto.

Solo `Primary Tumor` y `Solid Tissue Normal`, archivos de una sola muestra, una por
paciente. Casi todos los pacientes tienen ambas: cada uno entra a **un solo grupo**, al azar
(semilla 20261217). Hasta 100 tumores y 150 sanos por tejido; se exigen 25 sanos. Glioma
queda fuera por tener menos.

## Congelado

Fórmula, umbral, pseudoconteo, los 50 pares SNT y los 50 pares de
`pair_discovery_summary.json` (`final_pairs_to_validate`). Aquí no se elige nada.

## Preguntas

| | Pregunta | Criterio |
|---|---|---|
| V1 | ¿Contar pares desviados separa tumor de sano fuera de TCGA? | AUC por tejido, IC 95 % y Holm en 9, para SNT y para los 50 nuevos; sano de la misma cohorte, validación cruzada de 5 |
| V2 | ¿Los 50 nuevos superan a los SNT? | Diferencia de AUC media, bootstrap por paciente |
| V3 | ¿Importa la conexión? | 50 nuevos contra 1,000 listas elegidas en TCGA con la red revuelta |
| V4 | ¿Importa la conexión en los SNT? | Contra 1,000 reconexiones de sus genes |
| V5 | ¿Sirve tal cual en otro hospital? | Referencia y corte fijados en TCGA, aplicados sin ajuste: % de tumores y % de sanos marcados, en los 7 tejidos compartidos |

Holm entre V2, V3 y V4. V5 es descriptiva y es la que decide si sería usable.

**Secundario (V6):** en TCGA los 50 SNT perdieron *menos* acoplamiento en el tumor que sus
reconexiones. Se repite la medición, ahora a dos colas.

**Lectura fijada de antemano.** Si V3 vuelve a salir sin diferencia, la conexión queda
descartada como explicación de la detección en dos fuentes independientes.

## Límites

El sano sigue siendo adyacente al tumor. Melanoma contra piel compara también tipos de
célula distintos. REBC-THYR son tumores papilares de población expuesta a Chernóbil o
pareada con ella. CPTAC comparte el proceso de cómputo del GDC.

## Desviaciones

Ninguna.
