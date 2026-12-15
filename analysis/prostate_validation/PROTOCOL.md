# Protocolo — Próstata en tres estudios de GEO

**Fijado:** 2026-12-15, antes de calcular ningún puntaje. Se han visto las etiquetas, los
conteos de muestras, los nombres de genes y las dos primeras filas de cada matriz. Todo
cambio se anota en "Desviaciones".

## Por qué próstata

Fue el tejido más débil en TCGA (AUC 0.747 con los 50 pares SNT). La pregunta es si la
debilidad es del método o de aquellos datos.

## Datos

RNA-seq de tejido, público en GEO, ajeno a TCGA y al GDC:

| Estudio | Pacientes | Tumor | Sin tumor | Unidad publicada |
|---|---|---|---|---|
| GSE201284 | 123 | 123 | 123 | TPM (RSEM, hg19) |
| GSE183019 | 84 | 84 | 84 | TPM (RSEM, hg19) |
| GSE237995 | 63 | 63 | 58 | conteos (HTSeq, GENCODE v25) |

Las muestras de sangre quedan fuera. Un paciente de GSE201284 tiene dos muestras benignas:
entra la de menor GSM. Los conteos se pasan a TPM con la longitud de la unión de exones de
GENCODE v25. Los genes renombrados se resuelven con HGNC; un gen ausente queda en `NaN` y su
par no cuenta. Cada estudio se analiza por separado: nunca se mezclan sus muestras.

## Congelado

Fórmula, umbral, pseudoconteo, los 50 pares SNT y los 50 pares de
`pair_discovery_summary.json`. Aquí no se elige nada.

## Cálculo

Cinco grupos **por paciente** (semilla 20261218): la referencia sale del tejido sin tumor de
los otros cuatro grupos y se puntúan el tumor y el tejido sin tumor del grupo restante. Así
ningún paciente aparece en la referencia con la que se le mide. Es un cambio frente a la
validación anterior, donde cada paciente entraba a un solo grupo; aquí casi todos tienen ambas
muestras y así se usan todas. Bootstrap por paciente (2,000), con sus dos muestras juntas.

## Preguntas

| | Pregunta | Criterio |
|---|---|---|
| S1 | ¿Contar pares desviados separa tumor de tejido sin tumor? | AUC por estudio, IC 95 % y Holm en 3, para SNT y para los 50 nuevos |
| S2 | ¿Los 50 nuevos superan a los SNT? | Diferencia de AUC media, bootstrap |
| S3 | ¿Importa la conexión? | 50 nuevos contra 1,000 listas elegidas en TCGA con la red revuelta |
| S4 | ¿Importa la conexión en los SNT? | Contra 1,000 reconexiones de sus genes |
| S5 | ¿Sirve sin recalibrar? | Referencia y corte de próstata de TCGA sin ajuste: % de tumores y de tejido sin tumor marcados |

Holm entre S2, S3 y S4. S5 es descriptiva. Todo lo demás es secundario: AUC de |Z| de PLK1,
TOP2A y MKI67 por separado; acoplamiento de los SNT a dos colas; y S1 en GSE201284 sin los
pacientes cuyo tejido benigno declara más de 5 % de tumor.

## Lectura fijada de antemano (S1, pares SNT, media de los tres)

- **≤ 0.80:** próstata es un punto débil real del método y así se reporta.
- **> 0.85** y límite inferior del IC > 0.80 en al menos dos estudios: la debilidad de TCGA
  era de aquellos datos.
- Cualquier otro caso: no se puede decidir.

## Límites

El tejido sin tumor es adyacente y del mismo paciente, no de gente sana. GSE201284 y
GSE183019 parecen del mismo grupo y proceso; no coincide ningún paciente por PSA, edad y
estadio, pero no hay forma de comprobarlo del todo. Los pares nuevos se eligieron en TCGA
con próstata incluida.

## Desviaciones

1. **Antes de calcular puntajes**, al revisar la calidad sin separar tumor de tejido sin
   tumor: GSE183019 tiene muestras degradadas (hasta 8,192 genes detectados contra una mediana
   de 19,678). El análisis principal las conserva. Se agrega un secundario: S1 por estudio sin
   las muestras que detecten menos de 90 % de la mediana de genes codificantes de su estudio.
