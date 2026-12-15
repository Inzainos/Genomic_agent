# Protocolo — Enfermedad inflamatoria intestinal y banco de tejido sano

**Fijado:** 2026-12-15, antes de descargar ninguna matriz. Solo se han visto etiquetas,
conteos de muestras y tamaños de archivo. Todo cambio se anota en "Desviaciones".

## Por qué

1. El objetivo del proyecto es detectar enfermedades en general y solo se ha probado cáncer.
2. Con la referencia de un solo laboratorio el método no sirve en otro. Se prueba si un banco
   de tejido sano de **varios** laboratorios lo resuelve.

## Datos

Biopsias con RNA-seq de GEO. Los controles son personas sin enfermedad inflamatoria
intestinal, no tejido vecino. Una sola región por estudio y pregunta.

| Tejido | Estudio | Enfermos | Controles |
|---|---|---|---|
| Recto o colon, colitis ulcerosa | GSE193677, recto inflamado | 144 | 225 |
| | GSE109142, recto | 206 | 20 |
| | GSE117993, recto | 43 | 55 |
| | GSE111889, recto | 27 | 23 |
| | GSE165512, colon | 40 | 35 |
| Íleon, enfermedad de Crohn | GSE193677, íleon inflamado | 162 | 121 |
| | GSE101794, íleon | 254 | 50 |
| | GSE137344, íleon | 112 | 37 |
| | GSE111889, íleon | 44 | 21 |

**Excluidos por repetir pacientes:** GSE57945, GSE62207 y GSE93624 coinciden con GSE101794 en
edad y sexo en 215 a 265 pacientes: son la misma cohorte (RISK). **Por pocos controles o por
mezclar regiones:** GSE83687, GSE166925 y el íleon de GSE165512.

Los conteos se pasan a TPM con la unión de exones de GENCODE v25. Un gen ausente queda en
`NaN` y su par no cuenta; se informa cuántos pares se miden en cada estudio.

## Congelado

Fórmula, umbral, pseudoconteo, los 50 pares SNT y los 50 pares elegidos en cáncer
(`pair_discovery_summary.json`). Aquí no se elige nada.

## Parte I — ¿Detecta una enfermedad que no es cáncer?

Cada estudio contra sus propios controles, validación cruzada de 5 (semilla 20261219).

| | Pregunta | Criterio |
|---|---|---|
| I1 | ¿Separa enfermo de control? | AUC por estudio, IC 95 % por bootstrap, Holm en 9 |
| I2 | ¿Los 50 elegidos en cáncer superan a los SNT? | Diferencia de AUC media, bootstrap, dos colas |
| I3 | ¿Importa la conexión? | 50 elegidos contra 1,000 listas de redes revueltas |
| I4 | ¿Importa en los SNT? | Contra 1,000 reconexiones |

Holm entre I2, I3 e I4. **Lectura fijada (I1, SNT, media de los 9):** ≥ 0.80 y al menos 7
estudios significativos, detecta; 0.65 a 0.80, señal parcial; < 0.65, no detecta.

Secundarios: tejido **no** inflamado de enfermos en GSE193677; |Z| de PLK1, TOP2A y MKI67; y
S100A8, gen conocido de esta enfermedad, como control de que los datos traen señal.

## Parte B — ¿Sirve un banco de tejido sano de varios laboratorios?

Tres tejidos: recto o colon (5 laboratorios), íleon (4) y próstata (4: TCGA y los tres de
`prostate_validation/`). En cada uno se deja fuera un laboratorio y la referencia se arma con
k de los demás, para k = 1 hasta todos, con todas las combinaciones.

Cada laboratorio pesa igual: media de las medias, y varianza = varianza interna media más
varianza entre laboratorios. El corte deja a lo más 5 % de los sanos **del banco** por encima,
sin ver al laboratorio evaluado. Dos versiones:

- **B1, sin ajuste:** el banco tal cual.
- **B2, con 10 sanos locales:** el banco aporta la dispersión y 10 sanos del laboratorio nuevo
  solo corrigen la media. Esos 10 no se evalúan; se repite con 50 sorteos.

Se mide el % de sanos marcados por error y el % de enfermos detectados en el laboratorio
dejado fuera, por k. **Lectura fijada**, con todos los laboratorios y por versión:

- **Funciona:** sanos marcados ≤ 10 % de media y ≤ 20 % en el peor laboratorio, y detecta al
  menos 80 % de lo que se detecta con la referencia propia.
- **Mejora pero no basta:** los sanos marcados bajan al crecer k sin cumplir lo anterior.
- **No ayuda:** no bajan.

## Límites

GSE117993 y GSE101794 vienen de la misma cohorte, en regiones distintas. GSE193677 y GSE111889
no publican en GEO el paciente de cada biopsia: podría haber más de una por persona en la
misma región. Varias cohortes son pediátricas y GSE193677 es de adultos. La inflamación cambia
qué células hay en la biopsia, así que detectarla no prueba que cambie la regulación.

## Desviaciones

Ninguna.
