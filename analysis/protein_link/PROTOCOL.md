# Protocolo — ¿La proteína del hub explica el ARN de sus satélites?

**Fijado:** 2026-12-16, antes de calcular ninguna correlación. Todo cambio se anota en
"Desviaciones".

**Por qué:** en los estudios anteriores la conexión hub→satélite no quedó demostrada, pero el
hub se midió por su ARN, y quien regula es la proteína. Aquí se mide la proteína del hub y el
ARN del satélite en el mismo paciente. Es un estudio aparte del primer artículo.

## Qué se vio antes de fijarlo

- De la proteína: qué genes y pacientes están medidos. Al revisar el formato se imprimieron dos
  valores de A1BG por cáncer. Nada más.
- Del ARN: 536 de los 1,443 archivos de descubrimiento y 108 de los 327 de confirmación ya se
  usaron en [`external_validation/`](../external_validation/RESULTS.md), con la razón
  satélite/hub en ARN. Su cruce con la proteína no se ha visto.

## Datos

CPTAC, acceso abierto. Proteína: tabla `log2_ratio` del Proteomic Data Commons, con huella
sha256. ARN: TPM del GDC (STAR). Pacientes y archivos quedan fijos en `cohorts.json`; la
cobertura, en `coverage.json`. Los dos los genera `prepare_cohorts.py`.

| Descubrimiento | Estudio PDC | Tumores con proteína y ARN | Con tumor y normal, ambos completos |
|---|---|---|---|
| Mama (BRCA) | PDC000120 | 121 | 0 |
| Colon (COAD) | PDC000116 | 96 | 0 |
| Ovario (OV) | PDC000110 | 82 | 0 |
| Riñón (CCRCC) | PDC000127 | 110 | 75 |
| Endometrio (UCEC) | PDC000125 | 100 | 14 |
| Pulmón, adenocarcinoma (LUAD) | PDC000153 | 110 | 101 |
| Cerebro (GBM) | PDC000204 | 99 | 0 |
| Cabeza y cuello (HNSCC) | PDC000221 | 110 | 49 |
| Pulmón, escamoso (LSCC) | PDC000234 | 108 | 95 |
| Páncreas (PDAC) | PDC000270 | 137 | 21 |

| Confirmación, otros pacientes | Estudio PDC | Tumores | Con tumor y normal |
|---|---|---|---|
| Pulmón, adenocarcinoma (LUAD) | PDC000489 | 114 | 109 |
| Cerebro (GBM) | PDC000446 | 96 | 1 |

**Excluido:** la confirmación de riñón (PDC000411), porque PDC no ofrece esa tabla.

Con varias alícuotas de proteína por paciente se usa la media; de ARN, el primer archivo en
orden. Un valor ausente queda en `NaN`: no se rellena.

## Red

TRRUST v2 humano, sha256 `9b909319…ec11bed`, sin autorregulación: 794 hubs y 8,403 conexiones.

- **Hub:** proteína medida en al menos la mitad de los tumores, en 5 cánceres o más. Quedan
  442 hubs y 5,613 conexiones.
- **Satélite:** gen codificante con TPM medio ≥ 1 en el promedio de los 10 cánceres. Este filtro
  reducirá las conexiones; se informa cuántas quedan.
- Un par se calcula en un cáncer solo con 30 pacientes o más con ambos datos.

## Medida

Para cada conexión y cáncer, **ρ parcial de Spearman** entre la proteína del hub y el ARN del
satélite (log2(TPM + 0.01)), entre pacientes. Se descuentan cuatro índices que podrían crear
correlación sin regulación, cada uno la media de los valores z de sus genes en ARN:

| Índice | Genes |
|---|---|
| Células inmunes | PTPRC, CD3E, LAPTM5 |
| Tejido de soporte | DCN, LUM, COL3A1 |
| Vasos | PECAM1, CDH5 |
| Proliferación | MKI67, TOP2A, BUB1 |

Las conexiones que incluyan alguno de esos genes se excluyen. Se promedia por cáncer y después
entre cánceres, todos con el mismo peso.

**Comparación:** 1,000 redes con los satélites revueltos entre hubs (`rewire`, semilla
20261222), con el mismo número de conexiones por gen y sin repetir ninguna conexión real. Cada
red revuelta se usa igual en todos los cánceres, porque la red real también se repite.
**Ventaja** = valor real menos media de las revueltas. p = (1 + revueltas que igualan o
superan) / 1,001, a una cola.

## Controles, antes de mirar las preguntas

| | Control | Si falla |
|---|---|---|
| K1 | Mediana de ρ entre proteína y ARN del mismo gen ≥ 0.20 en cada cáncer | Ese cáncer sale del estudio y se informa |
| K2 | ESR1 (proteína) → PGR, GREB1 y TFF1 (ARN) en mama: ρ parcial media ≥ 0.30 | Un resultado negativo se informa como **no concluyente** |

## Preguntas principales (Holm entre las tres)

| | Pregunta | Medida |
|---|---|---|
| Q1 | ¿La proteína del hub va con el ARN de sus satélites? | Media de \|ρ\| en tumor, real contra revueltas |
| Q2 | ¿Va en la dirección esperada? | Media de ρ en activaciones menos media de ρ en represiones, real contra revueltas. Solo conexiones con un signo único en TRRUST; se revuelve dentro de cada signo |
| Q3 | ¿Se pierde ese control en el tumor? | \|ρ\| en normal menos \|ρ\| en tumor, real contra revueltas, en los mismos pacientes. Solo con 40 pacientes pareados o más: CCRCC, HNSCC, LSCC y LUAD |

En Q3 el hub debe estar medido en la mitad de los pacientes pareados, en tumor y en normal.

**Confirmación.** Lo que se cumpla se repite igual en la confirmación: Q1 y Q2 en LUAD y GBM,
Q3 solo en LUAD. Se confirma con ventaja positiva y p < 0.05 en cada cohorte disponible.

## Lectura fijada de antemano

Con miles de conexiones, una ventaja mínima puede dar una p muy baja. Por eso se exige tamaño:
0.02 es la ventaja que el acoplamiento ARN-ARN tuvo en tejido sano en
[`pair_discovery/`](../pair_discovery/RESULTS.md) (0.325 contra 0.305).

| Resultado de Q1 | Se dirá |
|---|---|
| p de Holm < 0.05, ventaja ≥ 0.02, positiva en al menos 7 de cada 10 cánceres, y confirmada | La proteína del hub se asocia con sus satélites más que al azar |
| p de Holm < 0.05 sin cumplir lo demás | Hay una asociación pequeña o inestable; no sostiene la teoría |
| p de Holm ≥ 0.05, con K2 aprobado | No se encontró la conexión tampoco con proteína: evidencia en contra |

- Solo si se cumplen **Q1 y Q2** se hablará de regulación, y siempre como asociación.
- Solo si se cumple y confirma **Q3** se hablará de pérdida de control en el tumor.
- Q1 sin Q3 no apoya la idea central de la teoría: la conexión existiría, pero sin perderse.
- Nada de esto cambia lo que el primer artículo dice sobre detección.

## Secundarios, sin cambiar la lectura

| | Qué |
|---|---|
| S1 | Q1 en nuestras listas, contra sus propias reconexiones: SNT (40 de 50 pares con hub evaluable) y elegida (35 de 50). Holm entre las dos |
| S2 | Q1 con el ARN del hub en lugar de su proteína, mismos pacientes y conexiones. ARN contra ARN comparte ruido de medición, así que esta comparación favorece al ARN |
| S3 | Q1 sin descontar los índices; con el mismo peso por hub; sin pares del mismo cromosoma; y con la tabla `unshared_log2_ratio`, que separa proteínas parecidas |

Tablas con media, mínimo y máximo entre cánceres.

## Límites

- Correlación no es causa: ni un resultado positivo probaría que el hub controla al satélite.
- Cantidad no es actividad. En hubs de señalización de la lista SNT (KRAS, BRAF, PIK3CA, EGFR)
  la actividad depende de mutaciones y fosforilación; un negativo ahí dice poco.
- Las proteínas escasas faltan más: MYC, E2F1 y EPAS1 no llegan a 5 cánceres. El resultado vale
  para los hubs medibles, no para todos.
- TRRUST sale de literatura, con sesgo hacia genes de cáncer, y no distingue tejidos.
- El normal es tejido vecino al tumor. Solo hay cáncer: no dice nada de otras enfermedades.
- La proteína y el ARN pueden venir de fragmentos distintos del mismo tejido.

## Fuera de este estudio

La metilación de los satélites y la comparación entre enfermedades tendrán su propio protocolo.

## Desviaciones

Ninguna.
