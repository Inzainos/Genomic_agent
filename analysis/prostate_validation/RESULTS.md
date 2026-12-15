# Resultados — Próstata en tres estudios de GEO

**Fecha:** 2026-12-15 · 270 pacientes, 270 tumores y 265 muestras sin tumor · método en
[`PROTOCOL.md`](PROTOCOL.md) · cifras en `prostate_summary.json`

## Veredicto

**Próstata es un punto débil real del método.** La regla escrita era AUC medio ≤ 0.80 con los
50 pares SNT; salió **0.655** (IC 95 % 0.614 a 0.696). En TCGA había sido 0.747.

| | Pregunta | Resultado |
|---|---|---|
| S1 | ¿Separa tumor de tejido sin tumor? | Más que el azar en los tres, pero mal: 0.655 con SNT, 0.708 con los 50 nuevos |
| S2 | ¿Los 50 nuevos superan a los SNT? | **Sí:** +0.052 (IC 95 % 0.015 a 0.085), Holm p=0.0075 |
| S3 | ¿Importa la conexión? | **No:** 0.7075 contra 0.7088 revuelta, p=0.50 |
| S4 | ¿Importa en los 50 SNT? | **No:** 0.655 contra 0.662, p=0.71 |
| S5 | ¿Sirve con la referencia de TCGA? | **No:** con los SNT marca de 96.7 % a 100 % del tejido sin tumor |

## Por estudio

| Estudio | Pares | AUC (IC 95 %) | Tumor mín / media / máx | Sin tumor mín / media / máx | Detectados* |
|---|---|---|---|---|---|
| GSE201284 | SNT | 0.737 (0.675–0.795) | 0 / 4.5 / 36 | 0 / 1.1 / 18 | 18.7 % |
| | nuevos | 0.802 (0.743–0.854) | 0 / 6.9 / 31 | 0 / 1.1 / 33 | 40.7 % |
| GSE183019 | SNT | 0.560 (0.496–0.626) | 0 / 2.8 / 27 | 0 / 1.7 / 27 | 11.9 % |
| | nuevos | 0.582 (0.519–0.647) | 0 / 3.0 / 22 | 0 / 2.0 / 30 | 7.1 % |
| GSE237995 | SNT | 0.669 (0.585–0.752) | 0 / 2.7 / 32 | 0 / 1.1 / 9 | 9.5 % |
| | nuevos | 0.738 (0.647–0.823) | 0 / 5.1 / 44 | 0 / 1.3 / 14 | 19.0 % |

\* Corte que deja a lo más 5 % del tejido sin tumor por encima, fijado con esas mismas
muestras: es optimista.

## ¿Son malos los datos o es el método?

Control **posterior a los resultados** (`marker_check.py`): AMACR y HPN, dos genes que ya se
sabe que suben en el cáncer de próstata.

| Estudio | 50 SNT | 50 nuevos | Solo AMACR | Solo HPN |
|---|---|---|---|---|
| GSE201284 | 0.737 | 0.802 | 0.916 | 0.888 |
| GSE183019 | 0.560 | 0.582 | 0.816 | 0.784 |
| GSE237995 | 0.669 | 0.738 | 0.857 | 0.834 |

La señal está en los datos y las etiquetas son correctas: el método no la recoge. La
comparación no es pareja, porque AMACR y HPN son genes propios de este cáncer y los pares
pretenden ser generales, pero fija cuánto se podía haber visto.

## Secundarios

- **Genes de división celular** (|Z| de un gen): de 0.569 a 0.770. TOP2A supera a los 50 SNT
  en los tres estudios.
- **Sin muestras degradadas** (18 de GSE183019): 0.522 con SNT y 0.530 con los nuevos. No
  mejora; lo poco que separaba ese estudio venía en parte de esas muestras.
- **Sin tejido benigno con más de 5 % de tumor** (7 pacientes de GSE201284): 0.729 y 0.806.
- **Acoplamiento de los SNT:** no baja en el tumor (−0.003 contra 0.037 en sus reconexiones,
  p=0.002 a dos colas). Tercera fuente que va en contra de "el hub pierde el control".

## La conexión en tres fuentes

| Fuente | Real | Revuelta | p |
|---|---|---|---|
| TCGA, 12 cánceres | 0.9685 | 0.9684 | 0.51 |
| CPTAC-3 y REBC-THYR, 9 cánceres | 0.9593 | 0.9515 | 0.021 |
| GEO, próstata | 0.7075 | 0.7088 | 0.50 |

La señal débil de la segunda no se repite aquí. Esto es un solo tejido y con poca señal, así
que no la descarta en los demás, pero tampoco la apoya.

## Verificación

El AUC de los SNT se recalculó con un programa aparte que lee los archivos originales y usa
otros diez repartos de pacientes: 0.727, 0.550 y 0.685 de media, contra 0.737, 0.560 y 0.669.

## Límites

El tejido sin tumor es adyacente y del mismo paciente. GSE201284 y GSE183019 parecen del mismo
grupo. En GSE183019 el intervalo de los SNT incluye 0.5: ese estudio, por sí solo, no
demuestra separación.
