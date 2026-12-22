# Resultados — Actividad del hub medida por sus satélites

**Fecha:** 2026-12-17 · reglas en [PROTOCOL.md](PROTOCOL.md), fijadas antes de correr · por estudio en
[`hub_activity.csv`](hub_activity.csv) · resumen en `hub_activity_summary.json`

## Conclusión

**No distingue Crohn de colitis en otros laboratorios, y en pulmón no aporta nada nuevo.** Con los mismos
pacientes del estudio donde aprende, la medida funciona; al cambiar de laboratorio se cae. Además el control K1
no se cumplió, así que el resultado negativo se informa como **no concluyente** para la idea de fondo: no quedó
demostrado que esta forma de medir la actividad sirva.

El motor no cambia. Lo que sí deja esta prueba es dónde está el problema: en el cambio de laboratorio, no en la
pregunta.

## Control K1 — No se cumplió

La actividad de TP53 debía detectar su propia mutación con AUC medio de 0.65 o más, y mejor que su ARN.

| Medida | AUC: media / mínimo / máximo (13 grupos) |
|---|---|
| Actividad por satélites | 0.649 / 0.428 / 0.792 |
| ARN de TP53 | 0.615 / 0.439 / 0.805 |

Quedó justo debajo del corte. Mejora al ARN en promedio, pero falla en mama (0.428) y en cabeza y cuello (0.479).
Por la regla fijada, todo lo negativo que sigue queda como no concluyente.

## T1 - Pulmón: adenocarcinoma o escamoso

| | AUC |
|---|---|
| Donde aprende (TCGA, 200 y 200) | 0.969 |
| **En otros pacientes (CPTAC-3, 100 y 51)** | **0.985** (IC 95 % 0.963–0.999) |

**A1: distingue.** Pero:

| Comparación | AUC | Diferencia con la actividad (IC 95 %) |
|---|---|---|
| Redes revueltas, media / mínimo / máximo | 0.967 / 0.875 / 0.994 | p = 0.085, Holm 0.170 |
| Los 50 pares elegidos | 0.975 | +0.011 (−0.010 a 0.033) |
| Los 50 pares SNT | 0.965 | +0.021 (−0.001 a 0.047) |
| ARN de los 28 hubs | 0.951 | +0.035 (0.010 a 0.065) |
| Un solo gen (KRT5) | 0.974 | +0.011 (−0.014 a 0.038) |

- **A2 no concluyente:** las redes revueltas ya dan 0.967, como se previó en el protocolo. No queda espacio para
  ver si la conexión importa.
- **A3 no se cumple:** solo le gana al ARN de los hubs. Un solo gen hace lo mismo. Estos dos cánceres son tan
  distintos que la prueba no separa métodos.

## T2 - Recto o colon: Crohn o colitis ulcerosa

| | AUC |
|---|---|
| Donde aprende (GSE193677, 116 y 144) | 0.791 |
| **En otros pacientes (media de 3 estudios)** | **0.597** (IC 95 % 0.519–0.673) |

| Estudio de confirmación | Casos | Actividad | Un gen (S100A8) | ARN de los hubs |
|---|---|---|---|---|
| GSE117993 (niños) | 32 y 43 | 0.575 | 0.713 | 0.549 |
| GSE111889 | 43 y 25 | 0.666 | 0.694 | 0.673 |
| GSE165512 | 40 y 40 | 0.551 | 0.481 | 0.696 |

| Comparación | AUC | Diferencia con la actividad (IC 95 %) |
|---|---|---|
| Redes revueltas, media / mínimo / máximo | 0.626 / 0.466 / 0.733 | p = 0.785, Holm 0.785 |
| Los 50 pares elegidos | 0.588 | +0.009 (−0.055 a 0.073) |
| Los 50 pares SNT | 0.611 | −0.013 (−0.080 a 0.052) |
| ARN de 26 hubs | 0.639 | −0.042 (−0.107 a 0.021) |
| Un solo gen (S100A8) | 0.629 | −0.032 (−0.127 a 0.063) |

- **A1: no distingue.** Pasa de 0.791 a 0.597 al cambiar de laboratorio.
- **A2: no.** Las redes revueltas quedan por encima de la red real.
- **A3: no.** Ningún método le gana a otro con claridad, y el gen de inflamación está por encima de la actividad.

## Descriptivo (pistas, no conclusiones)

| Variante | T1 | T2 |
|---|---|---|
| 81 hubs con 10 satélites o más | 0.989 | 0.667 |
| Satélites cambiados por genes de expresión parecida: media / mínimo / máximo | 0.965 / 0.834 / 0.997 | 0.625 / 0.441 / 0.734 |

**Dentro de un mismo estudio, con validación cruzada y sin cambiar de laboratorio**, la misma medida sí separa dos
enfermedades del mismo tejido:

| Par de enfermedades | Casos | AUC |
|---|---|---|
| Riñón: claro o papilar (TCGA) | 200 y 200 | 0.988 |
| Articulación: artritis reumatoide o artrosis | 150 y 18 | 0.959 |
| Piel: psoriasis o dermatitis atópica | 27 y 20 | 0.948 |
| Pulmón: fibrosis o neumonitis | 103 y 82 | 0.879 |
| Corazón: dilatada o hipertrófica | 161 y 28 | 0.670 |

El Crohn de íleon contra la colitis, en GSE117993, da 0.711: más que el de colon (0.575), aunque ahí el tejido ya
no es el mismo y puede delatar la respuesta.

**Cómo se lee esto:** el límite no es la pregunta sino el laboratorio. Dentro de un estudio hay señal de sobra; al
cruzar a otro, se pierde. Es el mismo problema que ya documentamos con las referencias por laboratorio.

## Verificación

- Los AUC de confirmación se repitieron con la U de Mann-Whitney de scipy: 0.575, 0.666 y 0.551, iguales.
- La actividad de un hub se recalculó paciente por paciente, sin matrices: igual.
- Con las etiquetas revueltas al entrenar, el AUC de confirmación en T2 cae a 0.484 de media (0.329 a 0.629): el
  resultado no viene de una fuga.

## Límites

Los de PROTOCOL.md siguen en pie. Además: con K1 fallado no se puede separar "la idea no sirve" de "esta forma de
medirla no sirve". TRRUST no distingue tejidos y en intestino podría faltar la red correcta.
