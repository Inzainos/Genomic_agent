# Resultados — ¿Con qué pares nos quedamos?

**Fecha:** 2026-12-16 · 8,040 muestras · método en [`PROTOCOL.md`](PROTOCOL.md) · cada par en
[`pair_review.csv`](pair_review.csv) · cifras por estudio en `pair_review_summary.json`

## Veredicto

1. **Tres pares cumplen las dos reglas fijadas:** EGFR→ERK2, BRCA1→FANCD2 y PPARGC1A→MFN2.
2. **La regla de "sigue en estudio" no sirve para escoger.** La cumplen 80 de 100 pares, pero con
  satélites al azar cambian en promedio 33 a 35 de cada 50. Casi cualquier par de genes cambia su
  correlación en el tumor.
3. **Ningún par supera por sí solo al azar** después de corregir por el número de pares (mejor q = 0.075).
4. Cambiar el satélite por un gen que responde a la vía **no ayudó**: 1 de 6 reemplazos cambió, menos
  que al azar.

| Decisión fijada | SNT | Elegida |
|---|---|---|
| Se queda | 2 | 1 |
| Sigue en estudio | 41 | 39 |
| Se ajusta | 3 | 0 |
| Sale | 4 | 10 |

## Contra satélites al azar (200 listas)

| | Reales | Azar mín / media / máx | p |
|---|---|---|---|
| SNT, pares que cambian | 42 | 23 / 34.7 / 43 | 0.025 |
| SNT, cambios confirmados | 73 | 38 / 59.1 / 84 | 0.080 |
| SNT, cambian distinto según la enfermedad | 14 | 5 / 13.2 / 21 | 0.42 |
| Elegida, pares que cambian | 40 | 22 / 32.6 / 43 | 0.035 |
| Elegida, cambios confirmados | 85 | 33 / 55.1 / 74 | 0.005 |
| Elegida, cambian distinto según la enfermedad | 18 | 6 / 11.8 / 20 | 0.020 |

Los valores p no están corregidos entre sí. La lista elegida se escogió con la mitad de estos tumores de
TCGA, así que parte de su ventaja puede venir de ahí.

## Pares principales

ρ en controles → enfermos; primero descubrimiento, luego confirmación en otros pacientes.

| Par | Ejemplo | Descubrimiento | Confirmación |
|---|---|---|---|
| PPARGC1A→MFN2 | Pulmón, adenocarcinoma | 0.68 → −0.08 | 0.63 → 0.07 |
| | Pulmón, escamoso | 0.64 → 0.06 | 0.42 → −0.04 |
| EGFR→ERK2 | Cabeza y cuello | 0.86 → 0.42 | 0.63 → 0.30 |
| | Colitis ulcerosa, al revés | 0.30 → 0.67 | 0.28 → 0.82 (GSE109142) |
| BRCA1→FANCD2 | Pulmón, adenocarcinoma | 0.44 → 0.75 | 0.29 → 0.87 |
| VHL→HIF1A | Cabeza y cuello | 0.51 → −0.17 | 0.49 → −0.14 |
| BRCA1→JAK2 | Pulmón, escamoso | 0.65 → 0.03 | 0.53 → −0.17 |
| EPAS1→MMP14 | Pulmón, escamoso | −0.21 → 0.23 | −0.55 → 0.26 |

## Propuesta de trabajo

Posterior a ver los resultados; es una recomendación, no una conclusión.

| Grupo | Pares | Por qué |
|---|---|---|
| **Quedarse (3)** | EGFR→ERK2, BRCA1→FANCD2, PPARGC1A→MFN2 | Cumplen K1 y K2 |
| **Seguir (3)** | BRCA1→JAK2, EPAS1→MMP14, VHL→HIF1A | Los dos primeros, q = 0.075 contra el azar. El tercero, p = 0.035 sin corregir, y en cabeza y cuello coincide con la literatura |
| **Ajustar con la mutación (9)** | Los de TP53 | En un estudio de 119 tumores la conexión aparece solo con TP53 sin mutar; otro, de 16, no la ve. **Ya se probó y no los rescata:** [resultados](../tp53_status/RESULTS.md) |
| **Ajustar con proteína activada (17)** | Los de EGFR, PIK3CA, KRAS, NRAS, BRAF y PTEN, menos EGFR→ERK2 | La relación publicada suele ser con la forma activada; el ARN no la ve |
| **Dejar de lado (68)** | Los demás | No se separan del azar en nuestros casos |

## Límites

- Estas 8,040 muestras ya se usaron para escoger. Medir con ellas qué tan bien distinguen los pares
  escogidos sería circular: hace falta otra fuente.
- La pureza del tumor y la mezcla de células cambian la correlación de casi cualquier par.
- Los controles de TCGA son tejido vecino al tumor.
- Nada de esto mide diagnóstico.

## Verificación

Un cálculo aparte, con `scipy` y desde los archivos originales, dio los mismos ρ en 3 pares y 2 estudios.
