# Resultados — ¿Importa la conexión hub-satélite?

**Fecha:** 2026-12-15 · 1,200 tumores no usados antes, 12 tejidos · método en
[`PROTOCOL.md`](PROTOCOL.md) · cifras en `pair_discovery_summary.json`

> **Después, fuera de TCGA,** la misma pregunta dio una señal débil (p=0.042). Ver
> [`external_validation/RESULTS.md`](../external_validation/RESULTS.md).

## Veredicto

**La conexión hub-satélite no aporta a la detección en estos datos.** Los mismos genes con
las conexiones revueltas separan tumor de sano igual de bien.

| | Comparación | AUC real | AUC de control | p | p Holm |
|---|---|---|---|---|---|
| **P1** | Conexiones reales / revueltas | 0.9685 | 0.9684 | 0.51 | 1.00 |
| P2 | Blancos reales / genes al azar | 0.9685 | 0.9661 | 0.26 | 0.79 |
| **P3** | Pares elegidos / 50 SNT | 0.9685 | 0.9481 | 0.0005 | **0.002** |
| P4 | 50 SNT / sus genes reconectados | 0.9481 | 0.9518 | 0.83 | 1.00 |

P3 es +0.020 (IC 95 % 0.012 a 0.029): elegir con datos mejora, pero revolver las
conexiones y volver a elegir da lo mismo. La mejora es de la selección, no de la teoría.

## Acoplamiento (secundario, sin corrección)

| Red | \|ρ\| en sano: real / revuelta | Pérdida en tumor: real / revuelta |
|---|---|---|
| TRRUST, 7,159 pares | **0.325 / 0.305** (p=0.001) | 0.071 / 0.072 (p=0.96) |
| 50 SNT | 0.413 / 0.401 (p=0.15) | 0.036 / 0.075 (p=1.00) |

Las conexiones publicadas sí se notan en tejido sano. Pero **no pierden más acoplamiento en
el tumor** que las revueltas. En los 50 SNT pierden menos que las 1,000 redes de control, lo
contrario de lo que predice la teoría; esa dirección no estaba en el protocolo, así que es
solo una observación.

## Por tejido (AUC)

| Tejido | 50 SNT | Pares elegidos |
|---|---|---|
| LUSC | 0.998 | 1.000 |
| UCEC | 0.996 | 1.000 |
| KIRP | 1.000 | 1.000 |
| LUAD | 0.991 | 0.999 |
| LIHC | 0.968 | 0.999 |
| COAD | 0.984 | 0.994 |
| BRCA | 0.983 | 0.988 |
| KIRC | 0.986 | 0.977 |
| THCA | 0.889 | 0.944 |
| STAD | 0.869 | 0.942 |
| HNSC | 0.901 | 0.935 |
| PRAD | 0.813 | 0.843 |

## Lo que sí se sostiene

- Contar pares desviados contra el sano del mismo tejido separa tumor de sano en 12 tejidos,
  ahora también en 1,200 tumores nuevos (50 SNT: AUC medio 0.948).
- Los 50 pares propuestos están en `final_pairs_to_validate`. No están en producción ni
  validados fuera de TCGA.

## Límites

Los AUC están cerca del máximo, lo que deja poco margen para ver diferencias chicas. Los
sanos son los mismos del estudio anterior. TRRUST no distingue tejido y la expresión de RNA
no mide la actividad de la proteína reguladora: esto descarta la ventaja en esta medición,
no toda forma posible de la teoría.
