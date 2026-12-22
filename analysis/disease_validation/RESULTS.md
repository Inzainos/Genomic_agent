# Resultados — Enfermedades nuevas, páncreas y banco con datos uniformes

**Fecha:** 2026-12-15 · método en [`PROTOCOL.md`](PROTOCOL.md) · cifras en `disease_summary.json`

## Veredicto

1. **La conexión SNT no se repite.** En 9 grupos de enfermedades nuevas da 0.772 contra 0.773
   revuelta (p=0.58; Holm 0.81). Según la lectura fijada, lo de intestino queda como un hallazgo
   aislado.
2. **Señal parcial en enfermedades que no son cáncer:** AUC medio **0.772** con los 50 SNT (IC
   95 % 0.745 a 0.798), por encima del azar en 9 de 9 grupos. No llega al 0.80 fijado.
3. **Páncreas es un punto débil confirmado:** 0.604 con los SNT y 0.699 con los nuevos.
4. **El banco no fallaba por el procesamiento.** Con datos reprocesados por igual no mejora.

## Parte D — Enfermedades

| Grupo (enfermos/controles) | SNT (IC 95 %) | Nuevos | Gen conocido | Pares desviados SNT, enfermos mín / media / máx | Controles |
|---|---|---|---|---|---|
| Psoriasis, GSE121212 (27/37) | 0.999 (0.994–1) | 1.000 | 0.977 | 5.2 / 18.8 / 26.4 | 0 / 1.0 / 7 |
| Dermatitis atópica (20/37) | 0.992 (0.974–1) | 0.987 | 0.972 | 2.8 / 13.6 / 25.4 | 0 / 1.0 / 7 |
| Psoriasis, GSE54456 (90/81) | 0.990 (0.978–0.999) | 0.999 | 1.000 | 1.2 / 10.1 / 33.2 | 0 / 0.8 / 8 |
| Neumonitis por hipersensibilidad (82/103) | 0.701 (0.629–0.770) | 0.832 | 0.540 | 0 / 3.6 / 17.0 | 0 / 1.0 / 7 |
| Miocardiopatía hipertrófica (28/161) | 0.676 (0.573–0.772) | 0.724 | 0.791 | 0 / 2.2 / 9.4 | 0 / 1.0 / 17 |
| Artrosis (18/23) | 0.676 (0.531–0.813) | 0.659 | 0.726 | 0 / 3.2 / 11.0 | 0 / 1.6 / 9 |
| Miocardiopatía dilatada (161/161) | 0.667 (0.616–0.719) | 0.727 | 0.799 | 0 / 2.7 / 19.0 | 0 / 0.9 / 17 |
| Artritis reumatoide (150/23) | 0.658 (0.543–0.771) | 0.696 | 0.832 | 0 / 3.5 / 14.8 | 0 / 2.7 / 14 |
| Fibrosis pulmonar (103/103) | 0.588 (0.522–0.660) | 0.780 | 0.733 | 0 / 1.2 / 8.6 | 0 / 1.0 / 9 |

**La media la sostiene la piel.** Los tres grupos de piel dan 0.99; los otros seis promedian
0.661 con los SNT y 0.736 con los nuevos (cuenta posterior a los resultados).

| | Pregunta | Resultado |
|---|---|---|
| D2 | ¿Los elegidos en cáncer superan a los SNT? | Sí: 0.823, +0.051 (IC 95 % 0.028 a 0.074), Holm p=0.003 |
| D3 | ¿Importa la conexión en ellos? | No: 0.823 contra 0.818, p=0.41 |
| D4 | ¿Se repite la conexión SNT? | No: 0.772 contra 0.773, p=0.58 |
| D5 | D4 sin VHL→HIF1A | No: 0.768 contra 0.768, p=0.49 |

Los nuevos superan a los SNT en las cinco fuentes probadas fuera de su selección: CPTAC,
próstata, intestino, estas enfermedades y páncreas. Donde se probó, las conexiones revueltas
logran lo mismo, salvo una ventaja débil en CPTAC: pesa más qué genes se miran que cómo se conectan.

## La conexión SNT en cinco fuentes

| Fuente | Real | Revuelta | p |
|---|---|---|---|
| TCGA | 0.948 | 0.952 | 0.83 |
| CPTAC y REBC | 0.923 | 0.925 | 0.71 |
| Próstata | 0.655 | 0.662 | 0.71 |
| Intestino | 0.700 | 0.669 | 0.003 |
| Enfermedades nuevas | 0.772 | 0.773 | 0.58 |

## Parte P — Páncreas

| Estudio (tumor/sin tumor) | SNT (IC 95 %) | Nuevos (IC 95 %) |
|---|---|---|
| GSE183795 (139/102) | 0.633 (0.571–0.691) | 0.705 (0.644–0.762) |
| GSE15471 (36/36) | 0.575 (0.474–0.676) | 0.694 (0.578–0.795) |
| GSE16515 (36/16), aparte | 0.766 (0.641–0.869) | 0.908 (0.824–0.968) |

En GSE183795 solo se miden 37 de los 50 SNT. Son microarreglos: parte de la debilidad puede ser
de la técnica, pero en CPTAC, con RNA-seq, páncreas también fue bajo con los SNT (0.676).

## Parte U — Banco con datos uniformes

Banco completo, 50 SNT:

| Tejido | Versión | Sanos marcados: autores → NCBI | Enfermos detectados | AUC |
|---|---|---|---|---|
| Recto o colon (4 laboratorios) | B1 | 26.3 → 37.9 % | 27.3 → 38.1 % | 0.559 → 0.458 |
| | B2 | 17.8 → 19.9 % | 20.8 → 22.3 % | 0.581 → 0.548 |
| Íleon (3) | B1 | 44.3 → 33.3 % | 55.8 → 33.9 % | 0.584 → 0.513 |
| | B2 | 23.8 → 26.6 % | 20.7 → 23.5 % | 0.508 → 0.479 |

La lectura pedía bajar a la mitad los sanos marcados sin perder AUC: no ocurre. Lo que separa a
los laboratorios viene de antes del cálculo: toma de muestra, pacientes o secuenciación.

## Verificación

Un programa aparte recalculó tres grupos desde los conteos, sin longitud de gen y con otros
repartos: psoriasis GSE54456 0.990 y 0.999 (igual), miocardiopatía dilatada 0.663 y 0.704 (0.667 y
0.727 aquí) y artritis reumatoide 0.714 y 0.744 (0.658 y 0.696 aquí). La artritis es la que más se
mueve, hasta 0.056: solo tiene 23 controles. Ninguna lectura cambia.

## Límites

Los del protocolo. Psoriasis y dermatitis cambian mucho la piel a simple vista: detectarlas con
0.99 no significa detección temprana.
