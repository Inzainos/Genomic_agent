# Resultados — Enfermedad inflamatoria intestinal y banco de tejido sano

**Fecha:** 2026-12-15 · 9 grupos de 7 estudios, 1,612 biopsias · método en
[`PROTOCOL.md`](PROTOCOL.md) · cifras en `ibd_summary.json` y `link_check.json`

## Veredicto

1. **Señal parcial** en una enfermedad que no es cáncer: AUC medio **0.700** con los 50 SNT
   (IC 95 % 0.671 a 0.727), significativo en 7 de 9 grupos. La regla pedía 0.80 para "detecta".
2. **El banco de varios laboratorios, así armado, no resuelve el problema.** La regla escrita da
   "mejora pero no basta", y esa etiqueta es generosa: bajan los sanos marcados, pero baja igual
   la detección de enfermos. El banco se vuelve más tolerante, no más certero.

## Parte I

| | Pregunta | Resultado |
|---|---|---|
| I1 | ¿Separa enfermo de control? | Parcial: 0.700 con SNT, 0.733 con los 50 elegidos en cáncer |
| I2 | ¿Los elegidos en cáncer superan a los SNT? | Sí: +0.034 (IC 95 % 0.010 a 0.057), Holm p=0.014 |
| I3 | ¿Importa la conexión en ellos? | No: 0.733 contra 0.751 revuelta, p=0.92 |
| I4 | ¿Importa en los SNT? | Sí en la prueba fijada: 0.700 contra 0.669, Holm p=0.009. Ver abajo |

| Grupo | SNT | Nuevos | Solo S100A8 | Pares desviados SNT, enfermos mín / media / máx | Controles |
|---|---|---|---|---|---|
| GSE109142 recto | 0.979 | 0.967 | 0.996 | 0.6 / 9.0 / 24.8 | 0 / 1.0 / 4 |
| GSE193677 recto | 0.850 | 0.900 | 0.859 | 0 / 4.9 / 20.6 | 0 / 0.8 / 11 |
| GSE117993 recto | 0.772 | 0.849 | 0.965 | 0 / 2.6 / 18.2 | 0 / 1.1 / 26 |
| GSE111889 recto | 0.758 | 0.880 | 0.902 | 0 / 5.6 / 14.6 | 0 / 2.5 / 16 |
| GSE165512 colon | 0.460 | 0.415 | 0.621 | 0 / 0.9 / 11.0 | 0 / 1.6 / 25 |
| GSE193677 íleon | 0.732 | 0.743 | 0.798 | 0 / 2.5 / 19.4 | 0 / 0.8 / 8 |
| GSE101794 íleon | 0.649 | 0.722 | 0.887 | 0 / 2.5 / 21.0 | 0 / 1.2 / 10 |
| GSE111889 íleon | 0.627 | 0.639 | 0.848 | 0 / 2.5 / 10.8 | 0 / 2.5 / 27 |
| GSE137344 íleon | 0.471 | 0.483 | 0.594 | 0 / 1.5 / 13.2 | 0 / 1.9 / 13 |

Recto y colon promedian 0.764; íleon, 0.620. Un solo gen conocido, S100A8, promedia 0.830 y
supera a los SNT en los nueve. En los dos grupos que fallan ese gen también separa poco.

**Tejido no inflamado de enfermos** (GSE193677, SNT): 0.633 en recto y 0.594 en íleon. Lo que
más se detecta es la inflamación. **Sin muestras degradadas:** 0.697 y 0.749 de media; no cambia
la lectura. **División celular:** PLK1 0.536, TOP2A 0.498, MKI67 0.557; aquí no es eso.

### La conexión SNT (I4)

Es la primera fuente en que aparece; en TCGA, CPTAC y próstata dio p=0.83, 0.71 y 0.71. No
depende de un estudio: quitando cualquiera, p ≤ 0.013. En un análisis **posterior a los
resultados**, el par que más pesa es VHL→HIF1A: sin él la ventaja baja de 0.031 a 0.022 (0.666
contra 0.644, p=0.024, sin corregir). No depende solo de ese par, pero se debilita. Es una señal
pequeña, en una sola enfermedad, que hay que repetir en otra antes de afirmarla.

## Parte B — Banco

Media entre laboratorios, 50 SNT, de un laboratorio en el banco a todos los disponibles:

| Tejido | Versión | Sanos marcados | Peor laboratorio | Enfermos detectados | Con referencia propia |
|---|---|---|---|---|---|
| Recto o colon | B1 | 75.2 → 20.5 % | 97.1 % | 74.5 → 20.5 % | 29.8 % |
| | B2 | 31.1 → 15.8 % | 77.1 % | 50.3 → 17.9 % | 29.8 % |
| Íleon | B1 | 78.9 → 50.0 % | 100 % | 81.9 → 49.4 % | 7.1 % |
| | B2 | 25.6 → 12.8 % | 48.4 % | 28.1 → 13.9 % | 7.1 % |
| Próstata | B1 | 78.9 → 24.6 % | 67.3 % | 81.2 → 34.8 % | 16.6 % |
| | B2 | 15.5 → 7.9 % | 28.8 % | 28.5 → 14.0 % | 16.6 % |

Con el banco completo el AUC queda entre 0.53 y 0.59, contra 0.61 a 0.76 con la referencia
propia. Los 50 nuevos se comportan igual. Las diferencias entre laboratorios son mayores que las
de la enfermedad, y sumarlas a la varianza ensancha lo "normal". Esto prueba hasta cuatro
laboratorios de referencia y esta forma de combinarlos; no descarta otra que corrija antes cada
laboratorio.

## Verificación

Un programa aparte, que lee los archivos originales, dio AUC a no más de 0.025 en cuatro grupos
y cifras idénticas en cuatro casos del banco de un laboratorio.

## Límites

Los del protocolo. Además, con corte de 5 % la detección es baja aun con referencia propia.
