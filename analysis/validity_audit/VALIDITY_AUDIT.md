# Auditoría de validez — ¿aguanta una revisión por pares?

**Fecha:** 2026-12-15 · **Datos:** TCGA abierto (NIH GDC, STAR-Counts, `tpm_unstranded`)
**Reproducir:** `python run_validity_audit.py` · IDs en `file_ids.json` (semilla 20261215) ·
resultados en `validity_summary.json`

Muestras: 40 sanas del baseline, 73 sanas **no usadas** en él, 100 tumores de mama y
30 de cada uno: LUAD, COAD, GBM, KIRC, SKCM (metastásico), PAAD.

> Las secciones de abajo miden el motor de **razón cruda** (commit 9c9711a), el que motivó
> el cambio a log2.

## Motor log2 contra razón cruda (2026-12-15)

`python run_engine_comparison.py` → `engine_comparison.json`. 976 tumores de mama y 73 sanas
no usadas en el baseline. El motor anterior se reimplementó y coincide en **976/976**
pacientes con el registro original de `scale_976/`.

| | Razón cruda | Log2 + dirección |
|---|---|---|
| Sanas no vistas con alguna firma | 28/73 (38.4 %) | **16/73 (21.9 %)**, McNemar exacto p=0.0075 |
| Tumores con alguna firma | 99.3 % | 98.9 % |
| AUC, pares desviados (IC 95 %) | 0.992 (0.987–0.996) | 0.990 (0.984–0.995) |
| Tumores detectados con ≤ 5 % de sanas sobre el corte | 95.2 % | 94.7 % |

Pares desviados por muestra, motor log2:

| Mama | Mínimo | Q1 | Mediana | Media | Q3 | Máximo |
|---|---|---|---|---|---|---|
| Tumor | 0 | 16 | 19 | 18.9 | 23 | 38 |
| Sana | 0 | 0 | 0 | 1.2 | 1 | 11 |

- **Mejora los falsos positivos, no la separación.** La diferencia de AUC es −0.002
  (−0.006 a 0.001).
- **SNT supera a un solo gen:** +0.016 (0.004 a 0.028) contra PLK1 y +0.022 (0.008 a
  0.039) contra TOP2A. Son 50 pares contra un gen, y el panel incluye PLK1 y TOP2A: en 11
  cánceres no se demuestra ventaja sobre pares al azar (`analysis/pan_cancer/RESULTS.md`).
- **Las firmas siguen sin identificar el cáncer.** En 976 tumores de mama la más frecuente
  es la de pulmón (88 %). J de Youden: glioblastoma +0.20 → +0.59, renal +0.25 → +0.48,
  pulmón −0.05 → +0.06, páncreas −0.09 → −0.12, colorrectal +0.27 → +0.20 y melanoma
  +0.37 → +0.12. Mejoran tres y empeoran tres.
- **Fuera de mama, un positivo no indica tumor.** Con referencia de mama, 15/15 pulmones
  y 15/15 riñones **sanos** dieron alguna firma. Se estudia en `analysis/pan_cancer/`.
- El pseudoconteo no cambia la conclusión: AUC 0.990, 0.990 y 0.992 con 0.01, 0.1 y 1 TPM.
- Las 73 sanas ya se habían usado para explorar log2 antes de adoptarlo: la baja de falsos
  positivos debe confirmarse en otra cohorte.

## Lo que se sostiene

1. **El baseline es reproducible.** Los 50 pares empíricos se recalculan desde cero con
   diferencia máxima de 0.00005 (redondeo).
2. **El desajuste hub-satélite separa tumor de mama de mama sana.** Contando pares
   anómalos (L1+L2), contra muestras sanas no vistas:

| Puntaje | AUC | IC 95 % |
|---|---|---|
| SNT L1+L2 | **0.986** | 0.967–0.998 |
| SNT solo L1 | 0.966 | 0.941–0.987 |
| Un solo gen, PLK1 | 0.969 | 0.946–0.987 |
| Un solo gen, TOP2A | 0.956 | 0.927–0.981 |

Los intervalos se traslapan: **no** se demuestra que SNT supere a un marcador de
proliferación. Falta esa comparación con más muestras y una cohorte externa.

## Lo que hoy no se sostiene

1. **Las firmas no identifican la enfermedad.** El 100 % de los tumores no mamarios y el
   99 % de los mamarios dan positivo a alguna.

| Firma | Positivos en su cáncer | Positivos en otros | J de Youden |
|---|---|---|---|
| Melanoma | 93 % | 56 % | +0.37 |
| Colorrectal | 90 % | 63 % | +0.27 |
| Renal | 100 % | 75 % | +0.25 |
| Glioblastoma | 83 % | 64 % | +0.20 |
| Pulmón | 53 % | 58 % | −0.05 |
| Páncreas | 20 % | 29 % | −0.09 |

   Exigir la dirección esperada mejora glioblastoma (J +0.46), no el conjunto.
2. **38 % de las muestras sanas no vistas dan positivo a alguna enfermedad.**
3. **Z sobre la razón cruda no puede detectar caídas en 35 de 51 pares**: con
   media/σ ≤ 2.5, Z no baja de −2.5 ni con el satélite en 0. Por eso 5 de las 7 firmas
   `SATELLITE_CAPTURE` evaluables solo pueden "confirmarse" con el signo contrario.
4. **n = 2,746 son archivos de muestra, no pacientes.** Conteo en el GDC: 2,364 pacientes
   únicos; 218 archivos son tejido sano y entraron al "baseline de cohorte" del 5-Event Wall.
5. **Las 19 firmas `EMPIRICAL_5EVENT` no se derivan del muro.** No tienen baseline, y 7
   dicen `HUB_COLLAPSE` o `SATELLITE_CAPTURE` cuando el muro solo observó
   sobreexpresión. Los combos líderes son 2–9 muestras, sin modelo nulo ni corrección
   por comparaciones múltiples. El reporte dice 64 genes; el script usa 34.

## Límites de esta auditoría

- El baseline es de **mama**: en otros cánceres se mezcla efecto tumoral y de tejido. La
  única comparación limpia tumor-sano aquí es la de mama.
- El tejido "sano" es adyacente al tumor, de pacientes con cáncer.
- Muestras de 30 por cáncer: estimaciones gruesas. No hay cohorte externa a TCGA.
- No se ajustó por pureza tumoral, lote, edad ni subtipo.
