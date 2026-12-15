# Auditoría de validez — ¿aguanta una revisión por pares?

**Fecha:** 2026-12-15 · **Datos:** TCGA abierto (NIH GDC, STAR-Counts, `tpm_unstranded`)
**Reproducir:** `python run_validity_audit.py` · IDs en `file_ids.json` (semilla 20261215) ·
resultados en `validity_summary.json`

Muestras: 40 sanas del baseline, 73 sanas **no usadas** en él, 100 tumores de mama y
30 de cada uno: LUAD, COAD, GBM, KIRC, SKCM (metastásico), PAAD.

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
