# Resultados — 12 cánceres, cada uno contra su tejido sano

**Fecha:** 2026-12-15 · 644 sanas, 1,200 tumores, un paciente por muestra · método en
[`PROTOCOL.md`](PROTOCOL.md) · cifras en `pan_cancer_summary.json` y `patient_scores.csv`

## Veredicto

| | Pregunta | Resultado |
|---|---|---|
| H1 | ¿Separa tumor de sano? | **Sí**, en 11 de 11 tejidos (Holm p=0.0055 en cada uno) |
| H2 | ¿Valen más los pares SNT que pares al azar? | **No se demuestra.** AUC medio 0.946 contra 0.939 al azar; el percentil 95 es 0.952; p=0.20 |
| H3 | ¿Más que un solo gen? | **Sí:** +0.094 contra PLK1, +0.108 TOP2A, +0.154 MKI67 |
| H4 | ¿Cuántos sanos marca? | 25 % a 44 % tienen al menos un par desviado |

Con H2 sin cumplirse, H3 **no** se puede atribuir a la estructura hub-satélite: 50 pares al
azar del mismo nivel de expresión dan casi lo mismo. Lo que se mide es una alteración
amplia de la expresión en el tumor.

## Por tejido

![Bandas por cáncer](bands.png)

| Tejido | AUC (IC 95 %) | Tumor mín / media / máx | Sano mín / media / máx | Tumores detectados* | Sanos con ≥ 1 par |
|---|---|---|---|---|---|
| UCEC | 0.999 (0.997–1.000) | 5 / 18.2 / 31.4 | 0 / 0.9 / 10 | 99 % | 34.3 % |
| KIRP | 0.998 (0.993–1.000) | 5.8 / 15.7 / 26.2 | 0 / 1.4 / 8 | 97 % | 37.5 % |
| LUAD | 0.995 (0.988–0.999) | 1.8 / 17 / 38.2 | 0 / 0.7 / 8 | 97 % | 28.8 % |
| BRCA | 0.994 (0.987–0.999) | 2.2 / 19.7 / 35.4 | 0 / 1.1 / 19 | 96 % | 34.5 % |
| LUSC | 0.989 (0.971–0.999) | 0 / 17.9 / 35 | 0 / 0.9 / 8 | 93 % | 39.2 % |
| COAD | 0.986 (0.968–0.998) | 2.8 / 14.7 / 33.2 | 0 / 1.7 / 11 | 81 % | 41.5 % |
| KIRC | 0.985 (0.960–1.000) | 4.2 / 13.9 / 25.2 | 0 / 1.1 / 19 | 99 % | 37.5 % |
| LIHC | 0.974 (0.949–0.993) | 0.6 / 13.9 / 29.8 | 0 / 1 / 10 | 78 % | 38 % |
| HNSC | 0.926 (0.865–0.974) | 0 / 9 / 24.8 | 0 / 1.4 / 13 | 27 % | 25 % |
| STAD | 0.913 (0.865–0.955) | 0.2 / 6.5 / 20.6 | 0 / 1 / 7 | 63 % | 44.4 % |
| THCA | 0.896 (0.830–0.949) | 0.4 / 6.8 / 23.2 | 0 / 1.6 / 21 | 4 % | 28.8 % |
| PRAD | 0.747 (0.672–0.817) | 0 / 4.5 / 19.8 | 0 / 1.2 / 11 | 18 % | 42.3 % |

\* Con el corte que deja a lo más 5 % de los sanos por encima. El corte se fija con los
mismos sanos, así que es optimista. En THCA y HNSC lo suben unos pocos sanos muy desviados.
BRCA ya se había visto antes del protocolo y no cuenta como confirmación.

## Exploratorio (pistas, no conclusiones)

- **E1, tipo de cáncer:** 79.8 % de aciertos entre 12 (azar 8.3 %). Cada tumor se puntúa contra el
  sano de su propio tejido, y eso puede delatar el órgano: hay que descartarlo antes de
  decir que los pares distinguen el cáncer.
- **E2:** ningún par se desvía en todos los tumores. Los más frecuentes en promedio:
  CDKN2A→CDK6 54 %, RB1→E2F1 46 %, CDKN2A→CDK4 45 %, BRCA1→RFC1 44 %.
- **E3:** con referencia de mama, del 91 % al 100 % de los sanos de otros tejidos sale con
  algún par desviado. La referencia debe ser del mismo tejido.
- **E4:** en estadio I detecta 98 % en UCEC y KIRC, 96 % en LUAD, 76 % en LIHC, 61 % en STAD
  y 4 % en THCA.
- **E5, qué mueve la banda del tumor:** cada etapa suma 0.63 pares (0.26 a 1.00). Edad, sexo
  y raza no muestran diferencia (IC cruza el cero). En sanos, los hombres tienen 0.64 pares
  menos (−1.24 a −0.08). Sin corrección por comparaciones múltiples.

## Verificación

El cálculo coincide con el motor de producción en 93 de 93 tumores de mama con la misma
referencia. Con números sin estructura, H2 no da ventaja falsa (p=0.67).

## Límites

Sano adyacente al tumor; solo TCGA; sin ajuste por pureza ni lote; el IC no incluye la
incertidumbre de la referencia. El estudio responde por cáncer, no por enfermedades en
general.
