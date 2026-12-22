# Resultados — Los pares de TP53, con y sin mutación

**Fecha:** 2026-12-16 · reglas en [PROTOCOL.md](PROTOCOL.md), fijadas antes de correr · por cáncer en
[`tp53_status.csv`](tp53_status.csv) · resumen en `tp53_status_summary.json`

## Conclusión

**Separar por mutación no rescata los 9 pares.** La conexión sí baja cuando TP53 está mutado, pero baja casi
igual con genes al azar, y ningún par cumple la regla en los dos grupos de pacientes. Lo que sí cambia con la
mutación es la cantidad de los satélites: 6 de 9 bajan en ambos grupos.

Por la regla fijada, el ARN de TP53 no sirve como hub, ni separando por mutación. El motor no cambia.

## Casos

| Grupo | Cánceres | Sin mutación | Con mutación |
|---|---|---|---|
| Descubrimiento (TCGA) | 9 | 938 | 797 |
| Confirmación (CPTAC-3) | 4 | 199 | 163 |

Con menos de 15 tumores en algún grupo quedaron fuera KIRC, THCA y KIRP de TCGA, y pulmón escamoso, riñón, cabeza y
cuello y melanoma de CPTAC-3. Tiroides de REBC no tiene mutaciones abiertas. Un tumor sin ese dato no se contó
como "sin mutación".

## M1 — ¿La conexión se pierde más que al azar? No

D = conexión sin mutación − conexión con mutación, promedio de los 9 pares. Azar: 1,000 listas de 9 genes.

| Grupo | D de los 9 pares | Azar: media / mínimo / máximo | p |
|---|---|---|---|
| Descubrimiento | 0.091 | 0.075 / −0.011 / 0.153 | 0.28 |
| Confirmación | 0.114 | 0.108 / −0.009 / 0.241 | 0.43 |

## M2 y M3 — Por par

ρ: media / mínimo / máximo de los 13 cánceres. M2: la conexión se pierde con la mutación. M3: el satélite baja con
la mutación.

| Par | ρ sin mutación | ρ con mutación | q descubrimiento | p confirmación | M2 | M3 |
|---|---|---|---|---|---|---|
| TP53→MDM2 | 0.37 / 0.14 / 0.68 | 0.21 / −0.12 / 0.45 | 0.0008 | 0.067 | no | sí |
| TP53→PUMA | 0.35 / −0.05 / 0.59 | 0.21 / 0.00 / 0.39 | 0.067 | 0.026 | no | sí |
| TP53→DDB2 | 0.37 / 0.11 / 0.78 | 0.27 / 0.07 / 0.59 | 0.067 | 0.076 | no | sí |
| TP53→TIGAR | 0.30 / 0.02 / 0.69 | 0.16 / −0.20 / 0.41 | 0.084 | 0.019 | no | no |
| TP53→GADD45A | 0.14 / −0.34 / 0.41 | 0.10 / −0.13 / 0.45 | 0.084 | 0.722 | no | sí |
| TP53→SESN1 | 0.18 / −0.11 / 0.41 | 0.07 / −0.24 / 0.40 | 0.115 | 0.077 | no | sí |
| TP53→BAX | 0.35 / −0.03 / 0.56 | 0.31 / 0.03 / 0.57 | 0.115 | 0.407 | no | no |
| TP53→PPARGC1A | −0.04 / −0.26 / 0.27 | −0.03 / −0.29 / 0.28 | 0.514 | 0.756 | no | no |
| TP53→CDKN1A | 0.12 / −0.16 / 0.41 | 0.13 / −0.13 / 0.44 | 0.652 | 0.520 | no | sí |

- **MDM2 es el más cercano.** Pasa con claridad en descubrimiento y se queda corto en confirmación, que tiene
  pocos casos. No está demostrado ni descartado.
- **CDKN1A (p21) no muestra lo publicado** en [119 tumores](https://doi.org/10.1002/path.1838): su ARN baja mucho con la
  mutación, pero no sigue al de TP53 en ningún grupo.

## Solo mutaciones de un cambio (descriptivo, no decide)

| Grupo | Cánceres | D de los 9 pares | Azar: media / mínimo / máximo | p |
|---|---|---|---|---|
| Descubrimiento | 8 | 0.112 | 0.015 / −0.077 / 0.114 | 0.002 |
| Confirmación | 4 | 0.087 | 0.046 / −0.119 / 0.228 | 0.19 |

En descubrimiento sí supera al azar; en confirmación no. Es una pista para un estudio nuevo con más casos, no un
resultado.

## Qué sigue de aquí

Los satélites delatan la mutación mejor que el ARN del propio TP53. Eso apunta a medir al hub por sus satélites, como
hace [VIPER](https://doi.org/10.1038/ng.3593), y no por su ARN. Aquí no se probó.

## Límites

La confirmación es chica: 23 a 72 tumores por grupo y cáncer. El subtipo del tumor y la pureza pueden explicar parte
de M3. La mutación se asigna por paciente, no por pieza de tumor. No mide diagnóstico.
