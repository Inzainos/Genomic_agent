# Protocolo — ¿La conexión de TP53 depende de que no esté mutado?

**Fijado:** 2026-12-16, antes de calcular ninguna correlación por estado de mutación. Todo cambio se
anota en "Desviaciones".

**Por qué:** los 9 pares de TP53 no se sostienen cuando se juntan todos los tumores
([`pair_review/`](../pair_review/RESULTS.md)). En un estudio de [119 tumores](https://doi.org/10.1002/path.1838) TP53 se
correlaciona con MDM2 y CDKN1A solo si no está mutado. Juntar los dos grupos escondería la conexión.

**Ya visto:** la correlación de cada par en todos los tumores juntos, por estudio. Nunca por mutación.

## Datos

- ARN de los tumores de `pair_review/`: 2,400 de TCGA (descubrimiento) y los de CPTAC-3 (confirmación, otros
  pacientes). REBC (tiroides) no tiene mutaciones abiertas y queda fuera.
- Mutación de TP53: archivos abiertos del GDC (`status.json`). Mutado = al menos una mutación que cambia la
  proteína. Paciente sin archivo de mutaciones = vacío, no "sin mutación", y no entra.
- Entra cada cáncer con 15 tumores o más en cada grupo.

## Pares

TP53 → CDKN1A, MDM2, BAX, PUMA (BBC3), GADD45A, TIGAR, DDB2, SESN1 y PPARGC1A.

## Medida

ρ de Spearman entre hub y satélite en cada grupo, en escala z de Fisher con varianza 1.06/(n−3). D = z sin
mutación − z con mutación. Los cánceres se juntan con peso inverso a la varianza.

## Reglas

- **M1, la principal.** D promedio de los 9 pares y todos los cánceres, mayor que 0 y por encima del percentil
  95 de 1,000 listas de 9 satélites al azar del mismo decil de expresión. Tiene que cumplirse en descubrimiento
  y otra vez, por separado, en confirmación.
- **M2, por par.** D > 0 con FDR < 5 % entre los 9 en descubrimiento, y mismo signo con p < 0.05 de una cola
  en confirmación.
- **M3, control de calidad.** El satélite está más bajo en los tumores mutados. Es conocido para varios
  blancos de TP53; si no se ve, hay que dudar del dato de mutación. No prueba la teoría.

| Resultado | Lectura |
|---|---|
| M1 y algún par en M2 | La conexión depende de la mutación: los pares de TP53 se usan separados por ella |
| M1 sin M2, o M2 sin M1 | Señal parcial; no se cambia el motor |
| Ninguna | El ARN de TP53 no sirve como hub, ni separando por mutación |

Si M3 se cumple y M1 no, se dirá así: la mutación cambia a los satélites, pero no a través de la cantidad de
ARN del hub.

**Solo descriptivo, no decide:** lo mismo comparando sin mutación contra mutaciones de un solo cambio
(`missense_variant`), porque las que acortan la proteína bajan el ARN del hub y eso por sí solo mueve ρ.

## Límites

TP53 puede estar apagado sin mutación (MDM2 amplificado, virus del papiloma). Las mutaciones que acortan la
proteína bajan el ARN del hub y las de un solo cambio lo suben; aquí van juntas. La pureza del tumor afecta a
la correlación y a la detección de mutaciones. No mide diagnóstico.

## Desviaciones

Ninguna.
