# Protocolo — ¿Importa la conexión hub-satélite?

**Fijado:** 2026-12-15, antes de descargar los tumores de prueba. Todo cambio se anota en
"Desviaciones".

**Por qué:** en [`pan_cancer/`](../pan_cancer/RESULTS.md) los 50 pares SNT separaron tumor
de sano, pero no superaron a pares al azar (p=0.20). Aquí se pregunta si una conexión
regulatoria real aporta algo que los mismos genes mal conectados no dan.

## Datos

- Sanos: los 644 de `pan_cancer/`. TCGA no tiene más; ya se usaron con los pares SNT.
- Selección de pares: los 1,200 tumores de `pan_cancer/`.
- Prueba: **1,200 tumores nuevos**, 100 por tejido, al azar (semilla 20261216), de
  pacientes que no están en ningún grupo anterior.
- Conexiones: TRRUST v2 humano (regulador→blanco, de literatura), sha256 `9b909319…ec11bed`.
  Se usan los genes codificantes con TPM medio en sano ≥ 1.

## Selección, igual en todos los brazos

Seis bloques de tejidos parecidos: KIRC+KIRP, LUAD+LUSC, COAD+STAD, BRCA+UCEC, THCA+HNSC,
PRAD+LIHC. Para probar un bloque, los pares se eligen **solo con los otros diez tejidos**.

Puntaje de un par: % de tumores con |Z| > 2.5 menos % de sanos, promediado entre tejidos.
Se toman los 50 mejores, con máximo 4 satélites por hub y cada satélite una sola vez.

Prueba: conteo de pares desviados, Z contra el sano del mismo tejido, validación cruzada de
5 grupos en los sanos. Medida: AUC promedio de los 12 tejidos. Fórmula, umbral y
pseudoconteo son los de producción.

## Hipótesis principales (Holm entre las cuatro)

| | Pregunta | Comparación |
|---|---|---|
| P1 | ¿Importa la conexión? | TRRUST contra 1,000 TRRUST con los blancos revueltos entre hubs; selección completa en cada una |
| P2 | ¿Importan los blancos? | TRRUST contra 1,000 redes con blancos cambiados por genes al azar del mismo decil de expresión |
| P3 | ¿Elegir con datos mejora? | Pares elegidos contra los 50 SNT actuales, bootstrap por paciente |
| P4 | ¿Importa la conexión en los 50 actuales? | SNT contra 1,000 reconexiones de sus mismos genes |

**Lectura fijada de antemano.** P1 es la prueba de la teoría. Si P1 no se cumple, no se dirá
que la conexión hub-satélite aporta a la detección, aunque P2 o P3 salgan bien.

## Secundario: acoplamiento

La teoría habla de perder *control*, y eso es correlación, no solo razón. En cada tejido,
con el mismo número de sanos y tumores, |ρ| de Spearman por par:

- **C1:** ¿los pares reales están más acoplados en sano que los revueltos?
- **C2:** ¿pierden más acoplamiento en el tumor que los revueltos?

Para TRRUST completo y para los 50 SNT, contra 1,000 redes revueltas. Sin corrección.

## Límites

Los sanos se repiten entre estudios. TRRUST viene de literatura, con sesgo hacia genes de
cáncer; por eso P1 usa los mismos genes. Todo es TCGA: la lista final de pares es una
propuesta que hay que validar fuera.

## Desviaciones

Ninguna.
