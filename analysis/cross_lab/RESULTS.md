# Resultados — Pasar de un laboratorio a otro

**Fecha:** 2026-12-17 · reglas en [PROTOCOL.md](PROTOCOL.md), fijadas antes de descargar los estudios nuevos · por
estudio en [`cross_lab.csv`](cross_lab.csv) · resumen en `cross_lab_summary.json`

## Conclusión

**Mejora parcial, y la dirección es la correcta: aprender en varios laboratorios a la vez.** En los dos estudios
que nunca habíamos tocado, la medida pasa de 0.597 a **0.679**, y esta vez le gana al gen de inflamación (0.548),
cosa que antes no lograba. Pero el intervalo de confianza toca el 0.50 y la muestra es de 50 personas: por la regla
fijada esto es **mejora parcial**, no "sirve". El motor no cambia todavía.

## Parte 1 — Qué forma elegir

Dejando fuera un estudio de los cuatro conocidos y aprendiendo en los otros tres.

| | Forma | AUC medio | GSE193677 | GSE117993 | GSE111889 | GSE165512 |
|---|---|---|---|---|---|---|
| M0 | Un solo laboratorio (como estaba) | 0.576 | 0.552 | 0.581 | 0.649 | 0.522 |
| **M1** | **Varios laboratorios** | **0.612** | 0.568 | 0.623 | 0.738 | 0.519 |
| M2 | M1 y centrado por estudio | 0.620 | 0.565 | 0.622 | 0.747 | 0.547 |
| M3 | M2 y covarianza diagonal | 0.613 | 0.569 | 0.602 | 0.683 | 0.599 |

**Se eligió M1.** M2 quedó 0.008 arriba, menos del 0.01 que fija el protocolo para declarar empate, y en ese caso
gana la más simple. Lo que sí queda claro: pasar de un laboratorio a varios sube 0.036; los arreglos de
normalización encima casi no aportan.

## Parte 2 — La prueba, una sola vez

M1 entrenado con los cuatro estudios conocidos, aplicado a los dos nuevos.

| Estudio | Crohn | Colitis | Actividad | Solo S100A8 |
|---|---|---|---|---|
| GSE83687 | 7 | 21 | 0.653 | 0.578 |
| GSE166925 | 14 | 8 | 0.705 | 0.518 |
| **Media** | 21 | 29 | **0.679** (IC 95 % 0.496–0.852) | 0.548 |

**Veredicto por la regla fijada: mejora parcial.** Para declarar que sirve hacía falta 0.70 con el intervalo por
encima de 0.50; se quedó en 0.679 y el intervalo baja hasta 0.496. Por separado, ninguno de los dos estudios es
significativo (p = 0.249 y p = 0.127): con 50 personas no alcanza.

## Controles

| | Control | Resultado | Lectura |
|---|---|---|---|
| C1 | Etiquetas revueltas al entrenar: media / mínimo / máximo | 0.509 / 0.217 / 0.771 | Sin fuga |
| C2 | Solo el gen de inflamación (S100A8) | 0.548 | **La actividad le gana**: ya no se explica solo por inflamación |
| C3 | Parecido de los sanos con el estudio grande (ρ) | 0.815 a 0.953 | Los laboratorios se parecen, pero no son iguales |

El C2 es el cambio más importante respecto a [`hub_activity/`](../hub_activity/RESULTS.md): allá el gen de
inflamación (0.629) superaba a la actividad (0.597); aquí la actividad (0.679) supera al gen (0.548).

## Descriptivo

En pulmón, de TCGA a CPTAC-3, M1 da 0.985: igual que antes. Esa pregunta ya estaba resuelta y no distingue métodos.

## Verificación

- Los AUC se repitieron con la U de Mann-Whitney: 0.653 y 0.705, iguales.
- Ninguna de las 110 muestras nuevas se había usado antes: 0 repetidas contra `hub_activity/groups.json`.
- Con etiquetas revueltas al entrenar, el resultado cae a 0.509.
- Se descartaron 9 muestras en GSE83687 y 5 en GSE166925 por ser de la misma persona.

## Qué sigue, si se retoma

La dirección sirve pero falta tamaño. Haría falta sumar más laboratorios de intestino al entrenamiento, no más
arreglos de normalización. Con 50 personas de confirmación no se puede cerrar la pregunta, y por protocolo estos dos
estudios ya no se pueden volver a usar para elegir nada.

## Límites

Los de PROTOCOL.md siguen en pie. El más serio: la confirmación es chica y el intervalo es ancho. GSE83687 no
publica identificador de paciente; la aproximación por diagnóstico, sexo y edad puede dejar dos biopsias de la misma
persona. No mide diagnóstico.
