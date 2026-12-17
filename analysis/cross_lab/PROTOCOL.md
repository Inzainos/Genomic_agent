# Protocolo — ¿Se puede hacer que lo aprendido en un laboratorio sirva en otro?

**Fijado:** 2026-12-17, antes de descargar las matrices nuevas y antes de calcular nada con ellas. Todo cambio se
anota en "Desviaciones".

**Por qué:** la actividad del hub separa dos enfermedades del mismo tejido dentro de un estudio (de 0.670 a 0.988) y
se cae al cambiar de laboratorio (0.791 → 0.597): [`hub_activity/`](../hub_activity/RESULTS.md). El cuello de botella
es el laboratorio, no la pregunta. Es el mismo muro del banco de tejido sano
([`ibd_validation/`](../ibd_validation/RESULTS.md)).

## Qué se vio antes de fijarlo

- De los cuatro estudios de intestino ya usados: que juntos dan 0.597 y cuánto da cada uno. **Por eso la parte 1 no
  es una confirmación, es una elección de método.**
- De los dos estudios nuevos: solo sus etiquetas públicas (diagnóstico, región, sexo, edad, control de calidad). Ni
  una lectura, ni una matriz. Los conteos se descargan al correr.

## Datos

Biopsias de recto o colon, una por persona, Crohn contra colitis ulcerosa. El z de cada gen se calcula contra los
controles del mismo estudio.

| Parte | Estudio | Crohn | Colitis | Controles |
|---|---|---|---|---|
| **1. Elegir el método** | GSE193677 (recto inflamado) | 116 | 144 | 225 |
| | GSE117993 (niños, colon) | 32 | 43 | 55 |
| | GSE111889 (recto) | 43 | 25 | 22 |
| | GSE165512 (colon) | 40 | 40 | 35 |
| **2. Confirmar, nunca tocados** | GSE83687 (adultos) | 7 | 21 | 22 |
| | GSE166925 (intestino grueso) | 14 | 8 | 38 |

En GSE166925 solo entran las muestras que sus autores marcan `include`, y una por `patient_id`. GSE83687 no publica
identificador de paciente: se toma una biopsia por combinación de diagnóstico, sexo y edad (99 de 134 muestras), y
se informa cuántas se descartaron por eso.

## Qué se mide

La actividad de los 28 hubs de [`hub_activity/network.json`](../hub_activity/network.json), igual que allá: z contra
los controles del estudio, rangos normales dentro de cada paciente, suma con signo entre la raíz del número de
satélites. Nada de esto se vuelve a elegir.

## Parte 1 — Cuatro formas de pasar de un laboratorio a otro

Se deja fuera un estudio, se aprende en los otros tres y se evalúa en el que quedó fuera. Cuatro veces.

| | Forma | Qué cambia |
|---|---|---|
| **M0** | Como está hoy | Aprende en un solo estudio y se aplica tal cual (línea base, ya medida) |
| **M1** | Varios laboratorios | Aprende en tres estudios, cada uno con el mismo peso |
| **M2** | M1 y centrado por estudio | Cada actividad se centra y escala dentro de cada estudio con **todas** sus muestras, sin mirar el diagnóstico |
| **M3** | M2 y covarianza diagonal | Igual que M2, pero el discriminante ignora la correlación entre hubs |

**Se elige una sola forma:** la de mayor AUC medio en los cuatro. Si dos quedan a menos de 0.01, gana la más simple
(el orden es M0, M1, M2, M3). La elección se escribe antes de tocar la parte 2.

## Parte 2 — Confirmación, una sola vez

La forma elegida se entrena con los cuatro estudios conocidos y se aplica a los dos nuevos. Se mide el AUC en cada
uno y su media, con IC 95 % por remuestreo de pacientes (2,000).

| Resultado | Se dirá |
|---|---|
| AUC ≥ 0.70 y el IC 95 % por encima de 0.50 | La corrección sirve: se propone para el motor |
| 0.60 a 0.70 | Mejora parcial; no se cambia el motor |
| < 0.60 | El cambio de laboratorio no se arregla así |

Se corre **una vez**. Si sale mal, no se prueba otra forma sobre estos dos estudios: harían falta datos nuevos.

## Controles, al mismo tiempo

| | Control | Para qué |
|---|---|---|
| C1 | Etiquetas revueltas al entrenar | Debe dar cerca de 0.50. Si no, hay fuga |
| C2 | Un solo gen de inflamación, S100A8, en los mismos dos estudios | Si gana, lo que medimos es cuánta inflamación hay, no cuál enfermedad |
| C3 | Los controles sanos de los dos estudios nuevos contra los de GSE193677 | Dice cuánto se parecen los laboratorios; es contexto, no prueba |

## Solo descriptivo

- La misma forma elegida en pulmón, de TCGA a CPTAC-3.
- El AUC de cada estudio por separado en la parte 1, para ver cuál es el raro.
- Crohn de íleon aparte, donde el estudio lo distinga.

Tablas con media, mínimo y máximo.

## Límites

- **La confirmación es chica:** 21 Crohn y 29 colitis en total. El IC será ancho; un resultado intermedio no
  decidirá nada.
- GSE83687 sin identificador de paciente: si una persona aportó dos regiones, el AUC puede quedar inflado.
- GSE166925 mezcla Crohn inflamado y no inflamado; se informa por separado.
- Los dos nuevos son de adultos y el estudio donde más se aprende es de adultos y niños mezclados.
- Esto no mide diagnóstico: distinguir dos enfermedades ya diagnosticadas no es diagnosticar a un paciente.

## Desviaciones

Anotadas al correr, 2026-12-17:

- **M0 precisado:** "aprende en un solo estudio" se implementó como el estudio más grande de los tres disponibles en
  cada vuelta, para que las cuatro formas se comparen con el mismo esquema.
- **M2 y M3** centran usando las muestras de enfermos de cada estudio, nunca sus diagnósticos ni los controles.
- **GSE83687** trae valores ya escalados por sus autores, no conteos crudos; se pasan a TPM igual que los demás, lo
  que no cambia el z porque el escalado por muestra se cancela.
