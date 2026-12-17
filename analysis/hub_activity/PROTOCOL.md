# Protocolo — ¿La actividad del hub, medida por sus satélites, distingue enfermedades?

**Fijado:** 2026-12-16, antes de calcular ninguna actividad. **No se corre sin el visto bueno del autor.** Todo
cambio se anota en "Desviaciones".

**Por qué:** el ARN del hub no dice si el hub está trabajando. Con TP53 se vio: al mutar bajan sus satélites, pero no
a través del ARN del propio TP53 ([`tp53_status/`](../tp53_status/RESULTS.md)). Aquí el hub se mide por lo que hacen sus
satélites juntos, idea tomada de [VIPER](https://doi.org/10.1038/ng.3593). Es una versión simple, no es VIPER.

## Preguntas

Las dos enfermedades de cada pregunta son del **mismo tejido**, así que el órgano no puede delatar la respuesta.

| | Pregunta | Aprende en | Se confirma en otros pacientes |
|---|---|---|---|
| **T1** | Pulmón: adenocarcinoma o escamoso | TCGA: 200 y 200 | CPTAC-3: 100 y 51 |
| **T2** | Recto o colon: Crohn o colitis ulcerosa | GSE193677, recto inflamado: 116 y 144 | GSE117993: 32 y 43 · GSE111889: 43 y 25 · GSE165512: 40 y 40 |

En GSE117993 solo entra el Crohn de colon; los 60 de íleon se informan aparte. Una muestra por persona.

**Ya visto:** los tumores de pulmón y la colitis se usaron para separar enfermo de sano, y los de pulmón también en
una prueba exploratoria de tipo de cáncer. Nunca se comparó Crohn con colitis. Los de Crohn en recto o colon no se
habían usado.

## Red

TRRUST v2 humano, fija en `network.json`. Entra el satélite con TPM medio de 1 o más en sano y con una sola dirección
conocida (activa o reprime); entra el hub con 25 satélites o más, el mínimo que sugiere VIPER.

- Quedan **28 hubs y 1,386 conexiones** con 766 satélites distintos.
- Satélites por hub: media 49.5, mínimo 25, máximo 169.
- **De los 14 hubs SNT solo entran 3:** BRCA1, MYC y TP53. APC, RB1, SMAD4 y VHL tienen pocos. EGFR, KRAS, BRAF,
  NRAS, PIK3CA, PTEN y CDKN2A no tienen ninguno, porque no son factores de transcripción. Esta prueba no dice
  nada de ellos.
- La red no se escogió viendo enfermos: sale de la literatura y del tejido sano.

## Medida

1. Cada gen se compara con los sanos del mismo estudio: z en log2(TPM + 0.01). Los sanos de los dos tumores de
   pulmón se juntan en una sola referencia. Sale el gen que vale 0 en más del 20 % de los sanos o no varía en ellos.
2. Dentro de cada paciente, los z se pasan a rangos normales. Así un tejido alterado en general no cuenta como
   actividad.
3. **Actividad del hub** = suma de los rangos de sus satélites, con signo negativo en los que reprime, entre la
   raíz del número de satélites. Se necesitan 20 satélites medidos en todos los estudios de la pregunta.
4. Las 28 actividades entran a un discriminante lineal con la covarianza encogida a la mitad hacia su diagonal y el
   mismo peso por enfermedad. Se entrena una sola vez, sin ajustar nada, y se aplica tal cual a la confirmación.

## Control, antes de mirar las preguntas

**K1.** La actividad de TP53 debe ser menor en los tumores con TP53 mutado: AUC medio de 0.65 o más y mayor que el
del ARN de TP53, en los 13 grupos de `tp53_status/`. Ya se vio que 6 de 9 satélites bajan, así que es control y no
evidencia. Si falla, un resultado negativo se informa como **no concluyente**.

## Reglas

Todo se decide con el AUC en confirmación; en T2, la media de los tres estudios.

- **A1, ¿distingue?** AUC ≥ 0.80 y su IC 95 % por encima de 0.70: distingue. De 0.65 a 0.80: señal parcial.
  Menos de 0.65: no distingue.
- **A2, ¿importa la conexión?** Supera a 1,000 redes con los mismos genes y los satélites revueltos entre hubs,
  dentro de cada dirección (semilla 20261223). Cada red revuelta repite el entrenamiento. p de Holm < 0.05 entre T1 y T2.
- **A3, ¿mejora lo que hay?** Supera, con el mismo discriminante, al ARN de los 28 hubs y a los 50 pares elegidos. IC
  95 % de la diferencia por encima de 0, con 2,000 remuestreos de pacientes.

| Resultado | Se dirá |
|---|---|
| A1 "distingue", A2 y A3 en T1 **y** T2 | La actividad distingue estas enfermedades y la conexión importa. Se propone para el motor |
| A1 y A3 sin A2 | Sirve para distinguir, pero no por la conexión: otros grupos de esos genes harían lo mismo |
| Solo en una de las dos preguntas | Vale para esa pregunta; no se habla de enfermedades en general |
| A1 no distingue | La actividad por satélites, con esta red, no distingue |

Si las redes revueltas ya dan un AUC medio de 0.95 o más, A2 se informa como **no concluyente** en esa pregunta: no
queda espacio para ver ventaja. Es probable en T1, porque los dos tumores de pulmón son muy distintos. **La prueba
difícil es T2.**

## Solo descriptivo, no decide

- Un solo gen conocido: KRT5 en T1 y S100A8 en T2. Si S100A8 iguala a la actividad en T2, lo que se mide puede ser
  cuánta inflamación hay y no cuál enfermedad es.
- Los 50 pares SNT, y los 81 hubs con 10 satélites o más.
- Los 766 satélites reemplazados por genes al azar de expresión parecida.
- Sin estudio de confirmación, con validación cruzada: riñón claro o papilar (200 y 200), fibrosis pulmonar o
  neumonitis (103 y 82), cardiopatía dilatada o hipertrófica (161 y 28), artritis reumatoide o artrosis (150 y 18),
  psoriasis o dermatitis (27 y 20).
- Qué hubs pesan más en cada pregunta.

Tablas con media, mínimo y máximo.

## Límites

- TRRUST no distingue tejidos, y VIPER pide una red del tejido. Un negativo habla de esta red, no de la idea entera.
- Varios hubs comparten satélites (hasta 94 %): no se podrá decir cuál de ellos actúa.
- En Crohn el recto puede estar poco inflamado, y GSE111889, GSE165512 y GSE117993 no lo dicen en sus etiquetas de GEO.
- GSE117993 es de niños; el estudio donde se aprende no lo es. Puede bajar el AUC en confirmación.
- Distinguir dos enfermedades ya diagnosticadas no es diagnosticar a un paciente.

## Desviaciones

Anotadas al correr, 2026-12-17:

- **ARN de los hubs:** en intestino solo 26 de los 28 hubs se miden bien (MYCN y GATA1 no), así que esa comparación
  usa 26. En pulmón usa los 28.
- **Un solo gen:** se le dio la dirección que tiene en el estudio donde se aprende, igual que a los demás métodos.
- **Pares de enfermedades sin confirmación:** cada tejido usa sus propios genes medibles, no los de la pregunta.
