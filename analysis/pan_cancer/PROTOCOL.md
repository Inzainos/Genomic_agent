# Protocolo — ¿La pérdida de control hub-satélite detecta cáncer en general?

**Fijado:** 2026-12-15, antes de descargar y analizar estas cohortes. Todo cambio posterior
se anota en "Desviaciones" con fecha y motivo.

**Ya visto antes de fijarlo:** mama (tumor y sano), y 30 tumores de LUAD, COAD y KIRC con
referencia de mama. Está en curso un piloto con 15 muestras sanas de LUAD, KIRC y COAD,
también con referencia de mama. Mama se reporta, pero no cuenta como confirmación nueva.

## Pregunta

Objetivo general: un marco para detectar enfermedad por pérdida de control entre hubs y
satélites. Cáncer es el primer caso de prueba. Detectar no es diagnosticar, y distinguir un
cáncer de otro es una pregunta aparte (exploratoria, E1).

## Datos

- TCGA abierto (GDC), STAR-Counts, `tpm_unstranded`, genes codificantes.
- Los 12 proyectos con más de 30 muestras `Solid Tissue Normal`: BRCA, KIRC, LUAD, THCA,
  PRAD, LUSC, LIHC, HNSC, COAD, STAD, UCEC, KIRP.
- Una muestra por paciente. Sanos: todos. Tumores: 100 por proyecto, al azar (semilla
  20261215), de pacientes **sin** muestra sana en el estudio.

## Puntaje

Motor de producción: 50 pares, L = log2((sat+0.01)/(hub+0.01)), Z contra el sano del
**mismo tejido**, umbral |Z| > 2.5. Puntaje = número de pares desviados. No se ajustan
pares, umbral ni pseudoconteo con estos datos.

Referencia por validación cruzada de 5 grupos sobre los sanos: cada sano se puntúa con una
referencia que no lo incluye. AUC = promedio de los 5 grupos.

## Hipótesis

| | Pregunta | Criterio |
|---|---|---|
| H1 | ¿Separa tumor de sano en cada tejido? | AUC con IC 95 % (bootstrap por paciente) sobre 0.5; Holm en 11 tejidos |
| H2 | ¿Los pares SNT valen más que pares al azar? | AUC medio de 11 tejidos sobre el percentil 95 de 1,000 redes al azar |
| H3 | ¿Aporta más que un solo gen de proliferación? | Diferencia de AUC media contra PLK1, TOP2A y MKI67 (\|Z\| del gen), IC 95 % sobre 0 |
| H4 | ¿Cuántos sanos marca por error? | % de sanos con al menos un par desviado y media de pares; sin criterio de éxito |

Redes al azar (H2): misma forma que la real (mismos hubs compartidos, mismo número de
satélites), cada gen cambiado por otro codificante del mismo decil de expresión sana y que
no está en el panel.

## Exploratorio (no confirma nada)

- **E1:** ¿el perfil de Z de los 50 pares distingue entre cánceres? Es la base para un
  sistema que aprenda a diferenciarlos.
- **E2:** pares desviados en casi todos los tejidos contra pares de un solo tejido.
- **E3:** sanos de otros tejidos puntuados con referencia de mama: cuánto de la señal
  anterior era tejido y no tumor.
- **E4:** variación entre pacientes del mismo cáncer. Por tejido, en tumores y en sanos:
  media, mínimo, cuartiles y máximo de pares desviados, y % de tumores detectados con el corte que deja pasar a lo más 5 % de
  sus sanos. Por paciente: `patient_scores.csv`. Se cruza con etapa y sexo; dato clínico
  ausente = vacío, no se imputa (PRAD no publica etapa agrupada, solo T/N y Gleason).
- **E5:** ¿edad, sexo, raza o etnicidad mueven la banda? En tumores y en sanos por separado:
  tabla por grupo y regresión lineal de pares desviados con efecto fijo de tejido, edad (por
  década), sexo, raza (contra `white`) y, en tumores, etapa. Casos completos, IC 95 % por
  bootstrap dentro de tejido. Raza y etnicidad son categorías de registro hospitalario:
  asociación, nunca causa. **No mide riesgo de cáncer**: en TCGA todos son pacientes.

## Límites conocidos

El tejido sano es adyacente al tumor. Sin ajuste por pureza, lote, edad o sexo. Sin cohorte
externa: antes de publicar hay que repetirlo fuera de TCGA. "Enfermedades en general" exige
además una enfermedad que no sea cáncer.

## Desviaciones

- 2026-12-15: se agregó E4 a petición del capitán, antes de descargar las 12 cohortes
  (salvo una muestra sana de KIRC bajada para probar el descargador). Es descriptivo: no
  cambia H1–H4.
- 2026-12-15: se agregó E5 a petición del capitán, también antes de la descarga.

Ninguna en el método. Resultados del piloto, vistos el 2026-12-15 antes del análisis
(motor log2, referencia de **mama**, 15 sanos contra 30 tumores):

| Tejido | Pares desviados, sano | Pares desviados, tumor | AUC |
|---|---|---|---|
| LUAD | 6.8 | 20.6 | 0.99 |
| KIRC | 11.2 | 11.1 | 0.43 |
| COAD | no se obtuvo (el GDC cortó la conexión) | | |

El 100 % de los sanos de LUAD y KIRC dio alguna firma.
