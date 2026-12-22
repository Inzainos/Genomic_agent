# Documentos contra código — 2026-12-15

Se revisaron README, QUICKGUIDE, AGENTS_USE y SCALING contra el programa, ejecutándolo: opciones de
terminal, archivos, enlaces, rutas, pestañas, cifras de la base, tiempos y registros del demo en Docker.

| Los documentos decían | Lo que hacía el programa | Qué se hizo |
|---|---|---|
| Seguimiento de un paciente en el tiempo | No existía | Implementado (`--day` y pantalla) |
| ACO-A analiza la serie del paciente | Solo la serie simulada del demo | Implementado con las muestras por fecha |
| El JSON incluye ACO-A | No lo incluía | Implementado |
| La IA cambia sola entre un modelo rápido y uno completo | Un solo modelo | Implementado con dos modos del mismo modelo y revisión del texto |
| Diagnóstico y descubrimiento de biomarcadores | Cuenta pares desviados; nada de eso está demostrado | Texto corregido |
| LEAPFROG «activa vías», CAPTURE y COLLAPSE como hechos | Solo la dirección del cociente | Texto corregido |
| Resultados en unos 3 segundos | La pantalla esperaba el reporte de IA, de 22 a 192 s | Texto corregido |
| Registros de ejemplo con Z inventados | — | Sustituidos por una corrida real del demo |
| Subidas simultáneas corrompen los datos | Cada subida es una transacción | Texto corregido |
| Pasar a PostgreSQL son dos líneas | Hay disparadores y sintaxis de SQLite que portar | Texto corregido |
| Rama `genomic-agent-v3`, pestaña «System Logs» | No existen | Corregido |

`tests/test_documentos.py` revisa en cada corrida opciones, archivos, enlaces, rutas, pestañas y cifras.

## Lo que queda

- Resuelto después (CHANGELOG 18): la pantalla ya muestra las tablas sin esperar el reporte de IA.
- La revisión del reporte de IA cubre alfabeto y cifras decimales, no el sentido del texto.
- No se ha medido cuánto varía el conteo entre dos muestras de una misma persona sana.
- SCALING es una propuesta: nada de PostgreSQL, colas ni varios servidores está construido.
