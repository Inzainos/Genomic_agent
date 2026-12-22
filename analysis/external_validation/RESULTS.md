# Resultados — Validación fuera de TCGA

**Fecha:** 2026-12-15 · CPTAC-3 y REBC-THYR, 1,452 pacientes, 9 cánceres · método en
[`PROTOCOL.md`](PROTOCOL.md) · cifras en `external_validation_summary.json`

## Veredicto

| | Pregunta | Resultado |
|---|---|---|
| V1 | ¿Separa tumor de sano fuera de TCGA? | **Sí**, 9 de 9 cánceres (Holm p=0.0045). AUC medio: 0.923 con SNT, 0.959 con los 50 nuevos |
| V2 | ¿Los 50 nuevos superan a los SNT? | **Sí:** +0.037 (IC 95 % 0.026 a 0.048), Holm p=0.0015 |
| V3 | ¿Importa la conexión? | **Señal débil:** 0.9593 contra 0.9515 revuelta, p=0.021, Holm p=0.042 |
| V4 | ¿Importa en los 50 SNT? | **No:** 0.923 contra 0.925, p=0.71 |
| V5 | ¿Sirve tal cual en otro hospital? | **No:** con los pares nuevos marca de 2.7 % a 85 % de los sanos según el tejido |

## Por tejido, con sano de la misma cohorte

Bandas y detección corresponden a los 50 pares nuevos.

| Cáncer | AUC SNT | AUC nuevos | Tumor mín / media / máx | Sano mín / media / máx | Detectados* |
|---|---|---|---|---|---|
| Pulmón, adenocarcinoma | 0.988 (0.977–0.996) | 0.995 (0.988–1.000) | 8.8 / 34.9 / 49 | 0 / 1.1 / 32 | 100 % |
| Riñón | 0.983 (0.963–0.998) | 0.991 (0.981–0.999) | 2.6 / 27.3 / 38.4 | 0 / 1.2 / 27 | 99 % |
| Melanoma | 0.981 (0.953–0.998) | 0.987 (0.961–1.000) | 3 / 23.4 / 37 | 0 / 1.2 / 31 | 97.6 % |
| Pulmón escamoso | 0.987 (0.961–1.000) | 0.985 (0.954–1.000) | 16 / 39.3 / 47.2 | 0 / 1.1 / 46 | 100 % |
| Tiroides | 0.966 (0.940–0.987) | 0.975 (0.951–0.993) | 4.2 / 16.6 / 32.4 | 0 / 1.4 / 31 | 97 % |
| Cabeza y cuello | 0.957 (0.915–0.995) | 0.966 (0.932–0.995) | 0 / 21.1 / 33.8 | 0 / 1.8 / 22 | 85.4 % |
| Endometrio | 0.943 (0.892–0.985) | 0.960 (0.911–0.997) | 0 / 23.7 / 40.6 | 0 / 1.8 / 34 | 98 % |
| Estómago | 0.822 (0.728–0.907) | 0.914 (0.856–0.965) | 0.2 / 14.3 / 39 | 0 / 2 / 16 | 48 % |
| Páncreas | 0.676 (0.584–0.763) | 0.859 (0.789–0.921) | 0 / 7.2 / 25.6 | 0 / 1.1 / 10 | 31.7 % |

\* Corte que deja a lo más 5 % de los sanos por encima, fijado con esos mismos sanos: es
optimista. Páncreas es el punto débil.

## La conexión: cómo leer V3

Cumple el criterio escrito, pero no basta para afirmarlo:

- En TCGA la misma pregunta dio p=0.51 (`pair_discovery/`, P1). Aquí da 0.021.
- La ventaja es de 0.008 de AUC.
- Repetida con 5,000 redes (`link_precision.py`, posterior a los resultados), p=0.025.
- Depende de páncreas: sin él, p=0.10. Solo cabeza y cuello y páncreas bajan de 0.05 por
  separado, sin corregir.

Conclusión: la conexión **no queda descartada ni demostrada**. Los pares originales (V4) no
la muestran en ninguna de las dos fuentes.

## V5: referencia y corte de TCGA sin ajustar (tumores / sanos marcados)

| Cáncer | 50 SNT | 50 nuevos |
|---|---|---|
| Pulmón, adenocarcinoma | 100 % / 100 % | 100 % / 85.1 % |
| Pulmón escamoso | 100 % / 98.1 % | 100 % / 30.8 % |
| Riñón | 100 % / 84.5 % | 99 % / 2.7 % |
| Endometrio | 100 % / 97.8 % | 99 % / 24.4 % |
| Cabeza y cuello | 64.6 % / 6.2 % | 91.7 % / 6.2 % |
| Estómago | 98 % / 88.9 % | 80 % / 14.8 % |
| Tiroides | 31 % / 14 % | 94 % / 12 % |

Las cohortes miden en escalas distintas. Cada laboratorio necesita su propia referencia sana.

## V6: acoplamiento de los 50 SNT (secundario)

Los 50 SNT pierden **menos** acoplamiento en el tumor que sus reconexiones: 0.084 contra
0.112, p=0.02 a dos colas. Se repite lo visto en TCGA y va en contra de "el hub pierde el
control" para estos pares.

## Límites

El sano es adyacente al tumor. CPTAC comparte con TCGA el proceso de cómputo del GDC.
Algunos sanos tienen hasta 46 pares desviados y conviene revisarlos: podría ser tumor en la
muestra o etiquetas cambiadas. Melanoma contra piel compara también tipos de célula.
