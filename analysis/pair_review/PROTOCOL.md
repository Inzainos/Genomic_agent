# Protocolo — ¿Con qué pares nos quedamos?

**Fijado:** 2026-12-16, antes de calcular la correlación de ningún par por enfermedad. Todo cambio
se anota en "Desviaciones".

**Por qué:** el conteo de pares desviados da una señal amplia que no distingue enfermedades. La
literatura ([`LITERATURE.md`](LITERATURE.md)) dice que la correlación hub-satélite existe en varios
pares y cambia con la enfermedad. Aquí se revisa, par por par, si eso se ve en nuestros casos.

**Ya visto:** el AUC de las dos listas en todas estas fuentes, y el acoplamiento promedio de los 50
SNT en TCGA y CPTAC. Nunca el de cada par por enfermedad.

## Pares

Los 100: 50 SNT y 50 elegidos. Aparte, 6 reemplazos fijados aquí para relaciones que no ocurren en la
cantidad de ARN, donde el satélite es un gen que responde a la vía: VHL→CA9, APC→AXIN2, EGFR→DUSP6,
KRAS→DUSP6, NRAS→DUSP6 y BRAF→DUSP6.

## Casos

Solo ARN, ya descargado. No se usa la proteína de CPTAC.

| Enfermedad | Descubrimiento | Confirmación (otros pacientes) |
|---|---|---|
| Pulmón, adenocarcinoma y escamoso; riñón; endometrio; cabeza y cuello; estómago; tiroides | TCGA | CPTAC-3 y REBC |
| Próstata | TCGA | GSE201284, GSE183019, GSE237995 |
| Páncreas | CPTAC-3 | GSE183795, GSE15471 |
| Colitis ulcerosa (recto o colon) | GSE193677 | GSE109142, GSE117993, GSE111889, GSE165512 |
| Crohn (íleon) | GSE193677 | GSE101794, GSE137344, GSE111889 |
| Psoriasis | GSE54456 | GSE121212 |

Sin segunda fuente, solo descriptivo: mama, hígado, colon, riñón papilar, melanoma, fibrosis pulmonar,
neumonitis, dos miocardiopatías, dos artritis y dermatitis atópica.

## Medida

ρ de Spearman entre hub y satélite, por separado en controles y en enfermos de cada estudio, en
escala z de Fisher con varianza 1.06/(n−3). Un gen con más de 20 % de ceros en el grupo no se mide: el
par queda vacío ahí, no en cero. Varios estudios se juntan con peso inverso a la varianza.

## Reglas

- **K1, hay conexión.** En controles, |z| promedio por encima del percentil 95 de 1,000 satélites al azar
  del mismo hub y del mismo decil de expresión. Debe cumplirse en descubrimiento y en confirmación,
  con el mismo signo.
- **K2, cambia con la enfermedad.** Δ = z en enfermos − z en controles. FDR < 5 % (Benjamini-Hochberg
  sobre todos los pares y enfermedades) en descubrimiento, y mismo signo con p < 0.05 de una cola en
  confirmación.
- **K3, cambia distinto según la enfermedad.** Heterogeneidad de Δ entre enfermedades (Q de Cochran)
  con FDR < 5 % en descubrimiento y p < 0.05 en confirmación, y Δ de ambas fuentes correlacionados
  entre enfermedades (Spearman, p < 0.05 de una cola).

| Decisión | Regla |
|---|---|
| **Se queda** | K1 y K2 |
| **Sigue en estudio** | Solo K1 o solo K2 |
| **Se ajusta** | Ninguna, y la relación es de unión, degradación o fosforilación, no de cantidad de ARN |
| **Sale** | Ninguna, y la relación sí es de transcripción |
| **No evaluable** | Medible en menos de 6 de las 12 enfermedades |

Relaciones que no son de cantidad de ARN: las de EGFR, PIK3CA, KRAS, NRAS, BRAF, PTEN, APC, CDKN2A y
BRCA1, VHL→HIF1A y KAT2B→RB1 si está en la lista.

**Control contra el azar.** Las mismas reglas se aplican a 200 listas con el mismo hub y satélites al azar
del mismo decil. Si los pares reales no superan el percentil 95 de esas listas en K2 o K3, se dirá que el
cambio no es propio de la conexión, aunque haya pares que pasen.

## Límites

Nada de esto mide diagnóstico. Quedarse con un par significa que vale la pena probarlo, no que detecte
algo. Los pares elegidos se escogieron con la mitad de estos tumores de TCGA; por eso manda la
confirmación. La pureza del tumor y la mezcla de células mueven la correlación. Sin estado de mutación.

## Desviaciones

- 2026-12-16, **después de ver los resultados**: la regla de "sigue en estudio" resultó muy permisiva. 80 de
  100 pares la cumplen, pero también la cumplen unos 33 a 35 de cada 50 con satélites al azar. Se agregó una
  comparación por par: cuántos satélites al azar del mismo hub y decil (hasta 1,000) tienen al menos los
  mismos cambios confirmados, con FDR dentro de cada lista. Es exploratoria y no cambia la decisión fijada
  arriba; se informan las dos.
