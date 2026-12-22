# Protocolo — Enfermedades nuevas, páncreas y banco con datos uniformes

**Fijado:** 2026-12-15, antes de calcular ningún puntaje. Solo se han visto etiquetas, conteos
de muestras y qué muestras trae cada matriz. Todo cambio se anota en "Desviaciones".

## Por qué

1. En intestino la conexión de los 50 pares SNT superó por primera vez a sus reconexiones (Holm
   p=0.009). Aparecer una vez no basta: hay que repetirlo en otras enfermedades.
2. Páncreas fue de lo más bajo fuera de TCGA.
3. El banco de tejido sano falló. NCBI reprocesó muchos estudios con un mismo método: permite
   saber si parte de la diferencia entre laboratorios era el procesamiento.

## Parte D — Enfermedades que no son cáncer ni intestino

| Grupo | Enfermos | Controles | Gen conocido, de control |
|---|---|---|---|
| Psoriasis, GSE54456 | lesión | piel sana | S100A7 |
| Psoriasis, GSE121212 | lesión | piel sana | S100A7 |
| Dermatitis atópica, GSE121212 | lesión (no crónica) | piel sana | CCL18 |
| Fibrosis pulmonar idiopática, GSE150910 | 103 | 103 | MMP7 |
| Neumonitis por hipersensibilidad, GSE150910 | 82 | 103 | MMP7 |
| Miocardiopatía dilatada, GSE141910 | DCM | donantes | NPPA |
| Miocardiopatía hipertrófica, GSE141910 | HCM | donantes | NPPA |
| Artritis reumatoide, GSE89408 | temprana y establecida | sinovial normal | CXCL13 |
| Artrosis, GSE89408 | artrosis | sinovial normal | MMP13 |

Conteos reprocesados por NCBI, salvo GSE150910, que no los tiene: se usan los de sus autores.
Se toman todas las muestras que trae la matriz; las cifras exactas se anotan abajo.
**Excluidos:** GSE135251 (10 controles) y GSE130970 (4): se pide un mínimo de 20.

| | Pregunta | Criterio |
|---|---|---|
| D1 | ¿Separa enfermo de control? | AUC por grupo, IC 95 % por bootstrap, Holm en 9 |
| D2 | ¿Los 50 elegidos en cáncer superan a los SNT? | Bootstrap, dos colas |
| D3 | ¿Importa la conexión en los elegidos? | 1,000 redes revueltas |
| **D4** | **¿Se repite la conexión SNT?** | 1,000 reconexiones, una cola |
| D5 | D4 sin VHL→HIF1A | Igual, con los otros 49 pares |

Holm entre D2, D3 y D4. **Lectura fijada de D4:** se repite si Holm p < 0.05 **y** D5 tiene
p < 0.05; si solo cumple D4, depende de un par; si no cumple D4, no se repite, y lo de intestino
queda como un hallazgo aislado. **Lectura de D1** (SNT, media): ≥ 0.80 con al menos 7
significativos, detecta; 0.65 a 0.80, señal parcial; < 0.65, no detecta.

## Parte P — Páncreas en microarreglos

| Estudio | Tumores | Sin tumor |
|---|---|---|
| GSE183795 | 139 | 102 |
| GSE15471 | 36 personas | 36 |
| GSE16515 | 36 | 16 |

**Excluidos:** GSE62452 está repetido dentro de GSE183795 (65 de 65 supervivencias iguales).
GSE28735 es del mismo grupo y no se puede descartar que comparta pacientes. Los 3 páncreas
normales de GSE183795 no se usan. De las repeticiones de GSE15471 se toma la primera muestra.
Cada gen usa la sonda de mayor media entre todas las muestras, sin mirar la etiqueta. La razón
es la resta de intensidades en log2. GSE16515 tiene menos de 20 controles: se informa aparte.

**Lectura fijada** (SNT, media de GSE183795 y GSE15471): ≤ 0.80, punto débil confirmado.

## Parte U — Banco con datos uniformes

Mismas muestras y mismo cálculo de la Parte B de `ibd_validation/`, con dos matrices: la de los
autores y la de NCBI. Recto o colon (GSE193677, GSE109142, GSE117993, GSE165512) e íleon
(GSE193677, GSE101794, GSE137344). Solo entran muestras presentes en ambas.

**Lectura fijada,** con el banco completo y los SNT: el procesamiento explica buena parte si los
sanos marcados en B1 bajan al menos a la mitad con los datos de NCBI sin que baje el AUC. El
criterio de "funciona" es el mismo de antes.

## Congelado

Fórmula, umbral, pseudoconteo, 50 pares SNT y 50 elegidos en cáncer. Semilla 20261220.

## Límites

Dos enfermedades de la misma fila de estudio comparten controles, así que los nueve grupos no
son independientes. El tejido enfermo cambia de células (piel, sinovial, pulmón), y detectarlo
no prueba que cambie la regulación. La sinovial, el pulmón y el corazón de control vienen de
donantes o de cirugías distintas a las de los enfermos. El tejido pancreático sin tumor es
vecino al tumor y a menudo está inflamado.

## Desviaciones

Anotadas el 2026-12-15, después de revisar las matrices y **antes** de calcular un puntaje.

1. **Muestras que trae cada matriz** (enfermos/controles): psoriasis 90/81 y 27/37, dermatitis
   20/37, fibrosis 103/103, neumonitis 82/103, miocardiopatía dilatada 161/161, hipertrófica
   28/161, artritis reumatoide 150/23, artrosis 18/23. En la Parte U, GSE137344 se queda en
   74/22 y GSE165512 en 40/31.
2. **Genes ausentes.** La matriz de los autores de GSE150910 no trae SSTR1, NRAS, BRAF, DUSP1,
   E2F1 ni TGFB1: se miden 44 de 50 pares en cada lista. La de GSE183795 tampoco trae varios,
   entre ellos VHL y EGFR: 37 de 50 SNT y 42 de los nuevos. No se sustituyen.
3. **Sondas** que apuntan a más de un gen no se usan.
4. **Parte U:** las cifras de los autores se recalculan con las muestras comunes, así que no
   tienen que coincidir con las de `ibd_validation/`.
