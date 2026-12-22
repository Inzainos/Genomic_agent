# CHANGELOG — SNT Genomic Topologic Analyzer

Cronológico, inverso. Todo lo listado fue **medido corriendo**, no leído.

---

## 2026-12-22 (31) — Las pruebas corren en GitHub

### Added
- `.github/workflows/tests.yml`: en cada PR y en cada push a `main`, instala el entorno de
  `REPRODUCE.md` (Python 3.10 con los cinco `requirements`), compila y corre `pytest tests -q -rs`.
  Hasta ahora el repositorio no tenía CI y nada se comprobaba en GitHub.
- No corre ruff: hoy da 20 avisos en scripts de descarga que no cambian ninguna cifra, y el CI
  fallaría siempre.

---

## 2026-12-22 (30) — Regeneración completa: los 10 estudios se reproducen byte a byte

### Verificado
- Entornos nuevos armados solo con lo que dicen los documentos. Los 10 estudios (`run_*.py`) se
  volvieron a correr desde las cachés: **todas sus salidas salen idénticas byte a byte** a las
  guardadas. Las 3 comprobaciones *post hoc* terminan sin error.
- El artículo se volvió a armar en los dos idiomas: texto del PDF idéntico, figuras 1 a 3
  idénticas; los `.docx` solo cambian la fecha interna, así que no se vuelven a guardar.
- `pytest tests -q -rs`: **235 passed, 0 skipped** (233 + 2 nuevas).

### Fixed
- `analysis/snt_pipeline.py`: un TPM vacío o ilegible ya no se cuenta como 0.0 medido; el gen
  se omite en ese caso (regla 8). Se quita un `except` sin tipo que no podía dispararse.
  Prueba nueva: `tests/test_pipeline_lectura.py`, validada fallando antes del arreglo.
- `REPRODUCE.md`, README y `requirements-dev.txt`: el entorno de análisis que se mandaba
  instalar no corría las pruebas (`pandas`, `fastapi`, `uvicorn`) ni el estudio 2 (`pandas`,
  vía `data_sanitizer`). Ahora instala también los requirements de `agent_core`,
  `mock_services` y `genomic_database`.
- `.gitignore`: `.venv-analysis/` y `.venv-paper/`.

### Changed
- `analysis/pan_cancer/bands.png`: regenerada con matplotlib 3.11.2, la versión declarada (la
  guardada se hizo con 3.10.9). Mismo contenido.

### Added
- `docs/audits/2026-12-22-regeneracion-completa.md`.

---

## 2026-12-22 (29) — Los casos TCGA se nombran de una sola manera

### Changed
- Los 9 archivos de `analysis/real_patient_validation/` que llevaban el código de caso en el
  **nombre** pasaron a `pseudo-<16 hex>` (con `git mv`, el historial se conserva).
- Los **1,982 códigos** repartidos dentro de 11 archivos rastreados —976 en
  `scale_976/scale_results.jsonl`, 976 en `scale_976/tcga_case_file_ids.txt`, 8 en
  `round2/` (resumen, documento y lista de file_id), y uno suelto en `README.md`,
  `BASELINE_DERIVATION.md`, `REAL_PATIENT_VALIDATION.md`, `real_validation_summary.json` y
  `run_real_validation.py`— se reescribieron con el mismo pseudónimo.
- El identificador lo calcula `_pseudo_id()` de `analysis/snt_pipeline.py`, la **misma función**
  que el pipeline aplica a su propia salida: no se escribió una copia. Un pseudónimo de aquí y
  uno de una corrida nueva coinciden.
- `REPRODUCE.md`: sección nueva «Case identifiers» que explica el identificador y dice en claro
  que **no es una medida de privacidad**.

### Added
- `tests/test_documentos.py`: `test_ningun_nombre_de_archivo_lleva_un_codigo_de_caso` y
  `test_ningun_archivo_rastreado_lleva_un_codigo_de_caso_dentro`.

### Lo que NO se tocó
- El `file_id` del GDC, en las dos listas y en `real_validation_summary.json`. Es la llave que
  descarga la muestra exacta y la que recupera el código contra la API del GDC si hiciera falta.
  Reproducir la cohorte no depende del código, y sigue sin depender.
- El comentario `# barcode del GDC` de `snt_pipeline.py:66`: describe el formato del nombre del
  archivo de entrada, no es un dato. El script lo había reescrito y se revirtió.

### Verificado
- Mutación de las dos pruebas: devolver un código a un documento tira la segunda y solo la
  segunda; devolverlo a un nombre de archivo tira la primera y solo la primera.
- Primer patrón de la prueba cazaba `lung_tcga_to_cptac` de `cross_lab`. Se corrigió exigiendo
  un dígito en el campo del participante, que todo barcode TCGA lleva.
- `pytest tests -q -rs`: **233 passed, 0 skipped** (231 + las 2 nuevas).
- Ninguna referencia quedó rota: `test_csv_ingesta.py`, `run_real_validation.py` y
  `run_round2_batch.py` (que deriva el caso del nombre del archivo) resuelven.

### Lo que esto NO hace
- No protege a nadie. Son datos abiertos del GDC, no PHI, y con el salt vacío por defecto
  cualquiera revierte el mapa hasheando la lista pública de barcodes. Es coherencia del
  repositorio con lo que declara, no seguridad.

---

## 2026-12-22 (28) — Auditoría: los análisis y el entorno contra los documentos

La auditoría del 2026-12-15 cubrió los documentos contra **el programa**. Quedó fuera `analysis/`,
de donde salen todos los resultados del artículo, y el entorno para correrlo.

### Added
- `REPRODUCE.md`: qué correr para reproducir cada resultado, en qué orden, qué escribe cada paso y
  qué caché llena cada descarga. Antes **ningún documento nombraba los 15 `run_*.py`** y los 11
  `PROTOCOL.md` no traen un solo comando, mientras el artículo promete en Declaraciones que el
  repositorio permite reproducir.
- `requirements-analysis.txt` (Python 3.10: numpy 1.26.4, scipy 1.13.1) y `requirements-paper.txt`
  (Python 3.12: numpy 2.5.5, matplotlib 3.11.2, pypandoc_binary 1.17). **matplotlib no estaba en
  ningún requirements** y lo necesitan `analysis/pan_cancer/plot_bands.py` y `paper/build_paper.py`.
  Los dos entornos son incompatibles a propósito: las cifras publicadas salieron de scipy 1.13.1.
- `docs/audits/2026-12-22-analisis-y-entorno-contra-documentos.md`: la matriz completa.
- `tests/test_documentos.py`: dos pruebas nuevas, validadas por mutación.
  `test_cada_script_se_nombra_en_algun_documento` recorre los 37 scripts, uno por caso; cae al
  quitar las 2 menciones de `run_cross_lab.py`. `test_lo_que_se_importa_esta_declarado` lee los
  imports con `ast` —`from healthy tissue.` dentro de una cadena no es un import— y cae con
  `assert ['matplotlib'] == []` al sacarlo del requirements.

### Fixed
- README decía «Remote GitHub pendiente de crear por el operador». El remoto existe y responde:
  `Inzainos/Genomic_agent`, con `main` publicado, y el artículo ya cita esa URL. Quick Start lleva
  ahora el `git clone` real.
- README: «Estado medido (2026-12-15)» → 2026-12-17; la tabla ya incluía los tres estudios del 16
  y el 17.
- El árbol del repositorio en el README no listaba `CHANGELOG.md` ni los `requirements*.txt`.

### Verificación
- `pytest tests -q -rs`: **231 passed, 0 skipped** (193 de antes más los 38 casos nuevos).
- Las cifras del README se contrastaron contra los `*_summary.json`: cross_lab 0.679 y 0.548,
  hub_activity 0.791→0.597 y 0.985, TP53 p = 0.28 y 0.43, intestino 0.700, otras 0.772. Cuadran.
- `plot_bands.py` corrido de verdad con `.venv-paper` (exit 0); la figura del repositorio sin tocar.
- Las rutas citadas en los 5 documentos de contrato existen todas.
- Cobertura recomprobada: de 15 scripts sin documentar a 0.

### Sin resolver
- Los códigos TCGA: resueltos en la entrada (29).
- 50 commits locales sin publicar: el trabajo científico y el artículo están solo en local.

---

## 2026-12-17 (27) — Paper v3: los tres estudios nuevos y la cita de VIPER

### Added
- `paper/manuscrito.md` y `paper/manuscrito_en.md`: subsección de Métodos **«Tres pruebas más del mecanismo»** y
  subsección de Resultados **«Ni separar por mutación ni medir al hub por sus satélites rescatan el mecanismo»**, con
  los resultados de `analysis/tp53_status/`, `analysis/hub_activity/` y `analysis/cross_lab/`. El párrafo de la
  referencia entre laboratorios suma la prueba de entrenar en varios a la vez (0.679 en dos estudios nuevos).
- Tres referencias nuevas, verificadas en PubMed: **VIPER** (Alvarez *et al.*, doi:10.1038/ng.3593), **GSE83687**
  (Peters *et al.*, doi:10.1038/ng.3947) y **GSE166925** (Friedrich *et al.*, doi:10.1038/s41591-021-01520-5). Las
  citas 27–30 pasaron a 30–33.
- Tabla 5: dos filas nuevas (¿distingue una enfermedad de otra? y qué pasa al entrenar en varios laboratorios).
- Tabla 1: fila de GSE83687 y GSE166925, 50 casos y 60 controles. El total sube de 8,460 a **8,570 muestras**.

### Changed
- `paper/build_paper.py` lee los tres resúmenes nuevos; las 35 cifras añadidas salen de los JSON, ninguna a mano.
- Resumen, Discusión, Limitaciones y Conclusiones dicen ahora que el mecanismo tampoco aparece al separar por
  mutación ni al leer al hub por sus satélites, y que el control previo de esa segunda prueba falló por poco.
- Orden del trabajo: se precisa que los seis primeros protocolos se escribieron el mismo día y las tres pruebas del
  mecanismo en los dos días siguientes, conociendo todo lo anterior.
- `tests/test_paper.py`: 0.65, 0.70 y 0.50 se suman a los umbrales permitidos (son cortes de protocolo, no
  resultados). Validado por mutación: sin ellos la prueba cae con esos tres números exactos.

### Verificación
- `build_paper.py` arma los dos idiomas: `fill()` exige que toda cifra declarada se use y que ninguna falte, y
  `check_citations()` exige que las 33 referencias se citen en orden. Ambos pasan.
- `pytest tests -q`: **193 passed, 0 skipped**.
- Cifras contrastadas contra los `RESULTS.md` de los tres estudios: D = 0.091 / p = 0.28, K1 = 0.649, pulmón 0.985
  contra revueltas 0.967, intestino 0.791 → 0.597, cruce 0.679 (IC 0.496–0.852).
- Repo e historial revisados: sin llaves (`.env.example` solo trae plantillas vacías) y sin códigos de barras TCGA en
  el contenido de los archivos rastreados. Pendiente de decisión del capitán: nueve archivos de
  `analysis/real_patient_validation/` llevan el código TCGA en el **nombre** y `tcga_case_file_ids.txt` lista 976
  pares file_id–código. Son datos abiertos del GDC, no PHI, pero contradicen la pseudonimización que el propio repo
  declara con `SNT_PSEUDO_SALT`.

---

## 2026-12-17 (26) — Entre laboratorios: aprender en varios mejora, pero no alcanza

### Added
- `analysis/cross_lab/`: protocolo fijado antes de descargar nada y resultados. Entre cuatro formas de cruzar de un
  laboratorio a otro gana **aprender en varios a la vez** (0.576 → 0.612 con dejar uno fuera); los arreglos de
  normalización encima casi no aportan.
- Confirmación **una sola vez** en dos estudios de intestino nunca usados (GSE83687 y GSE166925, 21 Crohn y 29
  colitis): **AUC 0.679** (IC 95 % 0.496–0.852). Por la regla fijada es **mejora parcial**, no "sirve".
- Por primera vez la actividad (0.679) le gana al gen de inflamación S100A8 (0.548); en `hub_activity/` perdía.
- `prepare_new.py` arma los dos estudios nuevos; descarta 9 y 5 muestras por repetir persona.
- `tests/test_cross_lab.py`: las cifras salen de los archivos, la regla de empate se respeta y ninguna muestra nueva
  se había usado antes (0 de 110).

### Notes
- Verificado aparte: AUC repetidos con la U de Mann-Whitney y, con etiquetas revueltas al entrenar, cae a 0.509.
- Ninguno de los dos estudios es significativo por separado (p = 0.249 y 0.127): con 50 personas no alcanza.

## 2026-12-17 (25) — Actividad del hub: no distingue fuera del laboratorio

### Added
- `analysis/hub_activity/RESULTS.md`: corrido el protocolo. **Crohn contra colitis cae de 0.791 a 0.597** al pasar a
  otros tres estudios, y el gen de inflamación S100A8 (0.629) queda por encima. En pulmón da 0.985, pero las redes
  revueltas dan 0.967 y un solo gen (KRT5) 0.974: la prueba no separa métodos. Ninguna pregunta cumple A2 ni A3.
- El control K1 no se cumplió (AUC 0.649 contra el corte de 0.65), así que lo negativo se informa como **no
  concluyente**, según la regla fijada.
- Dentro de un mismo estudio la medida sí separa dos enfermedades del mismo tejido: riñón 0.988, articulación 0.959,
  piel 0.948, pulmón 0.879, corazón 0.670. El límite es el cambio de laboratorio, no la pregunta.
- `prepare_disease.py` arma los grupos de Crohn de recto y colon, que no se habían usado (231 personas).
- `tests/test_hub_activity.py`: las cifras salen de los archivos y ninguna regla se declara cumplida sin dato.

### Notes
- Verificado aparte: los AUC se repiten con la U de Mann-Whitney, la actividad se recalcula a mano, y con etiquetas
  revueltas al entrenar cae a 0.484.

## 2026-12-16 (24) — Protocolo: actividad del hub medida por sus satélites

### Added
- `analysis/hub_activity/PROTOCOL.md`: si la actividad de 28 hubs distingue dos enfermedades del mismo tejido, con
  confirmación en otros pacientes (dos cánceres de pulmón; Crohn y colitis). **Sin calcular; no se corre sin visto bueno.**
- `prepare_network.py` deja fija la red en `network.json`: 1,386 conexiones de TRRUST con dirección conocida. De los
  14 hubs SNT solo BRCA1, MYC y TP53 tienen 25 satélites o más.
- `tests/test_hub_activity.py`: las cifras del protocolo salen de la red.

## 2026-12-16 (23) — Los pares de TP53, con y sin mutación

### Added
- `analysis/tp53_status/`: protocolo fijado antes de correr y resultados en 2,097 tumores (1,735 de TCGA y 362 de
  CPTAC-3). **Separar por mutación no rescata los 9 pares**: la conexión baja casi igual que con genes al azar
  (p = 0.28 y 0.43) y ninguno cumple la regla por par. 6 de 9 satélites bajan con la mutación en ambos grupos.
- `prepare_status.py` baja del GDC el estado de mutación. `status.json` no se guarda en git porque es por paciente.
- `tests/test_tp53_status.py`: tumor sin dato nunca cuenta como sin mutación, el cálculo encuentra una conexión
  sembrada y no inventa una, y las cifras salen de los archivos.

## 2026-12-16 (22) — Revisión de los 100 pares: literatura y casos propios

### Added
- `analysis/pair_review/LITERATURE.md` y `literature.csv`: correlación hub-satélite publicada en pacientes, con
  enlace a cada estudio. 24 de los 50 pares SNT y 4 de los 50 elegidos. `literature_reviewed.csv` guarda los 467
  casos revisados y por qué se excluyó cada uno.
- `analysis/pair_review/`: protocolo fijado antes de correr y resultados en 8,040 muestras. Tres pares cumplen
  las reglas; ninguno supera por sí solo a satélites al azar tras corregir (mejor q = 0.075).
- `tests/test_pair_review.py`: las cifras salen de los archivos y toda exclusión tiene motivo.

### Notes
- La regla "sigue en estudio" fue muy permisiva: la cumplen 80 de 100 pares, y al azar cambian unos 67. Se anotó como
  desviación, con una comparación por par posterior a los resultados.

## 2026-12-16 (21) — Protocolo del segundo estudio: proteína del hub

### Added
- `analysis/protein_link/PROTOCOL.md`: si la proteína del hub explica el ARN de sus satélites, en 10
  cánceres de CPTAC (1,073 tumores) y 2 cohortes de confirmación con otros pacientes (210). **Fijado sin
  calcular ninguna correlación; todavía no se corre.**
- `prepare_cohorts.py` deja fijos pacientes, archivos y cobertura (`cohorts.json`, `coverage.json`): 442 de
  794 hubs de TRRUST son evaluables; en las listas propias, 40 (SNT) y 35 (elegida) de 50 pares.
- `tests/test_protein_link.py`: las cifras del protocolo salen de esos archivos y ningún paciente de
  confirmación está en el descubrimiento.

## 2026-12-15 (20) — Paper replanteado: señal amplia, no diagnóstico

### Changed
- Título, resumen, introducción, discusión y conclusiones, en español e inglés, giran en torno a una sola
  conclusión: el puntaje es una señal amplia de alteración del tejido, no un diagnóstico ni una prueba del
  mecanismo. Los resultados que ya estaban no cambian.

### Added
- Tabla 5, qué permiten decir los datos y qué no. Tabla S3 y una sección sobre las firmas por enfermedad,
  que se confunden entre cánceres. Es un análisis exploratorio y así se señala, junto con el resultado que
  apunta en contra (79.8 % de aciertos al reconocer el tipo).

## 2026-12-15 (19) — Paper verificado contra resultados y en inglés

### Added
- `paper/manuscrito_en.md` y su PDF y DOCX en inglés. Las cifras de los dos idiomas salen de
  `analysis/` al armar el documento: una clave sin valor, un valor sin usar o una cita fuera de orden
  detienen el armado. `tests/test_paper.py` impide escribir resultados a mano.
- Resultados que faltaban en el texto: la comparación con genes al azar (p = 0.20) y con blancos al azar
  (p = 0.26), la ventaja sobre un solo gen de proliferación y la prueba sin VHL→HIF1A.

### Fixed
- El texto atribuía a la SNT publicada una hipótesis sobre genes que el preprint no contiene. Ahora se
  presenta como una aplicación genómica, y se cita el preprint.
- AMACR citaba un artículo que no halló diferencia clara entre tumor y tejido benigno vecino; se cita Rubin 2002. CPTAC-3 no tenía cita.
- Se aclara que la fórmula en logaritmo se adoptó tras explorar mama, que el corte de 5 % es optimista,
  que en páncreas no se respetó el emparejamiento y qué análisis son *post hoc*.
- El código se declaraba ya publicado: se publicará al enviar el artículo.

## 2026-12-15 (18) — Las tablas ya no esperan a la IA

### Changed
- La pantalla muestra el resultado completo en cuanto termina el cálculo; el reporte de IA se escribe
  después y los avisos salen al final, una sola vez. El motor se divide en `analyze_sample` y
  `write_report_and_notify`; `run_full_analysis` hace las dos cosas y la consola no cambia.
- Se quitó la barra de avance, que marcaba pasos ya terminados.

### Fixed
- El aviso de celdas reparadas por la limpieza se conserva junto al resultado.
- La pantalla decía SNT v2.5.0 y el reporte de IA v2.7.1; el motor usa el marco 2.7.1 y ahora coinciden.

## 2026-12-15 (17) — Lo que los documentos prometían: seguimiento, modos de IA y ACO-A honesto

### Added
- Seguimiento de una persona por fechas (`--day` y pantalla): compara los pares desviados de cada día con
  la misma referencia y rechaza mezclar laboratorios. Tabla nueva `patient_samples`.
- ACO-A usa esas muestras como serie de tiempo: τ = 0 es la primera fecha en que el hub baja de 10 % de
  su media sana. Si nunca baja, dice `Not_Collapsed` y no ajusta Δ.
- Modo rápido y completo de la IA, elegidos solos, con revisión del texto: caracteres de otro alfabeto y
  cifras decimales que no salen del análisis.
- El JSON incluye ACO-A (`aco_exploratory`) y el seguimiento (`samples_over_time`).

### Changed
- ACO-A se presenta como modelo exploratorio sin calibrar: sin alarmas, sin R² de dos puntos y sin
  hubs repetidos.
- README, AGENTS_USE y SCALING ya no prometen diagnóstico ni biomarcadores nuevos.

### Fixed
- El «absorbedor» de ACO-A contaba como ganancia un gen que faltaba en la primera muestra.

- Al cambiar de archivo, la pantalla heredaba el día y la segunda muestra podía pisar la primera; también
  podía perder el tejido y el laboratorio elegidos.
- Registros de ejemplo, tiempos y nombres que no correspondían al programa. Detalle en
  `docs/audits/2026-12-15-documentos-contra-codigo.md`; `tests/test_documentos.py` lo vigila.

### Límite
- No se ha medido cuánto varía el conteo entre dos muestras de una misma persona sana. Sin ese dato, un
  cambio entre fechas no demuestra mejoría ni empeoramiento.

---

## 2026-12-15 (16) — Reporte de IA con OpenCode y MiniMax M3.1 Flash

### Added
- Servicio `opencode` (versión 2.5.1 fija, verificada por sha256): sin puerto publicado, sin
  volúmenes, con contraseña y con todas las herramientas negadas. El programa usa solo su ruta de
  texto, que OpenCode marca como experimental.
- Variables `NVIDIA_API_KEY`, `OPENCODE_SERVER_PASSWORD` y `OPENCODE_MODEL`. La barra lateral dice qué
  IA está configurada, y cada fallo dice qué revisar.

### Changed
- OpenRouter queda como alternativa (`OPENCODE_URL` vacía). No hay cambio automático de proveedor:
  las notas clínicas van solo al configurado.
- Instrucciones del reporte: máximo 600 palabras, en el idioma de las notas. Definen LEAPFROG y
  SATELLITE_CAPTURE como dirección del cociente, tratan ACO-A como exploratorio y no recomiendan
  pruebas genéticas, tratamientos ni derivaciones a partir de los pares.

### Fixed
- Los huérfanos y tentativos enviados a la IA eran los primeros de la lista, sin decirlo. Ahora son
  los de mayor |Z|, con el total.

### Resultado (medido, no leído)
- Modelo real, paciente demo (sintético): el primer reporte tuvo 25,010 caracteres en 280 s; con las
  instrucciones nuevas, 4,145 en 187 s, y 4,701 en 127 s desde el dashboard.
- Sin razonamiento el modelo tarda de 22 a 33 s, pero metió caracteres asiáticos sueltos en 3 de 4
  reportes; con razonamiento, en ninguno de los que se revisaron. Se deja con razonamiento.
- Docker: las cuatro imágenes se construyen y arrancan sanas, sin root. El demo da en contenedores los
  mismos 19/50 pares, 8 firmas y 12 huérfanos. OpenCode rechaza peticiones sin contraseña (401).
- El reporte de IA también sale dentro de Docker: 4,032 caracteres en 192 s, sin la llave ni las notas
  en los logs. La llave que el `.env` local llamaba `OPENROUTER_API_KEY` era de NVIDIA; ahora se llama
  `NVIDIA_API_KEY`, y `LLM_MODEL` pasó a `OPENCODE_MODEL`.

---

## 2026-12-15 (15) — Motor con referencia por tejido y laboratorio

### Added
- 38 referencias sanas (2,606 controles, 16 tejidos) de TCGA, CPTAC, REBC, próstata, intestino y
  enfermedades nuevas, cada una con su propio corte y su detección publicada. Las arma
  `analysis/tissue_references/build_references.py`; solo guarda agregados. No se incluyen los
  microarreglos de páncreas: la entrada del programa es TPM.
- BD: `tissue_references`, `reference_pairs`, `reference_cutoffs` y `reference_performance`
  (migración hacia adelante; no se borra nada).
- Resultado principal: pares desviados contra el corte sano, con los 50 SNT y los 50 elegidos lado a
  lado. Si faltan genes que podrían cambiar la respuesta, sale "inconclusive".
- CLI: `--reference` y `--list-references`.

### Changed
- **Sin tejido y laboratorio no se analiza** (pantalla, CLI y `--watch`). Solo el demo trae la suya.
- "Confirmed" pasa a "Matched" en la pantalla: es un par desviado, no un diagnóstico.
- La prioridad del ticket sale del corte medido y ya no del número de firmas; los avisos llevan la
  referencia en lugar de nombres de enfermedades.
- "About SNT", README y el texto para la IA presentan la teoría como hipótesis, con lo medido.
- "5-Event Wall" queda como exploratorio y ya no habla de "pérdida" ni "colapso" de genes que en los
  datos están al alza.
- El piso residual de ACO-A usa la media real del hub en el tejido; antes usaba una aproximación
  de mama.

### Fixed
- `--csv` sin `--patient` guardaba la muestra sobre el paciente demo.

### Resultado (medido, no leído)
- El motor da el mismo conteo que los estudios en 13,702 comparaciones (todas las personas de las
  38 referencias, dos listas): 0 diferencias.
- Riñón sano real: con su referencia, 0 pares SNT desviados y 0 firmas; antes salía con 3 firmas.
- Las validaciones con pacientes reales (rondas 1 y 2) dan los mismos conteos. En un paciente de la
  ronda 2 desaparece el modo `Catastrophic_Cliff`, por el nuevo piso residual.
- Tumor de páncreas real: queda debajo del corte. Ahí los SNT solo detectan 3.2 % de los casos, y la
  pantalla lo dice junto al resultado.

### Pendiente
- Reconstruir los contenedores para que el cambio llegue a Docker (no se probó la imagen).
- Un laboratorio que no está en la lista necesita sus propios controles sanos.

---

## 2026-12-15 (14) — Dashboard revisado en el navegador

### Fixed
- Con un CSV cargado y la casilla del demo marcada (así viene), se mostraba el paciente demo:
  una mama sana real salía con 8 firmas confirmadas; ahora da 0.
- Un CSV ya no puede guardarse sobre `DEMO-PX-001`.
- El resultado desaparecía al mover cualquier control; ahora queda visible, con su paciente y umbral.
- Un error de captura dejaba en blanco las otras pestañas.

### Changed
- Aviso fijo: la referencia es solo de mama. "Tentative" pasa a "Not confirmed", porque incluye
  toda firma sin confirmar. El panel de IA muestra el modelo configurado.
- Guía rápida al día con lo anterior. El README ahora da también la cifra de los 50 SNT fuera
  de TCGA (6.2 % a 100 % de sanos marcados); solo traía la de los elegidos con datos.

### Pendiente (decisión del capitán)
- Un riñón sano real sigue dando 3 firmas confirmadas: el motor no conoce el tejido.
- "About SNT" y "5-Event Wall" afirman cosas que los datos no respaldan.

---

## 2026-12-15 (13) — Borrador del paper

### Added
- `paper/manuscrito.md`: borrador en español. `paper/build_paper.py` genera las tablas y figuras
  desde los resultados guardados y arma el PDF y el Word en `paper/salida/`.

### Resultado (medido, no leído)
- Con un corte de 5 % de controles por encima, los SNT detectan de media 71 % en TCGA, 66 % en
  CPTAC, 39 % en otras enfermedades, 19 % en intestino, 13 % en próstata y 9 % en páncreas.
- Falta que el autor declare afiliación, financiamiento y conflictos de interés.

---

## 2026-12-15 (12) — Enfermedades nuevas, páncreas y banco con datos uniformes

### Added
- `analysis/disease_validation/`: protocolo previo, análisis y resultados en 9 grupos de
  enfermedades de piel, pulmón, corazón y articulación, y 3 estudios de páncreas.

### Resultado (medido, no leído)
- **La conexión SNT de intestino no se repite** (0.772 contra 0.773 revuelta, p=0.58).
- Señal parcial: AUC medio 0.772 con los SNT y 0.823 con los nuevos; 9 de 9 grupos sobre el
  azar. La piel da 0.99; los otros seis grupos, 0.661.
- Páncreas, punto débil confirmado: 0.604 y 0.699.
- El banco tampoco funciona con datos reprocesados por NCBI. Motor sin cambios.

---

## 2026-12-15 (11) — Base de datos normalizada

### Added
- Tablas `diseases` (evidencia, activa, motivo de retiro), `genes` (cromosoma) y `patients`.
  Cada dato se edita en un solo lugar y el motor lee de ahí.
- Triggers: un cambio llega a las copias, editarlas por separado da error y todo paciente con
  datos queda registrado.

### Changed
- `ix_genes_chromosome` sustituye a `ix_baseline_chromosome` (entrada 10).
- Para retirar una enfermedad: `UPDATE diseases SET active = 0 ...`, ya no en las firmas.

- El perfil del paciente se guarda ordenado por gen: con genes en orden aleatorio, leerlo baja de
  9.4 a 5.5 ms sin índice extra.

### Índices revisados con las consultas reales del motor
- Todos los filtros usan índice; no falta ni sobra ninguno. Tras 150 reemplazos de paciente,
  `REINDEX` y `VACUUM` no aceleran la lectura: no hace falta reconstruirlos.

### Compatibilidad
- No se borró ninguna tabla ni columna. Las BD existentes se migran al correr `db_builder.py`,
  que debe correr antes que el motor. Salida idéntica con BD anterior, migrada y nueva.
- Registrar pacientes cuesta: cargar 40 simulados pasa de 1.5 a 2.2 s.

### Sin cambiar, a propósito
- El cromosoma solo está documentado para los hubs; en los demás genes es NULL.
- `patient_expression.gene_id` no se limita a `genes`: llegan unos 20,000 genes por paciente.
- `log2_pseudocount` sigue por fila: indica con qué constante se calculó esa referencia.
- La BD alterna de proteínas (`hpa_db_builder.py`) no se tocó; el motor no la usa.

---

## 2026-12-15 (10) — Índices y revisión de la base de datos

### Added
- `ix_timeseries_patient_timepoint` e `ix_baseline_chromosome`. Las BD existentes los reciben al
  correr `db_builder.py`. Con 40 pacientes de 20,000 genes simulados, leer el último punto de
  una serie baja de 4.0 a 2.0 ms. El de cromosoma evita el recorrido completo; con 51 pares la
  diferencia es de microsegundos.
- `tests/test_base_de_datos.py`: los índices existen, se usan y llegan a una BD anterior.

### Changed
- El triage carga el baseline en una consulta en vez de abrir una conexión por firma: de 1.87
  a 0.30 ms, con salida idéntica en el paciente demo.

### Descartado tras medirlo
- `ANALYZE` al sembrar: lee un paciente en 30 ms en vez de 5, porque lo calcula con uno solo.
- Índice que incluya `tpm_value`: no acelera y ocupa 22 MB más de 90.
- Índices en firmas y reglas: 44 y 15 filas, sin mejora apreciable.

### Normalización: parcial, sin datos contradictorios hoy
- `disease_snt_signatures`: `evidence_tier`, `active` y `retired_reason` dependen solo de
  `disease_name`, no de la clave completa (incumple 2FN).
- `chromosome` depende solo del hub y se repite en el baseline y en las firmas.
- No hay tabla de pacientes ni de genes, ni llaves foráneas. 19 firmas no tienen par en el
  baseline; todas están retiradas.
- `log2_pseudocount` es una constante repetida en cada fila.
- No se reestructuró ninguna tabla: queda a decisión del Capitán.

---

## 2026-12-15 (9) — Enfermedad inflamatoria intestinal y banco de tejido sano

### Added
- `analysis/ibd_validation/`: protocolo previo, análisis y resultados en 1,612 biopsias.

### Resultado (medido, no leído)
- Señal parcial fuera del cáncer: AUC medio 0.700 (SNT) y 0.733 (nuevos); 7 de 9 grupos.
- El banco de varios laboratorios baja las falsas alarmas, pero baja igual la detección: no basta.
- La conexión SNT aparece aquí (Holm p=0.009); sin VHL→HIF1A se debilita (p=0.024). Motor sin cambios.

---

## 2026-12-15 (8) — Próstata en tres estudios de GEO

### Added
- `analysis/prostate_validation/`: protocolo previo, análisis, control con genes conocidos y
  resultados en 270 pacientes de GSE201284, GSE183019 y GSE237995.

### Resultado (medido, no leído)
- **Próstata es un punto débil real**: AUC medio 0.655 con los 50 SNT y 0.708 con los 50
  nuevos (TCGA había dado 0.747). Un solo gen conocido, AMACR, da de 0.816 a 0.916.
- La conexión hub-satélite no aporta (p=0.50). Motor sin cambios.

---

## 2026-12-15 (7) — Validación fuera de TCGA

### Added
- `analysis/external_validation/`: protocolo previo, análisis y resultados en 1,452
  pacientes de CPTAC-3 y REBC-THYR.

### Resultado (medido, no leído)
- La detección se repite en 9 de 9 cánceres. AUC medio 0.923 con los 50 SNT y 0.959 con los
  50 pares elegidos en TCGA (+0.037, p=0.0015).
- La conexión hub-satélite da una señal débil (p=0.042) que no aparece en TCGA y depende de
  páncreas. Ni demostrada ni descartada.
- Con la referencia de TCGA sin recalibrar no es utilizable. Motor sin cambios.

---

## 2026-12-15 (6) — ¿Importa la conexión hub-satélite?

### Added
- `analysis/pair_discovery/`: protocolo previo, análisis y resultados en 1,200 tumores nuevos.

### Resultado (medido, no leído)
- **La conexión no aporta a la detección**: red real 0.9685 contra revuelta 0.9684 (p=0.51).
- Elegir pares con datos mejora a los 50 actuales (+0.020, p=0.002 con Holm), pero lo mismo
  logran las conexiones revueltas. El motor y sus pares no se cambiaron.

---

## 2026-12-15 (5) — Protocolo del estudio en 12 cánceres

### Added
- `analysis/pan_cancer/`: protocolo, cohortes fijadas (644 sanas y 1,200 tumores), datos
  clínicos publicados por el GDC, descargador y análisis. Se registró antes de analizar.
- `RESULTS.md`: separa tumor de sano en 12 de 12 tejidos (AUC 0.747 a 0.999), pero **no se
  demuestra ventaja sobre pares al azar** (0.946 contra 0.939, p=0.20).

### Fixed
- Los tres descargadores del GDC se caían si el servidor cortaba un archivo a la mitad.

---

## 2026-12-15 (4) — Motor: Z en log2, dirección exigida y firmas 5EW retiradas

Cambio de metodología autorizado por el Capitán.

### Changed
- **Z sobre log2 de la razón** (pseudoconteo 0.01 TPM), con media y σ derivadas de las
  mismas 40 muestras sanas. Con la razón cruda, 35 de 51 pares no podían detectar caídas.
- **Una firma solo se confirma en su dirección.** El par desviado al lado contrario pasa al
  Nivel 2 como huérfano.
- **19 firmas 5EW retiradas** (`active = 0` con `retired_reason`), sin borrarlas. Quedan 25.
- Un hub en 0 medido se puntúa; uno ausente del panel se omite con aviso.
- UI, CLI, Slack y Telegram dicen "firmas confirmadas", no "enfermedades". El prompt prohíbe
  presentarlas como diagnóstico.
- Migración forward-only e idempotente: correr `db_builder.py`. Una BD sin migrar falla.

### Added
- `validity_audit/run_engine_comparison.py` y `tests/test_motor_log2.py`.

### Fixed
- El CLI ignoraba `SNT_LOG_LEVEL`.

### Verificación (medida, no leída)
- Sanas con alguna firma: 38.4 % → 21.9 % (73 muestras, p=0.0075). AUC en 976 tumores de
  mama: 0.992 → 0.990, sin diferencia.
- **No mejora la especificidad entre cánceres**, y empeora melanoma y colorrectal.
- Rondas 1 y 2 repetidas sin excepciones: 5/7 y 4.25/13 (firmas/huérfanos).
- NO verificado: build de Docker, OpenRouter y Telegram reales.

---

## 2026-12-15 — Auditoría punta a punta: subida de CSV, LLM, ACO-A y token

### Fixed
- **Ningún CSV se podía analizar** (UI ni CLI, incluido el ejemplo del
  QUICKGUIDE): la regla `replace_comma_decimal` convertía `tpm_value` a texto y
  `_clip_tpm` reventaba con `TypeError: '>=' … 'str' and 'float'`. Los scripts de
  validación no lo detectaron porque insertan directo en SQLite. Ahora las reglas
  corren sobre texto y la conversión a número va después; `"450,3"` ya se lee 450.3.
- **Columnas corridas**: un CSV de 3 columnas tomaba el TPM como nombre de gen.
  Con 3+ columnas se exige encabezado `gene_id`/`tpm_value`; lo ambiguo (TSV, coma
  decimal sin comillas) se rechaza con aviso.
- **Regla 8 en el ETL**: TPM negativo se volvía 0 "medido" e infinito 1,000,000.
  Ahora la fila se descarta con aviso y el gen queda como faltante.
- **CSV inexistente o rechazado en el CLI** analizaba los datos previos del
  paciente (o el demo). Ahora no corre nada y sale con código 1; también sale con 1
  cualquier análisis individual con error. `--watch` renombra a `.error`.
- **Token de Telegram en los logs**: el texto de la excepción incluye la URL con el
  token. Se registra solo tipo de error y código HTTP, y `urllib3` queda en WARNING.
- **ACO-A no llegaba al LLM**: se calculaba pero el prompt decía siempre "None".
  Con menos de 3 puntos post-extinción el prompt declara el R² no informativo
  (2 parámetros sobre 2 puntos dan R²=1 por construcción).
- **`evidence_tier` no se leía de la BD**: el SELECT lo omitía y el fallback
  etiquetaba todo `CURATED_LITERATURE`. Fallback eliminado: una BD sin migrar falla
  explícitamente (correr `db_builder.py`).
- **Sin red hacia OpenRouter el pipeline reventaba** y se perdía el análisis. Ahora
  devuelve aviso y conserva triage, huérfanos y notificaciones.

### Added
- `tests/` (28 tests) y `requirements-dev.txt`. Sin red ni credenciales.

### Verificación (medida, no leída)
- 28/28 verdes con las versiones fijadas (Python 3.10). Validado por mutación:
  revertir `agent_logic.py`, `data_sanitizer.py` o `run_ingesta.py` tumba 9, 14 y
  2 tests respectivamente.
- UI Streamlit con `/data` montado: demo, Test Pad y subida de CSV sin excepciones.
- NO verificado: build de Docker (servicio apagado), OpenRouter y Telegram reales.

---

## 2026-12-15 (3) — Auditoría de validez para publicación

### Added
- `analysis/validity_audit/`: script, IDs de 393 muestras TCGA, resultados y reporte.
  No cambia el motor ni las firmas.

---

## 2026-12-15 (2) — Auditoría: resto de errores técnicos

### Fixed
- **Símbolos HGNC y TGFb1/2 por CSV** no cruzaban con el panel (41 de 51 pares
  alcanzables). Se normalizan con el mismo mapeo con que se derivó el baseline.
- **Recargar un paciente mezclaba muestras**: ahora el CSV nuevo reemplaza el perfil
  en una transacción; si no trae filas válidas, no se toca nada.
- **Umbral**: el slider y `--z-threshold` no tenían efecto. Ahora viajan como
  parámetro hasta L1, L2 y el prompt. `--mode gene` falla explícitamente.
- **5-Event Wall**: la UI y `/tcga/wall_summary` reventaban con el JSON v2 real.
- **ID de paciente en claro en logs** de mocks, sanitizador, ingesta y pipeline.
- **UI**: cuenta solo notificaciones entregadas; rutas `/data` fijas eliminadas, corre
  nativa en Kali. `SNT_LOG_LEVEL` ya llega al contenedor.
- **Guardrails** con contexto y en español: ya no rechazan "gastric bypass".
- **`hpa_db_builder.py`** duplicaba referencia y firmas en cada corrida (27 → 54) y
  mezclaba el baseline sintético con el de HPA. `requests` faltaba en su imagen.
- **`snt_pipeline.py` / `tcga_download_compress.py`**: rutas fijas de otra máquina.
  Usan `TCGA_DATA_DIR`, `SNT_OUT_DIR`, `SNT_LOG_DIR`; sin datos no pisan resultados.
  SQLite seudonimizaba dos veces (IDs distintos a los del JSON); la sal ya se usa.
- **Dependencias**: streamlit 1.35.0 → 1.54.0, requests 2.32.3 → 2.33.0 (5 avisos).

### Verificación (medida, no leída)
- 67/67 tests verdes; contra el commit anterior fallan 24. Docker, OpenRouter y
  Telegram reales siguen sin verificar.

---

## 2026-10-26 — Regla 8: satélite ausente del panel no se cuenta como TPM cero

### Fixed
- **`sat_tpm = expression.get(sat, 0.0)` eliminado** en Level 1 (`run_level1_triage`) y Level 2 (`run_level2_block_scanner`). Un gen satélite ausente del panel del paciente se convertía en TPM 0 "medido" → Z falso muy negativo → confirmaba `SATELLITE_CAPTURE` (o orphan en L2) sin dato real. Medido: 8/25 firmas y 16/51 pares del baseline disparaban falso con el satélite ausente (p. ej. "Glioblastoma_GBM Z=-3.102" solo por faltar PIK3CA).
- Ahora `sat_tpm = expression.get(sat)`; si es `None` se omite con `WARNING` ("faltante != cero medido"). TPM=0 real sigue computándose normalmente.
- El hub ya tenía guard (`hub_tpm <= 0 → skip`); no se toca.

### Verificación (medida, no leída)
- Panel sano sin PIK3CA → 0 falsos (antes 1: GBM Z=-3.102).
- Expresión sana → 1/25 confirmadas (banda 0-3 esperada).
- CDK4 ×12 → TNBC `MYC→CDK4` confirmada Z=+19.379, tier intacto.
- PIK3CA=0 medido → computado (no omitido).
- Servicios `snt_agent_core`/`snt_mock_services` healthy (loopback 127.0.0.1:8501/:8081, HTTP 200).

## 2026-10-25 — Alineación con SNT v2.7.1 (tela de incertidumbre) + 3 bugs

### Alineación con el marco (SNT v2.7.1 / marco v34)
- **Fin de la "confianza" inventada** (regla 8): los `confidence_score`
  hardcodeados (0.92, 0.95…) ya NO se muestran como "Conf: 92%" al LLM ni
  en la UI. Eran valores decorativos sin calibración de cohortes — el
  mismo patrón que Titan retiró ("asertividad 99.9%").
- **`evidence_tier` nuevo** (migración forward-only): `EMPIRICAL_5EVENT`
  (19 firmas del muro de 5 eventos, n=2,746 pacientes TCGA) vs
  `CURATED_LITERATURE` (25 firmas curadas de literatura). El triage
  reporta Z medido + tier; el ranking de la UI ordena por |Z|.
- **Marco de medición θ en el prompt LLM** (Axioma 0.2): B (razón R por
  par), V (proxy declarado m=R; u=NULL por diseño), ρ (1 sección
  transversal), W (un punto temporal), λ (|Z|>2.5 contra baseline n=40).
  El prompt declara que el diagnóstico es una sombra Π_θ — distinta
  patología puede producir la misma sombra.
- **φ honesto**: el índice de fricción F se etiqueta en el prompt como
  "φ proxy, umbral de diseño 0.5, no calibrado" (marco v34: φ postulado,
  no medido).
- README: ranking por |Z| + tier de evidencia, sin porcentajes inventados.

### Bugs corregidos (todos medidos antes del fix)
1. **Firmas duplicadas 4×** en la DB del volumen (176 filas / 44
   distintas): `INSERT OR IGNORE` sin restricción UNIQUE nunca ignoraba —
   cada `compose up` re-sembraba. Fix: dedup (id mínimo) + índice único
   `ux_disease_signature`. Verificado idempotente: 44/44 tras rebuild.
   (timeseries auditada por el mismo defecto: 20/20 correcta — 5 pares ×
   4 timepoints, sin bug.)
2. **DNS embebido de Docker roto en WSL2** (apt exit 100 en ambos
   builds; medido: `getent hosts deb.debian.org` FAIL dentro del
   contenedor, OK con `--dns 8.8.8.8` y OK con `--network=host`): builds
   del compose con `network: host` documentado en el propio compose.
3. **`.env.fractal` sin gitignore** (archivo cifrado FRCTL3, 600): el
   patrón `*.env` no matchea. Añadido `.env.fractal`/`.env.*` al
   `.gitignore` (verificado con `git check-ignore`).

### Verificación punta a punta
- DB construida local + en volumen: migración tier + dedup ✓ (19
  EMPIRICAL / 25 CURATED / 44 totales, idempotente).
- Triage smoke: expresión sana (medias del baseline) → ~0-3
  confirmaciones de banda; perturbada (CDK4 12×) → TNBC confirmada con
  tier y Z.
- Prompt LLM verificado programáticamente: `Conf:` ELIMINADO, marco θ
  PRESENTE, `u = NULL` PRESENTE, φ proxy PRESENTE (con resultado ACO).
- Servicios: `snt_agent_core` y `snt_mock_services` healthy, loopback
  127.0.0.1:8501/:8081, HTTP 200 ambos.

---

## 2026-10-20 — Separación como proyecto independiente

- Migrado de `The-shadow-Node-Theory/genomic_agent/` con 45 commits
  preservados (`git subtree split`); docker compose solo loopback;
  alineado con release 2.5.2 / marco v34 / auditoría v32.
