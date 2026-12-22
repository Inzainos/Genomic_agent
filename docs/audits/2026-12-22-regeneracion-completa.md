# Regeneración completa desde las cachés — 2026-12-22

La auditoría de esta misma mañana revisó los análisis **contra los documentos**. Esta los vuelve
a **correr**: un entorno nuevo, armado solo con lo que dicen `REPRODUCE.md` y el README, los 10
estudios, las 3 comprobaciones *post hoc*, la figura de bandas y el artículo en los dos idiomas.
Después se compara cada salida con la guardada.

## Cómo se corrió

- Entornos nuevos fuera del repositorio, con `uv`: Python 3.10.22 (numpy 1.26.4, scipy 1.13.1) y
  Python 3.12.16 (numpy 2.5.5, matplotlib 3.11.2, pypandoc_binary 1.17). Chromium 156.
- Datos: las cachés de `~/.cache/` (TCGA 353 MB, GEO 1.6 GB, CPTAC 225 MB, TRRUST). Solo se
  corrieron los pasos `run_*`. Los `prepare_*` no se repitieron: vuelven a descargar y a congelar
  cohortes que los protocolos dejaron fijas.

## Lo que se reproduce

| Paso | Salida | Contra lo guardado |
|---|---|---|
| Estudios 1 a 10 (`run_*.py`) | todos los `*_summary.json`, `.csv`, `cohorts.json`, `groups.json`, `network.json` | **Idénticos byte a byte** |
| `link_check`, `link_precision`, `marker_check` | salida en pantalla | Terminan sin error |
| `plot_bands.py` | `bands.png` | Mismo contenido. Difiere en el 6 % de los píxeles por el dibujo del texto (ver abajo) |
| `build_paper.py` | `paper/salida/` en los dos idiomas | Texto del PDF idéntico (21 y 22 páginas); en el `.docx` solo cambia `docProps/core.xml`, la fecha. Figuras 1 a 3 idénticas |

Tiempo total de los análisis: unos 38 minutos. El más lento es `link_precision.py` (14.5 min).

## Lo que no cuadraba

| Hallazgo | Efecto | Qué se hizo |
|---|---|---|
| El entorno de análisis de `REPRODUCE.md` y del README (`requirements-analysis.txt` + `requirements-dev.txt`) **no corre las pruebas ni el estudio 2**. `tests/conftest.py` y `run_pan_cancer.py` importan `agent_core/data_sanitizer.py`, que pide `pandas`; las pruebas de servicios piden `fastapi` y `uvicorn` | Quien siguiera las instrucciones obtenía un error en lugar de «233 passed» | Se añaden `agent_core/`, `mock_services/` y `genomic_database/requirements.txt` a la instalación, en `REPRODUCE.md`, el README y la cabecera de `requirements-dev.txt` |
| La prueba `test_lo_que_se_importa_esta_declarado` no lo detectaba | Comprueba que cada paquete esté en *algún* `requirements*.txt`, no que esté en el entorno que se manda instalar | Se deja documentado; cerrarlo pide una prueba que lea `REPRODUCE.md` |
| `analysis/snt_pipeline.py`, `load_cohort`: un TPM vacío o ilegible pasaba a `0.0` en silencio | Un gen sin medir contaba como expresión nula en la media y la sd del baseline: lo mismo que la regla 8 prohíbe en el motor | El gen se omite en ese caso. `tests/test_pipeline_lectura.py` (2 pruebas) falla sin el arreglo y pasa con él. En los archivos del GDC no se disparaba: las filas `N_*` no traen `gene_name` |
| `.gitignore` ignora `.venv/` pero no `.venv-analysis/` ni `.venv-paper/`, que `REPRODUCE.md` manda crear en la raíz | Los dos entornos aparecían como archivos sin rastrear | Añadidos |
| `bands.png` del repositorio lleva `Matplotlib version3.10.9` en sus metadatos; `requirements-paper.txt` dice que la versión que armó lo publicado es la 3.11.2 | La figura guardada no salió del entorno declarado | Se regenera con 3.11.2. Mismas bandas, medianas, medias y AUC |

## Lo que no se tocó

- El `.pdf` y el `.docx` de `paper/salida/`: su texto no cambió y solo diferían en la fecha
  interna. Volver a guardarlos solo añadiría un binario nuevo a la historia.
- 20 avisos de ruff en scripts que no intervienen en ningún resultado (imports sin usar, `except`
  sin tipo en los scripts de descarga). No cambian ninguna cifra.

## Lo que queda

- **GitHub**: `origin/main` sigue en el 2026-10-26. Los commits locales, ya más de 50, no están
  publicados, y el repositorio no tiene CI.
- El segundo estudio de `protein_link` sigue sin correr: su protocolo está congelado.
