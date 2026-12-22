# Los análisis y el entorno contra los documentos — 2026-12-22

La auditoría del [2026-12-15](2026-12-15-documentos-contra-codigo.md) revisó README, QUICKGUIDE,
AGENTS_USE y SCALING contra **el programa**. Quedó fuera `analysis/`, que es de donde salen todos
los resultados del artículo, y el entorno que hace falta para correrlo. Eso es lo que se revisó
aquí, ejecutando: inventario de los 37 scripts, búsqueda de cada uno en los documentos, rutas
citadas, cifras del README contra los JSON de resultados, dependencias reales contra las
declaradas, y la suite completa.

## Lo que estaba bien

- **Las rutas citadas existen.** Las 5 fuentes de contrato no nombran ningún archivo que falte.
  Lo cuida `tests/test_documentos.py` desde la auditoría anterior.
- **Las cifras del README coinciden con los resultados guardados.** Se comprobaron contra los
  `*_summary.json`: cross_lab 0.679 y 0.548, hub_activity 0.791→0.597 y pulmón 0.985, TP53
  p = 0.28 y 0.43, intestino 0.700, otras enfermedades 0.772. Todas cuadran.
- **Los 29 scripts de `analysis/` tienen docstring** que dice qué hacen y contra qué protocolo.
- **Las pruebas pasan:** 193 antes de tocar nada, exit 0.

## Lo que no cuadraba

| Los documentos decían | Lo que había | Qué se hizo |
|---|---|---|
| El artículo promete, en Declaraciones, que el repositorio trae «el código, los protocolos con su historial y los resultados por estudio» | **Ningún documento nombraba los 15 `run_*.py`**, y los 11 `PROTOCOL.md` no traen un solo comando: no había forma de saber qué correr ni en qué orden | Se escribió [`REPRODUCE.md`](../../REPRODUCE.md): las 10 preguntas, qué preparar, qué correr, qué escribe cada paso y de dónde sale cada dato |
| README: «Remote GitHub pendiente de crear por el operador» | `origin` existe y responde: `Inzainos/Genomic_agent`, con `main` publicado. El artículo ya cita esa URL | Quick Start corregido con el `git clone` real |
| README: «Estado medido (2026-12-15)» | La tabla ya incluía los tres estudios del 16 y el 17 | Fecha corregida a 2026-12-17 |
| README, Tests: un solo `pip install` para todo | `analysis/pan_cancer/plot_bands.py` y `paper/build_paper.py` necesitan **matplotlib**, que no estaba en ningún `requirements`, y **pypandoc** y chromium para el PDF. Además los dos entornos reales son incompatibles entre sí: los análisis corren en Python 3.10 con numpy 1.26.4 y scipy 1.13.1; el artículo, en 3.12 con numpy 2.5.5 | Se declararon los dos: `requirements-analysis.txt` y `requirements-paper.txt`, con las versiones que produjeron los resultados publicados |

Sobre el último punto: que el entorno del artículo pida numpy 2 y el de los análisis numpy 1 no es
un descuido que convenga «arreglar» unificando. Las cifras publicadas salieron de scipy 1.13.1, y
subir numpy obligaría a subir scipy y a volver a correr todo. Se documentan los dos tal como son.

## El upgrade: que no se vuelva a desalinear

Dos pruebas nuevas en `tests/test_documentos.py`, ambas **validadas por mutación**:

| Prueba | Qué vigila | Mutación que la tira |
|---|---|---|
| `test_cada_script_se_nombra_en_algun_documento` | Los 37 scripts, uno por caso, se nombran en algún documento de contrato o en un protocolo | Quitar las 2 menciones de `run_cross_lab.py` → falla ese caso |
| `test_lo_que_se_importa_esta_declarado` | Todo paquete de terceros que el repositorio importa está en algún `requirements*.txt`. Lee los imports con `ast`, no con texto, porque `from healthy tissue.` dentro de una cadena no es un import | Quitar `matplotlib` de `requirements-paper.txt` → `assert ['matplotlib'] == []` |

## Verificación

- Suite completa después de los cambios: **231 passed, 0 skipped** (193 de antes, más 37 casos de la prueba por script y 1 de dependencias).
- `plot_bands.py` se corrió de verdad con `.venv-paper` (exit 0) para confirmar que matplotlib era
  la dependencia que faltaba y no otra cosa. La figura del repositorio quedó sin tocar.
- `git ls-remote origin` responde: el remoto está vivo, con 50 commits locales todavía sin subir.
- Cobertura recomprobada: de 15 scripts sin documentar se pasó a 0.

## Lo que queda

- ~~Los códigos TCGA en nombres de archivo~~ **resuelto el 2026-12-22**: el Capitán ordenó
  arreglarlo. Los 9 nombres de archivo y los 1,982 códigos repartidos en 11 archivos pasaron a
  `pseudo-<16 hex>` con la misma `_pseudo_id()` del pipeline. El `file_id` del GDC se conservó
  intacto: es la llave que descarga la muestra y la que recupera el código si hace falta.
- **50 commits locales sin publicar.** Todo el trabajo científico y el artículo están solo en
  local; el `main` remoto va por el commit de seguridad de los puertos.
- SCALING sigue siendo una propuesta: nada de PostgreSQL, colas ni varios servidores está
  construido. No cambió desde la auditoría anterior.
- `~/.cache/snt_literatura` (4.8 MB) no lo crea ningún script del repositorio: es caché de una
  sesión de lectura. No se documenta como requisito porque no hace falta para reproducir nada.
