"""Los documentos son un contrato: lo que nombran debe existir en el programa."""
import ast
import re
import subprocess
import sys
from pathlib import Path

import pytest

import agent_logic as A
import mock_main
import run_ingesta

ROOT = Path(__file__).resolve().parents[1]
DOCS = ("README.md", "QUICKGUIDE.md", "AGENTS_USE.md", "SCALING.md")


@pytest.fixture(params=DOCS)
def doc(request):
    return (ROOT / request.param).read_text(encoding="utf-8")


def test_las_opciones_de_terminal_existen(doc):
    opciones = set(run_ingesta._build_parser()._option_string_actions)
    citadas = {f for linea in doc.splitlines() if "run_ingesta.py" in linea
               for f in re.findall(r"(?<![\w-])--[a-z][a-z-]*", linea)}
    assert citadas <= opciones


def test_los_enlaces_y_archivos_existen(doc):
    enlaces = re.findall(r"\]\((?!http|#)([^)#]+)", doc)
    assert [e for e in enlaces if not (ROOT / e).exists()] == []
    nombres = {p.name for p in ROOT.rglob("*") if ".git" not in p.parts}
    archivos = re.findall(r"`([\w./-]+\.(?:py|json|md|yml))`", doc)
    assert [a for a in archivos if Path(a).name not in nombres] == []


def test_las_rutas_del_servicio_simulado_existen(doc):
    reales = {r.path for r in mock_main.app.routes}
    assert set(re.findall(r"(/(?:jira|slack|email|tcga)/\w+)", doc)) <= reales


def test_las_pestanas_citadas_existen(doc):
    app = (ROOT / "agent_core/app.py").read_text(encoding="utf-8")
    assert "System Logs" not in doc
    for pestana in re.findall(r"(?:pestaña|[Tt]ab) \"?\*{0,2}\S+ ([A-Z5][\w -]+?)(?:\"|\*\*)", doc):
        assert pestana in app, pestana


def test_las_cifras_de_la_base_coinciden(db):
    uno = lambda sql: db.execute(sql).fetchone()[0]
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    assert f"**{len(A.list_references())} healthy references**" in readme
    assert (f"{uno('SELECT SUM(n_healthy) FROM tissue_references'):,} controls, "
            f"{uno('SELECT COUNT(DISTINCT tissue) FROM tissue_references')} tissues") in readme
    assert (f"**{uno('SELECT COUNT(*) FROM disease_snt_signatures WHERE active = 1')} active signatures spanning "
            f"{uno('SELECT COUNT(DISTINCT disease_name) FROM disease_snt_signatures WHERE active = 1')} disease") in readme


# --- El contrato se extiende a los análisis y al entorno (auditoría 2026-12-22) ---

SIN_TEST = tuple(sorted(
    p.relative_to(ROOT).as_posix()
    for p in ROOT.rglob("*.py")
    if ".git" not in p.parts and "tests" not in p.parts and ".venv" not in str(p)
    and "__pycache__" not in p.parts))

TODOS_LOS_DOCS = DOCS + ("CHANGELOG.md", "REPRODUCE.md")


def _texto_de_los_documentos():
    partes = [(ROOT / d).read_text(encoding="utf-8") for d in TODOS_LOS_DOCS]
    partes += [p.read_text(encoding="utf-8") for p in ROOT.glob("analysis/*/*.md")]
    return "\n".join(partes)


@pytest.mark.parametrize("script", SIN_TEST, ids=SIN_TEST)
def test_cada_script_se_nombra_en_algun_documento(script):
    """Un script que nadie documenta no se puede reproducir: el artículo promete que sí."""
    texto = _texto_de_los_documentos()
    assert Path(script).name in texto or script in texto


def test_lo_que_se_importa_esta_declarado():
    """matplotlib se usaba sin estar en ningún requirements: que no vuelva a pasar."""
    propios = {p.stem for p in ROOT.rglob("*.py") if ".git" not in p.parts}
    declarado = " ".join(f.read_text(encoding="utf-8").lower()
                         for f in ROOT.rglob("requirements*.txt"))
    importados = set()
    for p in ROOT.rglob("*.py"):
        if ".git" in p.parts or ".venv" in str(p):
            continue
        # Con ast, no con texto: `from healthy tissue.` dentro de una cadena no es un import.
        for nodo in ast.walk(ast.parse(p.read_text(encoding="utf-8"))):
            if isinstance(nodo, ast.Import):
                importados.update(a.name.split(".")[0] for a in nodo.names)
            elif isinstance(nodo, ast.ImportFrom) and nodo.level == 0 and nodo.module:
                importados.add(nodo.module.split(".")[0])
    externos = {m for m in importados
                if m not in propios and m not in sys.stdlib_module_names}
    assert sorted(m for m in externos if m not in declarado) == []


# El README promete "no re-identification of any kind" y el pipeline pseudonimiza su salida
# con _pseudo_id(); el repositorio tiene que nombrar los casos de una sola manera, en todas
# partes. Hasta 2026-12-22 nueve archivos llevaban el barcode en el nombre y otros diez lo
# llevaban dentro, incluidos 976 pares en scale_976/.
BARCODE = re.compile(r"TCGA-[0-9A-Z]{2}-[0-9A-Z]{4}")
# La variante con guion bajo viene de nombres de archivo (tcga_BH_A18H_...). Exige un dígito
# en el campo del participante —todo barcode TCGA lo lleva— para no cazar `lung_tcga_to_cptac`.
BARCODE_EN_NOMBRE = re.compile(
    r"tcga[-_]([0-9A-Z]{2})[-_]((?=[0-9A-Z]{4})[A-Z]*[0-9][0-9A-Z]*)(?![0-9A-Z])", re.I)


def _archivos_rastreados():
    salida = subprocess.run(["git", "ls-files", "-z"], cwd=ROOT,
                            capture_output=True, text=True, check=True).stdout
    return [ROOT / rel for rel in salida.split("\0") if rel]


def test_ningun_nombre_de_archivo_lleva_un_codigo_de_caso():
    """Un nombre de archivo con el barcode delata el caso aunque el contenido vaya limpio."""
    culpables = [p.relative_to(ROOT).as_posix() for p in _archivos_rastreados()
                 if BARCODE_EN_NOMBRE.search(p.name)]
    assert culpables == []


def test_ningun_archivo_rastreado_lleva_un_codigo_de_caso_dentro():
    """Los casos se nombran pseudo-<16 hex>; el barcode se recupera del file_id en el GDC."""
    culpables = {}
    for p in _archivos_rastreados():
        if not p.is_file():
            continue
        try:
            texto = p.read_text(encoding="utf-8")
        except (UnicodeDecodeError, ValueError):
            continue  # binario: no hay texto que revisar
        if p.name == Path(__file__).name:
            continue  # esta prueba escribe el patrón a propósito
        codigos = set(BARCODE.findall(texto)) | {
            f"TCGA-{a.upper()}-{b.upper()}" for a, b in BARCODE_EN_NOMBRE.findall(texto)}
        if codigos:
            culpables[p.relative_to(ROOT).as_posix()] = sorted(codigos)[:3]
    assert culpables == {}
