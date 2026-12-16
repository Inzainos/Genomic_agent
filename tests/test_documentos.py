"""Los documentos son un contrato: lo que nombran debe existir en el programa."""
import re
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
