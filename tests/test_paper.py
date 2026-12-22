"""Manuscrito en español e inglés: las mismas cifras calculadas, las mismas citas y nada escrito a mano."""
import re
from pathlib import Path

import pytest

PAPER = Path(__file__).resolve().parents[1] / "paper"
ES, EN = ((PAPER / f).read_text(encoding="utf-8") for f in ("manuscrito.md", "manuscrito_en.md"))
REFS = re.compile(r"\n## (?:Referencias|References)\n")
# Parámetros del método y umbrales, no resultados. 0.990 y 0.992: analysis/validity_audit.
# 0.65 es el corte del control previo de analysis/hub_activity; 0.70 y 0.50, los de analysis/cross_lab.
FIJAS = {"0.01", "0.1", "2.5", "0.80", "0.05", "0.5", "0.990", "0.992", "0.65", "0.70", "0.50"}


def _claves(texto):
    return re.findall(r"\{\{(\w+)\}\}", texto)


def test_los_dos_idiomas_usan_las_mismas_cifras():
    assert sorted(_claves(ES)) == sorted(_claves(EN)) and len(_claves(ES)) > 100


def test_los_dos_idiomas_citan_lo_mismo():
    (cuerpo_es, refs_es), (cuerpo_en, refs_en) = REFS.split(ES), REFS.split(EN)
    citas = re.compile(r"\[\d[^\]]*\]")
    assert citas.findall(cuerpo_es) == citas.findall(cuerpo_en)
    assert refs_es.split("\n## ")[0] == refs_en.split("\n## ")[0]


@pytest.mark.parametrize("texto", [ES, EN], ids=["es", "en"])
def test_ninguna_cifra_de_resultados_escrita_a_mano(texto):
    cuerpo = REFS.split(texto)[0].replace("[10, 11;", "")
    assert set(re.findall(r"(?<![\d.])\d+\.\d+", cuerpo)) <= FIJAS
