"""IA por OpenCode: ruta sin herramientas, espera del catálogo, errores claros y sin cambio de proveedor."""
import json
import logging
from pathlib import Path

import pytest
import requests

import agent_logic as A

ROOT = Path(__file__).resolve().parents[1]
MODELO = "nvidia/minimaxai/minimax-m3.1-flash"
CLAVE = "clave-opencode-de-prueba"


class Servidor:
    """Contesta las respuestas pedidas, en orden; la última se repite."""

    def __init__(self, *respuestas):
        self.respuestas, self.llamadas = list(respuestas), []

    def post(self, url, **kwargs):
        if "/api/experimental/" not in url:
            raise requests.exceptions.ConnectionError("sin avisos en esta prueba")
        self.llamadas.append((url, kwargs))
        codigo, cuerpo = self.respuestas.pop(0) if len(self.respuestas) > 1 else self.respuestas[0]
        resp = requests.Response()
        resp.status_code, resp.url = codigo, url
        resp._content = cuerpo.encode() if isinstance(cuerpo, str) else json.dumps(cuerpo).encode()
        return resp


@pytest.fixture
def opencode(monkeypatch):
    def montar(*respuestas):
        servidor = Servidor(*respuestas)
        monkeypatch.setattr(A, "OPENCODE_URL", "http://opencode:4096")
        monkeypatch.setattr(A, "OPENCODE_PASSWORD", CLAVE)
        monkeypatch.setattr(A, "OPENROUTER_KEY", "otra-clave")
        monkeypatch.setattr(A, "LLM_MODEL", MODELO)
        monkeypatch.setattr(A.time, "sleep", lambda s: None)
        monkeypatch.setattr(A.requests, "post", servidor.post)
        return servidor
    return montar


NO_LISTO = (404, {"_tag": "ModelNotFoundError", "message": "Model not found"})


def test_usa_la_ruta_sin_sesion_ni_herramientas(opencode):
    servidor = opencode((200, {"data": {"text": "reporte"}}))
    assert A.run_full_analysis(A.DEMO_PATIENT, "nota clínica").llm_diagnosis == "reporte"
    (url, kw), = servidor.llamadas
    assert url == "http://opencode:4096/api/experimental/generate/text"
    assert kw["auth"] == ("opencode", CLAVE)
    assert kw["json"]["model"] == {"providerID": "nvidia", "id": "minimaxai/minimax-m3.1-flash"}
    assert "nota clínica" in kw["json"]["prompt"] and set(kw["json"]) == {"model", "prompt"}


def test_espera_a_que_cargue_el_catalogo(opencode):
    servidor = opencode(NO_LISTO, NO_LISTO, (200, {"data": {"text": "reporte"}}))
    assert A.run_full_analysis(A.DEMO_PATIENT, "nota").llm_diagnosis == "reporte"
    assert len(servidor.llamadas) == 3


@pytest.mark.parametrize("respuesta,pista", [
    (NO_LISTO, "OPENCODE_MODEL and NVIDIA_API_KEY"),
    ((401, {"_tag": "UnauthorizedError"}), "OPENCODE_SERVER_PASSWORD"),
    ((502, {"_tag": "ProviderRequestError", "reason": "authentication"}), "NVIDIA_API_KEY"),
    ((502, {"_tag": "ProviderRequestError", "reason": "rate_limit"}), "usage limit"),
    ((500, "<html>"), "HTTP 500"),
    ((200, {"data": {"text": " "}}), "empty report"),
    ((200, {"data": {"text": None}}), "parsing error"),
    ((200, {"otra": 1}), "parsing error"),
    ((200, "<html>"), "still valid"),
])
def test_un_fallo_dice_que_revisar_y_no_cambia_de_proveedor(opencode, caplog, respuesta, pista):
    servidor = opencode(respuesta)
    with caplog.at_level(logging.DEBUG):
        report = A.run_full_analysis(A.DEMO_PATIENT, "nota")
    assert report.llm_diagnosis.startswith("⚠️") and pista in report.llm_diagnosis
    assert report.panel_scores and report.triage_matches
    assert len(servidor.llamadas) == (A.OPENCODE_ATTEMPTS if respuesta is NO_LISTO else 1)
    assert CLAVE not in caplog.text and CLAVE not in report.llm_diagnosis


def test_sin_contrasena_no_se_envia_nada(opencode, monkeypatch):
    servidor = opencode((200, {"data": {"text": "reporte"}}))
    monkeypatch.setattr(A, "OPENCODE_PASSWORD", "")
    assert "OPENCODE_SERVER_PASSWORD not configured" in A.run_full_analysis(A.DEMO_PATIENT, "n").llm_diagnosis
    assert servidor.llamadas == [] and A.llm_status() == (False, f"OpenCode · {MODELO}")


def test_el_contenedor_usa_el_mismo_modelo_y_niega_toda_herramienta():
    config = json.loads((ROOT / "opencode/opencode.json").read_text())
    assert config["model"] == MODELO
    assert config["permissions"] == [{"action": "*", "resource": "*", "effect": "deny"}]
    compose = (ROOT / "docker-compose.yml").read_text()
    servicio = compose.split("\n  opencode:\n")[1].split("\n  # ── 4.")[0]
    assert "ports:" not in servicio and "volumes:" not in servicio
    assert MODELO in compose


def test_el_texto_lleva_los_pares_mas_desviados_y_el_total():
    huerfanos = [A.SNTAnomaly(chromosome="chr1", hub_gene="HUB", satellite_gene=f"SAT{i}", z_score=z,
                              anomaly_type="LEAPFROG" if z > 0 else "SATELLITE_CAPTURE",
                              ratio_patient=1.0, ratio_healthy=1.0, source="ORPHAN_L2")
                 for i, z in enumerate([2.6] * 11 + [-9.5])]
    texto = A._build_llm_prompt("DEMO", "", [], huerfanos, reference=A.load_reference("TCGA-BRCA"), panel_scores=[])
    assert "Z=-9.500" in texto and "12 in total, the 10 with the largest |Z| listed" in texto
    assert "under 600 words" in texto


TEXTO = "Z=+7.670 y 4.4% de los sanos; corte 8"


def test_resultado_simple_usa_el_modo_rapido(opencode):
    servidor = opencode((200, {"data": {"text": "Z = 7,67 y 4,4 %"}}))
    assert A._write_report(TEXTO, simple=True) == "Z = 7,67 y 4,4 %"
    assert [k["json"]["model"].get("variant") for _, k in servidor.llamadas] == ["none"]


@pytest.mark.parametrize("rapido", [
    (200, {"data": {"text": "no distingue推進 de enfermedad"}}),
    (200, {"data": {"text": "detecta 99.9 %"}}),
    (200, {"data": {"text": " "}}),
    (400, {"_tag": "InvalidRequestError"}),
])
def test_un_reporte_rapido_malo_se_reescribe_en_modo_completo(opencode, rapido):
    servidor = opencode(rapido, (200, {"data": {"text": "Z=+7.670"}}))
    assert A._write_report(TEXTO, simple=True) == "Z=+7.670"
    assert [k["json"]["model"].get("variant") for _, k in servidor.llamadas] == ["none", None]


def test_un_reporte_completo_malo_se_muestra_con_aviso(opencode):
    servidor = opencode((200, {"data": {"text": "detecta 99.9 %"}}))
    texto = A._write_report(TEXTO, simple=False)
    assert "review before using" in texto and "99.9" in texto.split("\n")[0] and len(servidor.llamadas) == 1


def test_la_revision_acepta_redondeos_versiones_y_letras_griegas():
    assert A.check_report("SNT v2.7.1: Δ=−7.7, Π_θ, 4,40 %, año 2026, 1.ª, TPM µ", TEXTO) == []
