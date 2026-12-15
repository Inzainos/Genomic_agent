"""Pipeline: LLM, ACO-A, tier de evidencia y secretos en logs."""
import logging

import pytest
import requests

import agent_logic as A

DEMO = "DEMO-PX-001"
TOKEN = "111111:TOKEN-DE-PRUEBA"


@pytest.fixture
def llm_key(monkeypatch):
    monkeypatch.setattr(A, "OPENROUTER_KEY", "clave-de-prueba")


def test_prompt_incluye_todos_los_resultados_aco(http, llm_key):
    report = A.run_full_analysis(DEMO, "nota")
    assert report.aco_results
    for aco in report.aco_results:
        assert f"Hub={aco.hub_gene} | Mode={aco.collapse_mode}" in http.prompt
    assert "snapshot-only analysis" not in http.prompt


def test_prompt_no_presenta_r2_de_dos_puntos_como_evidencia(http, llm_key):
    A.run_full_analysis(DEMO, "nota")
    assert "R² no informativo: 2 puntos" in http.prompt
    assert "R²=1.00" not in http.prompt


@pytest.mark.parametrize("error", [
    requests.exceptions.ConnectionError("sin red"),
    requests.exceptions.Timeout("lento"),
    requests.exceptions.JSONDecodeError("no es JSON", "<html>", 0),
])
def test_fallo_del_llm_no_pierde_el_analisis(http, llm_key, error):
    http.llm_error = error
    report = A.run_full_analysis(DEMO, "nota")
    assert report.llm_diagnosis.startswith("⚠️")
    assert report.triage_matches and report.orphan_anomalies
    assert set(report.notification_ids) == {"jira", "slack", "email"}


@pytest.mark.parametrize("body", [{}, {"choices": []}, {"choices": None},
                                  {"choices": [{"message": {"content": None}}]}])
def test_respuesta_llm_malformada(http, llm_key, body):
    http.llm_body = body
    assert A.run_full_analysis(DEMO, "nota").llm_diagnosis.startswith("⚠️")


def test_triage_usa_el_tier_de_la_bd(db):
    # Las firmas 5EW no tienen par en el baseline de producción; se añade uno
    # solo en esta BD temporal para poder evaluar una de ellas.
    db.execute("INSERT INTO baseline_network_reference "
               "(hub_gene, satellite_gene, mean_ratio, std_dev_ratio) VALUES ('ATM','BRAF',1,0.1)")
    db.commit()
    matches = A.run_level1_triage({"ATM": 10.0, "BRAF": 20.0, "MYC": 10.0, "CDK4": 10.0})
    tiers = {m.disease_name: m.evidence_tier for m in matches}
    assert tiers == {"LUAD_5EW_ATM_hub": "EMPIRICAL_5EVENT",
                     "Breast_Cancer_Basal_TNBC": "CURATED_LITERATURE"}


@pytest.fixture
def telegram(monkeypatch):
    monkeypatch.setattr(A, "TELEGRAM_TOKEN", TOKEN)
    monkeypatch.setattr(A, "TELEGRAM_CHAT_ID", "1")


def test_token_no_llega_al_log_con_error_http(telegram, monkeypatch, caplog):
    def post(url, **_):
        resp = requests.Response()
        resp.status_code, resp.reason, resp.url = 401, "Unauthorized", url
        return resp

    monkeypatch.setattr(A.requests, "post", post)
    with caplog.at_level(logging.DEBUG):
        assert A.notify_telegram("x") is False
    assert "HTTP 401" in caplog.text
    assert TOKEN not in caplog.text


def test_token_no_llega_al_log_sin_conexion(telegram, monkeypatch, caplog):
    real_post = requests.post
    # Puerto local cerrado: excepción genuina de urllib3, con la ruta en el texto.
    monkeypatch.setattr(A.requests, "post", lambda url, **k: real_post(
        url.replace("https://api.telegram.org", "http://127.0.0.1:9"), json={}, timeout=2))
    with caplog.at_level(logging.DEBUG):
        assert A.notify_telegram("x") is False
    assert "Telegram notification failed" in caplog.text
    assert TOKEN not in caplog.text
