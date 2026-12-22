"""UI Streamlit, mocks, constructor HPA y pipeline TCGA."""
import io
import json
import logging
import os
import shutil
import sqlite3
import subprocess
import sys
from pathlib import Path

import pytest
from fastapi.testclient import TestClient
from streamlit.testing.v1 import AppTest

import agent_logic as A
import mock_main

ROOT = Path(__file__).resolve().parents[1]
WALL = ROOT / "analysis/results/five_event_wall_v2.json"


# ── UI ───────────────────────────────────────────────────────────────────────

def _app():
    at = AppTest.from_file(str(ROOT / "agent_core/app.py"), default_timeout=60).run()
    assert not at.exception
    return at


def _analizar(at, referencia=None):
    at.text_area[0].set_value("52F, TNBC")
    if referencia:
        tejido, laboratorio = referencia
        next(s for s in at.selectbox if s.label.startswith("Tissue")).set_value(tejido).run()
        next(s for s in at.selectbox if s.label.startswith("Laboratory")).set_value(laboratorio)
    next(b for b in at.button if "Run SNT" in b.label).click()
    at.run()
    assert not at.exception
    return {m.label: m.value for m in at.metric}


def test_ui_presenta_aco_como_exploratorio(http):
    at = _app()
    _analizar(at)
    panel = next(e for e in at.expander if e.label.startswith("🌀"))
    assert "exploratory, not calibrated" in panel.label
    tabla = panel.dataframe[0].value
    assert list(tabla["Hub"]) == ["PTEN", "VHL", "BRCA1"]   # sin repetir hubs
    assert tabla["Δ"].tolist() == ["-2.807 (2 points: fit not informative)", "not measurable",
                                   "-1.062 (2 points: fit not informative)"]
    visto = " ".join(e.value for tipo in (at.markdown, at.caption, at.metric) for e in tipo)
    assert "en riesgo" not in visto and "R²=1.00" not in tabla.to_string()
    assert "time series is synthetic" in visto


def test_ui_demo_y_wall_con_json_real(http):
    at = _app()
    assert any("combinaciones de 5 eventos" in m.value for m in at.markdown)
    metricas = _analizar(at)
    assert metricas["⚠️ Signature Pairs Matched"] == "8"
    assert metricas["📨 Notifications Sent"] == "3/3"


def test_ui_muestra_las_tablas_antes_que_la_ia(monkeypatch):
    """La IA falla a medias: lo que ya estaba en pantalla es lo que no tuvo que esperarla."""
    llamadas = []

    def ia_rota(report, notas, umbral):
        llamadas.append((report.patient_id, notas, umbral))
        raise RuntimeError("se cortó")

    monkeypatch.setattr(A, "write_report_and_notify", ia_rota)
    at = _app()
    at.text_area[0].set_value("52F, TNBC")
    next(b for b in at.button if "Run SNT" in b.label).click()
    at.run()
    assert [e.message for e in at.exception] == ["se cortó"]
    metricas = {m.label: m.value for m in at.metric}
    assert metricas["⚠️ Signature Pairs Matched"] == "8" and metricas["📨 Notifications Sent"] == "Pending"
    assert any("The AI report is being written" in i.value for i in at.info)
    assert any(b.label == "🔄 Refresh" for b in at.button)          # las demás pestañas tampoco esperan

    at.run()                                                        # otro clic no repite los avisos
    assert not at.exception and llamadas == [("DEMO-PX-001", "52F, TNBC", 2.5)]
    assert any("was not completed" in w.value for w in at.warning)


def test_ui_slider_de_umbral_cambia_el_resultado(http):
    at = _app()
    at.slider[0].set_value(4.0)
    assert _analizar(at)["⚠️ Signature Pairs Matched"] == "4"


def test_ui_no_cuenta_notificaciones_fallidas(monkeypatch):
    monkeypatch.setattr(A, "MOCK_SERVICE_URL", "http://127.0.0.1:9")
    assert _analizar(_app())["📨 Notifications Sent"] == "0/3"


class _Archivo(io.BytesIO):
    """Como el de Streamlit: cada archivo subido trae su identificador."""

    def __init__(self, csv):
        super().__init__(csv.encode())
        self.file_id = f"archivo-{csv}"


def _subir(monkeypatch, csv):
    monkeypatch.setattr("streamlit.file_uploader", lambda *a, **k: csv and _Archivo(csv))


def test_ui_otro_archivo_vacia_el_dia_y_conserva_el_tejido(http, monkeypatch):
    _subir(monkeypatch, "gene_id,tpm_value\nMYC,50\nCDK4,17\n")
    at = _app()
    at.text_input[0].set_value("PX-FECHAS")
    at.number_input[0].set_value(0)
    _analizar(at, ("kidney", "TCGA-KIRC"))
    assert A.load_samples("PX-FECHAS") == [(0, "TCGA-KIRC")]
    _subir(monkeypatch, None)                       # un instante sin archivo, como en el navegador
    at.run()
    _subir(monkeypatch, "gene_id,tpm_value\nMYC,90\nCDK4,17\n")
    at.run()
    assert at.number_input[0].value is None         # si heredara el 0, pisaría la primera muestra
    assert [s.value for s in at.selectbox[:2]] == ["kidney", "TCGA-KIRC"]
    at.number_input[0].set_value(0).run()
    assert any("already has a sample on day 0" in w.value for w in at.warning)
    at.number_input[0].set_value(90)
    _analizar(at)
    assert [x.day for x in at.session_state["last_report"].samples] == [0, 90]
    assert any("Samples over time" in m.value for m in at.markdown)


def test_ui_el_csv_cargado_manda_sobre_el_demo(http, monkeypatch):
    _subir(monkeypatch, "gene_id,tpm_value\nMYC,50\nCDK4,17\n")
    at = _app()
    at.text_input[0].set_value("PX-PROPIO")
    _analizar(at, ("kidney", "TCGA-KIRC"))
    report = at.session_state["last_report"]
    assert (report.patient_id, report.reference.reference_id) == ("PX-PROPIO", "TCGA-KIRC")


def test_ui_no_supone_el_tejido(http, monkeypatch):
    _subir(monkeypatch, "gene_id,tpm_value\nMYC,50\nCDK4,17\n")
    at = _app()
    at.text_input[0].set_value("PX-PROPIO")
    _analizar(at)
    assert any("Choose the tissue" in e.value for e in at.error)
    assert at.session_state["last_report"] is None
    assert A.load_patient_expression("PX-PROPIO") == {} and http.calls == {}


def test_ui_un_csv_no_pisa_al_paciente_demo(http, monkeypatch):
    _subir(monkeypatch, "gene_id,tpm_value\nMYC,50\nCDK4,17\n")
    antes = A.load_patient_expression("DEMO-PX-001")
    at = _app()
    _analizar(at)
    assert any("reserved for the demo" in e.value for e in at.error)
    assert at.session_state["last_report"] is None
    assert A.load_patient_expression("DEMO-PX-001") == antes


def test_ui_el_resultado_sigue_visible_al_mover_el_umbral(http):
    at = _app()
    _analizar(at)
    at.slider[0].set_value(4.0).run()
    assert {m.label: m.value for m in at.metric}["⚠️ Signature Pairs Matched"] == "8"
    assert any("|Z| > 2.5" in c.value for c in at.caption)
    assert any("TCGA-BRCA" in i.value and "not a diagnosis" in i.value for i in at.info)


def test_ui_un_error_no_apaga_las_otras_pestanas():
    at = _app()
    next(b for b in at.button if "Run SNT" in b.label).click()
    at.run()
    assert any("clinical notes" in e.value for e in at.error)
    assert any("combinaciones de 5 eventos" in m.value for m in at.markdown)


# ── Mocks ────────────────────────────────────────────────────────────────────

def test_wall_summary_con_json_real():
    body = TestClient(mock_main.app).get("/tcga/wall_summary").json()
    assert body["source"].endswith("five_event_wall_v2.json")
    top = body["cohorts"]["LUAD"][0]
    assert (top["n_patients"], top["pct"]) == (9, 1.5)
    assert {c: len(v) for c, v in body["cohorts"].items()} == dict.fromkeys(
        ("BRCA", "LUAD", "GBM", "COAD"), 3)


def test_wall_acepta_formato_de_snt_pipeline():
    assert mock_main._wall_rows([[["A", "B"], 4, 0.3]]) == [(["A", "B"], 4, 0.3)]


def test_mocks_no_registran_id_de_paciente(monkeypatch, caplog):
    monkeypatch.setattr(mock_main.time, "sleep", lambda _: None)
    client = TestClient(mock_main.app)
    with caplog.at_level(logging.DEBUG):
        for ruta, cuerpo in {
            "/jira/create_ticket": {"project": "G", "summary": "PX-SECRETO"},
            "/slack/notify_team": {"channel": "#g", "text": "PX-SECRETO"},
            "/email/notify_reporter": {"to": "a@b", "subject": "PX-SECRETO", "body": "PX-SECRETO"},
        }.items():
            assert client.post(ruta, json=cuerpo).status_code == 200
    assert "Email queued" in caplog.text
    assert "PX-SECRETO" not in caplog.text


# ── Scripts ──────────────────────────────────────────────────────────────────

def _script(path, *args, **env):
    return subprocess.run([sys.executable, str(path), *args], capture_output=True, text=True,
                          env={**os.environ, **{k: str(v) for k, v in env.items()}})


def test_cli_respeta_el_nivel_de_log(tmp_path):
    db = tmp_path / "v.db"
    entorno = {"SNT_DB_PATH": db, "SNT_DATA_DIR": tmp_path, "MOCK_SERVICE_URL": "http://127.0.0.1:9",
               "OPENROUTER_API_KEY": "", "TELEGRAM_BOT_TOKEN": "", "SNT_LOG_LEVEL": "ERROR"}
    assert _script(ROOT / "genomic_database/db_builder.py", **entorno).returncode == 0
    res = _script(ROOT / "agent_core/run_ingesta.py", "--patient", "DEMO-PX-001",
                  "--notes", "nota", **entorno)
    assert res.returncode == 0, res.stderr
    assert "MATCHED SIGNATURES (8)" in res.stdout
    assert "| INFO" not in res.stdout


def test_hpa_builder_es_idempotente(tmp_path):
    db = tmp_path / "hpa.db"
    conteos = []
    for _ in range(2):
        res = _script(ROOT / "genomic_database/hpa_db_builder.py", "--offline", SNT_DB_PATH=db)
        assert res.returncode == 0, res.stderr
        conn = sqlite3.connect(db)
        conteos.append([conn.execute(f"SELECT COUNT(*) FROM {t}").fetchone()[0] for t in (
            "hpa_protein_reference", "protein_baseline_stats", "disease_protein_snt_signatures")])
        conn.close()
    assert conteos == [[65, 59, 27]] * 2


@pytest.fixture
def tcga_env(tmp_path):
    return {"TCGA_DATA_DIR": tmp_path / "tcga", "SNT_OUT_DIR": tmp_path / "out",
            "SNT_LOG_DIR": tmp_path / "log", "SNT_PSEUDO_SALT": "sal"}


def test_pipeline_tcga_sin_datos_no_pisa_resultados(tcga_env):
    out = tcga_env["SNT_OUT_DIR"]
    out.mkdir()
    shutil.copy(ROOT / "analysis/results/pipeline_summary.json", out)
    antes = (out / "pipeline_summary.json").read_bytes()
    res = _script(ROOT / "analysis/snt_pipeline.py", **tcga_env)
    assert res.returncode == 1 and "Sin pacientes" in res.stderr
    assert [p.name for p in out.iterdir()] == ["pipeline_summary.json"]
    assert (out / "pipeline_summary.json").read_bytes() == antes


def test_pipeline_tcga_corre_con_pacientes_reales_del_repo(tcga_env):
    import csv
    import gzip
    destino = tcga_env["TCGA_DATA_DIR"] / "compressed/BRCA"
    destino.mkdir(parents=True)
    fuentes = sorted((ROOT / "analysis/real_patient_validation/round2/data").glob("*.csv"))
    for f in fuentes:
        caso = f.name.split("_")[0]
        with open(f) as src, gzip.open(destino / f"{caso}__x.csv.gz", "wt") as dst:
            w = csv.writer(dst)
            w.writerow(["gene_name", "tpm_unstranded"])
            w.writerows((r["gene_id"], r["tpm_value"]) for r in csv.DictReader(src))
    res = _script(ROOT / "analysis/snt_pipeline.py", **tcga_env)
    assert res.returncode == 0, res.stderr
    out = tcga_env["SNT_OUT_DIR"]
    en_json = {r["case_id"] for r in json.loads((out / "patient_anomalies.json").read_text())}
    conn = sqlite3.connect(out / "tcga_snt_results.db")
    en_sqlite = {r[0] for r in conn.execute("SELECT case_id FROM patient_anomalies")}
    conn.close()
    assert len(en_json) == len(fuentes) and en_json == en_sqlite  # un solo seudónimo
    assert not any("TCGA" in c for c in en_json)
