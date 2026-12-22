"""Subida de CSV: sanitizador → ingesta → análisis."""
import csv
import sys
from pathlib import Path

import pytest

import agent_logic
import run_ingesta
from data_sanitizer import HGNC_TO_PANEL, DataSanitizer

ROOT = Path(__file__).resolve().parents[1]
TCGA_CSV = ROOT / "analysis/real_patient_validation/pseudo-b83d7c602ac9b7c5_snt_panel_tpm.csv"


def clean(raw):
    df, report = DataSanitizer().sanitize(raw)
    return dict(zip(df["gene_id"], df["tpm_value"])), report


def test_ejemplo_del_quickguide():
    genes, report = clean("gene_id,tpm_value\nMYC,500.0\nTP53,15.0\nCDK4,310.0\nBRCA1,28.0\n")
    assert genes == {"MYC": 500.0, "TP53": 15.0, "CDK4": 310.0, "BRCA1": 28.0}
    assert report.rows_dropped == 0  # el encabezado no es una fila perdida


def test_encabezado_opcional_y_test_pad_de_la_ui():
    genes, report = clean("TPM-MYC,450.3\nNA,999\nCTRL_PROBE,0.1\nbrca1,30.4\nMYC,450.3\n")
    assert genes == {"MYC": 450.3, "BRCA1": 30.4}
    assert report.duplicates_removed == 1


def test_decimal_con_coma_entrecomillado():
    assert clean('MYC,"450,3"\nTP53,22.1\n')[0] == {"MYC": 450.3, "TP53": 22.1}


def test_columnas_extra_se_toman_por_nombre():
    raw = "sample,tpm_value,gene_id\nS1,450.3,MYC\nS1,22.1,TP53\n"
    assert clean(raw)[0] == {"MYC": 450.3, "TP53": 22.1}


@pytest.mark.parametrize("raw", [
    "MYC,450.3,7\nTP53,22.1,8\n",              # 3 columnas sin encabezado
    "MYC\t450.3\nTP53\t22.1\n",                # TSV
    "gene_id,tpm_value\nMYC,450,3\n",          # coma decimal sin comillas: ambiguo
    "",
])
def test_formato_ambiguo_se_rechaza_con_aviso(raw):
    genes, report = clean(raw)
    assert genes == {}
    assert report.warnings


@pytest.mark.parametrize("valor", ["-5", "inf", "abc", ""])
def test_tpm_invalido_es_faltante_no_cero(valor):
    genes, report = clean(f"MYC,{valor}\nTP53,22.1\n")
    assert genes == {"TP53": 22.1}
    assert report.rows_dropped == 1


def test_cero_medido_se_conserva():
    assert clean("MYC,0\nTP53,22.1\n")[0] == {"MYC": 0.0, "TP53": 22.1}


def test_cli_con_paciente_tcga_real(http):
    report = run_ingesta.run_single("TCGA", "nota", csv_path=TCGA_CSV, reference_id="TCGA-BRCA")
    assert report.error is None
    with open(TCGA_CSV) as f:
        esperado = {r["gene_id"]: float(r["tpm_value"]) for r in csv.DictReader(f)}
    assert agent_logic.load_patient_expression("TCGA") == pytest.approx(esperado)
    assert any(m.confirmed for m in report.triage_matches)


@pytest.mark.parametrize("contenido", [None, "MYC\t1\n"])
def test_cli_no_analiza_otros_datos_si_el_csv_falla(tmp_path, monkeypatch, http, contenido):
    path = tmp_path / "x.csv"
    if contenido is not None:
        path.write_text(contenido)
    agent_logic.ingest_csv_expression("PX", "MYC,50\nCDK4,17\n")
    monkeypatch.setattr(sys, "argv", ["run_ingesta.py", "--patient", "PX", "--csv", str(path),
                                      "--reference", "TCGA-BRCA"])
    with pytest.raises(SystemExit) as exc:
        run_ingesta.main()
    assert exc.value.code == 1
    assert http.calls == {}  # ni LLM ni notificaciones


def test_csv_con_simbolos_hgnc_evalua_lo_mismo_que_el_panel(http):
    demo = agent_logic.load_patient_expression("DEMO-PX-001")
    hgnc = {panel: oficial for oficial, panel in HGNC_TO_PANEL.items()}
    raw = "gene_id,tpm_value\n" + "\n".join(f"{hgnc.get(g, g)},{v}" for g, v in demo.items())
    genes, _ = clean(raw)
    assert genes == demo


def test_recargar_paciente_reemplaza_el_perfil_anterior():
    agent_logic.ingest_csv_expression("PX", "MYC,100\nCDK4,9999\n")
    agent_logic.ingest_csv_expression("PX", "MYC,50\n")
    assert agent_logic.load_patient_expression("PX") == {"MYC": 50.0}


def test_csv_sin_filas_validas_no_borra_el_perfil():
    antes = agent_logic.load_patient_expression("DEMO-PX-001")
    assert agent_logic.ingest_csv_expression("DEMO-PX-001", "basura") == 0
    assert agent_logic.load_patient_expression("DEMO-PX-001") == antes
