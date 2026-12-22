"""Motor: Z sobre log2 de la razón, dirección de la firma y firmas retiradas."""
import math
import sqlite3

import pytest

import agent_logic as A
import db_builder

C = db_builder.LOG2_PSEUDOCOUNT
LOG2 = db_builder.BASELINE_LOG2


def perfil(hub, sat, z, hub_tpm=50.0):
    """Expresión de dos genes cuya razón cae exactamente en el Z pedido."""
    mean, sd = LOG2[hub, sat]
    return {hub: hub_tpm, sat: 2 ** (mean + z * sd) * (hub_tpm + C) - C}


def firma(expr, disease, hub, sat, **kw):
    return next(m for m in A.run_level1_triage(expr, **kw)
                if (m.disease_name, m.hub_gene, m.satellite_gene) == (disease, hub, sat))


@pytest.mark.parametrize("z", [-4.0, -1.0, 0.0, 1.0, 4.0])
def test_z_recupera_el_valor_construido(z):
    m = firma(perfil("MYC", "CDK4", z), "Breast_Cancer_Basal_TNBC", "MYC", "CDK4")
    assert m.detected_z_score == pytest.approx(z, abs=1e-3)


def test_todos_los_pares_pueden_detectar_una_caida():
    for hub, sat in LOG2:
        caidas = A.run_level2_block_scanner({hub: 50.0, sat: 0.0}, set())
        assert [(a.hub_gene, a.anomaly_type) for a in caidas] == [(hub, "SATELLITE_CAPTURE")], sat


@pytest.mark.parametrize("disease,hub,sat,signo", [
    ("Breast_Cancer_Basal_TNBC", "MYC", "CDK4", +1),      # LEAPFROG
    ("Glioblastoma_GBM", "EGFR", "PIK3CA", -1),           # SATELLITE_CAPTURE
])
def test_firma_exige_su_direccion(disease, hub, sat, signo):
    assert firma(perfil(hub, sat, 4 * signo), disease, hub, sat).confirmed
    assert not firma(perfil(hub, sat, -4 * signo), disease, hub, sat).confirmed


def test_hub_collapse_acepta_ambos_signos():
    for z in (-4, 4):
        assert firma(perfil("PTEN", "MTOR", z), "Glioblastoma_GBM", "PTEN", "MTOR").confirmed


def test_par_desviado_contra_su_firma_aparece_en_nivel_2(http):
    expr = perfil("EGFR", "PIK3CA", 4)
    A.ingest_csv_expression("PX", "\n".join(f"{g},{v!r}" for g, v in expr.items()))
    report = A.run_full_analysis("PX", "nota", reference_id="TCGA-BRCA")
    assert not any(m.confirmed for m in report.triage_matches)
    assert [(a.hub_gene, a.satellite_gene, a.anomaly_type) for a in report.orphan_anomalies] == [
        ("EGFR", "PIK3CA", "LEAPFROG")]


def test_hub_en_cero_medido_se_puntua_y_ausente_no():
    medido = A.run_level2_block_scanner({"MYC": 0.0, "CDK4": 20.0}, set())
    assert [(a.hub_gene, a.anomaly_type) for a in medido] == [("MYC", "LEAPFROG")]
    assert math.isinf(medido[0].ratio_patient)
    assert A.run_level2_block_scanner({"CDK4": 20.0}, set()) == []
    assert A.run_level2_block_scanner({"MYC": 0.0, "CDK4": 0.0}, set()) == []


def test_firmas_5ew_retiradas_pero_conservadas(db):
    filas = db.execute("SELECT active, COUNT(*), COUNT(retired_reason) "
                       "FROM disease_snt_signatures GROUP BY active").fetchall()
    assert filas == [(0, 19, 19), (1, 25, 0)]
    assert len(A.load_disease_signatures()) == 25


def test_toda_firma_activa_tiene_baseline_log2():
    for s in A.load_disease_signatures():
        assert (s["hub_gene_id"], s["satellite_gene_id"]) in LOG2


def test_par_sintetico_no_se_puntua():
    assert ("NRAS", "PI3K") not in LOG2
    assert A.run_level2_block_scanner({"NRAS": 1.0, "PI3K": 5000.0}, set()) == []


def test_migra_una_bd_del_esquema_anterior(tmp_path):
    conn = sqlite3.connect(tmp_path / "vieja.db")
    conn.executescript("""
        CREATE TABLE baseline_network_reference (id INTEGER PRIMARY KEY AUTOINCREMENT,
            hub_gene TEXT NOT NULL, satellite_gene TEXT NOT NULL, mean_ratio REAL NOT NULL,
            std_dev_ratio REAL NOT NULL, chromosome TEXT NOT NULL DEFAULT 'unknown',
            created_at TEXT, UNIQUE(hub_gene, satellite_gene));
        INSERT INTO baseline_network_reference (hub_gene, satellite_gene, mean_ratio, std_dev_ratio)
            VALUES ('MYC', 'CDK4', 0.3867, 0.2195);
        CREATE TABLE disease_snt_signatures (id INTEGER PRIMARY KEY AUTOINCREMENT,
            disease_name TEXT NOT NULL, hub_gene_id TEXT NOT NULL, satellite_gene_id TEXT NOT NULL,
            expected_anomaly TEXT NOT NULL, chromosome TEXT NOT NULL DEFAULT 'unknown',
            confidence_score REAL NOT NULL DEFAULT 0.80, created_at TEXT);
        INSERT INTO disease_snt_signatures (disease_name, hub_gene_id, satellite_gene_id, expected_anomaly)
            VALUES ('LUAD_5EW_ATM_hub', 'ATM', 'BRAF', 'LEAPFROG');
    """)
    for _ in range(2):  # idempotente
        db_builder.create_schema(conn)
        db_builder.seed_baseline(conn)
        db_builder.seed_disease_signatures(conn)
    assert conn.execute("SELECT mean_log2_ratio, std_log2_ratio FROM baseline_network_reference "
                        "WHERE hub_gene='MYC' AND satellite_gene='CDK4'").fetchone() == LOG2["MYC", "CDK4"]
    assert conn.execute("SELECT active, COUNT(*) FROM disease_snt_signatures GROUP BY active"
                        ).fetchall() == [(0, 19), (1, 25)]
    conn.close()


def test_prompt_no_permite_leer_las_firmas_como_diagnostico(http, monkeypatch):
    monkeypatch.setattr(A, "OPENROUTER_KEY", "clave-de-prueba")
    A.run_full_analysis("DEMO-PX-001", "nota")
    assert "NUNCA como diagnóstico" in http.prompt
    assert "2,746" not in http.prompt
