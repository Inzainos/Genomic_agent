"""Índices de la BD: que existan, que se usen y que lleguen a una BD anterior."""
import pytest

import agent_logic as A
import db_builder

CONSULTAS = {
    "ix_timeseries_patient_timepoint":
        "SELECT gene_id, tpm_value FROM patient_expression_timeseries "
        "WHERE patient_id = 'P' AND timepoint = 3",
    "ix_baseline_chromosome":
        "SELECT hub_gene FROM baseline_network_reference WHERE chromosome = 'chr17'",
    "sqlite_autoindex_patient_expression_1":
        "SELECT gene_id, tpm_value FROM patient_expression WHERE patient_id = 'P'",
}


@pytest.mark.parametrize("indice", CONSULTAS)
def test_la_consulta_usa_su_indice(db, indice):
    plan = " ".join(r[3] for r in db.execute("EXPLAIN QUERY PLAN " + CONSULTAS[indice]))
    assert "SEARCH" in plan and indice in plan


def test_una_bd_anterior_recibe_los_indices_sin_perder_datos(db):
    tablas = ("patient_expression", "patient_expression_timeseries", "baseline_network_reference")
    antes = [db.execute(f"SELECT COUNT(*) FROM {t}").fetchone() for t in tablas]
    for indice in ("ix_timeseries_patient_timepoint", "ix_baseline_chromosome"):
        db.execute(f"DROP INDEX {indice}")
    for _ in range(2):
        db_builder.create_schema(db)
    indices = {r[0] for r in db.execute("SELECT name FROM sqlite_master WHERE type = 'index'")}
    assert {"ix_timeseries_patient_timepoint", "ix_baseline_chromosome"} <= indices
    assert [db.execute(f"SELECT COUNT(*) FROM {t}").fetchone() for t in tablas] == antes


def test_el_triage_no_abre_una_conexion_por_firma(monkeypatch):
    abiertas, original = [], A._get_connection
    monkeypatch.setattr(A, "_get_connection", lambda: abiertas.append(1) or original())
    expresion = A.load_patient_expression("DEMO-PX-001")
    abiertas.clear()
    assert A.run_level1_triage(expresion)
    assert len(abiertas) == 2
