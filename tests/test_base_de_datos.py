"""Índices y tablas normalizadas: que se usen, que no se contradigan y que migren."""
import sqlite3

import pytest

import agent_logic as A
import db_builder

CONSULTAS = {
    "ix_timeseries_patient_timepoint":
        "SELECT gene_id, tpm_value FROM patient_expression_timeseries "
        "WHERE patient_id = 'P' AND timepoint = 3",
    "ix_genes_chromosome":
        "SELECT gene FROM genes WHERE chromosome = 'chr17'",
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
    for indice in ("ix_timeseries_patient_timepoint", "ix_genes_chromosome"):
        db.execute(f"DROP INDEX {indice}")
    for _ in range(2):
        db_builder.create_schema(db)
    indices = {r[0] for r in db.execute("SELECT name FROM sqlite_master WHERE type = 'index'")}
    assert {"ix_timeseries_patient_timepoint", "ix_genes_chromosome"} <= indices
    assert [db.execute(f"SELECT COUNT(*) FROM {t}").fetchone() for t in tablas] == antes


def test_el_triage_no_abre_una_conexion_por_firma(monkeypatch):
    abiertas, original = [], A._get_connection
    monkeypatch.setattr(A, "_get_connection", lambda: abiertas.append(1) or original())
    expresion = A.load_patient_expression("DEMO-PX-001")
    abiertas.clear()
    assert A.run_level1_triage(expresion)
    assert len(abiertas) == 2


COPIAS = """
    SELECT (SELECT COUNT(*) FROM disease_snt_signatures s LEFT JOIN diseases d USING (disease_name)
            LEFT JOIN genes g ON g.gene = s.hub_gene_id
            WHERE d.evidence_tier IS NOT s.evidence_tier OR d.active IS NOT s.active
               OR d.retired_reason IS NOT s.retired_reason OR g.chromosome IS NOT s.chromosome),
           (SELECT COUNT(*) FROM baseline_network_reference b LEFT JOIN genes g ON g.gene = b.hub_gene
            WHERE g.chromosome IS NOT b.chromosome)
"""


def test_un_cambio_llega_a_todas_las_copias(db):
    assert db.execute(COPIAS).fetchone() == (0, 0)
    db.execute("UPDATE diseases SET active = 0, retired_reason = 'prueba' WHERE disease_name LIKE 'Breast%'")
    db.execute("UPDATE genes SET chromosome = 'chrZ' WHERE gene = 'TP53'")
    assert db.execute(COPIAS).fetchone() == (0, 0)
    db.commit()
    assert not [s for s in A.load_disease_signatures() if s["disease_name"].startswith("Breast")]
    assert {p["hub_gene"] for p in A.load_baseline_for_chromosome("chrZ")} == {"TP53"}


@pytest.mark.parametrize("cambio", [
    "UPDATE disease_snt_signatures SET active = 0 WHERE disease_name LIKE 'Breast%'",
    "UPDATE disease_snt_signatures SET chromosome = 'chrZ' WHERE hub_gene_id = 'TP53'",
    "UPDATE baseline_network_reference SET chromosome = 'chrZ' WHERE hub_gene = 'TP53'",
])
def test_no_se_puede_contradecir_a_la_tabla_duena(db, cambio):
    with pytest.raises(sqlite3.IntegrityError, match="columna copiada"):
        db.execute(cambio)


def test_todo_paciente_con_datos_queda_registrado(db):
    A.ingest_csv_expression("PX-NUEVO", "gene_id,tpm_value\nMYC,50")
    db.execute("INSERT INTO patient_expression_timeseries (patient_id, gene_id, timepoint, tpm_value) "
               "VALUES ('PX-SERIE', 'MYC', 0, 1)")
    assert {r[0] for r in db.execute("SELECT patient_id FROM patients")} == {
        "DEMO-PX-001", "PX-NUEVO", "PX-SERIE"}
