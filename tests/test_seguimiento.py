"""Seguimiento por fechas, ACO-A con series reales y exportación."""
import json

import pytest

import agent_logic as A
import run_ingesta

REF = "TCGA-BRCA"


def perfil(**cambios):
    """Muestra sintética: cada hub y satélite en el centro sano, salvo los cambios pedidos."""
    ref = A.load_reference(REF).pairs["SNT"]
    tpm = {}
    for (hub, sat), r in ref.items():
        if r["mean_log2_ratio"] is None:
            continue
        tpm.setdefault(hub, 50.0)
        tpm.setdefault(sat, (tpm[hub] + 0.01) * 2 ** r["mean_log2_ratio"] - 0.01)
    return {**tpm, **cambios}


def csv(tpm):
    return "gene_id,tpm_value\n" + "\n".join(f"{g},{v}" for g, v in tpm.items())


def analizar(tpm, dia=None, paciente="PX-7", ref=REF):
    return A.run_full_analysis(paciente, "nota", csv_content=csv(tpm), reference_id=ref, sample_day=dia)


def sano(gen):
    return next(r["hub_mean_tpm"] for (h, _), r in A.load_reference(REF).pairs["SNT"].items() if h == gen)


def test_compara_las_fechas_con_la_misma_referencia(http):
    primera = analizar(perfil(), 0)
    assert primera.error is None and primera.samples == []
    segunda = analizar(perfil(PTEN=0.5), 90)
    assert [s.day for s in segunda.samples] == [0, 90]
    antes, despues = (s.scores[0].deviated for s in segunda.samples)
    assert antes == primera.panel_scores[0].deviated < despues == segunda.panel_scores[0].deviated
    ticket = next(v for k, v in http.calls.items() if "jira" in k)["json"]
    assert f"day 0: {antes}, day 90: {despues}" in json.dumps(ticket)


def test_repetir_un_dia_lo_reemplaza_y_no_lo_duplica(http):
    analizar(perfil(), 0)
    analizar(perfil(PTEN=0.5), 90)
    corregida = analizar(perfil(), 90)
    assert [s.day for s in corregida.samples] == [0, 90]
    assert corregida.samples[0].scores[0].deviated == corregida.samples[1].scores[0].deviated


def test_no_compara_fechas_de_laboratorios_distintos(http, db):
    analizar(perfil(), 0)
    otra = next(r["reference_id"] for r in A.list_references() if r["reference_id"] != REF)
    assert REF in analizar(perfil(PTEN=0.5), 90, ref=otra).error
    assert A.load_samples("PX-7") == [(0, REF)]                       # lo rechazado no se guarda
    assert A.load_patient_expression("PX-7")["PTEN"] == 50.0


@pytest.mark.parametrize("dia", [-1, float("nan"), float("inf")])
def test_dia_invalido_no_se_guarda(http, dia):
    assert "0 or more" in analizar(perfil(), dia).error
    assert A.load_patient_expression("PX-7") == {}


def test_el_dia_exige_un_csv(http):
    assert "needs the CSV" in A.run_full_analysis(A.DEMO_PATIENT, "nota", sample_day=3).error


def test_aco_ajusta_la_serie_real_desde_que_cae_el_hub(http):
    h = sano("PTEN")
    # Cae debajo de 10 % el día 30 y después sigue 0.3·h·τ^-0.5.
    for dia, tpm in [(0, h), (30, 0.09 * h)] + [(30 + t, 0.3 * h * t ** -0.5) for t in (16, 36, 64, 100)]:
        reporte = analizar(perfil(PTEN=tpm), dia)
    aco = next(a for a in reporte.aco_results if a.hub_gene == "PTEN")
    assert aco.tau_points == [-30, 0, 16, 36, 64, 100]
    assert aco.delta == pytest.approx(-0.5, abs=1e-3) and aco.fit_is_informative and aco.trigger == "abrupt"


def test_aco_no_llama_colapso_a_un_hub_que_no_cayo(http):
    h = sano("PTEN")
    for dia in (0, 30, 60):
        reporte = analizar(perfil(PTEN=0.5 * h, MTOR=5000.0), dia)
    aco = next(a for a in reporte.aco_results if a.hub_gene == "PTEN")
    assert aco.collapse_mode == "Not_Collapsed" and aco.delta != aco.delta


def test_una_muestra_sin_fecha_no_usa_el_seguimiento_guardado(http):
    h = sano("PTEN")
    for dia in (0, 30):
        analizar(perfil(PTEN=0.05 * h), dia)
    suelta = analizar(perfil(PTEN=0.05 * h))
    assert suelta.samples == [] and all(a.tau_points == [] for a in suelta.aco_results)


def test_un_gen_que_falta_no_cuenta_como_ganancia():
    assert A.find_absorber("PTEN", {"AKT1": 1.0}, {"AKT1": 2.0, "MTOR": 900.0}) == ("AKT1", 1.0)


def test_json_valido_con_aco_y_fechas(http, tmp_path, capsys):
    for dia, tpm in ((0, 50.0), (90, 0.5)):
        archivo, salida = tmp_path / f"{dia}.csv", tmp_path / f"{dia}.json"
        archivo.write_text(csv(perfil(PTEN=tpm)))
        run_ingesta.run_single("PX-8", "nota", csv_path=archivo, json_out=salida, reference_id=REF, sample_day=dia)
    datos = json.loads(salida.read_text(), parse_constant=lambda c: pytest.fail(f"JSON no válido: {c}"))
    assert datos["sample_day"] == 90 and [s["day"] for s in datos["samples_over_time"]] == [0, 90]
    assert datos["aco_exploratory"] and all(a["delta_r2"] is None for a in datos["aco_exploratory"])
    assert "SAMPLES OVER TIME" in capsys.readouterr().out
