"""Referencias por tejido y laboratorio: BD, conteo contra el corte y elección obligatoria."""
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pytest

import agent_logic as A
import db_builder
import run_ingesta

ANALYSIS = Path(__file__).resolve().parents[1] / "analysis"
DATA = json.loads(db_builder.REFERENCES_PATH.read_text())
IDS = [r["id"] for r in DATA["references"]]
C = DATA["log2_pseudocount"]


def publicado(path, *keys):
    data = json.loads((ANALYSIS / path).read_text())
    for k in keys:
        data = data[k]
    return data


def muestra(ref, panel, desviados):
    """Perfil con exactamente `desviados` pares fuera de rango y el resto cerca de su media."""
    pares = {k: r for k, r in ref.pairs[panel].items() if r["mean_log2_ratio"] is not None}
    genes = sorted({g for k in pares for g in k})
    uso = Counter(g for k in pares for g in k)
    # La red tiene ciclos: el perfil más cercano a todas las medias sale por mínimos cuadrados.
    m, y = np.zeros((len(pares), len(genes))), np.zeros(len(pares))
    for i, ((hub, sat), r) in enumerate(pares.items()):
        m[i, genes.index(sat)], m[i, genes.index(hub)] = 1 / r["std_log2_ratio"], -1 / r["std_log2_ratio"]
        y[i] = r["mean_log2_ratio"] / r["std_log2_ratio"]
    x = dict(zip(genes, np.linalg.lstsq(m, y, rcond=None)[0]))
    hojas = [(sat, r["std_log2_ratio"]) for (_, sat), r in pares.items() if uso[sat] == 1]
    assert len(hojas) >= desviados
    for sat, sd in hojas[:desviados]:  # mover una hoja solo cambia su par
        x[sat] += 8 * sd
    base = 19 - max(x.values())  # por debajo del tope de TPM del limpiador
    perfil = {g: float(2 ** (v + base) - C) for g, v in x.items()}
    assert min(perfil.values()) > 0
    return perfil


def test_la_bd_trae_todas_las_referencias_del_archivo(db):
    assert [r["reference_id"] for r in A.list_references()] and len(IDS) == 38
    for r in DATA["references"]:
        ref = A.load_reference(r["id"])
        assert (ref.tissue, ref.source, ref.n_healthy) == (r["tissue"], r["source"], r["n_healthy"])
        assert {p: len(v) for p, v in ref.pairs.items()} == {"SNT": 50, "SELECTED": 50}
        assert set(ref.pairs["SNT"]) == set(db_builder.BASELINE_LOG2)
        assert all(v["hub_mean_tpm"] is not None for p in ref.pairs.values() for v in p.values()
                   if v["mean_log2_ratio"] is not None)


def test_los_cortes_y_detecciones_son_los_publicados():
    casos = {
        "TCGA-KIRC": ("pan_cancer/pan_cancer_summary.json", "E4_variation_between_patients", "KIRC"),
        "CPTAC-3-KIDNEY": ("external_validation/external_validation_summary.json", "V1_by_tissue", "KIDNEY", "snt"),
        "GSE201284-prostate": ("prostate_validation/prostate_summary.json", "S1_by_study", "GSE201284", "snt"),
        "GSE165512-colon": ("ibd_validation/ibd_summary.json", "I1_by_study", "GSE165512_colon", "snt"),
        "GSE54456-skin": ("disease_validation/disease_summary.json", "D_diseases", "by_group",
                          "psoriasis_GSE54456", "snt")}
    for rid, ruta in casos.items():
        ref, row = A.load_reference(rid), publicado(*ruta)
        assert ref.cutoffs["SNT"]["cut_pairs"] == row["cut_pairs"]
        assert ref.cutoffs["SNT"]["healthy_max"] == row["healthy"]["max"]
        assert ref.performance["SNT"][0]["detected_pct"] == row["tumor_detected_pct"]


def test_los_pares_elegidos_no_presumen_deteccion_en_tcga():
    """Se eligieron con esos tumores: un AUC ahí saldría inflado."""
    for rid in IDS:
        ref = A.load_reference(rid)
        assert bool(ref.performance["SELECTED"]) == (not rid.startswith("TCGA-"))
        assert ref.performance["SNT"]


def test_sembrar_dos_veces_da_lo_mismo_y_no_toca_lo_demas(db):
    tablas = [t for t, in db.execute("SELECT name FROM sqlite_master WHERE type='table' "
                                     "AND name NOT LIKE 'sqlite_%'")]

    def foto():
        return {t: db.execute(f"SELECT COUNT(*) FROM {t}").fetchone() for t in tablas}
    antes = foto()
    db_builder.create_schema(db)
    assert db_builder.seed_tissue_references(db) == 38
    assert foto() == antes


def test_el_corte_decide_y_lo_faltante_no_cuenta_como_sano():
    ref = A.load_reference("TCGA-KIRC")
    corte = ref.cutoffs["SNT"]["cut_pairs"]
    for n, arriba in ((0, False), (corte - 1, False), (corte, True)):
        snt, elegidos = A.score_panels(muestra(ref, "SNT", n), ref)
        assert (snt.deviated, snt.missing, snt.above_cut) == (n, 0, arriba)
        assert elegidos.missing > 0 and elegidos.above_cut is None
    vacia = A.score_panels({"MYC": 1.0}, ref)[0]
    assert (vacia.deviated, vacia.above_cut, vacia.missing) == (0, None, 50)


def test_un_par_que_el_laboratorio_no_midio_no_se_puntua(db):
    ref = A.load_reference("GSE150910-lung")
    assert A.score_panels({}, ref)[0].evaluable == 44
    sin = next(k for k, r in ref.pairs["SNT"].items() if r["mean_log2_ratio"] is None)
    assert A.run_level2_block_scanner({sin[0]: 1.0, sin[1]: 5000.0}, set(), None, ref.pairs["SNT"]) == []


def test_cada_tejido_usa_su_propia_media(http):
    """La media del riñón es normal en riñón y anormal con la referencia de mama."""
    rinon = A.load_reference("TCGA-KIRC")
    csv = "\n".join(f"{g},{v!r}" for g, v in muestra(rinon, "SNT", 0).items())
    propio = A.run_full_analysis("PX", "nota", csv, reference_id="TCGA-KIRC")
    ajeno = A.run_full_analysis("PX", "nota", csv, reference_id="TCGA-BRCA")
    assert propio.panel_scores[0].above_cut is False
    assert not propio.orphan_anomalies and not any(m.confirmed for m in propio.triage_matches)
    assert ajeno.panel_scores[0].above_cut is True


@pytest.mark.parametrize("rid,mensaje", [(None, "Choose the healthy reference"),
                                         ("NO-EXISTE", "Unknown healthy reference")])
def test_sin_referencia_no_se_analiza_ni_se_guarda(http, rid, mensaje):
    report = A.run_full_analysis("PX", "nota", "MYC,50\nCDK4,17\n", reference_id=rid)
    assert mensaje in report.error and http.calls == {}
    assert A.load_patient_expression("PX") == {}
    report = A.run_full_analysis(A.DEMO_PATIENT, "nota", "MYC,50\nCDK4,17\n")
    assert "Choose the healthy reference" in report.error


def _cli(monkeypatch, *args):
    monkeypatch.setattr(sys, "argv", ["run_ingesta.py", *args])
    run_ingesta.main()


@pytest.mark.parametrize("args", [
    ["--patient", "PX"], ["--patient", "PX", "--csv", "x.csv"], ["--watch", "entrada"],
    ["--patient", "PX", "--reference", "NO-EXISTE"],
    ["--csv", "x.csv", "--reference", "TCGA-BRCA"],  # pisaría al paciente demo
])
def test_cli_exige_referencia(http, monkeypatch, tmp_path, args):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit) as exc:
        _cli(monkeypatch, *args)
    assert exc.value.code == 2 and http.calls == {} and not list(tmp_path.iterdir())


def test_cli_lista_y_exporta_la_referencia(http, monkeypatch, capsys, tmp_path):
    _cli(monkeypatch, "--list-references")
    salida = capsys.readouterr().out
    assert all(rid in salida for rid in IDS)
    ref, out = A.load_reference("CPTAC-3-KIDNEY"), tmp_path / "r.json"
    (tmp_path / "m.csv").write_text("gene_id,tpm_value\n" + "\n".join(
        f"{g},{v!r}" for g, v in muestra(ref, "SELECTED", 12).items()))
    _cli(monkeypatch, "--patient", "PX", "--csv", str(tmp_path / "m.csv"),
         "--reference", "CPTAC-3-KIDNEY", "--json-out", str(out))
    data = json.loads(out.read_text())
    assert data["reference"]["reference_id"] == "CPTAC-3-KIDNEY"
    elegidos = data["panel_scores"][1]
    assert (elegidos["panel"], elegidos["deviated"], elegidos["above_cut"]) == ("SELECTED", 12, True)


def test_avisos_y_prompt_llevan_la_referencia_y_no_un_diagnostico(http, monkeypatch):
    monkeypatch.setattr(A, "OPENROUTER_KEY", "clave-de-prueba")
    ref = A.load_reference("TCGA-KIRC")
    csv = "\n".join(f"{g},{v!r}" for g, v in muestra(ref, "SNT", 2).items())
    A.run_full_analysis("PX", "nota", csv, reference_id="TCGA-KIRC")
    jira = next(v["json"] for k, v in http.calls.items() if "jira" in k)
    assert "TCGA-KIRC" in jira["summary"] and jira["priority"] == "Medium"
    assert "Cancer" not in jira["summary"] and "Carcinoma" not in jira["summary"]
    assert "72 controles sanos" in http.prompt and "kidney" in http.prompt
    assert "does NOT rule out disease" in http.prompt
