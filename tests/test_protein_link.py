"""El protocolo de proteínas dice las mismas cifras que los archivos que lo respaldan."""
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parents[1] / "analysis/protein_link"
COHORTS = json.loads((HERE / "cohorts.json").read_text())
COVERAGE = json.loads((HERE / "coverage.json").read_text())
TEXT = " ".join((HERE / "PROTOCOL.md").read_text().split())


def test_patients_per_cohort_match():
    for part, group in COHORTS.items():
        for name, c in group.items():
            row = re.search(rf"\({name}\) \| {c['pdc_study_id']} \| (\d+) \| (\d+) \|", TEXT)
            assert row, f"{part}/{name} no está en el protocolo"
            assert [int(x) for x in row.groups()] == [
                len(c["tumor"]), COVERAGE["paired_patients"][f"{part}/{name}"]]


def test_confirmatory_patients_are_new():
    def cases(part):
        return {p for c in COHORTS[part].values() for kind in ("tumor", "normal") for p in c[kind]}
    assert cases("discovery").isdisjoint(cases("confirmatory"))


def test_network_counts_match():
    n = COVERAGE["networks"]
    t = n["TRRUST"]
    assert f"{t['hubs']} hubs y {t['edges']:,} conexiones" in TEXT
    assert f"{t['testable_hubs']} hubs y {t['testable_edges']:,} conexiones" in TEXT
    assert f"SNT ({n['SNT']['testable_edges']} de 50 pares con hub evaluable)" in TEXT
    assert f"elegida ({n['SELECTED']['testable_edges']} de 50)" in TEXT


def test_reused_rna_is_declared():
    used = json.loads((HERE.parent / "external_validation/cohorts.json").read_text())
    used = {f for group in used.values() for kind in ("tumor", "normal") for f in group[kind]}
    for part, words in (("discovery", "descubrimiento"), ("confirmatory", "confirmación")):
        files = [p["rna"] for c in COHORTS[part].values() for k in ("tumor", "normal")
                 for p in c[k].values()]
        assert re.search(rf"{sum(f in used for f in files)} de los {len(files):,} "
                         rf"(archivos )?de {words}", TEXT)
