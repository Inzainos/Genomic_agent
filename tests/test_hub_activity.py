"""El protocolo de actividad del hub dice las mismas cifras que la red que deja fija."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parents[1] / "analysis/hub_activity"
DATA = json.loads((HERE / "network.json").read_text(encoding="utf-8"))
TEXT = " ".join((HERE / "PROTOCOL.md").read_text(encoding="utf-8").split())


def test_network_matches_protocol():
    net = DATA["network"]
    assert min(map(len, net.values())) >= 25
    assert all(s != h and v in (1, -1) for h, t in net.items() for s, v in t.items())
    edges, satellites = sum(map(len, net.values())), len(set().union(*net.values()))
    assert f"**{len(net)} hubs y {edges:,} conexiones** con {satellites} satélites" in TEXT
    n = DATA["targets_per_hub"]
    assert f"media {n['mean']}, mínimo {n['min']:.0f}, máximo {n['max']:.0f}" in TEXT
    assert f"hasta {100 * DATA['overlap']['max']:.0f} %" in TEXT
    assert f"los {DATA['hubs_with_10']} hubs con 10 satélites" in TEXT


def test_snt_hubs_left_out_are_declared():
    snt = DATA["snt_hubs"]
    assert len(snt) == 14
    assert sorted(h for h in snt if h in DATA["network"]) == ["BRCA1", "MYC", "TP53"]
    few = TEXT.split("TP53. ")[1].split(" tienen pocos")[0]
    none = TEXT.split("tienen pocos. ")[1].split(" no tienen ninguno")[0]
    assert all(h in few for h, n in snt.items() if 0 < n < 25)
    assert all(h in none for h, n in snt.items() if n == 0)


def results():
    return (json.loads((HERE / "hub_activity_summary.json").read_text(encoding="utf-8")),
            " ".join((HERE / "RESULTS.md").read_text(encoding="utf-8").replace("−", "-").replace("–", "-").split()))


def test_results_match_files():
    data, text = results()
    k1 = data["control"]["K1"]
    assert not k1["passes"] and "no se cumplió" in text.lower()
    for key, label in (("activity", "Actividad por satélites"), ("rna", "ARN de TP53")):
        v = k1[key]
        assert f"| {label} | {v['mean']:.3f} / {v['min']:.3f} / {v['max']:.3f} |" in text
    for name, q in data["questions"].items():
        assert f"**{q['auc_confirmation']:.3f}** (IC 95 % {q['ci'][0]:.3f}-{q['ci'][1]:.3f})" in text
        r = q["rewired"]
        assert f"{r['mean']:.3f} / {r['min']:.3f} / {r['max']:.3f} | p = {r['p']:.3f}" in text
        for study, v in q["by_study"].items():
            assert f"| {v:.3f} |" in text or name == "T1"
        section = text.split(f"## {name} - ")[1].split("## ")[0]
        assert f"**A1: {q['A1']}.**" in section, name


def test_no_rule_is_claimed_without_evidence():
    data, text = results()
    for name, q in data["questions"].items():
        assert not q["A2"], name  # ninguna pregunta cumplió A2
        assert not any(v["better"] for k, v in q["A3"].items() if "pares" in k), name
    assert "no quedó demostrado" in text


def test_cross_validated_pairs_are_declared():
    data, text = results()
    for group in data["descriptive"].values():
        for v in group["cross_validated"].values():
            assert f"| {v:.3f} |" in text
