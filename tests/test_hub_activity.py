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
