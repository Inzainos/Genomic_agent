"""Las cifras de analysis/cross_lab salen de sus archivos."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parents[1] / "analysis/cross_lab"
DATA = json.loads((HERE / "cross_lab_summary.json").read_text(encoding="utf-8"))
GROUPS = json.loads((HERE / "groups.json").read_text(encoding="utf-8"))
TEXT = " ".join((HERE / "RESULTS.md").read_text(encoding="utf-8").replace("–", "-").split())
PROTOCOL = " ".join((HERE / "PROTOCOL.md").read_text(encoding="utf-8").split())


def test_part1_table_matches():
    for way, v in DATA["part1"].items():
        row = f"| {way} | " if way != DATA["chosen"] else f"| **{way}** | "
        line = next(x for x in TEXT.split(row)[1:] if True)
        assert f"{v['auc']:.3f}" in line[:120], way
        for study, auc in v["by_study"].items():
            assert f"| {auc:.3f} " in line[:120] or f"| {auc:.3f} |" in line[:120], (way, study)


def test_chosen_way_follows_the_tie_rule():
    order = ["M0", "M1", "M2", "M3"]
    top = max(v["auc"] for v in DATA["part1"].values())
    expected = next(m for m in order if DATA["part1"][m]["auc"] >= top - .01)
    assert DATA["chosen"] == expected
    assert f"**Se eligió {expected}.**" in TEXT


def test_part2_matches_and_is_not_oversold():
    p = DATA["part2"]
    assert p["verdict"] == "mejora parcial" and "mejora parcial" in TEXT
    assert f"**{p['auc']:.3f}** (IC 95 % {p['ci'][0]:.3f}-{p['ci'][1]:.3f})" in TEXT
    assert p["auc"] > p["C2_marker_only"]["auc"]  # la actividad gana al gen de inflamación
    assert .4 < p["C1_shuffled_labels"]["mean"] < .6  # sin fuga
    for study, auc in p["by_study"].items():
        assert f"| {study} | {GROUPS[study]['CD']['samples']} | {GROUPS[study]['UC']['samples']} | {auc:.3f} |" in TEXT


def test_new_studies_were_untouched_and_counts_are_fixed():
    old = json.loads((HERE.parent / "hub_activity/groups.json").read_text(encoding="utf-8"))
    used = {x for s in old for k in old[s] if k != "note" for x in old[s][k]["gsm"]}
    new = {x for s in GROUPS for k in ("CD", "UC", "healthy") for x in GROUPS[s][k]["gsm"]}
    assert not (new & used)
    for study, group in GROUPS.items():
        for kind in ("CD", "UC", "healthy"):
            assert len(group[kind]["gsm"]) == group[kind]["samples"]
        assert f"| {study}" in PROTOCOL
