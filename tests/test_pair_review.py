"""Las cifras de analysis/pair_review salen de sus archivos."""
import csv
import json
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parents[1] / "analysis/pair_review"


def rows(name):
    with open(HERE / name, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def test_decisions_match_results():
    count = Counter((r["list"], r["decision"]) for r in rows("pair_review.csv"))
    text = (HERE / "RESULTS.md").read_text(encoding="utf-8")
    for decision in ("se queda", "sigue en estudio", "se ajusta", "sale"):
        line = f"| {decision.capitalize()} | {count['SNT', decision]} | {count['elegida', decision]} |"
        assert line in text, line


def test_random_lists_match_results():
    data = json.loads((HERE / "pair_review_summary.json").read_text(encoding="utf-8"))
    text = (HERE / "RESULTS.md").read_text(encoding="utf-8")
    assert f"{data['total_samples']:,} muestras" in text
    for name in ("SNT", "elegida"):
        for key in ("K2_pairs", "K2_events", "K3_pairs"):
            v = data["lists"][name][key]
            assert f"| {v['real']} | {v['random_min']} / {v['random_mean']:.1f} / {v['random_max']} |" in text


def test_every_used_study_was_reviewed_and_linked():
    used, reviewed = rows("literature.csv"), rows("literature_reviewed.csv")
    ok = {(r["pair"], r["pmid"]) for r in reviewed if r["used"] == "1"}
    assert {(r["pair"], r["pmid"]) for r in used} == ok
    assert all(r["url"].startswith("https://") for r in used)
    assert all(r["reason_excluded"] not in ("", "PENDIENTE") for r in reviewed if r["used"] == "0")


def test_literature_counts_match_text():
    used = rows("literature.csv")
    text = (HERE / "LITERATURE.md").read_text(encoding="utf-8")
    snt = {r["pair"] for r in used if r["list"] == "SNT"}
    found = {r["pair"] for r in used if r["result"] != "ninguna"}
    results = {}
    for r in used:
        results.setdefault(r["pair"], []).append(r["result"])
    many = [p for p in snt if len(results[p]) > 1]
    flips = [p for p in snt if {"positiva", "inversa"} <= set(results[p])]
    assert f"en {len(found & snt)} de los 50 pares SNT" in text
    assert f"En {len(found - snt)} de los 50 elegidos" in text
    assert f"de {len(many)} pares SNT medidos" in text
    assert f"{sum(len(set(results[p])) > 1 for p in many)} dan resultados" in text
    assert len(flips) == 4 and all(p in text for p in flips)
