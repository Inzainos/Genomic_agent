"""Comparación de los pares de TP53 con y sin mutación (analysis/tp53_status)."""
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pytest

FOLDER = Path(__file__).resolve().parent.parent / "analysis" / "tp53_status"


@pytest.fixture(scope="module")
def study():
    spec = importlib.util.spec_from_file_location("run_tp53_status", FOLDER / "run_tp53_status.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def test_unknown_status_is_never_wild_type(study):
    status = {"a": {"mutated": False, "kinds": []}, "b": None,
              "c": {"mutated": True, "kinds": ["missense_variant"]},
              "d": {"mutated": True, "kinds": ["stop_gained"]}}
    ids = ["a", "b", "c", "d", "sin_registro"]
    assert study.split(ids, status) == ([0], [2, 3])
    assert study.split(ids, status, "missense_variant") == ([0], [2])


def simulate(study, linked):
    """Gen 0 = hub, 1 a 9 = satélites, el resto al azar; 60 tumores sin mutación y 60 con ella."""
    rng = np.random.default_rng(3)
    d, var = [], []
    for _ in range(4):
        x = rng.normal(5, 1, (120, 200)).astype(np.float32)
        if linked:
            x[:60, 1:10] += x[:60, [0]]
        zw, zm, v = study.difference(x, list(range(60)), list(range(60, 120)), 0)
        d.append(zw - zm)
        var.append([v])
    fakes = rng.integers(10, 200, (500, 9))
    return study.main_rule(np.array(d), np.array(var), np.arange(1, 10), fakes)


def test_finds_a_link_lost_by_mutation(study):
    r = simulate(study, linked=True)
    assert r["passes"] and r["D"] > .5


def test_does_not_invent_a_link(study):
    r = simulate(study, linked=False)
    assert not r["passes"] and abs(r["D"]) < .15


def test_results_match_files():
    data = json.loads((FOLDER / "tp53_status_summary.json").read_text(encoding="utf-8"))
    text = (FOLDER / "RESULTS.md").read_text(encoding="utf-8").replace("−", "-")
    for block in ("M1", "missense_only"):
        for v in data[block].values():
            assert f"{v['D']:.3f} | {v['random_mean']:.3f} / {v['random_min']:.3f} / {v['random_max']:.3f} |" in text
    for side, name in (("discovery", "Descubrimiento (TCGA)"), ("confirmation", "Confirmación (CPTAC-3)")):
        used = [c for c in data["n"].values() if c["side"] == side and c["used"]]
        wild, mutated = (sum(c[k] for c in used) for k in ("wild_type", "mutated"))
        assert f"| {name} | {len(used)} | {wild} | {mutated} |" in text
    for pair, v in data["pairs"].items():
        line = next(x for x in text.split("\n") if x.startswith(f"| {pair} |"))
        assert line.endswith(f"| {'sí' if v['M2'] else 'no'} | {'sí' if v['M3'] else 'no'} |"), line
        assert f"| {v['p_confirmation']:.3f} |" in line, line
