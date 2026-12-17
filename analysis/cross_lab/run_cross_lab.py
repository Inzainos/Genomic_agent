#!/usr/bin/env python3
"""
run_cross_lab.py — Análisis fijado en PROTOCOL.md
=================================================
    python run_cross_lab.py   # → cross_lab_summary.json y cross_lab.csv

Parte 1 elige la forma de pasar de un laboratorio a otro; parte 2 la prueba una sola vez en los dos
estudios nunca usados. Usa lo ya descargado.
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / d) for d in ("hub_activity", "pan_cancer")]
import run_hub_activity as A  # noqa: E402
from run_pan_cancer import auc  # noqa: E402

D, E, P, C = A.D, A.E, A.P, A.C
KNOWN = A.READY  # hub_activity_ready
NEW = A.V.T.I.CACHE / "cross_lab_ready"
SEED, BOOTS, MARKER = 20261224, 2000, "S100A8"
PART1 = ["GSE193677_rectum", "GSE117993", "GSE111889", "GSE165512"]
PART2 = ["GSE83687", "GSE166925"]
WAYS = ["M0", "M1", "M2", "M3"]


def bowel(name, folder):
    return {k: np.load(folder / f"{name}.{v}.npy") for k, v in
            (("healthy", "healthy"), ("A", "CD"), ("B", "UC"))}


def studies():
    return {**{s: bowel(s, KNOWN) for s in PART1}, **{s: bowel(s, NEW) for s in PART2}}


def features(data, names, net):
    """{estudio: {A, B}: actividad de cada hub} con los genes que miden todos los estudios."""
    keep = np.ones(len(names), bool)
    for g in data.values():
        keep &= A.usable(g)
    keep_index = {}
    for i, g in enumerate(np.flatnonzero(keep)):
        keep_index.setdefault(names[g], i)
    hubs = [h for h in net if sum(s in keep_index for s in net[h]) >= A.MIN_TARGETS]
    M = A.weights(net, keep_index, hubs, int(keep.sum()))
    out, marker = {}, {}
    for s, g in data.items():
        r = A.ranks(g, keep)
        out[s] = {k: v @ M for k, v in r.items()}
        marker[s] = {k: v[:, [keep_index[MARKER]]] for k, v in r.items()}
    return out, marker, hubs, int(keep.sum())


def center(act, way):
    """M2 y M3 centran y escalan cada actividad dentro de su estudio, sin mirar el diagnóstico."""
    if way in ("M0", "M1"):
        return act
    out = {}
    for s, g in act.items():
        both = np.vstack([g["A"], g["B"]])
        mean, scale = both.mean(0), both.std(0)
        scale = np.where(scale > 0, scale, 1)
        out[s] = {k: (v - mean) / scale for k, v in g.items()}
    return out


def train(act, where, way):
    """Discriminante aprendido en los estudios de `where`."""
    if way == "M0":  # un solo laboratorio: el más grande de los disponibles
        where = [max(where, key=lambda s: len(act[s]["A"]) + len(act[s]["B"]))]
    means = {k: np.mean([act[s][k].mean(0) for s in where], 0) for k in ("A", "B")}
    cov = np.mean([np.atleast_2d(np.cov(act[s][k], rowvar=False)) for s in where for k in ("A", "B")], 0)
    shrink = 1.0 if way == "M3" else A.SHRINK
    cov = (1 - shrink) * cov + shrink * np.diag(np.diag(cov))
    return np.linalg.solve(cov, means["A"] - means["B"])


def evaluate(act, w, where):
    return {s: auc(act[s]["A"] @ w, act[s]["B"] @ w) for s in where}


def labs(data):
    """C3: qué tanto se parecen los sanos de cada laboratorio al del estudio donde más se aprende."""
    from scipy import stats
    base = np.log2(data["GSE193677_rectum"]["healthy"] + C).mean(0)
    out = {}
    for s, g in data.items():
        if s == "GSE193677_rectum":
            continue
        mean = np.log2(g["healthy"] + C).mean(0)
        ok = np.isfinite(mean) & np.isfinite(base)
        out[s] = round(float(stats.spearmanr(base[ok], mean[ok]).statistic), 3)
    return out


def main():
    rng = np.random.default_rng(SEED)
    names, index, panel = A.genes()
    net = json.loads((HERE.parent / "hub_activity/network.json").read_text())["network"]
    data = studies()
    act, marker, hubs, genes = features(data, names, net)
    print("hubs", len(hubs), "genes usables", genes, flush=True)
    out = {"hubs": len(hubs), "genes": genes,
           "n": {s: {k: len(v) for k, v in g.items()} for s, g in data.items()}, "part1": {}, "part2": {}}

    # Parte 1: dejar un estudio fuera entre los cuatro conocidos
    rows = []
    for way in WAYS:
        moved = center({s: act[s] for s in PART1}, way)
        by_study = {}
        for left in PART1:
            w = train(moved, [s for s in PART1 if s != left], way)
            by_study[left] = round(evaluate(moved, w, [left])[left], 3)
        out["part1"][way] = {"auc": round(float(np.mean(list(by_study.values()))), 3), "by_study": by_study}
        rows += [{"part": 1, "way": way, "study": s, "auc": v} for s, v in by_study.items()]
        print("parte 1", way, out["part1"][way], flush=True)
    best = max(WAYS, key=lambda m: (round(out["part1"][m]["auc"], 2), -WAYS.index(m)))
    top = max(out["part1"][m]["auc"] for m in WAYS)
    chosen = next(m for m in WAYS if out["part1"][m]["auc"] >= top - .01)  # empate: la más simple
    out["chosen"] = chosen
    print("forma elegida:", chosen, "(mejor por AUC:", best, ")", flush=True)

    # Parte 2: una sola vez, en los dos estudios nunca usados
    moved = center(act, chosen)
    w = train(moved, PART1, chosen)
    scores = {s: {k: moved[s][k] @ w for k in ("A", "B")} for s in PART2}
    by_study = {s: round(auc(g["A"], g["B"]), 3) for s, g in scores.items()}
    real = float(np.mean(list(by_study.values())))
    boot = []
    for _ in range(BOOTS):
        boot.append(np.mean([auc(scores[s]["A"][rng.integers(0, len(scores[s]["A"]), len(scores[s]["A"]))],
                                 scores[s]["B"][rng.integers(0, len(scores[s]["B"]), len(scores[s]["B"]))])
                             for s in PART2]))
    boot = np.array(boot)
    # C1: etiquetas revueltas al entrenar
    shuffled = []
    for i in range(50):
        draw = np.random.default_rng([SEED, i])
        fake = {}
        for s in PART1:
            pool = np.vstack([moved[s]["A"], moved[s]["B"]])
            p = draw.permutation(len(pool))
            fake[s] = {"A": pool[p[:len(moved[s]["A"])]], "B": pool[p[len(moved[s]["A"]):]]}
        fw = train(fake, PART1, chosen)
        shuffled.append(np.mean([auc(moved[s]["A"] @ fw, moved[s]["B"] @ fw) for s in PART2]))
    # C2: solo el gen de inflamación
    gene = center({s: marker[s] for s in PART1 + PART2}, chosen)
    gw = train({s: gene[s] for s in PART1}, PART1, chosen)
    gene_auc = {s: round(auc(gene[s]["A"] @ gw, gene[s]["B"] @ gw), 3) for s in PART2}
    out["part2"] = {"auc": round(real, 3), "by_study": by_study,
                    "ci": [round(float(x), 3) for x in np.percentile(boot, [2.5, 97.5])],
                    "verdict": "la corrección sirve" if real >= .7 and np.percentile(boot, 2.5) > .5 else
                               "mejora parcial" if real >= .6 else "no se arregla así",
                    "C1_shuffled_labels": A.spread(shuffled),
                    "C2_marker_only": {"gene": MARKER, "by_study": gene_auc,
                                       "auc": round(float(np.mean(list(gene_auc.values()))), 3)},
                    "C3_healthy_profiles": labs(data)}
    rows += [{"part": 2, "way": chosen, "study": s, "auc": v} for s, v in by_study.items()]
    rows += [{"part": 2, "way": f"solo {MARKER}", "study": s, "auc": v} for s, v in gene_auc.items()]
    print("parte 2", out["part2"], flush=True)

    # descriptivo: la misma forma en pulmón, de TCGA a CPTAC
    lung = A.questions()["T1"]
    lung = {**lung["discovery"], **lung["confirmation"]}
    lact, _, lhubs, _ = features(lung, names, net)
    lmoved = center(lact, chosen)
    lw = train({s: lmoved[s] for s in ["TCGA_LUNG"]}, ["TCGA_LUNG"], chosen)
    out["descriptive"] = {"lung_tcga_to_cptac": round(evaluate(lmoved, lw, ["CPTAC_LUNG"])["CPTAC_LUNG"], 3),
                          "lung_hubs": len(lhubs)}
    print("descriptivo", out["descriptive"], flush=True)
    with open(HERE / "cross_lab.csv", "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, rows[0])
        writer.writeheader()
        writer.writerows(rows)
    (HERE / "cross_lab_summary.json").write_text(json.dumps(out, ensure_ascii=False, indent=1) + "\n")


if __name__ == "__main__":
    main()
