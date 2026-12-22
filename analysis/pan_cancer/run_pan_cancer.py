#!/usr/bin/env python3
"""
run_pan_cancer.py — Análisis fijado en PROTOCOL.md
==================================================
H1 separación tumor-sano por tejido, H2 contra redes al azar, H3 contra un solo gen,
H4 falsos positivos; E1–E5 exploratorios. Guarda agregados y el conteo de pares por
muestra (patient_scores.csv), nunca la expresión.

    python download_cohorts.py && python run_pan_cancer.py
"""
import csv
import json
import re
import sys
from pathlib import Path

import numpy as np

import download_cohorts as D

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "genomic_database"), str(ROOT / "agent_core")]
from data_sanitizer import canonical_gene  # noqa: E402
from db_builder import BASELINE_LOG2, LOG2_PSEUDOCOUNT as C  # noqa: E402

Z, FOLDS, BOOTS, RANDOM_NETS = 2.5, 5, 2000, 1000
SEEN = "BRCA"  # ya visto antes del protocolo: se reporta, no confirma
MARKERS = ("PLK1", "TOP2A", "MKI67")


def auc(pos, neg):
    """P(tumor > sano) + ½·P(empate)."""
    neg = np.sort(neg)
    return (np.searchsorted(neg, pos, "left") + np.searchsorted(neg, pos, "right")).mean() / (2 * len(neg))


def pair_z(x, ref, hub, sat):
    """Z por muestra y par. NaN si hub y satélite miden 0 (razón indefinida)."""
    def ratio(m):
        h, s = m[:, hub], m[:, sat]
        return np.where((h <= 0) & (s <= 0), np.nan, np.log2((s + C) / (h + C)))
    base = ratio(ref)
    sd = np.nanstd(base, axis=0, ddof=1)
    return (ratio(x) - np.nanmean(base, axis=0)) / np.where(sd > 0, sd, np.nan)


def gene_z(x, ref, gene):
    """|Z| de cada gen en log2, con la misma referencia que los pares."""
    base = np.log2(ref[:, gene] + C)
    return np.abs((np.log2(x[:, gene] + C) - base.mean(0)) / base.std(0, ddof=1))


def count(z):
    return (np.abs(z) > Z).sum(1)


def folds(n, rng):
    return np.array_split(rng.permutation(n), FOLDS)


def cv_scores(normal, tumor, parts, score):
    """[(puntaje de tumores, puntaje de sanos no vistos)] por grupo."""
    out = []
    for test in parts:
        ref = np.delete(normal, test, axis=0)
        out.append((score(tumor, ref), score(normal[test], ref)))
    return out


def cv_auc(scores):
    return float(np.mean([auc(t, n) for t, n in scores]))


def boot_auc(scores, rng):
    """Remuestrea pacientes: los tumores son los mismos en todos los grupos."""
    t = rng.integers(0, len(scores[0][0]), len(scores[0][0]))
    return float(np.mean([auc(s[t], n[rng.integers(0, len(n), len(n))]) for s, n in scores]))


def holm(p):
    order, out, worst = sorted(p, key=p.get), {}, 0.0
    for i, k in enumerate(order):
        worst = max(worst, min(1.0, p[k] * (len(p) - i)))
        out[k] = worst
    return out


def stage_group(stage):
    """'Stage IIIA' → 'III'. None si no hay etapa publicada."""
    m = re.match(r"Stage (IV|I{1,3})", stage or "")
    return m.group(1) if m else None


def spread(tumor, healthy):
    """Variación entre pacientes y % detectado con a lo más 5 % de sanos por encima."""
    cut = min(c for c in range(int(healthy.max()) + 2) if (healthy >= c).mean() <= .05)
    def summary(v):
        return {"mean": round(float(v.mean()), 1), **dict(zip(
            ("min", "q1", "median", "q3", "max"),
            np.percentile(v, [0, 25, 50, 75, 100]).round(1).tolist()))}
    return {"cut_pairs": cut, "healthy_above_cut_pct": round(100 * float((healthy >= cut).mean()), 1),
            "tumor_detected_pct": round(100 * float((tumor >= cut).mean()), 1),
            "tumor": summary(tumor), "healthy": summary(healthy)}


def age_group(age):
    return None if age is None else "<50" if age < 50 else "50-64" if age < 65 else "65+"


def by_group(score, info, cut):
    """Mediana de pares y % sobre el corte en cada grupo clínico."""
    out = {}
    for field, f in (("stage", stage_group), ("sex", str), ("age", age_group),
                     ("race", str), ("ethnicity", str)):
        values = [f(i[field]) for i in info]
        out[field] = {str(v): {"n": values.count(v), "median_pairs": float(np.median(sel)),
                               "detected_pct": round(100 * float((sel >= cut).mean()))}
                      for v in sorted(set(values), key=str)
                      for sel in [score[[x == v for x in values]]]}
    return out


def band_shift(rows, with_stage, rng):
    """Pares que se mueve la banda por factor, dentro del mismo tejido. [efecto, IC 95 %]"""
    races = ("black or african american", "asian")
    names = ["age_per_decade", "male", *(f"race_{r}" for r in races)] + ["stage_step"] * with_stage
    y, x, tissue = [], [], []
    for p, score, i in rows:
        stage = stage_group(i["stage"])
        if i["age"] is None or i["sex"] is None or i["race"] not in ("white", *races) \
                or (with_stage and stage is None):
            continue
        y.append(score)
        x.append([i["age"] / 10, i["sex"] == "male", *(i["race"] == r for r in races)]
                 + ([("I", "II", "III", "IV").index(stage)] if with_stage else []))
        tissue.append(p)
    y, x, tissue = np.array(y, float), np.array(x, float), np.array(tissue)
    members = [np.flatnonzero(tissue == p) for p in sorted(set(tissue))]

    def fit(groups):  # centrar por tejido equivale a un efecto fijo de tejido
        cx = np.concatenate([x[g] - x[g].mean(0) for g in groups])
        cy = np.concatenate([y[g] - y[g].mean() for g in groups])
        return np.linalg.lstsq(cx, cy, rcond=None)[0]
    effect = fit(members)
    boots = np.array([fit([rng.choice(g, len(g)) for g in members]) for _ in range(BOOTS)])
    return {"n": len(y), "n_by_race": {r: int(x[:, 2 + k].sum()) for k, r in enumerate(races)},
            **{n: [round(float(effect[k]), 2), *np.percentile(boots[:, k], [2.5, 97.5]).round(2).tolist()]
               for k, n in enumerate(names)}}


def random_network(panel, decile, allowed, rng):
    """Cada gen del panel → otro codificante del mismo decil, sin repetir."""
    swap = {}
    used = set()
    for g in panel:
        pool = [i for i in allowed[decile[g]] if i not in used]
        swap[g] = int(rng.choice(pool))
        used.add(swap[g])
    return swap


def main():
    genes = [canonical_gene(name) for _, name in json.loads((D.CACHE / "genes.json").read_text())]
    index = {}
    for i, g in enumerate(genes):
        index.setdefault(g, i)
    pairs = list(BASELINE_LOG2)
    hub, sat = (np.array([index[p[k]] for p in pairs]) for k in (0, 1))
    groups = D.cohorts()
    data = {p: {k: np.stack([np.load(D.CACHE / f"{f}.npy") for f in ids]).astype(float)
                for k, ids in g.items()} for p, g in groups.items()}
    confirm = [p for p in data if p != SEEN]
    rng = np.random.default_rng(D.SEED)
    parts = {p: folds(len(g["normal"]), rng) for p, g in data.items()}
    out = {"n": {p: {k: len(v) for k, v in g.items()} for p, g in data.items()}, "pairs": len(pairs)}

    # H1, H3 y H4
    real, boots, h1, e4, rows, shift = {}, {}, {}, {}, [], {"tumor": [], "normal": []}
    info = D.clinical()
    for p, g in data.items():
        methods = {"SNT": cv_scores(g["normal"], g["tumor"], parts[p],
                                    lambda x, ref: count(pair_z(x, ref, hub, sat)))}
        for m in MARKERS:
            methods[m] = cv_scores(g["normal"], g["tumor"], parts[p],
                                   lambda x, ref, i=index[m]: gene_z(x, ref, [i])[:, 0])
        real[p] = {m: cv_auc(s) for m, s in methods.items()}
        boots[p] = {m: [] for m in methods}
        for _ in range(BOOTS):
            state = rng.integers(2 ** 32)  # mismos pacientes para todos los puntajes
            for m, s in methods.items():
                boots[p][m].append(boot_auc(s, np.random.default_rng(state)))
        boots[p] = {m: np.array(b) for m, b in boots[p].items()}
        healthy = np.concatenate([n for _, n in methods["SNT"]])
        tumor = np.mean([t for t, _ in methods["SNT"]], axis=0)
        e4[p] = spread(tumor, healthy)
        cut = e4[p]["cut_pairs"]
        order = np.concatenate(parts[p])
        scores = {"tumor": tumor, "normal": healthy[np.argsort(order)]}
        for kind, score in scores.items():
            people = [info[f] for f in groups[p][kind]]
            e4[p][f"{kind}_by_group"] = by_group(score, people, cut)
            shift[kind] += [(p, s, i) for s, i in zip(score, people)]
            rows += [(p, kind, f, round(float(s), 1), int(s >= cut),
                      *("" if i[k] is None else i[k] for k in ("stage", "sex", "age", "race", "ethnicity")))
                     for f, s, i in zip(groups[p][kind], score, people)]
        h1[p] = {"auc": round(real[p]["SNT"], 3),
                 "ci95": np.percentile(boots[p]["SNT"], [2.5, 97.5]).round(3).tolist(),
                 "healthy_with_any_pair_pct": round(100 * float((healthy > 0).mean()), 1),
                 "healthy_mean_pairs": round(float(healthy.mean()), 2),
                 "tumor_mean_pairs": round(float(tumor.mean()), 2),
                 **{f"auc_{m}": round(real[p][m], 3) for m in MARKERS}}
    p_h1 = {p: (1 + float((boots[p]["SNT"] <= 0.5).sum())) / (BOOTS + 1) for p in confirm}
    for p, v in holm(p_h1).items():
        h1[p]["p_holm"] = round(v, 4)
    out["H1_H4_by_tissue"] = h1
    mean = {m: float(np.mean([real[p][m] for p in confirm])) for m in real[SEEN]}
    out["H3_mean_auc_difference"] = {
        m: [round(mean["SNT"] - mean[m], 3)] + np.percentile(
            np.mean([boots[p]["SNT"] - boots[p][m] for p in confirm], axis=0),
            [2.5, 97.5]).round(3).tolist() for m in MARKERS}

    # H2: redes al azar con la misma forma y la misma expresión
    level = np.mean([np.log2(data[p]["normal"] + C).mean(0) for p in confirm], axis=0)
    decile = np.searchsorted(np.quantile(level, np.arange(.1, 1, .1)), level, "right")
    panel = sorted(set(hub) | set(sat))
    in_panel = {i for g in {g for p in pairs for g in p} for i, n in enumerate(genes) if n == g}
    allowed = {d: [i for i in np.flatnonzero(decile == d) if i not in in_panel] for d in range(10)}
    null = []
    for _ in range(RANDOM_NETS):
        swap = random_network(panel, decile, allowed, rng)
        h, s = np.array([swap[i] for i in hub]), np.array([swap[i] for i in sat])
        null.append(float(np.mean([cv_auc(cv_scores(
            data[p]["normal"], data[p]["tumor"], parts[p],
            lambda x, ref: count(pair_z(x, ref, h, s)))) for p in confirm])))
    null = np.array(null)
    out["H2_random_networks"] = {
        "snt_mean_auc": round(mean["SNT"], 3), "random_mean": round(float(null.mean()), 3),
        "random_p95": round(float(np.percentile(null, 95)), 3),
        "random_max": round(float(null.max()), 3),
        "p_value": round((1 + float((null >= mean["SNT"]).sum())) / (RANDOM_NETS + 1), 4)}

    # E1: centroide más cercano sobre los 50 Z, tejido propio, validación cruzada de 5
    profile, label = [], []
    for p in data:
        z = pair_z(data[p]["tumor"], data[p]["normal"], hub, sat)
        profile.append(np.clip(np.nan_to_num(z), -10, 10))
        label += [p] * len(z)
    x, label = np.vstack(profile), np.array(label)
    names, guess = list(data), np.empty(len(label), dtype=object)
    for test in folds(len(x), rng):
        train = np.setdiff1d(np.arange(len(x)), test)
        centers = np.stack([x[train][label[train] == n].mean(0) for n in names])
        guess[test] = [names[i] for i in ((x[test, None] - centers) ** 2).sum(2).argmin(1)]
    out["E1_cancer_type"] = {
        "accuracy_pct": round(100 * float((guess == label).mean()), 1),
        "chance_pct": round(100 / len(names), 1),
        "recall_pct": {n: round(100 * float((guess[label == n] == n).mean())) for n in names}}

    # E2: % de tumores de cada tejido con el par desviado
    share = {p: (np.abs(pair_z(g["tumor"], g["normal"], hub, sat)) > Z).mean(0) for p, g in data.items()}
    out["E2_pct_tumors_with_pair"] = {
        f"{a}→{b}": {p: round(100 * float(share[p][i])) for p in data} for i, (a, b) in enumerate(pairs)}

    # E3: sanos puntuados con referencia de mama
    out["E3_healthy_with_breast_reference"] = {
        p: {"mean_pairs": round(float(count(z).mean()), 2),
            "with_any_pair_pct": round(100 * float((count(z) > 0).mean()), 1)}
        for p in confirm for z in [pair_z(data[p]["normal"], data[SEEN]["normal"], hub, sat)]}

    out["E4_variation_between_patients"] = e4
    out["E5_band_shift_pairs"] = {"tumor": band_shift(shift["tumor"], True, rng),
                                  "healthy": band_shift(shift["normal"], False, rng)}
    with open(HERE / "patient_scores.csv", "w", newline="") as fh:
        csv.writer(fh, lineterminator="\n").writerows(
            [("project", "group", "file_id", "deviating_pairs", "detected", "stage", "sex", "age",
              "race", "ethnicity"), *rows])

    (HERE / "pan_cancer_summary.json").write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps(out, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
