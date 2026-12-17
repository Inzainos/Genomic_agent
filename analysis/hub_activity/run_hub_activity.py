#!/usr/bin/env python3
"""
run_hub_activity.py — Análisis fijado en PROTOCOL.md
====================================================
    python run_hub_activity.py   # → hub_activity_summary.json y hub_activity.csv

Usa el ARN ya descargado, `network.json` y `prepare_disease.py`. No descarga nada.
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / d) for d in ("pair_review", "pan_cancer", "ibd_validation")]
import run_pair_review as V  # noqa: E402
from run_pan_cancer import auc, folds, holm  # noqa: E402

D, E, P, C = V.D, V.E, V.P, V.C
READY = V.T.I.CACHE / "hub_activity_ready"
SEED, REWIRES, BOOTS, MIN_TARGETS, MAX_ZERO, SHRINK = 20261223, 1000, 2000, 20, .2, .5
MARKER = {"T1": "KRT5", "T2": "S100A8"}
CROSS = {"KIDNEY_TCGA": ("KIRC", "KIRP"), "LUNG_GSE150910": ("pulmonary_fibrosis", "hypersensitivity_pneumonitis"),
         "HEART_GSE141910": ("dilated_cardiomyopathy", "hypertrophic_cardiomyopathy"),
         "JOINT_GSE89408": ("rheumatoid_arthritis", "osteoarthritis"),
         "SKIN_GSE121212": ("psoriasis_GSE121212", "atopic_dermatitis")}


def genes():
    names = [n for _, n in json.loads((D.CACHE / "genes.json").read_text())]
    index, panel = {}, {}
    for i, n in enumerate(names):
        index.setdefault(n, i)
        panel.setdefault(P.canonical_gene(n), i)  # la lista SNT usa nombres antiguos
    return names, index, panel


def gdc(ids):
    return np.stack([np.load(D.CACHE / f"{f}.npy") for f in ids]).astype(np.float32)


def extra_pairs(names, index):
    """Pares de enfermedades del mismo tejido sin cohorte de confirmación (solo descriptivos)."""
    tcga = D.cohorts()
    out = {"T1": {"KIDNEY_TCGA": {"healthy": gdc(tcga["KIRC"]["normal"] + tcga["KIRP"]["normal"]),
                                  "A": gdc(tcga["KIRC"]["tumor"]), "B": gdc(tcga["KIRP"]["tumor"])}}, "T2": {}}
    loaded = V.T.load_diseases(V.T.Genes())
    for label, (a, b) in CROSS.items():
        if label == "KIDNEY_TCGA":
            continue
        out["T2"][label] = {"healthy": loaded[a]["healthy"], "A": loaded[a]["test"], "B": loaded[b]["test"]}
    return out


def questions():
    """{pregunta: {parte: {estudio: {"healthy", "A", "B"}}}} en TPM. A y B son las dos enfermedades."""
    tcga, extra, cptac = D.cohorts(), P.new_tumors(), E.cohorts()
    t1 = {"discovery": {"TCGA_LUNG": {
        "healthy": gdc(tcga["LUAD"]["normal"] + tcga["LUSC"]["normal"]),
        "A": gdc(tcga["LUAD"]["tumor"] + extra["LUAD"]), "B": gdc(tcga["LUSC"]["tumor"] + extra["LUSC"])}},
        "confirmation": {"CPTAC_LUNG": {
            "healthy": gdc(cptac["LUNG_ADENO"]["normal"] + cptac["LUNG_SQUAMOUS"]["normal"]),
            "A": gdc(cptac["LUNG_ADENO"]["tumor"]), "B": gdc(cptac["LUNG_SQUAMOUS"]["tumor"])}}}

    def bowel(name):
        return {k: np.load(READY / f"{name}.{v}.npy") for k, v in (("healthy", "healthy"), ("A", "CD"), ("B", "UC"))}
    t2 = {"discovery": {"GSE193677_rectum": bowel("GSE193677_rectum")},
          "confirmation": {s: bowel(s) for s in ("GSE117993", "GSE111889", "GSE165512")}}
    return {"T1": t1, "T2": t2}


def usable(study):
    """Genes con sano medido, variable y con menos de 20 % de ceros."""
    healthy = study["healthy"]
    log = np.log2(healthy + C)
    with np.errstate(invalid="ignore"):
        ok = np.isfinite(log).all(0) & (log.std(0) > 0) & ((healthy <= 0).mean(0) <= MAX_ZERO)
    for kind in ("A", "B"):
        ok &= np.isfinite(np.log2(study[kind] + C)).all(0)
    return ok


def ranks(study, keep):
    """{A, B}: cada paciente, sus genes pasados a rangos normales (solo los genes de keep)."""
    log = np.log2(study["healthy"] + C)[:, keep]
    center, scale = log.mean(0), log.std(0)
    out = {}
    for kind in ("A", "B"):
        z = (np.log2(study[kind] + C)[:, keep] - center) / scale
        r = stats.rankdata(z, axis=1)
        out[kind] = stats.norm.ppf(r / (r.shape[1] + 1)).astype(np.float32)
    return out


def weights(net, keep_index, hubs, size):
    """Matriz (genes usables × hubs): signo del satélite entre la raíz de cuántos son."""
    out = np.zeros((size, len(hubs)), np.float32)
    for j, h in enumerate(hubs):
        rows = [(keep_index[s], v) for s, v in net[h].items() if s in keep_index]
        for i, v in rows:
            out[i, j] = v
        out[:, j] /= np.sqrt(len(rows))
    return out


def lda(a, b):
    """Discriminante lineal, mismo peso por enfermedad, covarianza encogida hacia su diagonal."""
    mean = [x.mean(0) for x in (a, b)]
    cov = np.mean([np.atleast_2d(np.cov(x, rowvar=False)) for x in (a, b)], 0)
    cov = (1 - SHRINK) * cov + SHRINK * np.diag(np.diag(cov))
    return np.linalg.solve(cov, mean[0] - mean[1])


def scores(features, w):
    return {part: {s: {k: v @ w for k, v in g.items()} for s, g in group.items()}
            for part, group in features.items()}


def mean_auc(score, part="confirmation"):
    return float(np.mean([auc(g["A"], g["B"]) for g in score[part].values()]))


def boot_auc(score, picks, part="confirmation"):
    return np.array([np.mean([auc(score[part][s]["A"][p["A"]], score[part][s]["B"][p["B"]])
                              for s, p in draw.items()]) for draw in picks])


def pair_features(study, keep, pairs, index):
    """z del log2(satélite/hub) contra el sano del mismo estudio."""
    log = np.log2(study["healthy"] + C)
    rows = [(index[h], index[s]) for h, s in pairs]
    ok = np.array([keep[h] and keep[s] for h, s in rows])
    ref = np.array([log[:, s] - log[:, h] for h, s in rows]).T
    center, scale = ref.mean(0), ref.std(0)
    out = {}
    for kind in ("A", "B"):
        x = np.log2(study[kind] + C)
        out[kind] = ((np.array([x[:, s] - x[:, h] for h, s in rows]).T - center) / np.where(scale > 0, scale, np.nan))
    return out, ok & np.isfinite(scale) & (scale > 0)


def activity(study, keep, keep_index, net, hubs, size):
    """Actividad de cada hub en los dos grupos de enfermos de un estudio."""
    M = weights(net, keep_index, hubs, size)
    return {k: v @ M for k, v in ranks(study, keep).items()}


def cv_auc_pair(study, names, net, rng):
    """AUC con validación cruzada de 5 en un solo estudio, sin cohorte de confirmación."""
    keep = usable(study)
    keep_index = {}
    for i, g in enumerate(np.flatnonzero(keep)):  # cada tejido mide sus propios genes
        keep_index.setdefault(names[g], i)
    hubs = [h for h in net if sum(s in keep_index for s in net[h]) >= MIN_TARGETS]
    act = activity(study, keep, keep_index, net, hubs, int(keep.sum()))
    parts = {k: folds(len(v), rng) for k, v in act.items()}
    out = []
    for i in range(5):
        train = {k: np.delete(v, parts[k][i], axis=0) for k, v in act.items()}
        w = lda(train["A"], train["B"])
        out.append(auc(act["A"][parts["A"][i]] @ w, act["B"][parts["B"][i]] @ w))
    return round(float(np.mean(out)), 3)


def control(names, index, net, rng):
    """K1: la actividad de TP53 contra su propia mutación, comparada con su ARN."""
    status = json.loads((HERE.parent / "tp53_status/status.json").read_text())["status"]
    tcga, extra, cptac = D.cohorts(), P.new_tumors(), E.cohorts()
    groups = {**{p: (g["normal"], g["tumor"] + extra[p]) for p, g in tcga.items()},
              **{p: (g["normal"], g["tumor"]) for p, g in cptac.items()}}
    out, rows = {}, []
    for cancer, (normal, tumor) in groups.items():
        wild = [f for f in tumor if status.get(f) and not status[f]["mutated"]]
        mutated = [f for f in tumor if status.get(f) and status[f]["mutated"]]
        if min(len(wild), len(mutated)) < 15:
            continue
        study = {"healthy": gdc(normal), "A": gdc(wild), "B": gdc(mutated)}
        keep = usable(study)
        keep_index = {}
        for i, g in enumerate(np.flatnonzero(keep)):
            keep_index.setdefault(names[g], i)
        if sum(s in keep_index for s in net["TP53"]) < MIN_TARGETS or "TP53" not in keep_index:
            continue
        act = activity(study, keep, keep_index, net, ["TP53"], int(keep.sum()))
        r = ranks(study, keep)
        rows.append({"cancer": cancer, "n_wild_type": len(wild), "n_mutated": len(mutated),
                     "auc_activity": round(auc(act["A"][:, 0], act["B"][:, 0]), 3),
                     "auc_rna": round(auc(r["A"][:, keep_index["TP53"]], r["B"][:, keep_index["TP53"]]), 3)})
        print("K1", rows[-1], flush=True)
    activities = [r["auc_activity"] for r in rows]
    rna = [r["auc_rna"] for r in rows]
    out["K1"] = {"groups": len(rows), "activity": spread(activities), "rna": spread(rna),
                 "passes": bool(np.mean(activities) >= .65 and np.mean(activities) > np.mean(rna)),
                 "by_group": rows}
    return out


def spread(values, digits=3):
    return {"mean": round(float(np.mean(values)), digits), "min": round(float(min(values)), digits),
            "max": round(float(max(values)), digits)}


def main():
    rng = np.random.default_rng(SEED)
    names, index, panel = genes()
    data = json.loads((HERE / "network.json").read_text())
    net = data["network"]
    chosen = json.loads((HERE.parent / "pair_discovery/pair_discovery_summary.json").read_text())
    lists = {"elegida": ([tuple(p.split("→")) for p in chosen["final_pairs_to_validate"]], index),
             "SNT": ([(a, b) for a, b in P.BASELINE_LOG2], panel)}
    out = {"questions": {}, "control": control(names, index, net, rng), "descriptive": {}}
    cross = extra_pairs(names, index)
    rows = []
    for name, question in questions().items():
        studies = {s: g for part in question.values() for s, g in part.items()}
        keep = np.ones(len(names), bool)
        for g in studies.values():
            keep &= usable(g)
        keep_index = {}
        for i, g in enumerate(np.flatnonzero(keep)):  # un nombre repetido se queda con su primera copia
            keep_index.setdefault(names[g], i)
        hubs = [h for h in net if sum(s in keep_index for s in net[h]) >= MIN_TARGETS]
        left = {h: sum(s in keep_index for s in net[h]) for h in net if h not in hubs}
        print(name, "genes usables", int(keep.sum()), "hubs", len(hubs), "fuera", left, flush=True)
        R = {part: {s: ranks(g, keep) for s, g in group.items()} for part, group in question.items()}
        M = weights(net, keep_index, hubs, int(keep.sum()))
        act = {part: {s: {k: v @ M for k, v in g.items()} for s, g in group.items()} for part, group in R.items()}
        train = act["discovery"][next(iter(act["discovery"]))]
        w = lda(train["A"], train["B"])
        score = scores(act, w)
        real = mean_auc(score)

        picks = [{s: {k: rng.integers(0, len(v), len(v)) for k, v in g.items()}
                  for s, g in act["confirmation"].items()} for _ in range(BOOTS)]
        boot = boot_auc(score, picks)
        others = {}
        for label, (pairs, where) in lists.items():
            feature, ok = {}, np.ones(len(pairs), bool)
            for part, group in question.items():
                feature[part] = {}
                for s, g in group.items():
                    f, good = pair_features(g, keep, pairs, where)
                    feature[part][s] = f
                    ok &= good
            feature = {p: {s: {k: v[:, ok] for k, v in g.items()} for s, g in group.items()}
                       for p, group in feature.items()}
            first = feature["discovery"][next(iter(feature["discovery"]))]
            others[f"pares {label}"] = (scores(feature, lda(first["A"], first["B"])), int(ok.sum()))
        own = [h for h in hubs if h in keep_index]  # el ARN del hub mismo, cuando se mide
        gene = MARKER[name]
        for label, columns in (("ARN de los hubs", [keep_index[h] for h in own]), (f"un gen ({gene})",
                                                                                   [keep_index[gene]])):
            f = {part: {s: {k: v[:, columns] for k, v in g.items()} for s, g in group.items()}
                 for part, group in R.items()}
            first = f["discovery"][next(iter(f["discovery"]))]
            others[label] = (scores(f, lda(first["A"], first["B"])), len(columns))

        compare = {}
        for label, (other, n) in others.items():
            diff = boot - boot_auc(other, picks)
            compare[label] = {"features": n, "auc": round(mean_auc(other), 3),
                              "difference": round(real - mean_auc(other), 3),
                              "ci": [round(float(x), 3) for x in np.percentile(diff, [2.5, 97.5])],
                              "better": bool(np.percentile(diff, 2.5) > 0)}
        edges = np.array([[hubs.index(h), keep_index[s], v] for h in hubs for s, v in net[h].items()
                          if s in keep_index])
        null = []
        for i in range(REWIRES):
            fake = np.zeros_like(M)
            for sign in (1, -1):
                part = edges[edges[:, 2] == sign]
                mixed = P.rewire(part[:, :2], np.random.default_rng([SEED, i, max(sign, 0)]))
                for h, s in mixed.tolist():
                    fake[s, h] = sign
            fake /= np.sqrt(np.abs(fake).sum(0))
            f = {p: {s: {k: v @ fake for k, v in g.items()} for s, g in group.items()} for p, group in R.items()}
            t = f["discovery"][next(iter(f["discovery"]))]
            null.append(mean_auc(scores(f, lda(t["A"], t["B"]))))
        null = np.array(null)
        out["questions"][name] = {
            "hubs": len(hubs), "genes": int(keep.sum()), "hubs_left_out": left,
            "auc_discovery": round(mean_auc(score, "discovery"), 3), "auc_confirmation": round(real, 3),
            "ci": [round(float(x), 3) for x in np.percentile(boot, [2.5, 97.5])],
            "by_study": {s: round(auc(g["A"], g["B"]), 3) for s, g in score["confirmation"].items()},
            "A1": "distingue" if real >= .8 and np.percentile(boot, 2.5) > .7 else
                  "señal parcial" if real >= .65 else "no distingue",
            "rewired": {"mean": round(float(null.mean()), 3), "min": round(float(null.min()), 3),
                        "max": round(float(null.max()), 3),
                        "p": round(float((1 + (null >= real).sum()) / (1 + REWIRES)), 4),
                        "inconclusive": bool(null.mean() >= .95)},
            "A3": compare,
            "top_hubs": {h: round(float(x), 2) for h, x in sorted(
                zip(hubs, w * train["A"].std(0)), key=lambda kv: -abs(kv[1]))[:6]}}
        for s, g in score["confirmation"].items():
            rows.append({"question": name, "study": s, "n_A": len(g["A"]), "n_B": len(g["B"]),
                         "auc_activity": round(auc(g["A"], g["B"]), 3),
                         **{f"auc_{'un_gen' if k.startswith('un gen') else k.replace(' ', '_')}":
                            round(auc(v[0]["confirmation"][s]["A"], v[0]["confirmation"][s]["B"]), 3)
                            for k, v in others.items()}})
        print(name, out["questions"][name], flush=True)
        # descriptivos: hubs con 10 satélites o más y satélites cambiados por genes parecidos
        ten = [h for h in data["network_ten"] if sum(s in keep_index for s in data["network_ten"][h]) >= 10]
        wide = {p: {s: {k: v @ weights(data["network_ten"], keep_index, ten, int(keep.sum()))
                        for k, v in g.items()} for s, g in group.items()} for p, group in R.items()}
        first = wide["discovery"][next(iter(wide["discovery"]))]
        level = np.log2(studies[next(iter(question["discovery"]))]["healthy"] + C).mean(0)[keep]
        decile = np.searchsorted(np.quantile(level, np.arange(.1, 1, .1)), level, "right")
        pools = {d: np.flatnonzero(decile == d) for d in range(10)}
        swapped = []
        for i in range(REWIRES):
            draw = np.random.default_rng([SEED, i, 7])
            fake = np.zeros_like(M)
            for j, h in enumerate(hubs):
                rows_h = [(keep_index[s], v) for s, v in net[h].items() if s in keep_index]
                for (g, v) in rows_h:
                    fake[draw.choice(pools[decile[g]]), j] = v
                fake[:, j] /= np.sqrt(len(rows_h))
            f = {p: {s: {k: v @ fake for k, v in g.items()} for s, g in group.items()} for p, group in R.items()}
            t = f["discovery"][next(iter(f["discovery"]))]
            swapped.append(mean_auc(scores(f, lda(t["A"], t["B"]))))
        out["descriptive"][name] = {
            "hubs_with_10": {"hubs": len(ten), "auc": round(mean_auc(scores(wide, lda(first["A"], first["B"]))), 3)},
            "similar_genes_instead_of_satellites": spread(swapped),
            "cross_validated": {c: cv_auc_pair(g, names, net, np.random.default_rng([SEED, 9]))
                                for c, g in cross.get(name, {}).items()},
            **({"GSE117993_ileal_CD_vs_UC": round(auc(*[activity(
                {"healthy": np.load(READY / "GSE117993.healthy.npy"), "A": np.load(READY / "GSE117993.CD_ileal.npy"),
                 "B": np.load(READY / "GSE117993.UC.npy")}, keep, keep_index, net, hubs, int(keep.sum()))[k] @ w
                for k in ("A", "B")]), 3)} if name == "T2" else {})}
        print(name, out["descriptive"][name], flush=True)
    p = holm({q: out["questions"][q]["rewired"]["p"] for q in out["questions"]})
    for q, v in p.items():
        out["questions"][q]["rewired"]["holm"] = round(float(v), 4)
        out["questions"][q]["A2"] = bool(v < .05 and not out["questions"][q]["rewired"]["inconclusive"])
    with open(HERE / "hub_activity.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, rows[0])
        w.writeheader()
        w.writerows(rows)
    (HERE / "hub_activity_summary.json").write_text(json.dumps(out, ensure_ascii=False, indent=1) + "\n")
    print(json.dumps(out["questions"], ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
