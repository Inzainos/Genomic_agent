#!/usr/bin/env python3
"""
run_external_validation.py — Análisis fijado en PROTOCOL.md
===========================================================
    python run_external_validation.py --download   # reanudable
    python run_external_validation.py              # → external_validation_summary.json
"""
import json
import os
import random
import sys
import time
import urllib.parse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "pan_cancer"), str(HERE.parent / "pair_discovery")]
import download_cohorts as D  # noqa: E402
import run_pair_discovery as P  # noqa: E402
from run_pan_cancer import C, auc, folds, holm, spread  # noqa: E402

SEED, MAX_TUMOR, MAX_NORMAL, MIN_NORMAL, REPS, BOOTS = 20261217, 100, 150, 25, 1000, 2000
ADENO, SQUAMOUS = "Adenomas and Adenocarcinomas", "Squamous Cell Neoplasms"
MOUTH = ("Base of tongue", "Floor of mouth", "Gum", "Larynx", "Lip", "Oropharynx",
         "Other and ill-defined sites in lip, oral cavity and pharynx",
         "Other and unspecified parts of mouth", "Other and unspecified parts of tongue")
# cohorte: (proyecto, sitios, tipo de tumor, tejido equivalente en TCGA)
GROUPS = {"LUNG_ADENO": ("CPTAC-3", ("Bronchus and lung",), ADENO, "LUAD"),
          "LUNG_SQUAMOUS": ("CPTAC-3", ("Bronchus and lung",), SQUAMOUS, "LUSC"),
          "KIDNEY": ("CPTAC-3", ("Kidney",), ADENO, "KIRC"),
          "ENDOMETRIUM": ("CPTAC-3", ("Uterus, NOS",), ADENO, "UCEC"),
          "HEAD_NECK": ("CPTAC-3", MOUTH, SQUAMOUS, "HNSC"),
          "STOMACH": ("CPTAC-3", ("Stomach",), ADENO, "STAD"),
          "THYROID": ("REBC-THYR", ("Thyroid gland",), ADENO, "THCA"),
          "PANCREAS": ("CPTAC-3", ("Pancreas",), "Ductal and Lobular Neoplasms", None),
          "MELANOMA": ("CPTAC-3", ("Skin",), "Nevi and Melanomas", None)}


def query(project):
    wanted = {"cases.project.project_id": project, "access": "open",
              "data_type": "Gene Expression Quantification", "analysis.workflow_type": "STAR - Counts"}
    filters = {"op": "and", "content": [
        {"op": "in", "content": {"field": k, "value": [v]}} for k, v in wanted.items()]}
    fields = ("file_id,cases.submitter_id,cases.primary_site,cases.disease_type,"
              "cases.samples.sample_type")
    out, start = [], 0
    while True:
        page = json.loads(D.fetch(D.GDC + "files?" + urllib.parse.urlencode(
            {"filters": json.dumps(filters), "fields": fields, "format": "JSON",
             "size": "1000", "from": str(start), "sort": "file_id"})))["data"]["hits"]
        out += page
        start += 1000
        if len(page) < 1000:
            return out


def cohorts():
    path = HERE / "cohorts.json"
    if path.exists():
        return json.loads(path.read_text())
    files = {p: query(p) for p in {g[0] for g in GROUPS.values()}}
    rng, out = random.Random(SEED), {}
    for name, (project, sites, kind, _) in GROUPS.items():
        by = {"Primary Tumor": {}, "Solid Tissue Normal": {}}
        for h in files[project]:
            case = h["cases"][0]
            samples = case.get("samples", [])
            if len(samples) != 1 or case["primary_site"] not in sites or case["disease_type"] != kind:
                continue
            group = by.get(samples[0].get("sample_type"))
            if group is not None:
                group.setdefault(case["submitter_id"], h["file_id"])
        tumor, normal = by.values()
        only = sorted(set(tumor) - set(normal))
        both = sorted(set(tumor) & set(normal))
        # pacientes con ambas muestras que pasan al grupo tumor, sin dejar menos sanos que tumores
        move = max(0, min(MAX_TUMOR - len(only), (len(normal) - len(only)) // 2, len(both)))
        moved = set(rng.sample(both, move))
        t_cases = sorted(rng.sample(only, min(len(only), MAX_TUMOR)) + sorted(moved))
        n_cases = sorted(set(normal) - moved)
        n_cases = sorted(rng.sample(n_cases, min(len(n_cases), MAX_NORMAL)))
        if len(n_cases) < MIN_NORMAL or set(t_cases) & set(n_cases):
            sys.exit(f"{name}: no cumple el protocolo")
        out[name] = {"normal": [normal[c] for c in n_cases], "tumor": [tumor[c] for c in t_cases]}
    path.write_text(json.dumps(out, indent=1) + "\n")
    return out


def download():
    ids = [f for g in cohorts().values() for part in g.values() for f in part]
    for _ in range(20):
        missing = [f for f in ids if not (D.CACHE / f"{f}.npy").exists()]
        print(f"{time.strftime('%H:%M')} faltan {len(missing)} de {len(ids)}", flush=True)
        if not missing:
            return 0
        with ThreadPoolExecutor(3) as pool:
            list(pool.map(D.download, missing))
        time.sleep(10)
    return 1


TCGA, EXTERNAL = {}, {}  # vistas de P.W: mismas funciones sobre una u otra fuente


def load(rng):
    P.load()
    TCGA.update({k: P.W[k] for k in ("log", "zero", "parts")})
    raw = {n: {k: np.stack([np.load(D.CACHE / f"{f}.npy") for f in g[j]]).astype(np.float32)
               for k, j in (("healthy", "normal"), ("test", "tumor"))} for n, g in cohorts().items()}
    EXTERNAL.update(log={n: {k: np.log2(v + C) for k, v in g.items()} for n, g in raw.items()},
                    zero={n: {k: v <= 0 for k, v in g.items()} for n, g in raw.items()},
                    parts={n: folds(len(g["healthy"]), rng) for n, g in raw.items()}, ranks={})
    for name, g in EXTERNAL["log"].items():
        n = min(len(g["healthy"]), len(g["test"]))
        EXTERNAL["ranks"][name] = [P.rank_matrix(g[k][np.sort(rng.choice(len(g[k]), n, replace=False))])
                                   for k in ("healthy", "test")]


def select_in_tcga(net):
    P.W.update(TCGA)
    return P.select(net, np.mean(list(P.pair_scores(net).values()), axis=0))


def external_auc(net):
    P.W.update(EXTERNAL)
    return P.fixed_auc(net)


def replicate(i):
    rng = np.random.default_rng([SEED, i])
    links = select_in_tcga(P.rewire(P.W["edges"], rng, P.W["known"]))
    snt = P.rewire(P.W["snt"], rng)
    return external_auc(links), external_auc(snt), *P.coupling([snt]).ravel()


def transported(net, name, tissue):
    """Referencia y corte de TCGA aplicados sin ajuste a la cohorte externa."""
    P.W.update(TCGA)
    ref = P.ratios(tissue, "healthy", net)
    inner = np.concatenate([n for _, n in P.test_scores(tissue, net)])
    cut = min(c for c in range(len(net) + 2) if (inner >= c).mean() <= .05)
    P.W.update(EXTERNAL)
    tumor, healthy = (P.deviates(P.ratios(name, k, net), ref).sum(1) for k in ("test", "healthy"))
    return {"cut_pairs": cut, "tumor_flagged_pct": round(100 * float((tumor >= cut).mean()), 1),
            "healthy_flagged_pct": round(100 * float((healthy >= cut).mean()), 1),
            "healthy_mean_pairs": round(float(healthy.mean()), 1),
            "tumor_mean_pairs": round(float(tumor.mean()), 1), "auc": round(float(auc(tumor, healthy)), 3)}


def main():
    rng = np.random.default_rng(SEED)
    load(rng)
    new = select_in_tcga(P.W["edges"])
    names = P.W["names"]
    frozen = json.loads((HERE.parent / "pair_discovery/pair_discovery_summary.json").read_text())
    if [f"{names[h]}→{names[s]}" for h, s in new.tolist()] != frozen["final_pairs_to_validate"]:
        sys.exit("los pares no coinciden con la lista congelada")
    nets = {"snt": P.W["snt"], "new": new}
    P.W.update(EXTERNAL)
    scores = {m: {t: P.test_scores(t, net) for t in EXTERNAL["log"]} for m, net in nets.items()}
    real = {m: float(np.mean([P.cv_auc(s) for s in v.values()])) for m, v in scores.items()}
    couple = P.coupling([P.W["snt"]]).ravel()

    boots = {m: {t: [] for t in v} for m, v in scores.items()}
    for _ in range(BOOTS):
        for t in EXTERNAL["log"]:  # mismos pacientes para ambas listas
            tumors = rng.integers(0, len(scores["snt"][t][0][0]), len(scores["snt"][t][0][0]))
            picks = [rng.integers(0, len(n), len(n)) for _, n in scores["snt"][t]]
            for m in scores:
                boots[m][t].append(np.mean([auc(a[tumors], n[i])
                                            for (a, n), i in zip(scores[m][t], picks)]))
    boots = {m: {t: np.array(b) for t, b in v.items()} for m, v in boots.items()}
    out = {"n": {t: {k: len(v) for k, v in g.items()} for t, g in EXTERNAL["log"].items()},
           "V1_mean_auc": {m: round(v, 4) for m, v in real.items()}, "V1_by_tissue": {}}
    adjusted = {m: holm({t: (1 + int((b <= .5).sum())) / (BOOTS + 1) for t, b in v.items()})
                for m, v in boots.items()}
    for t in EXTERNAL["log"]:
        out["V1_by_tissue"][t] = {}
        for m in scores:
            healthy = np.concatenate([n for _, n in scores[m][t]])
            tumor = np.mean([a for a, _ in scores[m][t]], axis=0)
            out["V1_by_tissue"][t][m] = {
                "auc": round(P.cv_auc(scores[m][t]), 3),
                "ci95": np.percentile(boots[m][t], [2.5, 97.5]).round(3).tolist(),
                "p_holm": round(adjusted[m][t], 4), **spread(tumor, healthy)}
    diff = np.mean([boots["new"][t] - boots["snt"][t] for t in EXTERNAL["log"]], axis=0)
    out["V2_new_minus_snt"] = {"difference": round(real["new"] - real["snt"], 4),
                               "ci95": np.percentile(diff, [2.5, 97.5]).round(4).tolist(),
                               "p_value": round((1 + int((diff <= 0).sum())) / (BOOTS + 1), 4)}
    with ProcessPoolExecutor(min(4, os.cpu_count() or 1)) as pool:  # fork: hereda los datos
        null = np.array(list(pool.map(replicate, range(REPS), chunksize=5)))
    out["V3_link"] = P.versus(real["new"], null[:, 0])
    out["V4_snt_link"] = P.versus(real["snt"], null[:, 1])
    keys = ("V2_new_minus_snt", "V3_link", "V4_snt_link")
    out["p_holm"] = {k: round(v, 4) for k, v in holm({k: out[k]["p_value"] for k in keys}).items()}
    out["V5_tcga_reference_unchanged"] = {
        t: {m: transported(net, t, g[3]) for m, net in nets.items()}
        for t, g in GROUPS.items() if g[3]}
    out["V6_snt_coupling"] = {}
    for k, label in enumerate(("healthy", "loss_in_tumor")):
        v = null[:, 2 + k]
        tail = 1 + min(int((v >= couple[k]).sum()), int((v <= couple[k]).sum()))
        out["V6_snt_coupling"][label] = {
            "real": round(float(couple[k]), 4), "null_mean": round(float(v.mean()), 4),
            "p_two_sided": round(min(1.0, 2 * tail / (REPS + 1)), 4)}
    (HERE / "external_validation_summary.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps(out, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    sys.exit(download() if "--download" in sys.argv else main())
