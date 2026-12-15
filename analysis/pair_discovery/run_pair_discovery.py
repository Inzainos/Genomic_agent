#!/usr/bin/env python3
"""
run_pair_discovery.py — Análisis fijado en PROTOCOL.md
======================================================
    python run_pair_discovery.py --download   # tumores de prueba, reanudable
    python run_pair_discovery.py              # análisis → pair_discovery_summary.json

TRRUST se lee de SNT_TRRUST (por defecto ~/.cache/snt_networks/trrust_human.tsv),
descargado de https://www.grnpedia.org/trrust/data/trrust_rawdata.human.tsv
"""
import hashlib
import json
import os
import random
import sys
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "pan_cancer"))
import download_cohorts as D  # noqa: E402
from run_pan_cancer import BASELINE_LOG2, C, Z, auc, canonical_gene, folds, holm  # noqa: E402

TRRUST = Path(os.getenv("SNT_TRRUST") or Path.home() / ".cache/snt_networks/trrust_human.tsv")
TRRUST_SHA256 = "9b909319ccc8e36588b5a1bd3640e0dfba03936c6fc154cc4304d742bec11bed"
SEED, N_NEW, N_PAIRS, MAX_PER_HUB, REPS = 20261216, 100, 50, 4, 1000
BLOCKS = (("KIRC", "KIRP"), ("LUAD", "LUSC"), ("COAD", "STAD"),
          ("BRCA", "UCEC"), ("THCA", "HNSC"), ("PRAD", "LIHC"))
W = {}  # datos compartidos con los procesos hijos


def new_tumors():
    path = HERE / "test_tumors.json"
    if path.exists():
        return json.loads(path.read_text())
    rng, out = random.Random(SEED), {}
    for p, g in D.cohorts().items():
        normal, tumor = (D.one_per_patient(p, k) for k in ("Solid Tissue Normal", "Primary Tumor"))
        free = sorted(f for case, f in tumor.items() if case not in normal and f not in set(g["tumor"]))
        out[p] = sorted(rng.sample(free, N_NEW))
    path.write_text(json.dumps(out, indent=1) + "\n")
    return out


def download():
    ids = [f for v in new_tumors().values() for f in v]
    for _ in range(20):
        missing = [f for f in ids if not (D.CACHE / f"{f}.npy").exists()]
        print(f"{time.strftime('%H:%M')} faltan {len(missing)} de {len(ids)}", flush=True)
        if not missing:
            return 0
        with ThreadPoolExecutor(3) as pool:
            list(pool.map(D.download, missing))
        time.sleep(10)
    return 1


def load():
    if hashlib.sha256(TRRUST.read_bytes()).hexdigest() != TRRUST_SHA256:
        sys.exit("TRRUST no es la versión del protocolo")
    names = [n for _, n in json.loads((D.CACHE / "genes.json").read_text())]
    index, panel = {}, {}
    for i, n in enumerate(names):
        index.setdefault(n, i)
        panel.setdefault(canonical_gene(n), i)

    def tpm(ids):
        return np.stack([np.load(D.CACHE / f"{f}.npy") for f in ids]).astype(np.float32)
    test = new_tumors()
    raw = {p: {"healthy": tpm(g["normal"]), "train": tpm(g["tumor"]), "test": tpm(test[p])}
           for p, g in D.cohorts().items()}
    level = np.mean([g["healthy"].mean(0) for g in raw.values()], axis=0)
    log_level = np.mean([np.log2(g["healthy"] + C).mean(0) for g in raw.values()], axis=0)
    usable = np.flatnonzero(level >= 1)
    cuts = np.quantile(log_level[usable], np.arange(.1, 1, .1))
    edges = {(index.get(a), index.get(b)) for a, b, *_ in
             (line.split("\t") for line in TRRUST.read_text().splitlines())}
    ok = set(usable.tolist())
    edges = np.array(sorted((a, b) for a, b in edges if a in ok and b in ok and a != b))
    rng = np.random.default_rng(SEED)
    W.update(names=names, edges=edges, known={tuple(e) for e in edges.tolist()},
             snt=np.array([(panel[a], panel[b]) for a, b in BASELINE_LOG2]),
             usable=usable, decile=np.searchsorted(cuts, log_level, "right"),
             log={p: {k: np.log2(v + C) for k, v in g.items()} for p, g in raw.items()},
             zero={p: {k: v <= 0 for k, v in g.items()} for p, g in raw.items()},
             parts={p: folds(len(g["healthy"]), rng) for p, g in raw.items()})
    W["pool"] = {d: usable[W["decile"][usable] == d] for d in range(10)}


def ratios(p, kind, net):
    """log2 de la razón; NaN si hub y satélite miden 0, como en producción."""
    h, s = net.T
    out = W["log"][p][kind][:, s] - W["log"][p][kind][:, h]
    out[W["zero"][p][kind][:, s] & W["zero"][p][kind][:, h]] = np.nan
    return out


def deviates(x, ref):
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.abs((x - np.nanmean(ref, axis=0)) / np.nanstd(ref, axis=0, ddof=1)) > Z


def pair_scores(net):
    """Por tejido: % de tumores menos % de sanos desviados en cada par candidato."""
    out = {}
    for p in W["log"]:
        healthy = ratios(p, "healthy", net)
        out[p] = deviates(ratios(p, "train", net), healthy).mean(0) - deviates(healthy, healthy).mean(0)
    return out


def select(net, score):
    per_hub, used, chosen = {}, set(), []
    for i in np.argsort(-score, kind="stable"):
        h, s = net[i].tolist()
        if s in used or per_hub.get(h, 0) >= MAX_PER_HUB:
            continue
        chosen.append(i)
        used.add(s)
        per_hub[h] = per_hub.get(h, 0) + 1
        if len(chosen) == N_PAIRS:
            break
    return net[chosen]


def test_scores(p, net):
    """[(conteo en tumores nuevos, conteo en sanos no vistos)] por grupo."""
    healthy, tumor, out = ratios(p, "healthy", net), ratios(p, "test", net), []
    for part in W["parts"][p]:
        ref = np.delete(healthy, part, axis=0)
        out.append((deviates(tumor, ref).sum(1), deviates(healthy[part], ref).sum(1)))
    return out


def cv_auc(scores):
    return float(np.mean([auc(t, n) for t, n in scores]))


def block_networks(net):
    """{bloque: 50 pares elegidos sin ver sus tejidos}."""
    score = pair_scores(net)
    return {b: select(net, np.mean([score[p] for p in score if p not in b], axis=0)) for b in BLOCKS}


def selected_auc(net):
    return float(np.mean([cv_auc(test_scores(p, chosen))
                          for b, chosen in block_networks(net).items() for p in b]))


def fixed_auc(net):
    return float(np.mean([cv_auc(test_scores(p, net)) for p in W["log"]]))


def rewire(net, rng, avoid=frozenset()):
    """Mismos hubs y satélites con los mismos grados, conexiones revueltas."""
    hub, sat = net[:, 0], rng.permutation(net[:, 1])
    for _ in range(200):
        seen, bad = set(), []
        for i, e in enumerate(zip(hub.tolist(), sat.tolist())):
            if e[0] == e[1] or e in seen or e in avoid:
                bad.append(i)
            seen.add(e)
        if not bad:
            break
        for i in bad:
            j = rng.integers(len(sat))
            sat[i], sat[j] = sat[j], sat[i]
    else:
        raise RuntimeError("no se pudo revolver la red")
    return np.column_stack([hub, sat])


def random_targets(net, rng):
    """Mismos hubs; cada satélite → otro gen de su decil que no sea blanco conocido."""
    swap = {}
    taken = set(net[:, 1].tolist())
    for s in sorted(taken):
        pool = W["pool"][W["decile"][s]]
        while (g := int(rng.choice(pool))) in taken:
            pass
        taken.add(g)
        swap[s] = g
    out = np.array([(h, swap[s]) for h, s in net.tolist()])
    return out[out[:, 0] != out[:, 1]]


def coupling(nets):
    """|ρ| medio en sano y pérdida en tumor, promedio de tejidos, para cada red."""
    out = np.zeros((len(nets), 2))
    for ranks in W["ranks"].values():
        rho = [[np.abs(np.einsum("ij,ij->j", r[:, n[:, 0]], r[:, n[:, 1]])).mean() for r in ranks]
               for n in nets]
        out += [(h, h - t) for h, t in rho]
    return out / len(W["ranks"])


def rank_matrix(x):
    """Rangos normalizados por gen: ρ de Spearman = producto punto de dos columnas."""
    from scipy.stats import rankdata
    r = rankdata(x, axis=0)
    r -= r.mean(0)
    norm = np.sqrt((r ** 2).sum(0))
    return (r / np.where(norm > 0, norm, 1)).astype(np.float32)


def replicate(i):
    rng = np.random.default_rng([SEED, i])
    links, targets = rewire(W["edges"], rng, W["known"]), random_targets(W["edges"], rng)
    snt = rewire(W["snt"], rng)
    return (selected_auc(links), selected_auc(targets), fixed_auc(snt),
            *coupling([links, snt]).ravel())


def versus(real, null):
    null = np.asarray(null)
    return {"real": round(float(real), 4), "null_mean": round(float(null.mean()), 4),
            "null_p95": round(float(np.percentile(null, 95)), 4),
            "p_value": round((1 + int((null >= real).sum())) / (len(null) + 1), 4)}


def main():
    load()
    rng = np.random.default_rng(SEED)
    W["ranks"] = {}
    for p, g in W["log"].items():
        n = min(len(g["healthy"]), len(g["test"]))
        W["ranks"][p] = [rank_matrix(g[k][np.sort(rng.choice(len(g[k]), n, replace=False))])
                         for k in ("healthy", "test")]
    chosen = block_networks(W["edges"])
    scores = {"selected": {p: test_scores(p, net) for b, net in chosen.items() for p in b},
              "snt": {p: test_scores(p, W["snt"]) for p in W["log"]}}
    means = {m: float(np.mean([cv_auc(s) for s in v.values()])) for m, v in scores.items()}
    with ProcessPoolExecutor(min(8, os.cpu_count() or 1)) as pool:  # fork: hereda W
        null = np.array(list(pool.map(replicate, range(REPS), chunksize=5)))
    couple = coupling([W["edges"], W["snt"]])

    # P3: mismos pacientes para ambos puntajes en cada réplica
    diff = []
    for _ in range(2000):
        d = []
        for p in W["log"]:
            t = rng.integers(0, N_NEW, N_NEW)
            for (st, sn), (ct, cn) in zip(scores["selected"][p], scores["snt"][p]):
                n = rng.integers(0, len(sn), len(sn))
                d.append((auc(st[t], sn[n]) - auc(ct[t], cn[n])) / len(W["parts"][p]))
        diff.append(sum(d) / len(W["log"]))
    diff = np.array(diff)

    out = {"n_edges": len(W["edges"]), "n_hubs": len(set(W["edges"][:, 0].tolist())),
           "P1_link": versus(means["selected"], null[:, 0]),
           "P2_targets": versus(means["selected"], null[:, 1]),
           "P3_selected_minus_snt": {
               "difference": round(means["selected"] - means["snt"], 4),
               "ci95": np.percentile(diff, [2.5, 97.5]).round(4).tolist(),
               "p_value": round((1 + int((diff <= 0).sum())) / (len(diff) + 1), 4)},
           "P4_snt_link": versus(means["snt"], null[:, 2])}
    tests = {k: out[k]["p_value"] for k in ("P1_link", "P2_targets", "P3_selected_minus_snt", "P4_snt_link")}
    out["p_holm"] = {k: round(v, 4) for k, v in holm(tests).items()}
    out["coupling"] = {name: {"C1_healthy": versus(couple[k, 0], null[:, 3 + 2 * k]),
                              "C2_loss_in_tumor": versus(couple[k, 1], null[:, 4 + 2 * k])}
                       for k, name in enumerate(("trrust", "snt"))}
    out["auc_by_tissue"] = {p: {m: round(cv_auc(scores[m][p]), 3) for m in scores} for p in W["log"]}
    label = lambda e: f"{W['names'][e[0]]}→{W['names'][e[1]]}"  # noqa: E731
    count = {}
    for net in chosen.values():
        for e in net.tolist():
            count[label(e)] = count.get(label(e), 0) + 1
    full = pair_scores(W["edges"])
    out["pairs_chosen_in_n_of_6_blocks"] = dict(sorted(count.items(), key=lambda x: (-x[1], x[0])))
    out["final_pairs_to_validate"] = [label(e) for e in select(
        W["edges"], np.mean(list(full.values()), axis=0)).tolist()]
    (HERE / "pair_discovery_summary.json").write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps(out, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    sys.exit(download() if "--download" in sys.argv else main())
