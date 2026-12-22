#!/usr/bin/env python3
"""
link_precision.py — Precisión de V3 (posterior a los resultados, no estaba en PROTOCOL.md)
==========================================================================================
V3 quedó cerca del límite. Aquí se repite con 5,000 redes revueltas nuevas para reducir el
error de sorteo, y se desglosa por tejido. No sustituye al valor del protocolo.
"""
import json
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import run_external_validation as X
from run_external_validation import P

REPS = 5000


def by_tissue(net):
    P.W.update(X.EXTERNAL)
    return [P.cv_auc(P.test_scores(t, net)) for t in X.EXTERNAL["log"]]


def replicate(i):
    rng = np.random.default_rng([X.SEED, 1, i])
    return by_tissue(X.select_in_tcga(P.rewire(P.W["edges"], rng, P.W["known"])))


def main():
    X.load(np.random.default_rng(X.SEED))
    real = np.array(by_tissue(X.select_in_tcga(P.W["edges"])))
    with ProcessPoolExecutor(min(3, os.cpu_count() or 1)) as pool:
        null = np.array(list(pool.map(replicate, range(REPS), chunksize=10)))
    names = list(X.EXTERNAL["log"])
    out = {"mean": P.versus(real.mean(), null.mean(1)),
           "by_tissue": {t: P.versus(real[i], null[:, i]) for i, t in enumerate(names)},
           "mean_without_tissue": {t: P.versus(np.delete(real, i).mean(), np.delete(null, i, 1).mean(1))
                                   for i, t in enumerate(names)}}
    (X.HERE / "link_precision.json").write_text(json.dumps(out, indent=2) + "\n")
    print(f"{out['mean']}")
    for t in names:
        print(t, out["by_tissue"][t], "sin él p =", out["mean_without_tissue"][t]["p_value"])


if __name__ == "__main__":
    main()
