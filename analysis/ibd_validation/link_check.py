#!/usr/bin/env python3
"""
link_check.py — ¿De dónde sale la ventaja de la conexión SNT en intestino? (I4)
===============================================================================
Posterior a los resultados: no forma parte de PROTOCOL.md y no cambia su lectura.
Usa las mismas 1,000 reconexiones de I4.  → link_check.json
"""
import json
import sys
import warnings

import numpy as np

import run_ibd as I

P, E = I.P, I.E


def by_cohort(net):
    return [P.cv_auc(s) for s in I.scores_of(net).values()]


def main():
    warnings.simplefilter("ignore", RuntimeWarning)
    I.load(np.random.default_rng(I.SEED))
    snt, names = P.W["snt"], P.W["names"]
    real = np.array(by_cohort(snt))
    null, nets = [], []
    for i in range(I.REPS):
        rng = np.random.default_rng([I.SEED, i])
        P.rewire(P.W["edges"], rng, P.W["known"])  # mismo estado del generador que en run_ibd.replicate
        nets.append(P.rewire(snt, rng))
        null.append(by_cohort(nets[-1]))
    null = np.array(null)
    cohorts = list(I.COHORTS)
    out = {"I4_again": P.versus(real.mean(), null.mean(1)),
           "by_study": {c: P.versus(real[j], null[:, j]) for j, c in enumerate(cohorts)},
           "leaving_one_study_out": {c: P.versus(np.delete(real, j).mean(), np.delete(null, j, 1).mean(1))
                                     for j, c in enumerate(cohorts)}}
    without = {}
    for j, (h, s) in enumerate(snt.tolist()):
        without[f"{names[h]}→{names[s]}"] = round(float(real.mean() - np.mean(by_cohort(np.delete(snt, j, 0)))), 4)
    out["auc_lost_without_pair"] = dict(sorted(without.items(), key=lambda x: -x[1])[:10])
    top = next(iter(out["auc_lost_without_pair"]))
    rest = np.array([e for e in snt.tolist() if f"{names[e[0]]}→{names[e[1]]}" != top])
    rng = np.random.default_rng([I.SEED, I.REPS])
    out["other_49_pairs"] = {"left_out": top, **P.versus(
        np.mean(by_cohort(rest)), [np.mean(by_cohort(P.rewire(rest, rng))) for _ in range(I.REPS)])}
    (I.HERE / "link_check.json").write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps(out, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    sys.exit(main())
