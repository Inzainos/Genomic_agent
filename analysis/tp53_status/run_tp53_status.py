#!/usr/bin/env python3
"""
run_tp53_status.py — Análisis fijado en PROTOCOL.md
===================================================
    python run_tp53_status.py   # → tp53_status_summary.json y tp53_status.csv

Usa el ARN ya descargado y status.json; no descarga nada.
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "pair_review"))
import run_pair_review as V  # noqa: E402

D, E, P, C = V.D, V.E, V.P, V.C
SEED, NULL_LISTS, MIN_GROUP = 20261216, 1000, 15
SATELLITES = {"CDKN1A": "CDKN1A", "MDM2": "MDM2", "BAX": "BAX", "PUMA": "BBC3", "GADD45A": "GADD45A",
              "TIGAR": "TIGAR", "DDB2": "DDB2", "SESN1": "SESN1", "PPARGC1A": "PPARGC1A"}


def split(ids, status, only=None):
    """Índices (sin mutación, con mutación). Estado desconocido no entra en ninguno."""
    known = [(i, status.get(f)) for i, f in enumerate(ids)]
    wild = [i for i, s in known if s is not None and not s["mutated"]]
    mutated = [i for i, s in known if s is not None and s["mutated"] and (only is None or s["kinds"] == [only])]
    return wild, mutated


def difference(x, wild, mutated, hub):
    """(D, varianza) de cada gen: z sin mutación − z con mutación."""
    zw, zm = (V.hub_correlations(x[g], [hub])[0] for g in (wild, mutated))
    return zw, zm, 1.06 / (len(wild) - 3) + 1.06 / (len(mutated) - 3)


def main_rule(d, var, real, fakes):
    """M1: D promedio de la lista contra listas al azar."""
    pooled, _ = V.pool(d, var)
    null = np.nanmean(pooled[fakes], 1)
    mean = float(np.nanmean(pooled[real]))
    return {"D": round(mean, 4), "random_mean": round(float(null.mean()), 4), "random_min": round(float(null.min()), 4),
            "random_max": round(float(null.max()), 4), "random_p95": round(float(np.percentile(null, 95)), 4),
            "p": round(float((1 + (null >= mean).sum()) / (1 + len(null))), 4),
            "passes": bool(mean > 0 and mean > np.percentile(null, 95))}


def main():
    names = [n for _, n in json.loads((D.CACHE / "genes.json").read_text())]
    index = {}
    for i, n in enumerate(names):
        index.setdefault(n, i)
    hub, real = index["TP53"], np.array([index[g] for g in SATELLITES.values()])
    status = json.loads((HERE / "status.json").read_text())["status"]
    tcga, extra = D.cohorts(), P.new_tumors()
    sides = {"discovery": {p: g["tumor"] + extra[p] for p, g in tcga.items()},
             "confirmation": {p: g["tumor"] for p, g in E.cohorts().items()}}

    level = np.mean([np.log2(np.stack([np.load(D.CACHE / f"{f}.npy") for f in g["normal"]]) + C).mean(0)
                     for g in tcga.values()], 0)
    usable = np.flatnonzero(level >= 0)  # mismo criterio que pair_review: TPM de 1 o más en sano
    decile = np.searchsorted(np.quantile(level[usable], np.arange(.1, 1, .1)), level, "right")
    rng = np.random.default_rng(SEED)
    banned = {hub, *real.tolist()}
    pools = {d: np.array([g for g in usable[decile[usable] == d] if g not in banned]) for d in range(10)}
    fakes = np.column_stack([rng.choice(pools[decile[s]], NULL_LISTS) for s in real])

    out, rows, pooled = {"n": {}, "M1": {}, "missense_only": {}}, [], {}
    for side, groups in sides.items():
        d, var, dm, varm, shift, se = [], [], [], [], [], []
        for cancer, ids in groups.items():
            wild, mutated = split(ids, status)
            _, missense = split(ids, status, "missense_variant")
            used = min(len(wild), len(mutated)) >= MIN_GROUP
            out["n"][cancer] = {"side": side, "wild_type": len(wild), "mutated": len(mutated),
                                "missense_only": len(missense), "unknown": len(ids) - len(wild) - len(mutated),
                                "used": used}
            print(cancer, out["n"][cancer], flush=True)
            if not used:
                continue
            x = np.log2(np.stack([np.load(D.CACHE / f"{f}.npy") for f in ids]).astype(np.float32) + C)
            zw, zm, v = difference(x, wild, mutated, hub)
            d.append(zw - zm)
            var.append([v])
            change = x[mutated].mean(0) - x[wild].mean(0)
            shift.append(change[real])
            se.append((x[mutated].var(0, ddof=1) / len(mutated) + x[wild].var(0, ddof=1) / len(wild))[real])
            if len(missense) >= MIN_GROUP:
                a, b, v = difference(x, wild, missense, hub)
                dm.append(a - b)
                varm.append([v])
            for s, g in zip(SATELLITES, real):
                rows.append({"side": side, "cancer": cancer, "pair": f"TP53→{s}", "n_wild_type": len(wild),
                             "n_mutated": len(mutated), "rho_wild_type": V.number(np.tanh(zw[g])),
                             "rho_mutated": V.number(np.tanh(zm[g])), "D": V.number(zw[g] - zm[g]),
                             "log2_mutated_minus_wild": V.number(change[g])})
        if not d:
            sys.exit(f"{side}: ningún cáncer con {MIN_GROUP} tumores por grupo")
        d, var = np.array(d), np.array(var)
        mean, v = V.pool(d, var)
        down, down_v = V.pool(np.array(shift), np.array(se))
        pooled[side] = (mean[real], np.broadcast_to(v, mean.shape)[real], down, down_v)
        out["M1"][side] = {"cancers": len(d), **main_rule(d, var, real, fakes)}
        if dm:
            out["missense_only"][side] = {"cancers": len(dm), **main_rule(np.array(dm), np.array(varm), real, fakes)}

    (d0, v0, s0, sv0), (d1, v1, s1, sv1) = pooled["discovery"], pooled["confirmation"]
    q = V.bh(2 * stats.norm.sf(np.abs(d0) / np.sqrt(v0)))
    p1 = stats.norm.sf(np.sign(d0) * d1 / np.sqrt(v1))
    out["pairs"] = {f"TP53→{s}": {
        "D_discovery": V.number(d0[j]), "q_discovery": V.number(q[j], 4), "D_confirmation": V.number(d1[j]),
        "p_confirmation": V.number(p1[j], 4), "M2": bool(d0[j] > 0 and q[j] < .05 and p1[j] < .05),
        "log2_shift_discovery": V.number(s0[j]), "log2_shift_confirmation": V.number(s1[j]),
        "M3": bool(stats.norm.sf(-s0[j] / np.sqrt(sv0[j])) < .05 and stats.norm.sf(-s1[j] / np.sqrt(sv1[j])) < .05)}
        for j, s in enumerate(SATELLITES)}
    with open(HERE / "tp53_status.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, rows[0])
        w.writeheader()
        w.writerows(rows)
    (HERE / "tp53_status_summary.json").write_text(json.dumps(out, ensure_ascii=False, indent=1) + "\n")
    print(json.dumps({k: out[k] for k in ("M1", "missense_only", "pairs")}, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
