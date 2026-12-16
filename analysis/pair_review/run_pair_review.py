#!/usr/bin/env python3
"""
run_pair_review.py — Análisis fijado en PROTOCOL.md
===================================================
    python run_pair_review.py   # → pair_review_summary.json y pair_review.csv

Usa las cachés de los estudios anteriores; no descarga nada. Un estudio en memoria a la vez.
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "disease_validation"))
import run_diseases as T  # noqa: E402

I, E, R, P = T.I, T.E, T.R, T.P
D, C = P.D, P.C
SEED, NULL_SATELLITES, NULL_LISTS, MAX_ZERO, MIN_DISEASES = 20261221, 1000, 200, .2, 6
REPLACEMENTS = ["VHL→CA9", "APC→AXIN2", "EGFR→DUSP6", "KRAS→DUSP6", "NRAS→DUSP6", "BRAF→DUSP6"]
NOT_RNA_HUBS = {"EGFR", "PIK3CA", "KRAS", "NRAS", "BRAF", "PTEN", "APC", "CDKN2A", "BRCA1"}
NOT_RNA_PAIRS = {"VHL→HIF1A", "KAT2B→RB1"}
# enfermedad: (descubrimiento, confirmación)
DISEASES = {"LUAD": (["LUAD"], ["LUNG_ADENO"]), "LUSC": (["LUSC"], ["LUNG_SQUAMOUS"]),
            "KIRC": (["KIRC"], ["KIDNEY"]), "UCEC": (["UCEC"], ["ENDOMETRIUM"]),
            "HNSC": (["HNSC"], ["HEAD_NECK"]), "STAD": (["STAD"], ["STOMACH"]),
            "THCA": (["THCA"], ["THYROID"]), "PRAD": (["PRAD"], ["GSE201284", "GSE183019", "GSE237995"]),
            "PANCREAS": (["PANCREAS"], ["GSE183795", "GSE15471"]),
            "RECTUM_COLON": (["GSE193677_rectum"], ["GSE109142_rectum", "GSE117993_rectum",
                                                    "GSE111889_rectum", "GSE165512_colon"]),
            "ILEUM": (["GSE193677_ileum"], ["GSE101794_ileum", "GSE137344_ileum", "GSE111889_ileum"]),
            "PSORIASIS": (["psoriasis_GSE54456"], ["psoriasis_GSE121212"])}


def sources(names):
    """(estudio, {"healthy", "test"}: log2) uno por uno."""
    tcga, extra = D.cohorts(), P.new_tumors()

    def gdc(ids):
        return np.log2(np.stack([np.load(D.CACHE / f"{f}.npy") for f in ids]).astype(np.float32) + C)
    for p, g in tcga.items():
        yield p, {"healthy": gdc(g["normal"]), "test": gdc(g["tumor"] + extra[p])}
    for p, g in E.cohorts().items():
        yield p, {"healthy": gdc(g["normal"]), "test": gdc(g["tumor"])}
    P.W["names"] = names
    for study in R.MATRIX:
        people = R.samples(study)
        columns, data = R.matrix(study)
        keys, at = R.gene_keys(study, data), {c: i for i, c in enumerate(columns)}
        empty = np.full(len(columns), np.nan)
        full = np.log2(np.stack([empty if k is None else data[k] for k in keys], 1).astype(np.float32) + C)
        yield study, {k: full[[at[v[k][1]] for _, v in sorted(people.items()) if k in v]]
                      for k in ("healthy", "test")}
    for c in I_COHORTS:
        yield c, {k: np.log2(np.load(T.IBD_READY / f"{c}.{k}.npy") + C) for k in ("healthy", "test")}
    genes = T.Genes()
    for name, g in T.load_diseases(genes).items():
        yield name, {k: np.log2(v + C) for k, v in g.items()}
    for name, g in T.load_pancreas(genes).items():
        if name != "GSE16515":  # 16 controles
            yield name, g


I_COHORTS = list(I.COHORTS)


def hub_correlations(x, hubs):
    """z de Fisher de cada hub contra todos los genes; NaN si alguno no se mide."""
    bad = ~np.isfinite(x).all(0) | ((x <= np.log2(C) + 1e-6).mean(0) > MAX_ZERO)
    r = stats.rankdata(np.where(np.isfinite(x), x, 0), axis=0).astype(np.float32)
    r -= r.mean(0)
    norm = np.sqrt((r ** 2).sum(0))
    bad |= norm == 0
    with np.errstate(invalid="ignore", divide="ignore"):
        rho = (r[:, hubs] / norm[hubs]).T @ (r / norm)
    rho[:, bad] = np.nan
    rho[bad[hubs]] = np.nan
    return np.arctanh(np.clip(rho, -.999, .999))


def pool(z, var):
    """Promedio con peso inverso a la varianza sobre el primer eje. (media, varianza)"""
    w = np.where(np.isfinite(z), 1 / var, 0)
    total = w.sum(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(total > 0, np.nansum(np.where(w > 0, z, 0) * w, 0) / total, np.nan), 1 / total


def bh(p):
    p = np.asarray(p, float)
    out, ok = np.full(p.shape, np.nan), np.isfinite(p)
    v = p[ok]
    order = np.argsort(v)
    q = np.minimum.accumulate((v[order] * len(v) / np.arange(1, len(v) + 1))[::-1])[::-1]
    back = np.empty(len(v))
    back[order] = np.minimum(q, 1)
    out[ok] = back
    return out


def heterogeneity(d, var):
    """p de la Q de Cochran por par (enfermedades en el primer eje)."""
    mean, _ = pool(d, var)
    k = np.isfinite(d).sum(0)
    q = np.nansum((d - mean) ** 2 / var, 0)
    return np.where(k > 1, stats.chi2.sf(q, np.maximum(k - 1, 1)), np.nan)


class Review:
    def __init__(self, z, n, hubs):
        self.z, self.n, self.row = z, n, {h: i for i, h in enumerate(hubs)}

    def cells(self, study, kind, net):
        return self.z[study][kind][[self.row[h] for h in net[:, 0]], net[:, 1]]

    def healthy(self, side, net):
        studies = [s for g in DISEASES.values() for s in g[side]]
        studies += [] if side else [s for s in ("BRCA", "LIHC", "COAD", "KIRP")]
        var = np.array([[1.06 / (self.n[s]["healthy"] - 3)] for s in studies])
        return pool(np.array([self.cells(s, "healthy", net) for s in studies]), var)[0]

    def delta(self, side, net):
        """(Δ, varianza) por enfermedad y par."""
        out = []
        for g in DISEASES.values():
            var = np.array([[sum(1.06 / (self.n[s][k] - 3) for k in ("healthy", "test"))] for s in g[side]])
            out.append(pool(np.array([self.cells(s, "test", net) - self.cells(s, "healthy", net)
                                      for s in g[side]]), var))
        return np.array([o[0] for o in out]), np.array([o[1] for o in out])

    def rules(self, net):
        d0, v0 = self.delta(0, net)
        d1, v1 = self.delta(1, net)
        both = np.isfinite(d0) & np.isfinite(d1)
        d0, d1 = np.where(both, d0, np.nan), np.where(both, d1, np.nan)
        q = bh(2 * stats.norm.sf(np.abs(d0) / np.sqrt(v0)))
        with np.errstate(invalid="ignore"):
            changes = (q < .05) & (stats.norm.sf(np.sign(d0) * d1 / np.sqrt(v1)) < .05)
            apart = (bh(heterogeneity(d0, v0)) < .05) & (heterogeneity(d1, v1) < .05)
        agree = np.full(len(net), np.nan)
        for j in range(len(net)):
            ok = both[:, j]
            if ok.sum() >= MIN_DISEASES:
                agree[j] = stats.spearmanr(d0[ok, j], d1[ok, j], alternative="greater").pvalue
        return {"d0": d0, "d1": d1, "q": q, "K2": changes, "K3": apart & (agree < .05),
                "measured": both.sum(0)}


def connection(review, net, pools, decile, rng):
    """K1 y el percentil de |z| contra satélites al azar del mismo hub."""
    percentile, value = [], []
    for side in (0, 1):
        real = review.healthy(side, net)
        rank = np.full(len(net), np.nan)
        for j, (h, s) in enumerate(net.tolist()):
            options = pools[decile[s]]
            fake = rng.choice(options[(options != s) & (options != h)], NULL_SATELLITES)
            null = np.abs(review.healthy(side, np.column_stack([np.full(len(fake), h), fake])))
            null = null[np.isfinite(null)]
            if np.isfinite(real[j]) and len(null):
                rank[j] = 100 * (null < abs(real[j])).mean()
        percentile.append(rank)
        value.append(real)
    with np.errstate(invalid="ignore"):
        ok = (percentile[0] > 95) & (percentile[1] > 95) & (np.sign(value[0]) == np.sign(value[1]))
    return ok, percentile, value


def stands_out(review, net, real, pools, decile, rng):
    """Posterior a los resultados: p de tener tantos cambios confirmados como el par, con satélites al azar."""
    p = {"K2": [], "K3": []}
    for j, (h, s) in enumerate(net.tolist()):
        options = pools[decile[s]]
        fake = rng.choice(options[(options != s) & (options != h)], min(NULL_SATELLITES, len(options) - 2), replace=False)
        f = review.rules(np.column_stack([np.full(len(fake), h), fake]))
        p["K2"].append((1 + (f["K2"].sum(0) >= real["K2"][:, j].sum()).sum()) / (1 + len(fake)))
        p["K3"].append(float(f["K3"].mean()))
    return np.array(p["K2"]), np.array(p["K3"])


def decide(pair, k1, k2, measured):
    if measured < MIN_DISEASES:
        return "no evaluable"
    if k1 and k2:
        return "se queda"
    if k1 or k2:
        return "sigue en estudio"
    return "se ajusta" if pair.split("→")[0] in NOT_RNA_HUBS or pair in NOT_RNA_PAIRS else "sale"


def main():
    rng = np.random.default_rng(SEED)
    names = [n for _, n in json.loads((D.CACHE / "genes.json").read_text())]
    index, panel = {}, {}
    for i, n in enumerate(names):
        index.setdefault(n, i)
        panel.setdefault(P.canonical_gene(n), i)
    chosen = json.loads((HERE.parent / "pair_discovery/pair_discovery_summary.json").read_text())
    lists = {"SNT": [f"{a}→{b}" for a, b in P.BASELINE_LOG2], "elegida": chosen["final_pairs_to_validate"],
             "reemplazo": REPLACEMENTS}
    nets = {k: np.array([[panel[g] if k == "SNT" else index[g] for g in p.split("→")] for p in v])
            for k, v in lists.items()}
    hubs = sorted({int(h) for net in nets.values() for h in net[:, 0]})

    z, n, level = {}, {}, []
    for study, g in sources(names):
        n[study] = {k: len(v) for k, v in g.items()}
        z[study] = {k: hub_correlations(v, hubs) for k, v in g.items()}
        if study in D.cohorts():
            level.append(g["healthy"].mean(0))
        print(study, n[study], flush=True)
    level = np.mean(level, 0)
    usable = np.flatnonzero(level >= 0)  # TPM de 1 o más en sano
    decile = np.searchsorted(np.quantile(level[usable], np.arange(.1, 1, .1)), level, "right")
    pools = {d: usable[decile[usable] == d] for d in range(10)}
    review = Review(z, n, hubs)

    out = {"n": n, "total_samples": total(n), "lists": {}}
    rows = []
    for label, net in nets.items():
        r = review.rules(net)
        k1, percentile, value = connection(review, net, pools, decile, rng)
        p_more, random_k3 = stands_out(review, net, r, pools, decile, np.random.default_rng([SEED, len(net), 1]))
        q_more = bh(p_more)
        null = []
        for _ in range(NULL_LISTS):
            fake = np.array([[h, rng.choice(pools[decile[s]][pools[decile[s]] != h])] for h, s in net.tolist()])
            f = review.rules(fake)
            null.append((int(f["K2"].any(0).sum()), int(f["K2"].sum()), int(f["K3"].sum())))
        null = np.array(null)
        real = (int(r["K2"].any(0).sum()), int(r["K2"].sum()), int(r["K3"].sum()))
        out["lists"][label] = {"pairs": len(net), "K1": int(k1.sum()), **{
            key: {"real": real[i], "random_mean": round(float(null[:, i].mean()), 2),
                  "random_min": int(null[:, i].min()), "random_max": int(null[:, i].max()),
                  "random_p95": float(np.percentile(null[:, i], 95)),
                  "p": round(float((1 + (null[:, i] >= real[i]).sum()) / (1 + NULL_LISTS)), 4)}
            for i, key in enumerate(("K2_pairs", "K2_events", "K3_pairs"))}}
        for j, pair in enumerate(lists[label]):
            hit = [f"{d}{'+' if r['d0'][i, j] > 0 else '-'}" for i, d in enumerate(DISEASES) if r["K2"][i, j]]
            rows.append({"list": label, "pair": pair, "decision": decide(pair, k1[j], bool(hit), r["measured"][j]),
                         "K1": int(k1[j]), "K2": len(hit), "K3": int(r["K3"][j]), "diseases_measured": int(r["measured"][j]),
                         "rho_healthy_discovery": number(np.tanh(value[0][j])),
                         "rho_healthy_confirmation": number(np.tanh(value[1][j])),
                         "percentile_discovery": number(percentile[0][j], 1),
                         "percentile_confirmation": number(percentile[1][j], 1), "p_more_changes_than_random": number(p_more[j], 4), "q_more_changes_than_random": number(q_more[j], 4),
                         "random_satellites_with_K3_pct": number(100 * random_k3[j], 1),
                         "changes": " ".join(hit)})
        print(label, out["lists"][label], flush=True)
    out["by_study"] = {p: {s: {k: number(np.tanh(review.cells(s, k, nets[lb][[j]])[0])) for k in ("healthy", "test")}
                           for s in z} for lb in nets for j, p in enumerate(lists[lb])}
    with open(HERE / "pair_review.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, rows[0])
        w.writeheader()
        w.writerows(rows)
    (HERE / "pair_review_summary.json").write_text(json.dumps(out, ensure_ascii=False, indent=1) + "\n")


def number(v, digits=3):
    return round(float(v), digits) if np.isfinite(v) else None


def total(n):
    """Muestras distintas: psoriasis y dermatitis, corazón, pulmón y articulación comparten controles."""
    shared = ["atopic_dermatitis", "hypersensitivity_pneumonitis", "hypertrophic_cardiomyopathy", "osteoarthritis"]
    return sum(sum(v.values()) for v in n.values()) - sum(n[s]["healthy"] for s in shared)


if __name__ == "__main__":
    main()
