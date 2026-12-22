#!/usr/bin/env python3
"""
run_engine_comparison.py — Motor de razón cruda (v1) contra motor log2 (v2)
===========================================================================
Compara, muestra por muestra y con los mismos datos de TCGA:
  v1: Z sobre TPM(sat)/TPM(hub), 44 firmas, sin exigir dirección. Se reimplementa
      aquí y se verifica contra scale_976/scale_results.jsonl, el registro por
      paciente de la corrida original.
  v2: las funciones de producción actuales de agent_logic.

Responde tres preguntas: ¿bajan los falsos positivos en mama sana no vista?,
¿se conserva la separación tumor-sano?, ¿supera SNT a un solo gen de
proliferación? Guarda solo agregados.

    python run_engine_comparison.py      # SNT_TCGA_CACHE=/ruta para la caché
"""
import json
import math
import statistics as st
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import run_validity_audit as V
from run_validity_audit import A, OWN, ROOT, SEED, TUMORS, db_builder

SCALE = ROOT / "analysis/real_patient_validation/scale_976"
Z = 2.5
C = db_builder.LOG2_PSEUDOCOUNT
REPS = 5000
RAW = {(h, s): (m, sd) for h, s, m, sd, _ in db_builder.BASELINE_NETWORK}
SIGNATURES = [r[:4] for r in db_builder.DISEASE_SNT_SIGNATURES]
TUMOR, NORMAL = "BRCA_976", "NORMAL_HELDOUT"


def result(hits, orphans):
    pairs = {(h, s) for _, h, s in hits} | set(orphans)
    return {"hits": len(hits), "orphans": len(orphans), "pairs": len(pairs),
            "diseases": {d for d, *_ in hits}}


def v1(e):
    def z(pair):
        hub, sat = pair
        if pair not in RAW or e.get(hub, 0) <= 0 or sat not in e:
            return None
        return (e[sat] / e[hub] - RAW[pair][0]) / RAW[pair][1]
    triage = [(d, h, s, z((h, s))) for d, h, s, _ in SIGNATURES]
    triage = [t for t in triage if t[3] is not None]
    seen = {(h, s) for _, h, s, _ in triage}
    return result([t[:3] for t in triage if abs(t[3]) > Z],
                  [p for p in RAW if p not in seen and z(p) is not None and abs(z(p)) > Z])


def v2(e):
    hits = [(m.disease_name, m.hub_gene, m.satellite_gene)
            for m in A.run_level1_triage(e) if m.confirmed]
    orphans = A.run_level2_block_scanner(e, {h[1:] for h in hits})
    return result(hits, [(a.hub_gene, a.satellite_gene) for a in orphans])


def log_ratio(e, pair, c):
    hub, sat = pair
    if hub not in e or sat not in e or (e[hub] <= 0 and e[sat] <= 0):
        return None
    return math.log2((e[sat] + c) / (e[hub] + c))


def deviating_pairs(samples, baseline, c):
    """Pares con |Z| > 2.5 por muestra, con el baseline rederivado para ese c."""
    table = {}
    for pair in db_builder.BASELINE_LOG2:
        values = [x for e in baseline if (x := log_ratio(e, pair, c)) is not None]
        table[pair] = st.mean(values), st.stdev(values)
    return [sum(x is not None and abs((x - m) / sd) > Z
                for p, (m, sd) in table.items() for x in [log_ratio(e, p, c)]) for e in samples]


def auc(pos, neg):
    """P(tumor > sano) + ½·P(empate)."""
    neg = np.sort(neg)
    return float((np.searchsorted(neg, pos, "left") + np.searchsorted(neg, pos, "right")).mean()
                 / (2 * len(neg)))


def ci(values):
    return [round(float(x), 3) for x in np.percentile(values, [2.5, 97.5])]


def rate(flags):
    """Porcentaje con IC 95 % de Wilson."""
    n, p, k = len(flags), st.mean(flags), 1.96
    mid, half = p + k * k / (2 * n), k * math.sqrt(p * (1 - p) / n + k * k / (4 * n * n))
    return [round(100 * x / (1 + k * k / n), 1) if i else round(100 * x, 1)
            for i, x in enumerate((p, mid - half, mid + half))]


def bands(run):
    """Media, mínimo y máximo de pares, y detección con a lo más 5 % de sanos sobre el corte."""
    tumor, healthy = (np.array([r["pairs"] for r in run[g]]) for g in (TUMOR, NORMAL))
    cut = min(c for c in range(len(RAW) + 2) if (healthy >= c).mean() <= .05)
    return {**{name: {"mean": round(float(v.mean()), 1), **dict(zip(
                ("min", "q1", "median", "q3", "max"), np.percentile(v, [0, 25, 50, 75, 100]).tolist()))}
               for name, v in (("tumor", tumor), ("healthy", healthy))},
            "cut_pairs": cut, "healthy_above_cut_pct": round(100 * float((healthy >= cut).mean()), 1),
            "tumor_detected_pct": round(100 * float((tumor >= cut).mean()), 1)}


def mcnemar(before, after):
    """Prueba exacta pareada sobre las mismas muestras: positivas antes contra después."""
    lost = sum(a and not b for a, b in zip(before, after))
    gained = sum(b and not a for a, b in zip(before, after))
    n = lost + gained
    p = min(1.0, 2 * sum(math.comb(n, k) for k in range(min(lost, gained) + 1)) / 2 ** n)
    return {"before": sum(before), "after": sum(after), "no_longer_positive": lost,
            "newly_positive": gained, "p_exact": round(p, 4)}


def main():
    db_builder.build_database()
    groups = V.cohort_ids()
    scale = dict(line.split() for line in (SCALE / "tcga_case_file_ids.txt").read_text().splitlines())
    groups[TUMOR] = sorted(scale)
    with ThreadPoolExecutor(3) as pool:
        data = {g: list(pool.map(V.expression, ids)) for g, ids in groups.items()}
    runs = {name: {g: [f(e) for e in v] for g, v in data.items()}
            for name, f in (("v1_raw", v1), ("v2_log2", v2))}

    # v1 reimplementado == registro por paciente de la corrida original. El registro es
    # anterior a la regla 8: contaba NRAS→PI3K (gen ausente) como un huérfano fijo.
    record = {r["file_id"]: (r["confirmed"], r["orphans"], set(r["diseases"]))
              for r in map(json.loads, (SCALE / "scale_results.jsonl").read_text().splitlines())}
    same = sum(record[i] == (r["hits"], r["orphans"] + 1, r["diseases"])
               for i, r in zip(groups[TUMOR], runs["v1_raw"][TUMOR]))
    out = {"n": {g: len(v) for g, v in data.items()},
           "v1_identical_to_original_record": f"{same}/{len(record)}"}

    for name, run in runs.items():
        table = {}
        for disease, own in OWN.items():
            rest = [r for g in TUMORS if g != own for r in run[g]]
            sens = st.mean(disease in r["diseases"] for r in run[own])
            other = st.mean(disease in r["diseases"] for r in rest)
            table[disease] = {"own": own, "sensitivity_pct": round(100 * sens),
                              "positive_in_other_cancers_pct": round(100 * other),
                              "youden_J": round(sens - other, 2)}
        out[name] = {
            "pct_with_any_confirmed_signature_wilson95": {
                g: rate([r["hits"] > 0 for r in v]) for g, v in run.items()},
            "pct_with_any_deviating_pair_wilson95": {
                g: rate([r["pairs"] > 0 for r in v]) for g, v in run.items()},
            "mean_confirmed": {g: round(st.mean(r["hits"] for r in v), 2) for g, v in run.items()},
            "mean_deviating_pairs": {
                g: round(st.mean(r["pairs"] for r in v), 2) for g, v in run.items()},
            "bands_breast": bands(run),
            "specificity": table}

    out["heldout_normals_with_any_signature_mcnemar"] = mcnemar(
        *([r["hits"] > 0 for r in runs[v][NORMAL]] for v in ("v1_raw", "v2_log2")))

    # AUC y diferencias pareadas: cada réplica remuestrea pacientes, no puntajes
    scores = {f"{name}_{key}": [np.array([r[key] for r in run[g]], float) for g in (TUMOR, NORMAL)]
              for name, run in runs.items() for key in ("hits", "pairs")}
    for gene in ("PLK1", "TOP2A"):
        scores[gene] = [np.array([e[gene] for e in data[g]]) for g in (TUMOR, NORMAL)]
    for c in (0.01, 0.1, 1.0):
        base = data["NORMAL_BASELINE"]
        scores[f"pairs_c={c}"] = [np.array(deviating_pairs(data[g], base, c), float)
                                  for g in (TUMOR, NORMAL)]
    rng = np.random.default_rng(SEED)
    boots = {k: [] for k in scores}
    n_t, n_n = len(data[TUMOR]), len(data[NORMAL])
    for _ in range(REPS):
        t, n = rng.integers(0, n_t, n_t), rng.integers(0, n_n, n_n)
        for k, (pos, neg) in scores.items():
            boots[k].append(auc(pos[t], neg[n]))
    boots = {k: np.array(v) for k, v in boots.items()}
    out["auc_ci95"] = {k: [round(auc(*v), 3), *ci(boots[k])] for k, v in scores.items()}
    out["auc_difference_ci95"] = {
        f"{a} - {b}": [round(auc(*scores[a]) - auc(*scores[b]), 3), *ci(boots[a] - boots[b])]
        for a, b in (("v2_log2_pairs", "v1_raw_pairs"), ("v2_log2_hits", "v1_raw_hits"),
                     ("v2_log2_pairs", "PLK1"), ("v2_log2_pairs", "TOP2A"),
                     ("v1_raw_pairs", "PLK1"), ("v1_raw_pairs", "TOP2A"))}
    out["pseudocount_sensitivity"] = {
        str(c): {"mean_pairs_heldout_normal": round(float(scores[f"pairs_c={c}"][1].mean()), 2),
                 "mean_pairs_tumor": round(float(scores[f"pairs_c={c}"][0].mean()), 2),
                 "auc": out["auc_ci95"][f"pairs_c={c}"]} for c in (0.01, 0.1, 1.0)}

    (V.HERE / "engine_comparison.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
