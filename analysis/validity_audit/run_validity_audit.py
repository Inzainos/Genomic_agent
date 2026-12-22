#!/usr/bin/env python3
"""
run_validity_audit.py — ¿Aguantan las firmas SNT una revisión por pares?
=======================================================================
Mide, con datos abiertos de TCGA (NIH GDC, STAR-Counts, tpm_unstranded):
  1. Reproducibilidad del baseline (las 40 muestras sanas originales).
  2. Falsos positivos en tejido mamario sano NO usado para el baseline.
  3. Discriminación tumor de mama vs mama sana, contra un solo gen.
  4. Especificidad: ¿la firma de cada cáncer sale más en ese cáncer?

validity_summary.json y file_ids.json son del motor de razón cruda (commit 9c9711a); con
el motor log2 este script da otros números: ver run_engine_comparison.py.

Usa las funciones y constantes de producción. Guarda solo IDs de archivo y
agregados; la expresión por paciente queda en la caché local, fuera de git.

    python run_validity_audit.py      # SNT_TCGA_CACHE=/ruta para la caché
"""
import http.client
import json
import logging
import os
import random
import statistics as st
import sys
import tempfile
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CACHE = Path(os.getenv("SNT_TCGA_CACHE") or Path(tempfile.gettempdir()) / "snt_validity_cache")
CACHE.mkdir(parents=True, exist_ok=True)
os.environ["SNT_DB_PATH"] = str(CACHE / "audit.db")
os.environ["SNT_DATA_DIR"] = str(CACHE)
os.environ["SNT_LOG_LEVEL"] = "ERROR"
os.environ["SNT_Z_THRESHOLD"] = "2.5"
sys.path[:0] = [str(ROOT / "agent_core"), str(ROOT / "genomic_database")]
logging.disable(logging.CRITICAL)

import agent_logic as A  # noqa: E402
import db_builder  # noqa: E402
from data_sanitizer import canonical_gene  # noqa: E402

SEED = 20261215
TUMORS = {"BRCA": 100, "LUAD": 30, "COAD": 30, "GBM": 30, "KIRC": 30, "SKCM": 30, "PAAD": 30}
OWN = {"Lung_Adenocarcinoma": "LUAD", "Colorectal_Cancer": "COAD", "Glioblastoma_GBM": "GBM",
       "Renal_Cell_Carcinoma": "KIRC", "Melanoma_BRAF_V600E": "SKCM", "Pancreatic_PDAC": "PAAD"}
PANEL = ({g for r in db_builder.BASELINE_NETWORK for g in r[:2]}
         | {g for r in db_builder.DISEASE_SNT_SIGNATURES for g in r[1:3]})
SIGN = {"LEAPFROG": 1, "SATELLITE_CAPTURE": -1}


def fetch(url):
    for attempt in range(6):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read().decode()
        except (OSError, http.client.HTTPException):
            if attempt == 5:
                raise
            time.sleep(2 ** attempt)


def query(project, sample_type):
    wanted = {"cases.project.project_id": f"TCGA-{project}", "access": "open",
              "data_type": "Gene Expression Quantification",
              "analysis.workflow_type": "STAR - Counts", "cases.samples.sample_type": sample_type}
    filters = {"op": "and", "content": [
        {"op": "in", "content": {"field": k, "value": [v]}} for k, v in wanted.items()]}
    params = {"filters": json.dumps(filters), "fields": "file_id", "format": "JSON", "size": "3000"}
    hits = json.loads(fetch("https://api.gdc.cancer.gov/files?" + urllib.parse.urlencode(params)))
    return sorted(h["file_id"] for h in hits["data"]["hits"])


def cohort_ids():
    """Muestras de la auditoría. Se fijan en file_ids.json para poder repetirla."""
    path = HERE / "file_ids.json"
    if path.exists():
        return json.loads(path.read_text())
    base = (ROOT / "analysis/baseline_derivation/normal_sample_file_ids.txt").read_text().split()
    groups = {"NORMAL_BASELINE": sorted(base),
              "NORMAL_HELDOUT": [f for f in query("BRCA", "Solid Tissue Normal") if f not in base]}
    rng = random.Random(SEED)
    for project, n in TUMORS.items():
        kind = "Metastatic" if project == "SKCM" else "Primary Tumor"
        groups[project] = sorted(rng.sample(query(project, kind), n))
    path.write_text(json.dumps(groups, indent=1) + "\n")
    return groups


def expression(file_id):
    path = CACHE / f"{file_id}.json"
    if path.exists():
        return json.loads(path.read_text())
    expr = {}
    for line in fetch("https://api.gdc.cancer.gov/data/" + file_id).splitlines():
        p = line.split("\t")
        if len(p) >= 7 and p[0].startswith("ENSG") and not p[0].endswith("_PAR_Y"):
            gene = canonical_gene(p[1])
            if gene in PANEL:
                expr[gene] = float(p[6])
    path.write_text(json.dumps(expr))
    return expr


def auc(pos, neg):
    """P(tumor > sano) + ½·P(empate)."""
    return sum((p > n) + 0.5 * (p == n) for p in pos for n in neg) / (len(pos) * len(neg))


def auc_ci(pos, neg, reps=2000):
    rng = random.Random(SEED)
    boots = sorted(auc(rng.choices(pos, k=len(pos)), rng.choices(neg, k=len(neg)))
                   for _ in range(reps))
    return [round(x, 3) for x in (auc(pos, neg), boots[int(.025 * reps)], boots[int(.975 * reps)])]


def main():
    db_builder.build_database()
    groups = cohort_ids()
    with ThreadPoolExecutor(6) as pool:
        data = {g: list(pool.map(expression, ids)) for g, ids in groups.items()}
    out = {"n": {g: len(v) for g, v in data.items()}}

    # 1. Baseline
    worst = pairs = 0
    for hub, sat, mean, sd, _ in db_builder.BASELINE_NETWORK:
        r = [e[sat] / e[hub] for e in data["NORMAL_BASELINE"] if e.get(hub, 0) > 0 and sat in e]
        if len(r) >= 10:
            m = st.mean(r)
            worst = max(worst, abs(m - mean), abs(max(st.pstdev(r), .05 * m, .01) - sd))
            pairs += 1
    out["baseline"] = {"pairs_reproduced": pairs, "max_abs_diff": round(worst, 5)}
    ref = {(h, s): m / sd for h, s, m, sd, _ in db_builder.BASELINE_NETWORK}
    capture = [(d, h, s) for d, h, s, kind, *_ in db_builder.DISEASE_SNT_SIGNATURES
               if kind == "SATELLITE_CAPTURE" and (h, s) in ref]
    out["z_floor"] = {
        "pairs_where_z_below_-2.5_is_impossible": sum(v <= 2.5 for v in ref.values()),
        "pairs_total": len(ref),
        "capture_signatures_evaluable": len(capture),
        "capture_signatures_unreachable": sum(ref[h, s] <= 2.5 for _, h, s in capture)}

    # Corrida de producción por muestra
    runs = {}
    for g, exprs in data.items():
        runs[g] = []
        for e in exprs:
            triage = A.run_level1_triage(e)
            hits = [m for m in triage if m.confirmed]
            orphans = A.run_level2_block_scanner(e, {(m.hub_gene, m.satellite_gene) for m in triage})
            signed = [m for m in hits if m.detected_z_score * SIGN.get(m.expected_anomaly, 0) >= 0]
            runs[g].append({"hits": len(hits), "all": len(hits) + len(orphans),
                            "any": {m.disease_name for m in hits},
                            "signed": {m.disease_name for m in signed}})

    # 2. Positivos por grupo
    out["pct_samples_with_any_disease"] = {
        g: round(100 * st.mean(bool(r["any"]) for r in v), 1) for g, v in runs.items()}
    out["mean_confirmed"] = {g: round(st.mean(r["hits"] for r in v), 2) for g, v in runs.items()}

    # 3. Tumor de mama vs mama sana no vista [AUC, IC95 bajo, alto]
    t, n = "BRCA", "NORMAL_HELDOUT"
    out["auc_breast_tumor_vs_heldout_normal"] = {
        "SNT_level1_count": auc_ci([r["hits"] for r in runs[t]], [r["hits"] for r in runs[n]]),
        "SNT_level1+2_count": auc_ci([r["all"] for r in runs[t]], [r["all"] for r in runs[n]]),
        **{f"single_gene_{g}": auc_ci([e[g] for e in data[t]], [e[g] for e in data[n]])
           for g in ("TOP2A", "PLK1", "MYC")}}

    # 4. Especificidad entre cánceres
    for key in ("any", "signed"):
        table = {}
        for disease, own in OWN.items():
            rest = [r for g in TUMORS if g != own for r in runs[g]]
            sens = st.mean(disease in r[key] for r in runs[own])
            other = st.mean(disease in r[key] for r in rest)
            table[disease] = {"own": own, "sensitivity_pct": round(100 * sens),
                              "positive_in_other_cancers_pct": round(100 * other),
                              "youden_J": round(sens - other, 2)}
        out["specificity_current" if key == "any" else "specificity_requiring_sign"] = table

    (HERE / "validity_summary.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
