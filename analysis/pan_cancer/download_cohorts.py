#!/usr/bin/env python3
"""
download_cohorts.py — Cohortes de PROTOCOL.md (TCGA abierto, NIH GDC)
=====================================================================
Fija las muestras en cohorts.json y guarda el TPM de los genes codificantes en la
caché local (fuera de git). Reanudable: solo baja lo que falta.

    python download_cohorts.py      # SNT_TCGA_FULL_CACHE=/ruta para la caché
"""
import http.client
import json
import os
import random
import sys
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CACHE = Path(os.getenv("SNT_TCGA_FULL_CACHE") or Path.home() / ".cache/snt_tcga_full")
PROJECTS = ("BRCA KIRC LUAD THCA PRAD LUSC LIHC HNSC COAD STAD UCEC KIRP").split()
SEED, N_TUMOR, MIN_NORMAL = 20261215, 100, 30
GDC = "https://api.gdc.cancer.gov/"


def fetch(url):
    for attempt in range(6):  # el GDC corta conexiones con cierta frecuencia
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read().decode()
        except (OSError, http.client.HTTPException):
            if attempt == 5:
                raise
            time.sleep(2 ** attempt)


def one_per_patient(project, sample_type):
    """{paciente: file_id}; con varias muestras se toma el primer file_id en orden."""
    wanted = {"cases.project.project_id": f"TCGA-{project}", "access": "open",
              "data_type": "Gene Expression Quantification",
              "analysis.workflow_type": "STAR - Counts", "cases.samples.sample_type": sample_type}
    filters = {"op": "and", "content": [
        {"op": "in", "content": {"field": k, "value": [v]}} for k, v in wanted.items()]}
    params = {"filters": json.dumps(filters), "fields": "file_id,cases.submitter_id",
              "format": "JSON", "size": "3000"}
    hits = json.loads(fetch(GDC + "files?" + urllib.parse.urlencode(params)))["data"]["hits"]
    out = {}
    for h in sorted(hits, key=lambda h: h["file_id"]):
        out.setdefault(h["cases"][0]["submitter_id"], h["file_id"])
    return out


def cohorts():
    path = HERE / "cohorts.json"
    if path.exists():
        return json.loads(path.read_text())
    rng, out = random.Random(SEED), {}
    for project in PROJECTS:
        normal = one_per_patient(project, "Solid Tissue Normal")
        tumor = one_per_patient(project, "Primary Tumor")
        free = sorted(f for case, f in tumor.items() if case not in normal)
        if len(normal) < MIN_NORMAL or len(free) < N_TUMOR:
            sys.exit(f"{project}: {len(normal)} sanos y {len(free)} tumores, no cumple el protocolo")
        out[project] = {"normal": sorted(normal.values()),
                        "tumor": sorted(rng.sample(free, N_TUMOR))}
    path.write_text(json.dumps(out, indent=1) + "\n")
    return out


def clinical():
    """{file_id: {stage, sex, age, race, ethnicity}} publicado por el GDC; lo ausente queda en None."""
    path = HERE / "clinical.json"
    if path.exists():
        return json.loads(path.read_text())
    fields = ["file_id", "cases.diagnoses.ajcc_pathologic_stage", "cases.diagnoses.figo_stage",
              "cases.demographic.sex_at_birth", "cases.demographic.age_at_index",
              "cases.demographic.race", "cases.demographic.ethnicity"]
    ids = [f for g in cohorts().values() for part in g.values() for f in part]
    out = {}
    for i in range(0, len(ids), 100):  # lotes chicos: el GDC corta respuestas grandes
        body = {"filters": {"op": "in", "content": {"field": "file_id", "value": ids[i:i + 100]}},
                "fields": ",".join(fields), "format": "JSON", "size": "100"}
        request = urllib.request.Request(GDC + "files", json.dumps(body).encode(),
                                         {"Content-Type": "application/json"})
        for h in json.loads(fetch(request))["data"]["hits"]:
            case = h.get("cases", [{}])[0]
            person = case.get("demographic", {})
            stages = [s for d in case.get("diagnoses", [])
                      if (s := d.get("ajcc_pathologic_stage") or d.get("figo_stage"))]
            out[h["file_id"]] = {
                "stage": stages[0] if stages else None, "sex": person.get("sex_at_birth"),
                "age": person.get("age_at_index"),
                **{k: None if str(person.get(k)).lower() in ("none", "not reported", "unknown")
                   else person[k] for k in ("race", "ethnicity")}}
    if set(out) != set(ids):
        raise RuntimeError(f"GDC devolvió {len(out)} de {len(ids)} muestras")
    path.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    return out


def download(file_id):
    path = CACHE / f"{file_id}.npy"
    if path.exists():
        return True
    try:
        rows = [p for line in fetch(GDC + "data/" + file_id).splitlines()
                if len(p := line.split("\t")) >= 7 and p[2] == "protein_coding"
                and not p[0].endswith("_PAR_Y")]
    except (OSError, http.client.HTTPException) as exc:
        print(f"{file_id}: {type(exc).__name__}", flush=True)
        return False
    genes = [[p[0], p[1]] for p in rows]
    index = CACHE / "genes.json"
    if not index.exists():
        index.write_text(json.dumps(genes))
    if json.loads(index.read_text()) != genes:  # columnas alineadas o nada
        raise RuntimeError(f"{file_id}: lista de genes distinta")
    tmp = path.with_suffix(".tmp.npy")
    np.save(tmp, np.array([float(p[6]) for p in rows], dtype=np.float32))
    tmp.rename(path)
    return True


def main():
    CACHE.mkdir(parents=True, exist_ok=True)
    groups = cohorts()
    ids = [f for g in groups.values() for part in g.values() for f in part]
    print({p: {k: len(v) for k, v in g.items()} for p, g in groups.items()}, flush=True)
    download(ids[0])  # fija genes.json antes de paralelizar
    for _ in range(8):
        missing = [f for f in ids if not (CACHE / f"{f}.npy").exists()]
        print(f"{time.strftime('%H:%M')} faltan {len(missing)} de {len(ids)}", flush=True)
        if not missing:
            return 0
        with ThreadPoolExecutor(3) as pool:
            list(pool.map(download, missing))
        time.sleep(10)
    return 1


if __name__ == "__main__":
    sys.exit(main())
