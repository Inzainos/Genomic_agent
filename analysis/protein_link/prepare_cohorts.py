#!/usr/bin/env python3
"""
prepare_cohorts.py — Pacientes con proteína y ARN en CPTAC, sin analizar ningún valor
====================================================================================
    python prepare_cohorts.py    # descarga reanudable → cohorts.json y coverage.json

Las tablas de proteína (log2_ratio) salen de https://pdc.cancer.gov y los archivos de ARN
se buscan en https://api.gdc.cancer.gov. Las tablas se guardan en SNT_CPTAC (por defecto
~/.cache/snt_cptac), nunca en el repositorio. De ellas solo se lee qué está medido.
coverage.json dice cuántos hubs y conexiones se podrían probar; TRRUST se lee de SNT_TRRUST.
"""
import hashlib
import json
import os
import sys
import time
import urllib.error
import urllib.request
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
CACHE = Path(os.getenv("SNT_CPTAC") or Path.home() / ".cache/snt_cptac")
PDC, GDC = "https://pdc.cancer.gov/graphql", "https://api.gdc.cancer.gov/files"
DISCOVERY = {"BRCA": "PDC000120", "COAD": "PDC000116", "OV": "PDC000110", "CCRCC": "PDC000127",
             "UCEC": "PDC000125", "LUAD": "PDC000153", "GBM": "PDC000204", "HNSCC": "PDC000221",
             "LSCC": "PDC000234", "PDAC": "PDC000270"}
CONFIRMATORY = {"LUAD": "PDC000489", "GBM": "PDC000446", "CCRCC": "PDC000411"}
TRRUST = Path(os.getenv("SNT_TRRUST") or Path.home() / ".cache/snt_networks/trrust_human.tsv")
TRRUST_SHA256 = "9b909319ccc8e36588b5a1bd3640e0dfba03936c6fc154cc4304d742bec11bed"
MIN_SHARE, MIN_CANCERS = 0.5, 5
SYMBOL = {"PRKN": "PARK2"}  # nombre anterior que usan algunas tablas de PDC
KINDS = {"tumor": "Primary Tumor", "normal": "Solid Tissue Normal"}


def post(url, body):
    request = urllib.request.Request(url, json.dumps(body).encode(),
                                     {"Content-Type": "application/json"})
    for attempt in range(6):
        try:
            with urllib.request.urlopen(request, timeout=280) as response:
                return json.load(response)
        except urllib.error.HTTPError as error:
            sys.exit(f"{url}: {error.code} {error.read().decode()[:300]}")
        except OSError as error:
            print(f"reintento {attempt + 1}: {error}", flush=True)
            time.sleep(8 * (attempt + 1))
    sys.exit(f"{url}: sin respuesta")


def protein(study):
    """Matriz genes × alícuotas y la ficha de cada alícuota, desde la copia local si existe."""
    path = CACHE / f"{study}.json"
    if not path.exists():
        matrix = post(PDC, {"query": '{ quantDataMatrix(pdc_study_id:"%s", data_type:"log2_ratio", '
                                     'acceptDUA:true) }' % study})
        samples = post(PDC, {"query": '{ biospecimenPerStudy(pdc_study_id:"%s", acceptDUA:true)'
                                      '{ aliquot_submitter_id sample_type case_submitter_id } }' % study})
        if "errors" in matrix or "errors" in samples:
            print(f"{study}: PDC no entrega la tabla: "
                  f"{str(matrix.get('errors') or samples.get('errors'))[:200]}")
            return None
        CACHE.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps([matrix["data"]["quantDataMatrix"],
                                    samples["data"]["biospecimenPerStudy"]]))
    return json.loads(path.read_text())


def digest(matrix):
    """Huella que no depende del orden en que PDC devuelva filas y columnas."""
    order = sorted(range(1, len(matrix[0])), key=lambda i: matrix[0][i])
    rows = sorted([r[0], *(r[i] for i in order)] for r in matrix[1:])
    return hashlib.sha256(json.dumps([[matrix[0][i] for i in order], rows]).encode()).hexdigest()


def aliquots(matrix, samples):
    """tipo → paciente → columnas de la matriz."""
    known = {s["aliquot_submitter_id"]: s for s in samples}
    out = {k: defaultdict(list) for k in KINDS}
    for column in matrix[0][1:]:
        name = column.split(":", 1)[1]
        sample = known.get(name) or known.get(name.rsplit(".", 1)[0])
        for kind, label in KINDS.items():
            if sample and sample["sample_type"] == label:
                out[kind][sample["case_submitter_id"]].append(column)
    return out


def rna(cases):
    """tipo → paciente → archivos abiertos de expresión (GDC STAR)."""
    def within(field, value):
        return {"op": "in", "content": {"field": field, "value": value}}
    hits = post(GDC, {"filters": {"op": "and", "content": [
        within("cases.submitter_id", sorted(cases)), within("access", ["open"]),
        within("data_type", ["Gene Expression Quantification"]),
        within("analysis.workflow_type", ["STAR - Counts"])]},
        "fields": "file_id,cases.submitter_id,cases.samples.sample_type", "size": 5000})["data"]["hits"]
    out = {k: defaultdict(list) for k in KINDS}
    for hit in hits:
        for case in hit["cases"]:
            for kind, label in KINDS.items():
                if {s["sample_type"] for s in case["samples"]} == {label}:
                    out[kind][case["submitter_id"]].append(hit["file_id"])
    return out


def cohort(study, skip=frozenset()):
    table = protein(study)
    if table is None:
        return None
    matrix, samples = table
    columns = aliquots(matrix, samples)
    files = rna(set(columns["tumor"]) | set(columns["normal"]))
    out = {"pdc_study_id": study, "sha256": digest(matrix), "genes": len(matrix) - 1}
    for kind in KINDS:
        both = sorted((set(columns[kind]) & set(files[kind])) - set(skip))
        out[f"n_protein_{kind}"] = len(set(columns[kind]) - set(skip))
        out[kind] = {c: {"protein": sorted(columns[kind][c]), "rna": min(files[kind][c])} for c in both}
    return out


def measured(entry, kind, cases=None):
    """Genes con proteína en al menos la mitad de los pacientes; no mira el valor."""
    matrix, _ = protein(entry["pdc_study_id"])
    position = {c: i for i, c in enumerate(matrix[0])}
    columns = [[position[c] for c in v["protein"]] for case, v in entry[kind].items()
               if cases is None or case in cases]
    return {row[0] for row in matrix[1:]
            if sum(any(row[i] != "NaN" for i in c) for c in columns) >= MIN_SHARE * len(columns)}


def networks():
    """TRRUST y las dos listas de 50 pares, sin autorregulación."""
    if hashlib.sha256(TRRUST.read_bytes()).hexdigest() != TRRUST_SHA256:
        sys.exit("TRRUST no es la versión del protocolo")
    analysis = HERE.parent
    frozen = json.loads((analysis / "pair_discovery/pair_discovery_summary.json").read_text())
    references = json.loads((analysis.parent / "genomic_database/tissue_references.json").read_text())
    return {"TRRUST": {tuple(line.split("\t")[:2]) for line in TRRUST.read_text().splitlines()},
            "SNT": {tuple(p[1:3]) for p in references["references"][0]["pairs"] if p[0] == "SNT"},
            "SELECTED": {tuple(p.split("→")) for p in frozen["final_pairs_to_validate"]}}


def coverage(cohorts):
    discovery = cohorts["discovery"]
    genes = {k: measured(v, "tumor") for k, v in discovery.items()}
    paired = {f"{part}/{k}": sorted(set(v["tumor"]) & set(v["normal"]))
              for part, group in cohorts.items() for k, v in group.items()}
    out = {"paired_patients": {k: len(v) for k, v in paired.items()}, "networks": {}}
    for name, edges in networks().items():
        edges = {(h, s) for h, s in edges if h != s}
        cancers = {h: sum(h in g or SYMBOL.get(h) in g for g in genes.values()) for h, _ in edges}
        testable = {h for h, n in cancers.items() if n >= MIN_CANCERS}
        out["networks"][name] = {
            "hubs": len(cancers), "edges": len(edges), "testable_hubs": len(testable),
            "testable_edges": sum(h in testable for h, _ in edges),
            "edges_by_cancer": {k: sum(h in testable and h in g for h, _ in edges)
                                for k, g in genes.items()}}
    return out


def main():
    discovery = {k: cohort(s) for k, s in DISCOVERY.items()}
    seen = {c for v in discovery.values() for kind in KINDS for c in v[kind]}
    confirmatory = {k: cohort(s, seen) for k, s in CONFIRMATORY.items()}
    out = {"discovery": discovery, "confirmatory": {k: v for k, v in confirmatory.items() if v}}
    (HERE / "cohorts.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    summary = coverage(out)
    (HERE / "coverage.json").write_text(json.dumps(summary, indent=1, sort_keys=True) + "\n")
    print(json.dumps(summary, indent=1))
    for part, cohorts in out.items():
        for k, v in cohorts.items():
            print(f"{part:13}{k:6} genes {v['genes']:6} proteína {v['n_protein_tumor']:4}/"
                  f"{v['n_protein_normal']:4}  con ARN {len(v['tumor']):4}/{len(v['normal']):4}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
