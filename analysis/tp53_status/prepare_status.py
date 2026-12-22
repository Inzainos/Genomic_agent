#!/usr/bin/env python3
"""
prepare_status.py — Estado de mutación de TP53 de cada tumor, con datos abiertos del GDC
========================================================================================
    python prepare_status.py   # → status.json

No calcula ninguna correlación. Paciente sin archivo de mutaciones = null, nunca "sin mutación".
"""
import json
import sys
import time
import urllib.request
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
ANALYSIS = HERE.parent
API = "https://api.gdc.cancer.gov/"
TRIES = 20
PROJECTS = ["TCGA-" + p for p in ("BRCA", "KIRC", "LUAD", "THCA", "PRAD", "LUSC", "LIHC", "HNSC", "COAD", "STAD",
                                 "UCEC", "KIRP")] + ["CPTAC-3", "REBC-THYR"]
# consecuencias que cambian la proteína
CODING = {"missense_variant", "stop_gained", "frameshift_variant", "splice_acceptor_variant",
          "splice_donor_variant", "inframe_deletion", "inframe_insertion", "start_lost", "stop_lost",
          "protein_altering_variant"}


def query(endpoint, content, fields, size=10000):
    """Todos los registros en una sola página; el GDC a veces deja colgada una petición y hay que repetirla."""
    body = json.dumps({"filters": {"op": "and", "content": [
        {"op": "in", "content": {"field": k, "value": v}} for k, v in content.items()]},
        "fields": ",".join(fields), "format": "JSON", "size": size}).encode()
    for _ in range(TRIES):
        try:
            request = urllib.request.Request(API + endpoint, body, {"Content-Type": "application/json"})
            with urllib.request.urlopen(request, timeout=40) as r:
                data = json.load(r)["data"]
            break
        except OSError as e:
            error = e
            time.sleep(2)
    else:
        sys.exit(f"GDC no responde: {error}")
    if len(data["hits"]) != data["pagination"]["total"]:
        sys.exit(f"{endpoint}: llegaron {len(data['hits'])} de {data['pagination']['total']}")
    return data["hits"]


def tumors():
    """{grupo: [file_id]}: los tumores de la revisión de pares."""
    first = json.loads((ANALYSIS / "pan_cancer/cohorts.json").read_text())
    second = json.loads((ANALYSIS / "pair_discovery/test_tumors.json").read_text())
    outside = json.loads((ANALYSIS / "external_validation/cohorts.json").read_text())
    return {**{p: g["tumor"] + second[p] for p, g in first.items()}, **{p: g["tumor"] for p, g in outside.items()}}


def main():
    groups = tumors()
    ids = sorted({f for g in groups.values() for f in g})
    case, sequenced, found = {}, set(), {}
    for project in PROJECTS:
        where = {"cases.project.project_id": [project], "access": ["open"]}
        for h in query("files", {**where, "data_type": ["Gene Expression Quantification"]},
                       ["file_id", "cases.case_id"]):
            case[h["file_id"]] = h["cases"][0]["case_id"]
        for h in query("files", {**where, "data_type": ["Masked Somatic Mutation"]}, ["file_id", "cases.case_id"]):
            sequenced |= {c["case_id"] for c in h["cases"]}
        for h in query("ssm_occurrences", {"case.project.project_id": [project],
                                           "ssm.consequence.transcript.gene.symbol": ["TP53"]},
                       ["case.case_id", "ssm.consequence.transcript.gene.symbol",
                        "ssm.consequence.transcript.is_canonical",
                        "ssm.consequence.transcript.consequence_type"]):
            for c in h["ssm"]["consequence"]:
                t = c["transcript"]
                if t["gene"]["symbol"] == "TP53" and t.get("is_canonical"):
                    found.setdefault(h["case"]["case_id"], set()).add(t["consequence_type"])
        print(project, len(case), len(sequenced), len(found), flush=True)
    case = {f: case[f] for f in ids if f in case}
    status = {}
    for f, c in case.items():
        kinds = sorted(found.get(c, set()) & CODING)
        status[f] = None if c not in sequenced else {"mutated": bool(kinds), "kinds": kinds}
    missing = [f for f in ids if f not in case]
    out = {"date": time.strftime("%Y-%m-%d"), "files_without_case": missing,
           "count": {g: dict(Counter("unknown" if status.get(f) is None else
                                     "mutated" if status[f]["mutated"] else "wild_type" for f in v))
                     for g, v in groups.items()}, "status": dict(sorted(status.items()))}
    (HERE / "status.json").write_text(json.dumps(out, indent=0, ensure_ascii=False) + "\n")
    for g, n in out["count"].items():
        print(g, n)
    print("sin caso", len(missing), "mutados sin archivo", len(set(found) - sequenced))


if __name__ == "__main__":
    main()
