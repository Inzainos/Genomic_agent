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
# consecuencias que cambian la proteína
CODING = {"missense_variant", "stop_gained", "frameshift_variant", "splice_acceptor_variant",
          "splice_donor_variant", "inframe_deletion", "inframe_insertion", "start_lost", "stop_lost",
          "protein_altering_variant"}


def query(endpoint, content, fields, size=2000):
    out = []
    while True:
        body = json.dumps({"filters": {"op": "and", "content": [
            {"op": "in", "content": {"field": k, "value": v}} for k, v in content.items()]},
            "fields": ",".join(fields), "format": "JSON", "size": size, "from": len(out)}).encode()
        for attempt in range(5):
            try:
                request = urllib.request.Request(API + endpoint, body, {"Content-Type": "application/json"})
                with urllib.request.urlopen(request, timeout=120) as r:
                    data = json.load(r)["data"]
                break
            except OSError as e:
                if attempt == 4:
                    sys.exit(f"GDC no responde: {e}")
                time.sleep(5 * (attempt + 1))
        out += data["hits"]
        if not data["hits"] or len(out) >= data["pagination"]["total"]:
            return out


def tumors():
    """{grupo: [file_id]}: los tumores de la revisión de pares."""
    first = json.loads((ANALYSIS / "pan_cancer/cohorts.json").read_text())
    second = json.loads((ANALYSIS / "pair_discovery/test_tumors.json").read_text())
    outside = json.loads((ANALYSIS / "external_validation/cohorts.json").read_text())
    return {**{p: g["tumor"] + second[p] for p, g in first.items()}, **{p: g["tumor"] for p, g in outside.items()}}


def main():
    groups = tumors()
    ids = sorted({f for g in groups.values() for f in g})
    case = {}
    for i in range(0, len(ids), 500):
        for h in query("files", {"file_id": ids[i:i + 500]}, ["file_id", "cases.case_id"]):
            case[h["file_id"]] = h["cases"][0]["case_id"]
    cases = sorted(set(case.values()))
    sequenced, found = set(), {}
    for i in range(0, len(cases), 300):
        part = cases[i:i + 300]
        for h in query("files", {"cases.case_id": part, "data_type": ["Masked Somatic Mutation"], "access": ["open"]},
                       ["file_id", "cases.case_id"]):
            sequenced |= {c["case_id"] for c in h["cases"]}
        for h in query("ssm_occurrences", {"case.case_id": part, "ssm.consequence.transcript.gene.symbol": ["TP53"]},
                       ["case.case_id", "ssm.consequence.transcript.gene.symbol",
                        "ssm.consequence.transcript.is_canonical",
                        "ssm.consequence.transcript.consequence_type", "ssm.consequence.transcript.aa_change"]):
            for c in h["ssm"]["consequence"]:
                t = c["transcript"]
                if t["gene"]["symbol"] == "TP53" and t.get("is_canonical"):
                    found.setdefault(h["case"]["case_id"], []).append((t["consequence_type"], t.get("aa_change")))
    status = {}
    for f, c in case.items():
        kinds = sorted({k for k, _ in found.get(c, []) if k in CODING})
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
