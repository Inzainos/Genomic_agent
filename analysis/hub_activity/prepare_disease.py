#!/usr/bin/env python3
"""
prepare_disease.py — Deja listas las muestras de intestino de PROTOCOL.md
=========================================================================
    python prepare_disease.py   # → TPM por grupo en la caché y groups.json

Mismo camino que `ibd_validation/run_ibd.py --prepare`. Aquí se arman además los grupos de Crohn de
recto o colon, que no se habían usado. No calcula ningún puntaje.
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "ibd_validation"))
import run_ibd as I  # noqa: E402

READY = I.CACHE / "hub_activity_ready"


def colonic(diagnosis):
    return lambda t: t.get("diagnosis") == diagnosis and t.get("disease subtype") != "ileal CD"


# cohorte: (estudio, {grupo: (regla, personas esperadas)})
COHORTS = {
    "GSE193677_rectum": ("GSE193677", {"CD": (I.mount_sinai("Rectum", "CD.I"), 116),
                                       "UC": (I.mount_sinai("Rectum", "UC.I"), 144),
                                       "healthy": (I.mount_sinai("Rectum", "Control.NonI"), 225)}),
    "GSE117993": ("GSE117993", {"CD": (colonic("CD"), 32), "UC": (colonic("UC"), 43),
                                "healthy": (colonic("Control"), 55),
                                "CD_ileal": (lambda t: t.get("disease subtype") == "ileal CD", 60)}),
    "GSE111889": ("GSE111889", {"CD": (I.hmp2("Rectum", "Crohn's Disease"), 43),
                                "UC": (I.hmp2("Rectum", "Ulcerative Colitis"), 25),
                                "healthy": (I.hmp2("Rectum", "Non IBD"), 22)}),
    "GSE165512": ("GSE165512", {"CD": (I.tagged(tissue="colon", **{"disease state": "Chrohn's Disease"}), 40),
                                "UC": (I.tagged(tissue="colon", **{"disease state": "Ulcerative colitis"}), 40),
                                "healthy": (I.tagged(tissue="colon", **{"disease state": "Healthy"}), 35)})}


def main():
    READY.mkdir(exist_ok=True)
    kb = I.R.exon_union_kb()
    by_symbol = I.symbol_kb(kb)
    out = {}
    for cohort, (study, kinds) in COHORTS.items():
        groups = {k: I.pick(study, *rule) for k, rule in kinds.items()}
        wanted = [column for g in groups.values() for _, column in g]
        data = I.table(study, wanted)
        if not I.MATRIX[study].endswith(".tar"):
            data = I.to_tpm(study, data, kb if study in I.ENSEMBL else by_symbol)
        keys = I.R.gene_keys("GSE237995" if study in I.ENSEMBL else study, data)
        empty = np.full(len(wanted), np.nan, np.float32)
        full = np.stack([empty if k is None else data[k] for k in keys], axis=1)
        start = 0
        out[cohort] = {}
        for kind, g in groups.items():
            part = full[start:start + len(g)]
            start += len(g)
            np.save(READY / f"{cohort}.{kind}.npy", part)
            detected = (part > 0).sum(1)
            out[cohort][kind] = {"samples": len(g), "gsm": [gsm for gsm, _ in g],
                                 "genes_measured": int((~np.isnan(part[0])).sum()),
                                 "detected_median": int(np.median(detected)), "detected_min": int(detected.min())}
            print(cohort, kind, {k: v for k, v in out[cohort][kind].items() if k != "gsm"}, flush=True)
    (HERE / "groups.json").write_text(json.dumps(out, ensure_ascii=False, indent=1) + "\n")


if __name__ == "__main__":
    main()
