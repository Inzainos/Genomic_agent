#!/usr/bin/env python3
"""
marker_check.py — Control posterior a los resultados (no estaba en PROTOCOL.md)
==============================================================================
¿Traen señal los tres estudios? AUC con dirección de genes que ya se sabe que suben en el
cáncer de próstata, y pacientes cuyo tumor supera a su propio tejido sin tumor.
    python marker_check.py              # → marker_check.json
"""
import json

import numpy as np
import run_prostate as R

GENES = ("AMACR", "HPN")


def main():
    R.load(np.random.default_rng(R.SEED))
    out = {}
    for study, g in R.STUDY.items():
        out[study] = {}
        for gene in GENES:
            i = R.P.W["names"].index(gene)
            tumor, healthy = (dict(zip(g["patient"][k].tolist(), g["tpm"][k][:, i].tolist()))
                              for k in ("test", "healthy"))
            both = tumor.keys() & healthy.keys()
            out[study][gene] = {
                "auc": round(float(R.auc(np.array(list(tumor.values())), np.array(list(healthy.values())))), 3),
                "higher_in_own_tumor": f"{sum(tumor[p] > healthy[p] for p in both)}/{len(both)}"}
    (R.HERE / "marker_check.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
