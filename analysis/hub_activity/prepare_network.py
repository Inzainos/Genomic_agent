#!/usr/bin/env python3
"""
prepare_network.py — Deja fija la red de PROTOCOL.md
====================================================
    python prepare_network.py   # → network.json

Solo usa TRRUST y el tejido sano de TCGA. No calcula ningún puntaje ni mira enfermos.
"""
import json
import sys
from itertools import combinations
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "pair_review"))
import run_pair_review as V  # noqa: E402

D, P, C = V.D, V.P, V.C
MIN_TARGETS, SIGNS = 25, {"Activation": 1, "Repression": -1}


def spread(values, digits=2):
    return {"mean": round(float(np.mean(values)), digits), "min": round(float(min(values)), digits),
            "max": round(float(max(values)), digits)}


def main():
    text = P.TRRUST.read_bytes()
    if P.hashlib.sha256(text).hexdigest() != P.TRRUST_SHA256:
        sys.exit("TRRUST no es la versión del protocolo")
    names = [n for _, n in json.loads((D.CACHE / "genes.json").read_text())]
    index = {}
    for i, n in enumerate(names):
        index.setdefault(n, i)
    level = np.mean([np.log2(np.stack([np.load(D.CACHE / f"{f}.npy") for f in g["normal"]]) + C).mean(0)
                     for g in D.cohorts().values()], 0)
    modes = {}
    for line in text.decode().splitlines():
        hub, sat, mode, _ = line.split("\t")
        if hub != sat and hub in index and sat in index and level[index[sat]] >= 0:  # TPM de 1 o más en sano
            modes.setdefault(hub, {}).setdefault(sat, set()).add(mode)
    signed = {h: {s: SIGNS[(m & set(SIGNS)).pop()] for s, m in sorted(t.items()) if len(m & set(SIGNS)) == 1}
              for h, t in sorted(modes.items())}
    net = {h: t for h, t in signed.items() if len(t) >= MIN_TARGETS}
    snt = sorted({P.canonical_gene(h) for h, _ in P.BASELINE_LOG2})
    overlap = [len(net[a].keys() & net[b].keys()) / min(len(net[a]), len(net[b])) for a, b in combinations(net, 2)]
    ten = {h: t for h, t in signed.items() if len(t) >= 10}
    out = {"trrust_sha256": P.TRRUST_SHA256, "hubs": len(net), "edges": sum(map(len, net.values())),
           "satellites": len(set().union(*net.values())), "activation": sum(v > 0 for t in net.values() for v in t.values()),
           "targets_per_hub": spread([len(t) for t in net.values()], 1), "overlap": spread(overlap),
           "hubs_with_10": sum(len(t) >= 10 for t in signed.values()),
           "snt_hubs": {h: len(signed.get(h, {})) for h in snt}, "network": net, "network_ten": ten}
    (HERE / "network.json").write_text(json.dumps(out, ensure_ascii=False, indent=1) + "\n")
    print({k: v for k, v in out.items() if k != "network"})


if __name__ == "__main__":
    main()
