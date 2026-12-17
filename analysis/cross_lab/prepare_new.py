#!/usr/bin/env python3
"""
prepare_new.py — Deja listos los dos estudios nunca usados de PROTOCOL.md
=========================================================================
    python prepare_new.py   # → TPM por grupo en la caché y groups.json

GSE83687 y GSE166925, biopsias de recto o colon. No calcula ningún puntaje.
"""
import gzip
import io
import json
import re
import sys
import tarfile
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / d) for d in ("ibd_validation", "hub_activity")]
import run_ibd as I  # noqa: E402

CACHE, READY = I.CACHE, I.CACHE / "cross_lab_ready"
COLON = ("rectum", "leftcolon", "rightcolon")  # el protocolo fija estas regiones
LABEL = {"Crohn's disease": "CD", "Ulcerative Colitis": "UC", "control": "healthy",
         "CD": "CD", "UC": "UC", "Control": "healthy"}
EXPECTED = {"GSE83687": {"CD": 7, "UC": 21, "healthy": 22}, "GSE166925": {"CD": 14, "UC": 8, "healthy": 38}}


def tags_of(study):
    """[(GSM, título, etiquetas)] del archivo público de muestras."""
    out = []
    text = (CACHE / study / "gsm.txt").read_text(errors="replace")
    for block in re.split(r"\^SAMPLE = ", text)[1:]:
        tags = {k.strip(): v.strip() for k, v in
                (m.split(":", 1) for m in re.findall(r"!Sample_characteristics_ch1 = (.*)", block) if ":" in m)}
        out.append((block.split()[0], re.search(r"!Sample_title = (.*)", block)[1].strip(), tags))
    return out


def pick_83687():
    """Una biopsia por persona aproximada: diagnóstico, sexo y edad. Sin identificador de paciente publicado."""
    groups, seen, dropped = {k: [] for k in ("CD", "UC", "healthy")}, {}, 0
    for gsm, title, t in tags_of("GSE83687"):
        region = title.split()[1]
        if region not in COLON:
            continue
        person = (t["clinical condition"], t["gender"], t["age (yr)"])
        if person in seen:
            dropped += 1
            continue
        seen[person] = gsm
        groups[LABEL[t["clinical condition"]]].append((gsm, title.split()[0]))
    return groups, {"samples_dropped_same_person": dropped}


def pick_166925():
    """Solo lo que sus autores marcan include, intestino grueso, una muestra por patient_id."""
    groups, seen, dropped = {k: [] for k in ("CD", "UC", "healthy")}, set(), 0
    for gsm, title, t in tags_of("GSE166925"):
        if t["qc"] != "include" or t["site_taken"] != "large_intestine" or t["disease"] not in LABEL:
            continue
        if t["patient_id"] in seen:
            dropped += 1
            continue
        seen.add(t["patient_id"])
        groups[LABEL[t["disease"]]].append((gsm, title))
    return groups, {"samples_dropped_same_person": dropped}


def counts_83687(wanted):
    """{gen: valores}. Un archivo por muestra, valores ya escalados por los autores."""
    genes, values = None, []
    with tarfile.open(CACHE / "GSE83687/GSE83687_RAW.tar") as tar:
        members = {m.name.split("_")[0]: m for m in tar.getmembers()}
        for gsm, _ in wanted:
            rows = [line.rstrip("\n").split("\t") for line in
                    gzip.decompress(tar.extractfile(members[gsm]).read()).decode().splitlines()[1:]]
            names = [r[0].strip('"') for r in rows]
            if genes is not None and names != genes:
                sys.exit(f"GSE83687: {gsm} trae otros genes")
            genes = names
            values.append(np.array([r[1] for r in rows], np.float32))
    count = Counter(genes)
    return {g: v for g, v in zip(genes, np.stack(values, axis=1)) if count[g] == 1}


def counts_166925(wanted):
    with gzip.open(CACHE / "GSE166925/GSE166925_featurecounts_counts.txt.gz", "rt") as f:
        header = next(f).rstrip("\n").split("\t")[1:]
        at = {c: i for i, c in enumerate(header)}
        take = [at[title] for _, title in wanted]
        data = {}
        for line in f:
            row = line.rstrip("\n").split("\t")
            data[row[0]] = np.array([row[i + 1] for i in take], np.float32)
    return data


def main():
    READY.mkdir(exist_ok=True)
    kb = I.R.exon_union_kb()
    by_symbol = I.symbol_kb(kb)
    out = {}
    for study, (picker, reader, by_ensembl) in {
            "GSE83687": (pick_83687, counts_83687, False),
            "GSE166925": (pick_166925, counts_166925, True)}.items():
        groups, note = picker()
        found = {k: len(v) for k, v in groups.items()}
        if found != EXPECTED[study]:
            sys.exit(f"{study}: {found}, el protocolo fija {EXPECTED[study]}")
        wanted = [x for g in groups.values() for x in g]
        data = I.to_tpm(study, reader(wanted), kb if by_ensembl else by_symbol)
        keys = I.R.gene_keys("GSE237995" if by_ensembl else study, data)
        empty = np.full(len(wanted), np.nan, np.float32)
        full = np.stack([empty if k is None else data[k] for k in keys], axis=1)
        start, out[study] = 0, {"note": note}
        for kind, g in groups.items():
            part = full[start:start + len(g)]
            start += len(g)
            np.save(READY / f"{study}.{kind}.npy", part)
            detected = (part > 0).sum(1)
            out[study][kind] = {"samples": len(g), "gsm": [gsm for gsm, _ in g],
                                "genes_measured": int((~np.isnan(part[0])).sum()),
                                "detected_median": int(np.median(detected)), "detected_min": int(detected.min())}
            print(study, kind, {k: v for k, v in out[study][kind].items() if k != "gsm"}, flush=True)
        print(study, note, flush=True)
    (HERE / "groups.json").write_text(json.dumps(out, ensure_ascii=False, indent=1) + "\n")


if __name__ == "__main__":
    main()
