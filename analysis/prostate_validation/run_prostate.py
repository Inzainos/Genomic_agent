#!/usr/bin/env python3
"""
run_prostate.py — Análisis fijado en PROTOCOL.md
================================================
    python run_prostate.py --download   # matrices y etiquetas de GEO, GENCODE y HGNC
    python run_prostate.py              # → prostate_summary.json, patient_scores.csv
"""
import csv
import gzip
import hashlib
import json
import os
import re
import sys
import urllib.request
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / d) for d in ("pan_cancer", "pair_discovery", "external_validation")]
import run_external_validation as E  # noqa: E402
import run_pair_discovery as P  # noqa: E402
from run_pan_cancer import C, auc, folds, holm, spread  # noqa: E402

CACHE = Path(os.getenv("SNT_GEO") or Path.home() / ".cache/snt_geo")
SEED, REPS, BOOTS = 20261218, 1000, 2000
GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/{}nnn/{}/suppl/{}"
GSM = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={}&targ=gsm&form=text&view=brief"
MATRIX = {"GSE201284": "GSE201284_processed_TPM.txt.gz",
          "GSE183019": "GSE183019_processed_TPM.txt.gz",
          "GSE237995": "GSE237995_RawCounts.csv.gz"}
PATIENTS = {"GSE201284": (123, 123), "GSE183019": (84, 84), "GSE237995": (63, 58)}
GTF, HGNC = CACHE / "ref/gencode.v25.gtf.gz", CACHE / "ref/hgnc.txt"
SOURCES = {**{CACHE / a / f: GEO.format(a[:6], a, f) for a, f in MATRIX.items()},
           **{CACHE / a / "gsm.txt": GSM.format(a) for a in MATRIX},
           GTF: "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_25/"
                "gencode.v25.annotation.gtf.gz",
           HGNC: "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/"
                 "hgnc_complete_set.txt"}
MARKERS = ("PLK1", "TOP2A", "MKI67")
STUDY = {}  # {estudio: {"tpm": {kind: matriz}, "patient": {kind: índices}, "parts": [...]}}


def download():
    for path, url in SOURCES.items():
        if path.exists():
            continue
        path.parent.mkdir(parents=True, exist_ok=True)
        part = path.with_suffix(path.suffix + ".part")
        with urllib.request.urlopen(url, timeout=120) as r, open(part, "wb") as f:
            while block := r.read(1 << 20):
                f.write(block)
        part.rename(path)
        print(path.name, flush=True)
    return 0


def samples(study):
    """{paciente: {kind: (GSM, columna, % de tumor declarado en el tejido benigno)}}"""
    out = {}
    for block in re.split(r"\^SAMPLE = ", (CACHE / study / "gsm.txt").read_text())[1:]:
        gsm = block.split()[0]
        title = re.search(r"!Sample_title = (.*)", block)[1].strip()
        tags = {k.strip(): v.strip() for k, v in
                (m.split(":", 1) for m in re.findall(r"!Sample_characteristics_ch1 = (.*)", block) if ":" in m)}
        if study == "GSE237995":
            patient, label, _ = re.fullmatch(r"(.+)_(NT|T)_(AA|EA)", title).groups()
            kind, column = {"NT": "healthy", "T": "test"}[label], title
        else:
            if "buffy coat" in title:
                continue
            patient = tags["patient id" if study == "GSE201284" else "patientid"]
            kind = {"BENIGN": "healthy", "NORMAL": "healthy", "TUMOR": "test",
                    "CANCER": "test"}[tags["sample type"].upper()]
            column = re.search(r"A\d+-\d+-\d+", title)[0]
        entry = (gsm, column, tags.get("% tumor-in-normal contamination"))
        group = out.setdefault(patient, {})
        group[kind] = min(group.get(kind, entry), entry)
    got = tuple(sum(k in g for g in out.values()) for k in ("test", "healthy"))
    if got != PATIENTS[study]:
        sys.exit(f"{study}: {got} muestras, el protocolo fija {PATIENTS[study]}")
    return out


def exon_union_kb():
    """Longitud de la unión de exones por gen (Ensembl sin versión), en kb."""
    exons = {}
    with gzip.open(GTF, "rt") as f:
        for line in f:
            if line[0] == "#":
                continue
            cols = line.split("\t", 8)
            if cols[2] == "exon":
                gene = re.match(r'gene_id "([^".]+)(?:\.\d+)?(_PAR_Y)?', cols[8])
                if not gene[2]:
                    exons.setdefault(gene[1], []).append((int(cols[3]), int(cols[4])))
    out = {}
    for gene, spans in exons.items():
        total, end = 0, 0
        for a, b in sorted(spans):
            total += max(0, b - max(a - 1, end))
            end = max(end, b)
        out[gene] = total / 1000
    return out


def matrix(study):
    """(columnas, {clave de gen: valores TPM}). Clave: símbolo, o Ensembl en GSE237995."""
    counts = study == "GSE237995"
    with gzip.open(CACHE / study / MATRIX[study], "rt", newline="") as f:
        rows = csv.reader(f, delimiter="," if counts else "\t")
        skip = 1 if study == "GSE201284" else 2
        columns = next(rows)[skip:]
        data = {}
        for r in rows:
            key = r[0].split(".")[0] if counts else r[0]
            if counts and r[0].endswith("_PAR_Y"):
                continue
            if key in data:
                sys.exit(f"{study}: gen repetido {key}")
            data[key] = np.array(r[skip:], float)
    if counts:
        kb = exon_union_kb()
        lost = [k for k in data if k not in kb]
        if lost:
            sys.exit(f"{study}: {len(lost)} genes sin longitud, p. ej. {lost[:5]}")
        data = {k: v / kb[k] for k, v in data.items()}
        scale = 1e6 / np.sum(list(data.values()), axis=0)
        data = {k: v * scale for k, v in data.items()}
    return columns, data


def gene_keys(study, present):
    """Clave de cada gen del proyecto en la matriz del estudio, o None si no está."""
    genes = json.loads((P.D.CACHE / "genes.json").read_text())
    if study == "GSE237995":
        return [e.split(".")[0] if e.split(".")[0] in present else None for e, _ in genes]
    official = {n for _, n in genes}
    old = {}
    with open(HGNC, encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            old[r["symbol"]] = [x for field in ("prev_symbol", "alias_symbol")  # el anterior manda
                                for x in r[field].split("|") if x]
    return [n if n in present else
            next((x for x in old.get(n, []) if x in present and x not in official), None) for _, n in genes]


def load(rng):
    P.load()
    E.TCGA.update({k: P.W[k] for k in ("log", "zero", "parts")})
    missing = {}
    for study in MATRIX:
        people = samples(study)
        columns, data = matrix(study)
        keys = gene_keys(study, data)
        empty = np.full(len(columns), np.nan)
        full = np.stack([empty if k is None else data[k] for k in keys], axis=1).astype(np.float32)
        missing[study] = [P.W["names"][i] for i, k in enumerate(keys) if k is None]
        names = sorted(people)
        at = {c: i for i, c in enumerate(columns)}
        patient = {k: np.array([i for i, p in enumerate(names) if k in people[p]]) for k in ("healthy", "test")}
        STUDY[study] = {
            "patient": patient, "parts": folds(len(names), rng),
            "gsm": [[people[p].get(k, (None,))[0] for k in ("test", "healthy")] for p in names],
            "impurity": [people[p].get("healthy", (None,) * 3)[2] for p in names],
            "tpm": {k: full[[at[people[names[i]][k][1]] for i in v]] for k, v in patient.items()}}
    E.EXTERNAL.update(
        log={s: {k: np.log2(v + C) for k, v in g["tpm"].items()} for s, g in STUDY.items()},
        zero={s: {k: v <= 0 for k, v in g["tpm"].items()} for s, g in STUDY.items()}, parts={}, ranks={})
    for s, g in E.EXTERNAL["log"].items():
        both = np.intersect1d(*STUDY[s]["patient"].values())
        E.EXTERNAL["ranks"][s] = [P.rank_matrix(g[k][np.isin(STUDY[s]["patient"][k], both)])
                                  for k in ("healthy", "test")]
    return missing


def paired_scores(study, healthy, tumor):
    """[(pacientes, puntaje de tumor, pacientes, puntaje sin tumor)] por grupo.

    La referencia es el tejido sin tumor de los pacientes de los otros grupos."""
    who, out = STUDY[study]["patient"], []
    for part in STUDY[study]["parts"]:
        t, n = np.isin(who["test"], part), np.isin(who["healthy"], part)
        ref = healthy[~n]
        out.append((who["test"][t], P.deviates(tumor[t], ref).sum(1),
                    who["healthy"][n], P.deviates(healthy[n], ref).sum(1)))
    return out


def net_scores(net):
    P.W.update(E.EXTERNAL)
    return {s: paired_scores(s, *(P.ratios(s, k, net) for k in ("healthy", "test"))) for s in STUDY}


def study_auc(parts):
    return float(np.mean([auc(t, n) for _, t, _, n in parts]))


def mean_auc(net):
    return float(np.mean([study_auc(v) for v in net_scores(net).values()]))


def replicate(i):
    warnings.simplefilter("ignore", RuntimeWarning)  # par con un gen ausente: todo NaN
    rng = np.random.default_rng([SEED, i])
    links = E.select_in_tcga(P.rewire(P.W["edges"], rng, P.W["known"]))
    snt = P.rewire(P.W["snt"], rng)
    return mean_auc(links), mean_auc(snt), *P.coupling([snt]).ravel()


def bootstrap(scores, rng):
    """{lista: {estudio: AUC por réplica}}; mismos pacientes para todas las listas."""
    out = {m: {s: np.empty(BOOTS) for s in STUDY} for m in scores}
    for b in range(BOOTS):
        for s, g in STUDY.items():
            # cuántas veces entra cada paciente, remuestreando dentro de su grupo
            times = np.zeros(sum(len(p) for p in g["parts"]), int)
            for part in g["parts"]:
                np.add.at(times, rng.choice(part, len(part)), 1)
            for m in scores:
                out[m][s][b] = np.mean([auc(np.repeat(t, times[pt]), np.repeat(n, times[pn]))
                                        for pt, t, pn, n in scores[m][s]])
    return out


def marker_auc(study, gene):
    """|Z| de un solo gen con los mismos grupos."""
    g = STUDY[study]
    healthy, tumor = (np.log2(g["tpm"][k][:, gene] + C) for k in ("healthy", "test"))
    out = []
    for part in g["parts"]:
        t, n = np.isin(g["patient"]["test"], part), np.isin(g["patient"]["healthy"], part)
        ref = healthy[~n]
        z = [np.abs((x - ref.mean()) / ref.std(ddof=1)) for x in (tumor[t], healthy[n])]
        out.append(auc(*z))
    return float(np.mean(out))


def transported(net, study):
    """Referencia y corte de próstata de TCGA, sin ajuste."""
    P.W.update(E.TCGA)
    ref = P.ratios("PRAD", "healthy", net)
    inner = np.concatenate([n for _, n in P.test_scores("PRAD", net)])
    cut = min(c for c in range(len(net) + 2) if (inner >= c).mean() <= .05)
    P.W.update(E.EXTERNAL)
    tumor, healthy = (P.deviates(P.ratios(study, k, net), ref).sum(1) for k in ("test", "healthy"))
    return {"cut_pairs": cut, "tumor_flagged_pct": round(100 * float((tumor >= cut).mean()), 1),
            "healthy_flagged_pct": round(100 * float((healthy >= cut).mean()), 1),
            "tumor_mean_pairs": round(float(tumor.mean()), 1),
            "healthy_mean_pairs": round(float(healthy.mean()), 1)}


def impure(text):
    """¿El tejido benigno declara más de 5 % de tumor?"""
    numbers = [float(x) for x in re.findall(r"\d+(?:\.\d+)?", text or "")]
    return bool(numbers) and max(numbers) > 5


def subset_auc(study, nets, keep):
    """AUC del estudio solo con las muestras de keep = {kind: máscara}."""
    views = [E.EXTERNAL["log"], E.EXTERNAL["zero"], {study: STUDY[study]["patient"]}]
    before = [v[study] for v in views]
    for v in views:
        v[study] = {k: x[keep[k]] for k, x in v[study].items()}
    STUDY[study]["patient"] = views[2][study]
    out = {"samples_removed": {k: int((~v).sum()) for k, v in keep.items()},
           **{m: round(study_auc(net_scores(n)[study]), 3) for m, n in nets.items()}}
    for v, x in zip(views, before):
        v[study] = x
    STUDY[study]["patient"] = before[2]
    return out


def main():
    rng = np.random.default_rng(SEED)
    missing = load(rng)
    names = P.W["names"]
    new = E.select_in_tcga(P.W["edges"])
    frozen = json.loads((HERE.parent / "pair_discovery/pair_discovery_summary.json").read_text())
    if [f"{names[h]}→{names[s]}" for h, s in new.tolist()] != frozen["final_pairs_to_validate"]:
        sys.exit("los pares no coinciden con la lista congelada")
    nets = {"snt": P.W["snt"], "new": new}
    used = {names[i] for net in nets.values() for i in net.ravel()}
    for s, lost in missing.items():
        if used & set(lost):
            sys.exit(f"{s}: faltan genes de las listas congeladas: {used & set(lost)}")
    scores = {m: net_scores(net) for m, net in nets.items()}
    real = {m: float(np.mean([study_auc(p) for p in v.values()])) for m, v in scores.items()}
    boots = bootstrap(scores, rng)
    adjusted = {m: holm({s: (1 + int((b <= .5).sum())) / (BOOTS + 1) for s, b in v.items()})
                for m, v in boots.items()}
    out = {"sha256": {str(p.relative_to(CACHE)): hashlib.sha256(p.read_bytes()).hexdigest() for p in SOURCES},
           "n": {s: {k: len(v) for k, v in g["patient"].items()} for s, g in STUDY.items()},
           "coding_genes_missing": {s: len(v) for s, v in missing.items()},
           "S1_mean_auc": {m: {"auc": round(real[m], 4), "ci95": np.percentile(
               np.mean(list(boots[m].values()), axis=0), [2.5, 97.5]).round(3).tolist()} for m in nets},
           "S1_by_study": {}}
    rows = []
    for s, g in STUDY.items():
        out["S1_by_study"][s] = {}
        for m in nets:
            tumor, healthy = (np.concatenate([p[i] for p in scores[m][s]]) for i in (1, 3))
            out["S1_by_study"][s][m] = {
                "auc": round(study_auc(scores[m][s]), 3),
                "ci95": np.percentile(boots[m][s], [2.5, 97.5]).round(3).tolist(),
                "p_holm": round(adjusted[m][s], 4), **spread(tumor, healthy)}
            for i, kind in ((0, "tumor"), (2, "no_tumor")):
                rows += [(s, g["gsm"][p][i // 2], kind, m, int(v)) for part in scores[m][s]
                         for p, v in zip(part[i].tolist(), part[i + 1].tolist())]
    diff = np.mean([boots["new"][s] - boots["snt"][s] for s in STUDY], axis=0)
    out["S2_new_minus_snt"] = {"difference": round(real["new"] - real["snt"], 4),
                               "ci95": np.percentile(diff, [2.5, 97.5]).round(4).tolist(),
                               "p_value": round((1 + int((diff <= 0).sum())) / (BOOTS + 1), 4)}
    couple = P.coupling([P.W["snt"]]).ravel()
    with ProcessPoolExecutor(min(4, os.cpu_count() or 1)) as pool:  # fork: hereda los datos
        null = np.array(list(pool.map(replicate, range(REPS), chunksize=5)))
    out["S3_link"] = P.versus(real["new"], null[:, 0])
    out["S4_snt_link"] = P.versus(real["snt"], null[:, 1])
    keys = ("S2_new_minus_snt", "S3_link", "S4_snt_link")
    out["p_holm"] = {k: round(v, 4) for k, v in holm({k: out[k]["p_value"] for k in keys}).items()}
    out["S5_tcga_reference_unchanged"] = {s: {m: transported(n, s) for m, n in nets.items()} for s in STUDY}
    out["markers_auc"] = {s: {g: round(marker_auc(s, names.index(g)), 3) for g in MARKERS} for s in STUDY}
    out["snt_coupling"] = {}
    for k, label in enumerate(("healthy", "loss_in_tumor")):
        v = null[:, 2 + k]
        tail = 1 + min(int((v >= couple[k]).sum()), int((v <= couple[k]).sum()))
        out["snt_coupling"][label] = {"real": round(float(couple[k]), 4), "null_mean": round(float(v.mean()), 4),
                                      "p_two_sided": round(min(1.0, 2 * tail / (REPS + 1)), 4)}
    dirty = [i for i, x in enumerate(STUDY["GSE201284"]["impurity"]) if impure(x)]
    out["GSE201284_without_impure_benign"] = subset_auc(
        "GSE201284", nets, {k: ~np.isin(v, dirty) for k, v in STUDY["GSE201284"]["patient"].items()})
    out["without_degraded_samples"] = {}
    for s, g in STUDY.items():
        detected = {k: (v > 0).sum(1) for k, v in g["tpm"].items()}
        floor = .9 * np.median(np.concatenate(list(detected.values())))
        out["without_degraded_samples"][s] = subset_auc(s, nets, {k: v >= floor for k, v in detected.items()})
    with open(HERE / "patient_scores.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(("study", "gsm", "group", "pairs", "deviated"))
        w.writerows(sorted(rows))
    (HERE / "prostate_summary.json").write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps(out, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    sys.exit(download() if "--download" in sys.argv else main())
