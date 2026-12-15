#!/usr/bin/env python3
"""
run_ibd.py — Análisis fijado en PROTOCOL.md
===========================================
    python run_ibd.py --download   # matrices y etiquetas públicas
    python run_ibd.py --prepare    # → TPM por grupo en la caché; muestras y pares medibles, sin puntajes
    python run_ibd.py              # → ibd_summary.json, patient_scores.csv

Usa un solo proceso. Las réplicas se guardan cada 25: si se corta, continúa donde iba.
"""
import csv
import gzip
import hashlib
import io
import itertools
import json
import re
import sys
import tarfile
import urllib.request
import warnings
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / d) for d in
                ("pan_cancer", "pair_discovery", "external_validation", "prostate_validation")]
import run_external_validation as E  # noqa: E402
import run_pair_discovery as P  # noqa: E402
import run_prostate as R  # noqa: E402
from run_pan_cancer import C, Z, auc, folds, holm, spread  # noqa: E402

CACHE, READY = R.CACHE, R.CACHE / "ibd_ready"
SEED, REPS, BOOTS, DRAWS, LOCAL = 20261219, 1000, 2000, 50, 10
FLOOR = 0.0100001  # tres estudios publican 0.01 donde el valor es 0
MATRIX = {"GSE193677": "GSE193677_MSCCR_Biopsy_counts.txt.gz", "GSE109142": "GSE109142_RAW.tar",
          "GSE117993": "GSE117993_RAW.tar", "GSE111889": "GSE111889_host_tx_counts.tsv.gz",
          "GSE165512": "GSE165512_normalized_counts.tsv.gz", "GSE101794": "GSE101794_RAW.tar",
          "GSE137344": "GSE137344_Raw_Counts.txt.gz"}
ENSEMBL = ("GSE193677", "GSE165512")
EMPTY = ("MSM719ME", "CSMDRVXI")  # GSE111889: columnas con cero lecturas, no son una medición
HMP2 = CACHE / "GSE111889/meta/hmp2.csv"
SOURCES = {**{CACHE / a / f: R.GEO.format(a[:6], a, f) for a, f in MATRIX.items()},
           **{CACHE / a / "gsm.txt": R.GSM.format(a) for a in MATRIX},
           HMP2: "https://g-227ca.190ebd.75bc.data.globus.org/ibdmdb/metadata/hmp2_metadata_2018-08-20.csv"}


def tagged(**want):
    return lambda tags: all(tags.get(k) == v for k, v in want.items())


def mount_sinai(region, label):
    return tagged(regionre=region, diseasetypere=label)


def hmp2(site, status):
    return tagged(**{"biopsy location": site, "disease status": status})


# grupo: (estudio, {tipo: (regla sobre las etiquetas, muestras esperadas)})
COHORTS = {
    "GSE193677_rectum": ("GSE193677", {"test": (mount_sinai("Rectum", "UC.I"), 144),
                                       "healthy": (mount_sinai("Rectum", "Control.NonI"), 225),
                                       "quiet": (mount_sinai("Rectum", "UC.NonI"), 167)}),
    "GSE109142_rectum": ("GSE109142", {"test": (tagged(diagnosis="Ulcerative Colitis"), 206),
                                       "healthy": (tagged(diagnosis="Control"), 20)}),
    "GSE117993_rectum": ("GSE117993", {"test": (tagged(diagnosis="UC"), 43),
                                       "healthy": (tagged(diagnosis="Control"), 55)}),
    "GSE111889_rectum": ("GSE111889", {"test": (hmp2("Rectum", "Ulcerative Colitis"), 25),
                                       "healthy": (hmp2("Rectum", "Non IBD"), 22)}),
    "GSE165512_colon": ("GSE165512", {
        "test": (tagged(tissue="colon", **{"disease state": "Ulcerative colitis"}), 40),
        "healthy": (tagged(tissue="colon", **{"disease state": "Healthy"}), 35)}),
    "GSE193677_ileum": ("GSE193677", {"test": (mount_sinai("Ileum", "CD.I"), 162),
                                      "healthy": (mount_sinai("Ileum", "Control.NonI"), 121),
                                      "quiet": (mount_sinai("Ileum", "CD.NonI"), 201)}),
    "GSE101794_ileum": ("GSE101794", {"test": (tagged(diagnosis="CD"), 254),
                                      "healthy": (tagged(diagnosis="Non-IBD"), 50)}),
    "GSE137344_ileum": ("GSE137344", {"test": (tagged(diagnosis="Crohn's Disease"), 112),
                                      "healthy": (tagged(diagnosis="Control"), 37)}),
    "GSE111889_ileum": ("GSE111889", {"test": (hmp2("Ileum", "Crohn's Disease"), 41),
                                      "healthy": (hmp2("Ileum", "Non IBD"), 20)})}
BANK = {"rectum_colon": [c for c in COHORTS if not c.endswith("ileum")],
        "ileum": [c for c in COHORTS if c.endswith("ileum")],
        "prostate": ["PRAD", *R.MATRIX]}
MARKERS = (*R.MARKERS, "S100A8")


def samples(study):
    """[(GSM, columna, persona, etiquetas)] del estudio."""
    out = []
    people = {}
    if study == "GSE111889":
        with open(HMP2, encoding="utf-8") as f:
            people = {r["External ID"]: (r["Participant ID"], int(r["visit_num"]))
                      for r in csv.DictReader(f) if r["data_type"] == "host_transcriptomics"}
    text = (CACHE / study / "gsm.txt").read_text(encoding="utf-8")
    for block in re.split(r"\^SAMPLE = ", text)[1:]:
        gsm = block.split()[0]
        title = re.search(r"!Sample_title = (.*)", block)[1].strip()
        tags = {k.strip(): v.strip() for k, v in
                (m.split(":", 1) for m in re.findall(r"!Sample_characteristics_ch1 = (.*)", block) if ":" in m)}
        column, person, visit = title, gsm, 0
        if study == "GSE193677":
            column = title.split(",")[0]
            person = re.fullmatch(r"MSCCR_reGRID_(\d+)_Biopsy_\d+", column)[1]
        elif study == "GSE111889":
            person, visit = people[title]
        elif MATRIX[study].endswith(".tar"):
            column = gsm
        out.append((gsm, column, person, visit, tags))
    return out


def pick(study, rule, expected):
    """Una biopsia por persona: la de la primera visita con lecturas."""
    first = {}
    for gsm, column, person, visit, tags in samples(study):
        if rule(tags) and column not in EMPTY:
            entry = (visit, gsm, column)
            first[person] = min(first.get(person, entry), entry)
    if len(first) != expected:
        sys.exit(f"{study}: {len(first)} personas, el protocolo fija {expected}")
    return sorted((gsm, column) for _, gsm, column in first.values())


def symbol_kb(kb):
    """Longitud por símbolo: la del Ensembl del proyecto y, si no está, la de GENCODE v25."""
    out = {}
    with gzip.open(R.GTF, "rt") as f:
        for line in f:
            if line[0] != "#" and line.split("\t", 3)[2] == "gene":
                gene = re.search(r'gene_id "([^".]+)', line)[1]
                if gene in kb:
                    out.setdefault(re.search(r'gene_name "([^"]+)"', line)[1], kb[gene])
    for ensembl, name in json.loads((P.D.CACHE / "genes.json").read_text()):
        if ensembl.split(".")[0] in kb:
            out[name] = kb[ensembl.split(".")[0]]
    current = dict(out)
    with open(R.HGNC, encoding="utf-8") as f:  # matrices con el nombre anterior del gen
        rows = list(csv.DictReader(f, delimiter="\t"))
    for field in ("prev_symbol", "alias_symbol"):  # el anterior manda
        for r in rows:
            for name in filter(None, r[field].split("|")):
                if r["symbol"] in current:
                    out.setdefault(name, current[r["symbol"]])
    return out


def table(study, wanted):
    """{gen: valores float32 en el orden de wanted}. Un gen repetido queda fuera: no hay cuál elegir."""
    path = CACHE / study / MATRIX[study]
    if path.suffix == ".tar":
        genes, values = None, []
        with tarfile.open(path) as tar:
            members = {m.name.split("_")[0]: m for m in tar.getmembers()}
            for gsm in wanted:
                text = gzip.decompress(tar.extractfile(members[gsm]).read()).decode()
                rows = list(csv.reader(io.StringIO(text), delimiter="\t"))[1:]
                if genes is None:
                    genes = [r[0] for r in rows]
                elif genes != [r[0] for r in rows]:
                    sys.exit(f"{study}: {gsm} trae otros genes")
                values.append(np.array([r[1] for r in rows], np.float32))
        full = np.stack(values, axis=1)
        full[full <= FLOOR] = 0
        data = list(zip(genes, full))
    else:
        data, space = [], study == "GSE193677"
        with gzip.open(path, "rt") as f:
            def cells(line):
                return [x.strip('"') for x in line.rstrip("\n").split(" " if space else "\t")]
            header = cells(next(f))
            skip = 2 if study == "GSE165512" else 1
            columns = header if space else header[skip:]  # GSE193677 no titula la columna de genes
            at = {c: i for i, c in enumerate(columns)}
            if len(at) != len(columns):
                sys.exit(f"{study}: columnas repetidas")
            take = np.array([at[c] + skip for c in wanted])
            for line in f:
                row = cells(line)
                if len(row) != len(columns) + skip:
                    sys.exit(f"{study}: fila incompleta en {row[0]}")
                data.append((row[skip - 1], np.array([row[i] for i in take], np.float32)))
    count = Counter(k for k, _ in data)
    out = {k: v for k, v in data if count[k] == 1}
    if not all(np.isfinite(v).all() and (v >= 0).all() for v in out.values()):
        sys.exit(f"{study}: valores no válidos")
    return out


def to_tpm(study, data, kb):
    """Conteos → TPM. Un gen sin longitud conocida queda fuera."""
    total = np.sum(list(data.values()), axis=0, dtype=float)
    if not (total > 0).all():
        sys.exit(f"{study}: {int((total <= 0).sum())} muestras sin lecturas")
    rate = {k: v / kb[k] for k, v in data.items() if k in kb}
    lost = 1 - np.sum([data[k] for k in rate], axis=0, dtype=float) / total
    print(f"{study}: {len(data) - len(rate)} genes sin longitud, "
          f"{100 * lost.mean():.2f} % de los conteos (máx {100 * lost.max():.2f} %)", flush=True)
    scale = 1e6 / np.sum(list(rate.values()), axis=0, dtype=float)
    return {k: (v * scale).astype(np.float32) for k, v in rate.items()}


def prepare():
    READY.mkdir(exist_ok=True)
    for old in READY.glob("*"):
        old.unlink()
    kb = R.exon_union_kb()
    by_symbol = symbol_kb(kb)
    for study in MATRIX:
        groups = {(c, k): pick(study, *rule) for c, (s, kinds) in COHORTS.items() if s == study
                  for k, rule in kinds.items()}
        wanted = [column for g in groups.values() for _, column in g]
        data = table(study, wanted)
        if not MATRIX[study].endswith(".tar"):
            data = to_tpm(study, data, kb if study in ENSEMBL else by_symbol)
        # GSE237995 es el nombre con que gene_keys reconoce una matriz por Ensembl
        keys = R.gene_keys("GSE237995" if study in ENSEMBL else study, data)
        empty = np.full(len(wanted), np.nan, np.float32)
        full = np.stack([empty if k is None else data[k] for k in keys], axis=1)
        start = 0
        for (cohort, kind), g in groups.items():
            np.save(READY / f"{cohort}.{kind}.npy", full[start:start + len(g)])
            (READY / f"{cohort}.{kind}.json").write_text(json.dumps([gsm for gsm, _ in g]))
            start += len(g)
            part = full[start - len(g):start]
            detected = (part > 0).sum(1)
            print(f"{cohort}.{kind}: {len(g)} muestras, genes medidos {int((~np.isnan(part[0])).sum())}, "
                  f"detectados mediana {int(np.median(detected))} mín {detected.min()}", flush=True)
    return 0


def load(rng):
    """Próstata (para el banco), TCGA y los grupos de intestino. Devuelve las vistas de próstata."""
    missing = R.load(np.random.default_rng(SEED))
    P.W.update(E.TCGA)
    views = {"PRAD": {f: {k: E.TCGA[f]["PRAD"][k] for k in ("healthy", "test")} for f in ("log", "zero")}}
    views.update({s: {f: E.EXTERNAL[f][s] for f in ("log", "zero")} for s in R.MATRIX})
    R.STUDY.clear()
    for f in ("log", "zero"):  # los tumores de prueba de TCGA no se usan aquí
        for g in E.TCGA[f].values():
            g.pop("test")
    log, zero = {}, {}
    for c, (_, kinds) in COHORTS.items():
        tpm = {k: np.load(READY / f"{c}.{k}.npy") for k in kinds}
        log[c] = {k: np.log2(v + C) for k, v in tpm.items()}
        zero[c] = {k: v <= 0 for k, v in tpm.items()}
    E.EXTERNAL.clear()
    E.EXTERNAL.update(log=log, zero=zero, parts={c: folds(len(g["healthy"]), rng) for c, g in log.items()})
    return views, missing


def scores_of(net, kind="test"):
    """{grupo: [(puntaje de enfermos, puntaje de controles no vistos)] por grupo de validación}"""
    P.W.update(E.EXTERNAL)
    out = {}
    for c, g in E.EXTERNAL["log"].items():
        if kind not in g:
            continue
        healthy, sick = P.ratios(c, "healthy", net), P.ratios(c, kind, net)
        out[c] = []
        for part in E.EXTERNAL["parts"][c]:
            ref = np.delete(healthy, part, axis=0)
            out[c].append((P.deviates(sick, ref).sum(1), P.deviates(healthy[part], ref).sum(1)))
    return out


def mean_auc(net):
    return float(np.mean([P.cv_auc(s) for s in scores_of(net).values()]))


def replicate(i):
    rng = np.random.default_rng([SEED, i])
    links = E.select_in_tcga(P.rewire(P.W["edges"], rng, P.W["known"]))
    return mean_auc(links), mean_auc(P.rewire(P.W["snt"], rng))


def null_replicates():
    path = READY / "null.npy"
    done = np.load(path).tolist() if path.exists() else []
    for i in range(len(done), REPS):
        done.append(replicate(i))
        if len(done) % 25 == 0:
            np.save(path, np.array(done))
            print(f"réplicas {len(done)}/{REPS}", flush=True)
    return np.array(done)


def bootstrap(scores, rng):
    """{lista: {grupo: AUC por réplica}}; mismas personas para todas las listas."""
    out = {m: {c: np.empty(BOOTS) for c in COHORTS} for m in scores}
    first = next(iter(scores.values()))
    for b in range(BOOTS):
        for c in COHORTS:
            sick = rng.integers(0, len(first[c][0][0]), len(first[c][0][0]))
            picks = [rng.integers(0, len(n), len(n)) for _, n in first[c]]
            for m in scores:
                out[m][c][b] = np.mean([auc(t[sick], n[i]) for (t, n), i in zip(scores[m][c], picks)])
    return out


def without_degraded(nets):
    """AUC sin las muestras que detectan menos del 90 % de los genes que detecta la mediana."""
    P.W.update(E.EXTERNAL)
    out = {}
    for c in COHORTS:
        found = {k: (~E.EXTERNAL["zero"][c][k] & ~np.isnan(E.EXTERNAL["log"][c][k])).sum(1)
                 for k in ("healthy", "test")}
        floor = .9 * np.median(np.concatenate(list(found.values())))
        keep = {k: v >= floor for k, v in found.items()}
        out[c] = {"samples_removed": {k: int((~v).sum()) for k, v in keep.items()}}
        for m, net in nets.items():
            healthy, sick = (P.ratios(c, k, net) for k in ("healthy", "test"))
            auc_by_part = []
            for part in E.EXTERNAL["parts"][c]:
                seen = np.zeros(len(healthy), bool)
                seen[part] = True
                ref = healthy[~seen & keep["healthy"]]
                auc_by_part.append(auc(P.deviates(sick[keep["test"]], ref).sum(1),
                                       P.deviates(healthy[seen & keep["healthy"]], ref).sum(1)))
            out[c][m] = round(float(np.mean(auc_by_part)), 3)
    return out


def marker_auc(cohort, gene):
    """|Z| de un solo gen con los mismos grupos; None si el estudio no lo mide."""
    g = E.EXTERNAL["log"][cohort]
    healthy, sick = g["healthy"][:, gene], g["test"][:, gene]
    if np.isnan(healthy).any():
        return None
    out = []
    for part in E.EXTERNAL["parts"][cohort]:
        ref = np.delete(healthy, part)
        out.append(auc(*(np.abs((x - ref.mean()) / ref.std(ddof=1)) for x in (sick, healthy[part]))))
    return round(float(np.mean(out)), 3)


# ---------------------------------------------------------------- banco de tejido sano

def pooled(labs):
    """(media, varianza interna, varianza entre laboratorios) por par; cada laboratorio pesa igual."""
    means = np.array([np.nanmean(x, axis=0) for x in labs])
    within = np.nanmean([np.nanvar(x, axis=0, ddof=1) for x in labs], axis=0)
    several = (~np.isnan(means)).sum(0) > 1
    between = np.zeros(means.shape[1])
    between[several] = np.nanvar(means[:, several], axis=0, ddof=1)
    return np.nanmean(means, axis=0), within, between


def count(x, mean, var):
    with np.errstate(invalid="ignore", divide="ignore"):
        return (np.abs(x - mean) / np.sqrt(var) > Z).sum(1)


def cutoff(groups, top):
    """Menor conteo que deja a lo más 5 % de sanos por encima; cada laboratorio pesa igual."""
    return next(c for c in range(top + 2) if np.mean([(g >= c).mean() for g in groups]) <= .05)


def plain(bank, healthy, sick, inner=False):
    """B1. inner: el corte sale de evaluar cada laboratorio del banco con los demás."""
    mean, within, between = pooled(bank)
    if inner:
        own = []
        for j, x in enumerate(bank):
            m, w, b = pooled(bank[:j] + bank[j + 1:])
            own.append(count(x, m, w + b))
    else:
        own = [count(x, mean, within + between) for x in bank]
    cut = cutoff(own, healthy.shape[1])
    n, t = (count(x, mean, within + between) for x in (healthy, sick))
    return 100 * (n >= cut).mean(), 100 * (t >= cut).mean(), auc(t, n)


def centered(bank, healthy, sick, rng, within_only=False):
    """B2: 10 sanos locales corrigen la media; el corte se calibra igual en cada laboratorio del banco."""
    _, within, between = pooled(bank)
    var = within if within_only else within + between
    out = []
    for _ in range(DRAWS):
        def split(x):
            at = rng.permutation(len(x))
            return np.nanmean(x[at[:LOCAL]], axis=0), x[at[LOCAL:]]
        own = []
        for x in bank:
            mean, rest = split(x)
            own.append(count(rest, mean, var))
        cut = cutoff(own, healthy.shape[1])
        mean, rest = split(healthy)
        n, t = count(rest, mean, var), count(sick, mean, var)
        out.append((100 * (n >= cut).mean(), 100 * (t >= cut).mean(), auc(t, n)))
    return np.mean(out, axis=0)


def own_reference(healthy, sick, rng):
    """% de controles marcados y de enfermos detectados con la referencia del propio laboratorio."""
    parts, n, t = folds(len(healthy), rng), [], []
    for part in parts:
        ref = np.delete(healthy, part, axis=0)
        n.append(P.deviates(healthy[part], ref).sum(1))
        t.append(P.deviates(sick, ref).sum(1))
    cut = cutoff([np.concatenate(n)], healthy.shape[1])
    return (100 * (np.concatenate(n) >= cut).mean(), 100 * np.mean([(x >= cut).mean() for x in t]),
            np.mean([auc(a, b) for a, b in zip(t, n)]))


def three(values):
    return {"mean": round(float(np.mean(values)), 1), "min": round(float(np.min(values)), 1),
            "max": round(float(np.max(values)), 1)}


def describe(by_lab):
    """{laboratorio: (marcados, detectados, AUC)} → media, mínimo y máximo entre laboratorios."""
    flagged, found, area = np.array(list(by_lab.values()), float).T
    return {"healthy_flagged_pct": three(flagged), "sick_detected_pct": three(found),
            "auc_mean": round(float(area.mean()), 3)}


def verdict(steps, own):
    last, first = steps[max(steps)], steps[1]
    flagged = last["healthy_flagged_pct"]
    if (flagged["mean"] <= 10 and flagged["max"] <= 20
            and last["sick_detected_pct"]["mean"] >= .8 * own["sick_detected_pct"]["mean"]):
        return "funciona"
    return "mejora pero no basta" if flagged["mean"] < first["healthy_flagged_pct"]["mean"] else "no ayuda"


def bank(nets, views, rng):
    out = {}
    for tissue, labs in BANK.items():
        out[tissue] = {}
        for m, net in nets.items():
            data = {}
            for lab in labs:
                view = views.get(lab) or {f: E.EXTERNAL[f][lab] for f in ("log", "zero")}
                P.W.update(log={lab: view["log"]}, zero={lab: view["zero"]})
                data[lab] = [P.ratios(lab, k, net) for k in ("healthy", "test")]
            local = {lab: own_reference(*x, rng) for lab, x in data.items()}
            res = {"own_reference": describe(local)}
            runs = {v: {} for v in ("B1", "B2", "B1_inner_cut", "B2_within_only")}
            for lab, (healthy, sick) in data.items():
                others = [x for x in labs if x != lab]
                for k in range(1, len(others) + 1):
                    sets = [[data[o][0] for o in combo] for combo in itertools.combinations(others, k)]
                    todo = {"B1": lambda b: plain(b, healthy, sick),
                            "B2": lambda b: centered(b, healthy, sick, rng)}
                    if k == len(others):
                        todo["B1_inner_cut"] = lambda b: plain(b, healthy, sick, inner=True)
                        todo["B2_within_only"] = lambda b: centered(b, healthy, sick, rng, within_only=True)
                    for v, run in todo.items():
                        runs[v].setdefault(k, {})[lab] = np.mean([run(b) for b in sets], axis=0)
            for v in ("B1", "B2"):
                steps = {k: describe(by) for k, by in runs[v].items()}
                res[v] = {"by_number_of_labs": steps, "verdict": verdict(steps, res["own_reference"]),
                          "by_lab_with_full_bank": {
                              lab: {"healthy_flagged_pct": round(float(x[0]), 1),
                                    "sick_detected_pct": round(float(x[1]), 1),
                                    "own_reference_detected_pct": round(float(local[lab][1]), 1)}
                              for lab, x in runs[v][max(runs[v])].items()}}
            for v in ("B1_inner_cut", "B2_within_only"):
                res[f"{v}_secondary"] = describe(*runs[v].values())
            out[tissue][m] = res
            print(f"banco {tissue} {m}: B1 {res['B1']['verdict']}, B2 {res['B2']['verdict']}", flush=True)
    return out


def main():
    warnings.simplefilter("ignore", RuntimeWarning)  # par con un gen ausente: todo NaN
    rng = np.random.default_rng(SEED)
    views, _ = load(rng)
    names = P.W["names"]
    new = E.select_in_tcga(P.W["edges"])
    frozen = json.loads((HERE.parent / "pair_discovery/pair_discovery_summary.json").read_text())
    if [f"{names[h]}→{names[s]}" for h, s in new.tolist()] != frozen["final_pairs_to_validate"]:
        sys.exit("los pares no coinciden con la lista congelada")
    nets = {"snt": P.W["snt"], "new": new}
    measured = {c: {m: int((~np.isnan(g["healthy"][0][net]).any(1)).sum()) for m, net in nets.items()}
                for c, g in E.EXTERNAL["log"].items()}
    print(json.dumps(measured, indent=1), flush=True)
    if "--check" in sys.argv:
        return 0
    scores = {m: scores_of(net) for m, net in nets.items()}
    real = {m: float(np.mean([P.cv_auc(s) for s in v.values()])) for m, v in scores.items()}
    boots = bootstrap(scores, rng)
    adjusted = {m: holm({c: (1 + int((b <= .5).sum())) / (BOOTS + 1) for c, b in v.items()})
                for m, v in boots.items()}
    out = {"sha256": {str(p.relative_to(CACHE)): hashlib.sha256(p.read_bytes()).hexdigest() for p in SOURCES},
           "n": {c: {k: len(v) for k, v in g.items()} for c, g in E.EXTERNAL["log"].items()},
           "pairs_measured": measured,
           "I1_mean_auc": {m: {"auc": round(real[m], 4), "ci95": np.percentile(
               np.mean(list(boots[m].values()), axis=0), [2.5, 97.5]).round(3).tolist(),
               "significant": sum(p < .05 for p in adjusted[m].values())} for m in nets},
           "I1_by_study": {}}
    rows = []
    for c in COHORTS:
        out["I1_by_study"][c] = {}
        gsm = {k: json.loads((READY / f"{c}.{k}.json").read_text()) for k in ("healthy", "test")}
        for m in nets:
            s = scores[m][c]
            sick, healthy = np.mean([t for t, _ in s], axis=0), np.concatenate([n for _, n in s])
            out["I1_by_study"][c][m] = {
                "auc": round(P.cv_auc(s), 3), "ci95": np.percentile(boots[m][c], [2.5, 97.5]).round(3).tolist(),
                "p_holm": round(adjusted[m][c], 4), **spread(sick, healthy)}
            order = np.concatenate(E.EXTERNAL["parts"][c])
            rows += [(c, gsm["test"][i], "sick", m, round(float(v), 1)) for i, v in enumerate(sick)]
            rows += [(c, gsm["healthy"][i], "control", m, int(v)) for i, v in zip(order, healthy)]
    diff = np.mean([boots["new"][c] - boots["snt"][c] for c in COHORTS], axis=0)
    tail = 1 + min(int((diff <= 0).sum()), int((diff >= 0).sum()))
    out["I2_new_minus_snt"] = {"difference": round(real["new"] - real["snt"], 4),
                               "ci95": np.percentile(diff, [2.5, 97.5]).round(4).tolist(),
                               "p_value": round(min(1.0, 2 * tail / (BOOTS + 1)), 4)}
    out["not_inflamed_auc"] = {m: {c: round(P.cv_auc(s), 3) for c, s in scores_of(net, "quiet").items()}
                               for m, net in nets.items()}
    out["markers_auc"] = {c: {g: marker_auc(c, names.index(g)) for g in MARKERS} for c in COHORTS}
    out["without_degraded_samples"] = without_degraded(nets)
    out["bank"] = bank(nets, views, np.random.default_rng([SEED, 1]))
    with open(HERE / "patient_scores.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(("cohort", "gsm", "group", "pairs", "deviated"))
        w.writerows(sorted(rows))

    def save():
        (HERE / "ibd_summary.json").write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n")
    save()
    print("partes I1, I2 y B guardadas; faltan las redes revueltas", flush=True)
    null = null_replicates()
    out["I3_link"] = P.versus(real["new"], null[:, 0])
    out["I4_snt_link"] = P.versus(real["snt"], null[:, 1])
    keys = ("I2_new_minus_snt", "I3_link", "I4_snt_link")
    out["p_holm"] = {k: round(v, 4) for k, v in holm({k: out[k]["p_value"] for k in keys}).items()}
    save()
    print(json.dumps(out, indent=2, ensure_ascii=False))


def download():
    for path, url in SOURCES.items():
        if not path.exists():
            path.parent.mkdir(parents=True, exist_ok=True)
            part = path.with_suffix(path.suffix + ".part")
            with urllib.request.urlopen(url, timeout=120) as r, open(part, "wb") as f:
                while block := r.read(1 << 20):
                    f.write(block)
            part.rename(path)
            print(path.name, flush=True)
    return R.download()


if __name__ == "__main__":
    sys.exit(download() if "--download" in sys.argv else prepare() if "--prepare" in sys.argv else main())
