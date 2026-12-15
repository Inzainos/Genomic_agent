#!/usr/bin/env python3
"""
run_diseases.py — Análisis fijado en PROTOCOL.md
================================================
    python run_diseases.py --check   # muestras y pares medibles, sin puntajes
    python run_diseases.py           # → disease_summary.json

Necesita las matrices de GEO en la caché (SOURCES) y `ibd_validation/run_ibd.py --prepare`.
Un solo proceso; las réplicas se guardan cada 25.
"""
import csv
import gzip
import hashlib
import json
import re
import sys
import warnings
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "ibd_validation"))
import run_ibd as I  # noqa: E402

P, E, R, CACHE = I.P, I.E, I.R, I.CACHE
SEED, REPS, BOOTS = 20261220, 1000, 2000
IBD_READY = I.READY
I.SEED, I.READY = SEED, CACHE / "disease_ready"

NCBI = "{0}/{0}_ncbi_counts.tsv.gz"
OWN = "GSE150910/GSE150910_gene-level_count_file.csv.gz"
ARRAYS = {"GSE183795": "GPL6244", "GSE15471": "GPL570", "GSE16515": "GPL570"}


def skin(condition, kind):
    return lambda t: t.get("patient's condition") == condition and t.get("skin type") == kind


def field(key, *values):
    return lambda t: t.get(key) in values


DONOR, NORMAL = field("etiology", "Non-Failing Donor"), field("disease", "Normal")
# grupo: (estudio, regla de enfermos, regla de controles, gen conocido)
DISEASES = {
    "psoriasis_GSE54456": ("GSE54456", field("tissue type", "lesional psoriatic skin"),
                           field("tissue type", "normal skin"), "S100A7"),
    "psoriasis_GSE121212": ("GSE121212", skin("PSO", "lesional"), skin("CTRL", "healthy"), "S100A7"),
    "atopic_dermatitis": ("GSE121212", skin("AD", "lesional"), skin("CTRL", "healthy"), "CCL18"),
    "pulmonary_fibrosis": ("GSE150910", field("diagnosis", "ipf"), field("diagnosis", "control"), "MMP7"),
    "hypersensitivity_pneumonitis": ("GSE150910", field("diagnosis", "chp"),
                                     field("diagnosis", "control"), "MMP7"),
    "dilated_cardiomyopathy": ("GSE141910", field("etiology", "Dilated cardiomyopathy (DCM)"), DONOR, "NPPA"),
    "hypertrophic_cardiomyopathy": ("GSE141910", field("etiology", "Hypertrophic cardiomyopathy (HCM)"),
                                    DONOR, "NPPA"),
    "rheumatoid_arthritis": ("GSE89408", field("disease", "Rheumatoid arthritis (early)",
                                               "Rheumatoid arthritis (established)"), NORMAL, "CXCL13"),
    "osteoarthritis": ("GSE89408", field("disease", "Osteoarthritis"), NORMAL, "MMP13")}
PANCREAS = {
    "GSE183795": (field("tissue", "Tumor"), field("tissue", "adjacent non-tumor")),
    "GSE15471": (field("sample", "tumor"), field("sample", "normal")),
    "GSE16515": (lambda t: t["tissue"].startswith("Tumor"), lambda t: t["tissue"].startswith("Normal"))}
UNIFORM = {"rectum_colon": ["GSE193677_rectum", "GSE109142_rectum", "GSE117993_rectum", "GSE165512_colon"],
           "ileum": ["GSE193677_ileum", "GSE101794_ileum", "GSE137344_ileum"]}
SOURCES = [NCBI.format(a) for a in ("GSE54456", "GSE121212", "GSE141910", "GSE89408", "GSE193677", "GSE109142",
                                    "GSE117993", "GSE165512", "GSE101794", "GSE137344")]
SOURCES += [OWN] + [f"{a}/{a}_series_matrix.txt.gz" for a in ARRAYS] + ["ref/GPL570.annot.gz", "ref/GPL6244.annot.gz"]
PEAK = ("VHL", "HIF1A")


def samples(study):
    """[(GSM, título, etiquetas)]"""
    out = []
    text = (CACHE / study / "gsm.txt").read_text(encoding="utf-8", errors="replace")
    for block in re.split(r"\^SAMPLE = ", text)[1:]:
        tags = {k.strip(): v.strip() for k, v in
                (m.split(":", 1) for m in re.findall(r"!Sample_characteristics_ch1 = (.*)", block) if ":" in m)}
        out.append((block.split()[0], re.search(r"!Sample_title = (.*)", block)[1].strip(), tags))
    return out


class Genes:
    """Cada gen del proyecto, en el orden del proyecto, por GeneID de NCBI y por Ensembl."""

    def __init__(self):
        self.pairs = [(e.split(".")[0], n) for e, n in json.loads((P.D.CACHE / "genes.json").read_text())]
        with open(R.HGNC, encoding="utf-8") as f:
            rows = [r for r in csv.DictReader(f, delimiter="\t") if r["entrez_id"]]
        by_ensembl = {r["ensembl_gene_id"]: r["entrez_id"] for r in rows if r["ensembl_gene_id"]}
        by_symbol = {r["symbol"]: r["entrez_id"] for r in rows}
        self.entrez = [by_ensembl.get(e) or by_symbol.get(n) for e, n in self.pairs]
        kb = R.exon_union_kb()
        self.kb = {r["entrez_id"]: kb[r["ensembl_gene_id"]] for r in rows if r["ensembl_gene_id"] in kb}
        self.symbol_kb = I.symbol_kb(kb)

    def order(self, data, keys):
        size = len(next(iter(data.values())))
        empty = np.full(size, np.nan, np.float32)
        return np.stack([data.get(k, empty) for k in keys], axis=1).astype(np.float32)


def table(path, separator="\t"):
    """(columnas, {gen: conteos})"""
    with gzip.open(CACHE / path, "rt", newline="") as f:
        rows = csv.reader(f, delimiter=separator)
        columns, data, repeated = next(rows)[1:], {}, set()
        for r in rows:
            if r[0] in data:
                repeated.add(r[0])
            data[r[0]] = np.array(r[1:], np.float32)
    return columns, {k: v for k, v in data.items() if k not in repeated}


def rna(study, genes):
    """({muestra: fila}, TPM en el orden del proyecto). Muestra: GSM, o título en GSE150910."""
    own = study == "GSE150910"
    columns, data = table(OWN, ",") if own else table(NCBI.format(study))
    data = I.to_tpm(study, data, genes.symbol_kb if own else genes.kb)
    keys = R.gene_keys(study, data) if own else genes.entrez
    return {c: i for i, c in enumerate(columns)}, genes.order(data, keys)


def array(study, genes):
    """Intensidad en log2; por gen, la sonda de mayor media entre todas las muestras."""
    with gzip.open(CACHE / f"ref/{ARRAYS[study]}.annot.gz", "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                break
        ids = ((r["ID"], set(filter(None, (r["Gene ID"] or "").split("///"))))
               for r in csv.DictReader(f, delimiter="\t"))
        probe = {name: gene.pop() for name, gene in ids if len(gene) == 1}  # solo sondas de un único gen
    best = {}
    with gzip.open(CACHE / study / f"{study}_series_matrix.txt.gz", "rt") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
        columns = [x.strip('"') for x in next(f).rstrip("\n").split("\t")[1:]]
        for line in f:
            if line.startswith("!series_matrix_table_end"):
                break
            name, *values = line.rstrip("\n").split("\t")
            gene = probe.get(name.strip('"'))
            if gene:
                v = np.array(values, np.float32)
                if gene not in best or v.mean() > best[gene].mean():
                    best[gene] = v
    if max(v.max() for v in best.values()) > 50:  # intensidades sin logaritmo
        best = {k: np.log2(v) for k, v in best.items()}
    if not all(np.isfinite(v).all() for v in best.values()):
        sys.exit(f"{study}: intensidades no válidas")
    return {c: i for i, c in enumerate(columns)}, genes.order(best, genes.entrez)


def view(groups, logged=False):
    """Vista que entienden las funciones de P: {"log": {grupo: {kind: matriz}}, "zero": ...}"""
    return {"log": {c: {k: v if logged else np.log2(v + I.C) for k, v in g.items()} for c, g in groups.items()},
            "zero": {c: {k: np.zeros(v.shape, bool) if logged else v <= 0 for k, v in g.items()}
                     for c, g in groups.items()}}


def use(source, rng):
    """Pone los grupos de source como los datos externos."""
    E.EXTERNAL.clear()
    E.EXTERNAL.update(source, parts={c: I.folds(len(g["healthy"]), rng) for c, g in source["log"].items()})
    I.COHORTS = dict.fromkeys(source["log"])


def load_diseases(genes):
    out, cache = {}, {}
    for name, (study, sick, control, _) in DISEASES.items():
        if study not in cache:
            cache[study] = rna(study, genes)
        at, full = cache[study]
        pick = {k: [at[x] for gsm, title, tags in samples(study) if rule(tags)
                    for x in ([title] if study == "GSE150910" else [gsm]) if x in at]
                for k, rule in (("test", sick), ("healthy", control))}
        out[name] = {k: full[v] for k, v in pick.items()}
    return out


def load_pancreas(genes):
    out = {}
    for study, (sick, control) in PANCREAS.items():
        at, full = array(study, genes)
        out[study] = {}
        for kind, rule in (("test", sick), ("healthy", control)):
            first = {}
            for gsm, _, tags in samples(study):
                if rule(tags):
                    first.setdefault(tags["patient"] if study == "GSE15471" else gsm, gsm)
            out[study][kind] = full[[at[g] for g in first.values()]]
    return out


def load_uniform(genes):
    """{"authors" | "ncbi": {grupo: {kind: TPM}}} con las mismas muestras."""
    out, cache = {"authors": {}, "ncbi": {}}, {}
    for cohort in sum(UNIFORM.values(), []):
        study = cohort.split("_")[0]
        if study not in cache:
            cache = {study: rna(study, genes)}
        at, full = cache[study]
        for kind in ("healthy", "test"):
            gsm = json.loads((IBD_READY / f"{cohort}.{kind}.json").read_text())
            keep = [i for i, g in enumerate(gsm) if g in at]
            out["authors"].setdefault(cohort, {})[kind] = np.load(IBD_READY / f"{cohort}.{kind}.npy")[keep]
            out["ncbi"].setdefault(cohort, {})[kind] = full[[at[gsm[i]] for i in keep]]
    return out


def describe(groups, nets, logged=False):
    out = {}
    for c, g in groups.items():
        row = {k: len(v) for k, v in g.items()}
        for m, net in nets.items():
            row[f"pairs_{m}"] = int((~np.isnan(g["healthy"][0][net]).any(1)).sum())
        if not logged:
            row["detected_median_min"] = [int(f((g["healthy"] > 0).sum(1))) for f in (np.median, np.min)]
        out[c] = row
    return out


def evaluate(nets, rng):
    """AUC por grupo y diferencia entre listas para los grupos en uso."""
    scores = {m: I.scores_of(net) for m, net in nets.items()}
    real = {m: float(np.mean([P.cv_auc(s) for s in v.values()])) for m, v in scores.items()}
    boots = I.bootstrap(scores, rng)
    adjusted = {m: I.holm({c: (1 + int((b <= .5).sum())) / (BOOTS + 1) for c, b in v.items()})
                for m, v in boots.items()}
    by = {c: {m: {"auc": round(P.cv_auc(scores[m][c]), 3),
                  "ci95": np.percentile(boots[m][c], [2.5, 97.5]).round(3).tolist(),
                  "p_holm": round(adjusted[m][c], 4),
                  **I.spread(np.mean([t for t, _ in scores[m][c]], axis=0),
                             np.concatenate([n for _, n in scores[m][c]]))} for m in nets}
          for c in E.EXTERNAL["log"]}
    diff = np.mean([boots["new"][c] - boots["snt"][c] for c in by], axis=0)
    tail = 1 + min(int((diff <= 0).sum()), int((diff >= 0).sum()))
    return real, {
        "mean_auc": {m: {"auc": round(real[m], 4), "ci95": np.percentile(
            np.mean(list(boots[m].values()), axis=0), [2.5, 97.5]).round(3).tolist(),
            "significant": sum(p < .05 for p in adjusted[m].values())} for m in nets},
        "by_group": by,
        "new_minus_snt": {"difference": round(real["new"] - real["snt"], 4),
                          "ci95": np.percentile(diff, [2.5, 97.5]).round(4).tolist(),
                          "p_value": round(min(1.0, 2 * tail / (BOOTS + 1)), 4)}}


def main():
    warnings.simplefilter("ignore", RuntimeWarning)  # par con un gen ausente: todo NaN
    I.READY.mkdir(exist_ok=True)
    rng = np.random.default_rng(SEED)
    P.load()
    E.TCGA.update({k: P.W[k] for k in ("log", "zero", "parts")})
    for f in ("log", "zero"):
        for g in E.TCGA[f].values():
            g.pop("test")
    names, genes = P.W["names"], Genes()
    new = E.select_in_tcga(P.W["edges"])
    frozen = json.loads((HERE.parent / "pair_discovery/pair_discovery_summary.json").read_text())
    if [f"{names[h]}→{names[s]}" for h, s in new.tolist()] != frozen["final_pairs_to_validate"]:
        sys.exit("los pares no coinciden con la lista congelada")
    nets = {"snt": P.W["snt"], "new": new}
    disease, pancreas, uniform = load_diseases(genes), load_pancreas(genes), load_uniform(genes)
    n = {"diseases": describe(disease, nets), "pancreas": describe(pancreas, nets, logged=True),
         **{f"uniform_{k}": describe(v, nets) for k, v in uniform.items()}}
    print(json.dumps(n, indent=None, ensure_ascii=False).replace("}, ", "},\n"), flush=True)
    if "--check" in sys.argv:
        return 0
    out = {"sha256": {p: hashlib.sha256((CACHE / p).read_bytes()).hexdigest() for p in SOURCES}, "n": n}

    def save():
        (HERE / "disease_summary.json").write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n")

    # Parte U
    out["U_bank"] = {}
    for source, groups in uniform.items():
        use(view(groups), np.random.default_rng([SEED, 1]))  # mismos grupos en las dos matrices
        I.BANK = UNIFORM
        out["U_bank"][source] = I.bank(nets, {}, np.random.default_rng([SEED, 2]))
    del uniform, groups
    # Parte P: GSE16515 tiene menos de 20 controles y va aparte
    for label, studies in (("P_pancreas", ("GSE183795", "GSE15471")), ("P_small_study", ("GSE16515",))):
        use(view({s: pancreas[s] for s in studies}, logged=True), rng)
        out[label] = evaluate(nets, rng)[1]
    save()
    # Parte D
    use(view(disease), rng)
    real, out["D_diseases"] = evaluate(nets, rng)
    out["known_gene_auc"] = {c: {d[3]: I.marker_auc(c, names.index(d[3]))} for c, d in DISEASES.items()}
    save()
    print("partes U, P, D1 y D2 guardadas; faltan las redes revueltas", flush=True)
    null = I.null_replicates()
    out["D3_link"] = P.versus(real["new"], null[:, 0])
    out["D4_snt_link"] = P.versus(real["snt"], null[:, 1])
    rest = np.array([e for e in nets["snt"].tolist() if (names[e[0]], names[e[1]]) != PEAK])
    if len(rest) != len(nets["snt"]) - 1:
        sys.exit("no se encontró el par VHL→HIF1A")
    rng = np.random.default_rng([SEED, REPS])
    out["D5_snt_link_without_peak"] = P.versus(
        I.mean_auc(rest), [I.mean_auc(P.rewire(rest, rng)) for _ in range(REPS)])
    tests = {"D2": out["D_diseases"]["new_minus_snt"], "D3": out["D3_link"], "D4": out["D4_snt_link"]}
    out["p_holm"] = {k: round(v, 4) for k, v in I.holm({k: t["p_value"] for k, t in tests.items()}).items()}
    save()
    print("listo", flush=True)


if __name__ == "__main__":
    sys.exit(main())
