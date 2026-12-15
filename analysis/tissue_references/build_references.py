"""Referencias sanas por tejido y laboratorio para el motor.

Reúne los controles sanos de los estudios ya hechos (TCGA, CPTAC, REBC, próstata,
intestino y enfermedades nuevas) y guarda solo agregados: media y desviación de
log2(satélite/hub) por par. Ningún dato de paciente sale de la caché local.

Cada referencia es un tejido medido en UN laboratorio. No se mezclan: con la
referencia de otro laboratorio el mismo tejido sano sale marcado (V5 y S5).

El corte y el desempeño no se recalculan: se copian de los resúmenes publicados.
La excepción es el corte de los pares elegidos en TCGA, que no estaba publicado; sale
de los sanos no vistos, con los mismos grupos de validación. Su AUC queda en null: esos
pares se eligieron con esos mismos tumores y el número saldría inflado.

    python analysis/tissue_references/build_references.py
"""
import json
import sys
import warnings
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "analysis/disease_validation"), str(ROOT / "analysis/ibd_validation"),
                str(ROOT / "analysis/prostate_validation"), str(ROOT / "analysis/external_validation"),
                str(ROOT / "analysis/pair_discovery"), str(ROOT / "analysis/pan_cancer"),
                str(ROOT / "agent_core"), str(ROOT / "genomic_database")]

import run_diseases as X  # noqa: E402
from data_sanitizer import canonical_gene  # noqa: E402

I, R, E, P = X.I, X.R, X.E, X.P
OUT = ROOT / "genomic_database/tissue_references.json"
GDC = "GDC STAR, TPM unstranded"
TCGA = {"BRCA": ("breast", "Breast cancer"), "KIRC": ("kidney", "Clear cell kidney cancer"),
        "LUAD": ("lung", "Lung adenocarcinoma"), "THCA": ("thyroid", "Thyroid cancer"),
        "PRAD": ("prostate", "Prostate cancer"), "LUSC": ("lung", "Lung squamous cancer"),
        "LIHC": ("liver", "Liver cancer"), "HNSC": ("head and neck", "Head and neck cancer"),
        "COAD": ("colon", "Colon cancer"), "STAD": ("stomach", "Stomach cancer"),
        "UCEC": ("endometrium", "Endometrial cancer"), "KIRP": ("kidney", "Papillary kidney cancer")}
EXTERNAL = {"LUNG_ADENO": ("lung", "Lung adenocarcinoma"), "LUNG_SQUAMOUS": ("lung", "Lung squamous cancer"),
            "KIDNEY": ("kidney", "Kidney cancer"), "ENDOMETRIUM": ("endometrium", "Endometrial cancer"),
            "HEAD_NECK": ("head and neck", "Head and neck cancer"), "STOMACH": ("stomach", "Stomach cancer"),
            "THYROID": ("thyroid", "Thyroid cancer"), "PANCREAS": ("pancreas", "Pancreatic cancer"),
            "MELANOMA": ("skin", "Melanoma")}
TISSUE = {"GSE54456": "skin", "GSE121212": "skin", "GSE150910": "lung", "GSE141910": "heart",
          "GSE89408": "synovium"}
DISEASE = {"psoriasis_GSE54456": "Psoriasis", "psoriasis_GSE121212": "Psoriasis",
           "atopic_dermatitis": "Atopic dermatitis", "pulmonary_fibrosis": "Idiopathic pulmonary fibrosis",
           "hypersensitivity_pneumonitis": "Chronic hypersensitivity pneumonitis",
           "dilated_cardiomyopathy": "Dilated cardiomyopathy",
           "hypertrophic_cardiomyopathy": "Hypertrophic cardiomyopathy",
           "rheumatoid_arthritis": "Rheumatoid arthritis", "osteoarthritis": "Osteoarthritis"}
PANELS = {"SNT": "snt", "SELECTED": "new"}  # nombre en el motor: nombre en los resúmenes
NETS = {}


def summary(path, *keys):
    data = json.loads((ROOT / "analysis" / path).read_text())
    for k in keys:
        data = data[k]
    return data


def three(values):
    return {k: values[k] for k in ("mean", "min", "max")}


def performance(disease, n, rows):
    """Filas de desempeño de una enfermedad a partir de lo publicado para cada lista."""
    return [{"panel": panel, "disease": disease, "n_cases": n, "auc": row["auc"], "ci95": row["ci95"],
             "cut_pairs": row["cut_pairs"], "detected_pct": row["tumor_detected_pct"],
             "cases": three(row["tumor"])}
            for panel, key in PANELS.items() for row in [rows[key]]]


def cut(row):
    return {"cut_pairs": row["cut_pairs"], "healthy_above_cut_pct": row["healthy_above_cut_pct"],
            "healthy": three(row["healthy"])}


def reference(name, tissue, source, processing, control, tpm, cuts, performance):
    """tpm: personas sanas × genes, en el orden del proyecto; NaN = gen no medido."""
    P.W["log"], P.W["zero"] = {name: {"healthy": np.log2(tpm + P.C)}}, {name: {"healthy": tpm <= 0}}
    pairs = []
    for panel, key in PANELS.items():
        x = P.ratios(name, "healthy", NETS[key]).astype(float)
        for (hub, sat), v in zip(NETS[key].tolist(), x.T):
            v = v[~np.isnan(v)]
            known = len(v) > 1
            pairs.append([panel, *(canonical_gene(P.W["names"][g]) for g in (hub, sat)),
                          round(float(v.mean()), 6) if known else None,
                          round(float(v.std(ddof=1)), 6) if known else None,
                          round(float(tpm[:, hub].mean()), 4) if known else None])
    flat = [p[1:3] for p in pairs if p[4] == 0]
    if flat:
        sys.exit(f"{name}: pares sin variación en los sanos: {flat}")
    print(f"{name}: {len(tpm)} sanos, pares medidos "
          f"{[sum(p[0] == m and p[3] is not None for p in pairs) for m in PANELS]}", flush=True)
    return {"id": name, "tissue": tissue, "source": source, "processing": processing, "control": control,
            "n_healthy": len(tpm), "cuts": cuts, "performance": performance, "pairs": pairs}


def tcga(healthy):
    published, auc = summary("pan_cancer/pan_cancer_summary.json", "E4_variation_between_patients"), \
        summary("pan_cancer/pan_cancer_summary.json", "H1_H4_by_tissue")
    for p, (tissue, disease) in TCGA.items():
        own = np.concatenate([n for _, n in healthy[p][1]])
        row = published[p]
        yield reference(
            f"TCGA-{p}", tissue, "TCGA", GDC, "Normal tissue next to the tumor", healthy[p][0],
            {"SNT": cut(row), "SELECTED": cut(I.spread(own, own))},
            [{"panel": "SNT", "disease": disease, "n_cases": 100, "auc": auc[p]["auc"],
              "ci95": auc[p]["ci95"], "cut_pairs": row["cut_pairs"],
              "detected_pct": row["tumor_detected_pct"], "cases": three(row["tumor"])}])



def external():
    rows = summary("external_validation/external_validation_summary.json", "V1_by_tissue")
    n = summary("external_validation/external_validation_summary.json", "n")
    for c, g in E.cohorts().items():
        tissue, disease = EXTERNAL[c]
        source = "REBC-THYR" if c == "THYROID" else "CPTAC-3"
        yield reference(
            f"{source}-{c}", tissue, source, GDC, "Normal tissue next to the tumor",
            np.stack([np.load(P.D.CACHE / f"{f}.npy") for f in g["normal"]]).astype(np.float32),
            {m: cut(rows[c][k]) for m, k in PANELS.items()}, performance(disease, n[c]["test"], rows[c]))


def prostate():
    rows = summary("prostate_validation/prostate_summary.json", "S1_by_study")
    for s, g in R.STUDY.items():
        yield reference(
            f"{s}-prostate", "prostate", s, "TPM published by the authors", "Prostate tissue without tumor",
            g["tpm"]["healthy"], {m: cut(rows[s][k]) for m, k in PANELS.items()},
            performance("Prostate cancer", len(g["tpm"]["test"]), rows[s]))


def intestine():
    rows = summary("ibd_validation/ibd_summary.json", "I1_by_study")
    n = summary("ibd_validation/ibd_summary.json", "n")
    for c, (study, _) in I.COHORTS.items():
        tissue = c.split("_")[1]
        yield reference(
            f"{study}-{tissue}", tissue, study,
            "TPM published by the authors" if I.MATRIX[study].endswith(".tar") else "Counts converted to TPM",
            "People without inflammatory bowel disease", np.load(X.IBD_READY / f"{c}.healthy.npy"),
            {m: cut(rows[c][k]) for m, k in PANELS.items()},
            performance("Crohn's disease" if tissue == "ileum" else "Ulcerative colitis", n[c]["test"], rows[c]))


def diseases():
    rows = summary("disease_validation/disease_summary.json", "D_diseases", "by_group")
    groups, by_study = X.load_diseases(X.Genes()), {}
    for c, (study, *_) in X.DISEASES.items():
        by_study.setdefault(study, []).append(c)
    for study, names in by_study.items():
        # Varias enfermedades con los mismos controles: manda el corte más alto, que es
        # el que deja a lo más 5 % de sanos por encima en todas las particiones.
        cuts = {m: cut(max((rows[c][k] for c in names), key=lambda r: r["cut_pairs"]))
                for m, k in PANELS.items()}
        yield reference(
            f"{study}-{TISSUE[study]}", TISSUE[study], study,
            "Counts converted to TPM" if study == "GSE150910" else "NCBI counts converted to TPM",
            "People without the disease", groups[names[0]]["healthy"], cuts,
            [r for c in names for r in performance(DISEASE[c], len(groups[c]["test"]), rows[c])])


def main():
    warnings.simplefilter("ignore", RuntimeWarning)  # par con un gen ausente: todo NaN
    R.load(np.random.default_rng(R.SEED))  # también carga TCGA
    P.W.update(E.TCGA)
    NETS.update(snt=P.W["snt"], new=E.select_in_tcga(P.W["edges"]))
    P.W.update(E.TCGA)
    frozen = summary("pair_discovery/pair_discovery_summary.json", "final_pairs_to_validate")
    if [f"{P.W['names'][h]}→{P.W['names'][s]}" for h, s in NETS["new"].tolist()] != frozen:
        sys.exit("los pares no coinciden con la lista congelada")
    healthy = {p: (np.stack([np.load(P.D.CACHE / f"{f}.npy") for f in g["normal"]]).astype(np.float32),
                   P.test_scores(p, NETS["new"])) for p, g in P.D.cohorts().items()}
    references = [*tcga(healthy), *external(), *prostate(), *intestine(), *diseases()]
    ids = [r["id"] for r in references]
    if len(set(ids)) != len(ids):
        sys.exit("identificadores repetidos")
    lines = ",\n".join(json.dumps(r, ensure_ascii=False) for r in references)
    OUT.write_text(f'{{"log2_pseudocount": {P.C}, "z_threshold": {P.Z}, "references": [\n{lines}\n]}}\n')
    print(f"{len(references)} referencias, {sum(r['n_healthy'] for r in references)} sanos → {OUT.name}")


if __name__ == "__main__":
    main()
