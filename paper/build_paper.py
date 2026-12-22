#!/usr/bin/env python3
"""
build_paper.py — Figuras, tablas y documento final desde los resultados guardados
=================================================================================
    python build_paper.py   # necesita matplotlib, pypandoc y Chromium
Las tablas, las figuras y las cifras del texto salen de analysis/*/*.json; la redacción, de
manuscrito.md (español) y manuscrito_en.md (inglés). En el texto, {{clave}} es un valor de values().
"""
import json
import logging
import re
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "genomic_database"))
from db_builder import BASELINE_LOG2  # noqa: E402

logging.getLogger().setLevel(logging.WARNING)  # db_builder lo deja en DEBUG

A = HERE.parent / "analysis"
OUT = HERE / "salida"
SNT, NEW, INK, MUTED = "#2563eb", "#c2410c", "#1f2937", "#6b7280"
plt.rcParams.update({"font.size": 9, "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": "#d1d5db",
                     "xtick.color": MUTED, "ytick.color": INK, "axes.spines.top": False,
                     "axes.spines.right": False, "ytick.major.size": 0})


LANG = "es"


def t(es, en):
    return es if LANG == "es" else en


def read(path):
    return json.loads((A / path).read_text())


TCGA, PAN = read("pair_discovery/pair_discovery_summary.json"), read("pan_cancer/pan_cancer_summary.json")
CPTAC, PROST = read("external_validation/external_validation_summary.json"), read("prostate_validation/prostate_summary.json")
IBD, DIS = read("ibd_validation/ibd_summary.json"), read("disease_validation/disease_summary.json")
IBD_LINK, CPTAC_LINK = read("ibd_validation/link_check.json"), read("external_validation/link_precision.json")
SIGNATURES = read("validity_audit/engine_comparison.json")["v2_log2"]
MARKERS = read("prostate_validation/marker_check.json")
MUT = read("tp53_status/tp53_status_summary.json")
ACT, LAB = read("hub_activity/hub_activity_summary.json"), read("cross_lab/cross_lab_summary.json")

NAMES_ES = {
    "BRCA": "Mama", "KIRC": "Riñón, células claras", "LUAD": "Pulmón, adenocarcinoma", "THCA": "Tiroides",
    "PRAD": "Próstata", "LUSC": "Pulmón, escamoso", "LIHC": "Hígado", "HNSC": "Cabeza y cuello", "COAD": "Colon",
    "STAD": "Estómago", "UCEC": "Endometrio", "KIRP": "Riñón, papilar",
    "LUNG_ADENO": "Pulmón, adenocarcinoma", "LUNG_SQUAMOUS": "Pulmón, escamoso", "KIDNEY": "Riñón",
    "ENDOMETRIUM": "Endometrio", "HEAD_NECK": "Cabeza y cuello", "STOMACH": "Estómago", "THYROID": "Tiroides",
    "PANCREAS": "Páncreas", "MELANOMA": "Melanoma",
    "GSE193677_rectum": "Recto, GSE193677", "GSE109142_rectum": "Recto, GSE109142",
    "GSE117993_rectum": "Recto, GSE117993", "GSE111889_rectum": "Recto, GSE111889",
    "GSE165512_colon": "Colon, GSE165512", "GSE193677_ileum": "Íleon, GSE193677",
    "GSE101794_ileum": "Íleon, GSE101794", "GSE137344_ileum": "Íleon, GSE137344", "GSE111889_ileum": "Íleon, GSE111889",
    "psoriasis_GSE54456": "Psoriasis, GSE54456", "psoriasis_GSE121212": "Psoriasis, GSE121212",
    "atopic_dermatitis": "Dermatitis atópica", "pulmonary_fibrosis": "Fibrosis pulmonar",
    "hypersensitivity_pneumonitis": "Neumonitis por hipersens.", "dilated_cardiomyopathy": "Miocardiopatía dilatada",
    "hypertrophic_cardiomyopathy": "Miocardiopatía hipertrófica", "rheumatoid_arthritis": "Artritis reumatoide",
    "osteoarthritis": "Artrosis"}


NAMES_EN = {
    "BRCA": "Breast", "KIRC": "Kidney, clear cell", "LUAD": "Lung, adenocarcinoma", "THCA": "Thyroid",
    "PRAD": "Prostate", "LUSC": "Lung, squamous", "LIHC": "Liver", "HNSC": "Head and neck", "COAD": "Colon",
    "STAD": "Stomach", "UCEC": "Endometrium", "KIRP": "Kidney, papillary",
    "LUNG_ADENO": "Lung, adenocarcinoma", "LUNG_SQUAMOUS": "Lung, squamous", "KIDNEY": "Kidney",
    "ENDOMETRIUM": "Endometrium", "HEAD_NECK": "Head and neck", "STOMACH": "Stomach", "THYROID": "Thyroid",
    "PANCREAS": "Pancreas", "MELANOMA": "Melanoma",
    "psoriasis_GSE54456": "Psoriasis, GSE54456", "psoriasis_GSE121212": "Psoriasis, GSE121212",
    "atopic_dermatitis": "Atopic dermatitis", "pulmonary_fibrosis": "Pulmonary fibrosis",
    "hypersensitivity_pneumonitis": "Hypersensitivity pneumonitis", "dilated_cardiomyopathy": "Dilated cardiomyopathy",
    "hypertrophic_cardiomyopathy": "Hypertrophic cardiomyopathy", "rheumatoid_arthritis": "Rheumatoid arthritis",
    "osteoarthritis": "Osteoarthritis",
    **{k: v.replace("Recto", "Rectum").replace("Íleon", "Ileum") for k, v in NAMES_ES.items() if k.startswith("GSE")}}


NEW_LABS = ("GSE83687", "GSE166925")  # los dos estudios de intestino que solo se usaron en la prueba entre laboratorios


def name_of(key):
    return t(NAMES_ES, NAMES_EN).get(key, key)


def pick(by):
    return {name_of(c): (v["snt"], v["new"]) for c, v in by.items()}


PANCREAS = {**DIS["P_pancreas"]["by_group"], **DIS["P_small_study"]["by_group"]}


def series():
    return {
        "TCGA": {name_of(p): ({"auc": v["snt"]}, {"auc": v["selected"]}) for p, v in TCGA["auc_by_tissue"].items()},
        t("CPTAC-3 y REBC-THYR", "CPTAC-3 and REBC-THYR"): pick(CPTAC["V1_by_tissue"]),
        t("Próstata, GEO", "Prostate, GEO"): pick(PROST["S1_by_study"]),
        t("Páncreas, GEO", "Pancreas, GEO"): pick(PANCREAS),
        t("Enfermedad inflamatoria intestinal", "Inflammatory bowel disease"): pick(IBD["I1_by_study"]),
        t("Otras enfermedades", "Other diseases"): pick(DIS["D_diseases"]["by_group"])}


def figure1():
    data = series()
    left, right = list(data)[:3], list(data)[3:]
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 7.4))
    for ax, names in zip(axes, (left, right)):
        y, ticks, labels = 0, [], []
        for name in names:
            ax.text(.385, y, name, weight="bold", va="center", zorder=4,
                    bbox={"fc": "white", "ec": "none", "pad": 1.5})
            y += 1
            for label, (snt, new) in sorted(data[name].items(), key=lambda x: -x[1][0]["auc"]):
                ax.plot([snt["auc"], new["auc"]], [y - .16, y + .16], color="#d1d5db", lw=1.5, zorder=1)
                ax.plot(new["auc"], y + .16, "D", ms=5, color=NEW, mec="white", mew=.6, zorder=2)
                ax.plot(snt["auc"], y - .16, "o", ms=5.5, color=SNT, mec="white", mew=.6, zorder=3)
                ticks.append(y)
                labels.append(label)
                y += 1
            y += .5
        ax.axvline(.5, color=MUTED, lw=1, ls=":")
        ax.set_yticks(ticks, labels)
        ax.set(xlim=(.38, 1.02), ylim=(27.5, -.8), xlabel="AUC")
        ax.grid(axis="x", color="#eef0f3")
        ax.set_axisbelow(True)
    marks = [plt.Line2D([], [], marker="o", ls="", ms=7, color=SNT), plt.Line2D([], [], marker="D", ls="", ms=6, color=NEW)]
    fig.legend(marks, [t("50 pares SNT", "50 SNT pairs"), t("50 pares elegidos con datos", "50 data-selected pairs")], ncol=2, loc="lower center", frameon=False)
    fig.tight_layout(rect=(0, .045, 1, 1), w_pad=2)
    fig.savefig(HERE / f"figura1{t('', '_en')}.png", dpi=220)


def links():
    return (("TCGA", TCGA["P4_snt_link"], TCGA["P1_link"]), (t("CPTAC-3 y REBC-THYR", "CPTAC-3 and REBC-THYR"), CPTAC["V4_snt_link"], CPTAC["V3_link"]),
            (t("Próstata", "Prostate"), PROST["S4_snt_link"], PROST["S3_link"]), (t("Intestino", "Bowel"), IBD["I4_snt_link"], IBD["I3_link"]),
            (t("Otras enfermedades", "Other diseases"), DIS["D4_snt_link"], DIS["D3_link"]))


def figure2():
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 2.7), sharex=True, sharey=True)
    for ax, k, title, color in ((axes[0], 1, t("50 pares SNT", "50 SNT pairs"), SNT),
                                (axes[1], 2, t("50 pares elegidos con datos", "50 data-selected pairs"), NEW)):
        for y, row in enumerate(links()):
            v = row[k]
            gain = v["real"] - v["null_mean"]
            ax.barh(y, v["null_p95"] - v["null_mean"], height=.36, color="#d1d5db")
            ax.plot(gain, y, "o", ms=8, color=color, mec="white", mew=1)
            ax.text(.047, y, f"p = {v['p_value']:.3f}" if v["p_value"] < .05 else f"p = {v['p_value']:.2f}",
                    va="center", color=INK)
        ax.axvline(0, color=MUTED, lw=1)
        ax.set_title(title, loc="left", weight="bold", fontsize=9)
        ax.set_yticks(range(len(links())), [r[0] for r in links()])
        ax.set(xlim=(-.025, .062), ylim=(4.6, -.6), xlabel=t("Ventaja en AUC sobre las conexiones revueltas", "AUC gain over shuffled connections"))
        ax.set_xticks([-.02, 0, .02, .04])
    fig.tight_layout(w_pad=2)
    fig.savefig(HERE / f"figura2{t('', '_en')}.png", dpi=220)


def figure3():
    bank = IBD["bank"]["rectum_colon"]["snt"]
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 2.9), sharey=True)
    for ax, key, title in ((axes[0], "B1", t("Banco sin ajuste", "Bank without adjustment")),
                           (axes[1], "B2", t("Con 10 controles locales", "With 10 local controls"))):
        steps = bank[key]["by_number_of_labs"]
        k = [int(x) for x in steps]
        for field, label, color, mark, line in (("sick_detected_pct", t("Enfermos detectados", "Cases detected"), INK, "D", "-"),
                                          ("healthy_flagged_pct", t("Controles marcados por error", "Controls flagged in error"), "#9ca3af", "o", "--")):
            ax.plot(k, [s[field]["mean"] for s in steps.values()], marker=mark, ms=7, lw=2, ls=line, color=color,
                    mec="white", label=label)
        ax.set_title(title, loc="left", weight="bold", fontsize=9)
        ax.set(xticks=k, ylim=(0, 85), xlabel=t("Laboratorios en el banco", "Laboratories in the bank"))
        ax.grid(axis="y", color="#eef0f3")
        ax.set_axisbelow(True)
    axes[0].set_ylabel(t("% de muestras (media)", "% of samples (mean)"))
    fig.legend(*axes[0].get_legend_handles_labels(), ncol=2, loc="lower center", frameon=False)
    fig.tight_layout(rect=(0, .09, 1, 1), w_pad=2)
    fig.savefig(HERE / f"figura3{t('', '_en')}.png", dpi=220)


def grid(head, rows, caption, widths=None):
    widths = widths or [3] + [2] * (len(head) - 1)
    rule = ["-" * 6 * widths[0]] + [":" + "-" * 6 * w + ":" for w in widths[1:]]
    lines = ["| " + " | ".join(head) + " |", "|" + "|".join(rule) + "|"]
    return "\n".join([caption, ""] + lines + ["| " + " | ".join(map(str, r)) + " |" for r in rows])


def ci(v):
    return f"{v['auc']:.3f} ({v['ci95'][0]:.3f}–{v['ci95'][1]:.3f})"


def percent(v):
    return t(f"{v:.0f} %", f"{v:.0f}%")


def totals():
    """Muestras distintas por fuente. En GSE121212, GSE150910, GSE141910 y GSE89408 se comparten controles."""
    n = DIS["n"]["diseases"]
    shared = ("atopic_dermatitis", "hypersensitivity_pneumonitis", "hypertrophic_cardiomyopathy", "osteoarthritis")
    return {"TCGA": (2 * 1200, 644),
            "CPTAC": tuple(sum(v[k] for v in CPTAC["n"].values()) for k in ("test", "healthy")),
            "PROST": tuple(sum(v[k] for v in PROST["n"].values()) for k in ("test", "healthy")),
            "IBD": tuple(sum(v[k] for v in IBD["n"].values()) for k in ("test", "healthy")),
            "DIS": (sum(v["test"] for v in n.values()), sum(v["healthy"] for c, v in n.items() if c not in shared)),
            "PANC": tuple(sum(v[k] for v in DIS["n"]["pancreas"].values()) for k in ("test", "healthy")),
            "CROSS": (sum(LAB["n"][s]["A"] + LAB["n"][s]["B"] for s in NEW_LABS),
                      sum(LAB["n"][s]["healthy"] for s in NEW_LABS))}


def groups():
    """Detección por fuente (Tabla 3) y resultados por grupo (Tabla S2)."""
    def spread(v):
        return f"{v['min']:.0f} / {v['mean']:.1f} / {v['max']:.0f}"

    def line(label, n, snt, new, counts):
        return [label, f"{n[0]} / {n[1]}", ci(snt), new, spread(counts["tumor"]), spread(counts["healthy"]),
                percent(counts["tumor_detected_pct"])]

    detected, rows = [], []
    def summarize(name, *lists):
        row = [name]
        for v in lists:
            row += [percent(sum(v) / len(v)), percent(min(v)), percent(max(v))] if v else ["—"] * 3
        detected.append(row)

    between = PAN["E4_variation_between_patients"]
    for p, v in PAN["H1_H4_by_tissue"].items():
        n = PAN["n"][p]
        rows.append(line(f"{name_of(p)}, TCGA", (n["tumor"], n["normal"]), v,
                         f"{TCGA['auc_by_tissue'][p]['selected']:.3f}", between[p]))
    summarize("TCGA", [between[p]["tumor_detected_pct"] for p in PAN["H1_H4_by_tissue"]], [])
    for name, by, n, suffix in (
            (t("CPTAC-3 y REBC-THYR", "CPTAC-3 and REBC-THYR"), CPTAC["V1_by_tissue"], CPTAC["n"], ", CPTAC/REBC"),
            (t("Próstata", "Prostate"), PROST["S1_by_study"], PROST["n"], t(", próstata", ", prostate")),
            (t("Páncreas", "Pancreas"), PANCREAS, DIS["n"]["pancreas"], t(", páncreas", ", pancreas")),
            (t("Intestino", "Bowel"), IBD["I1_by_study"], IBD["n"], ""),
            (t("Otras enfermedades", "Other diseases"), DIS["D_diseases"]["by_group"], DIS["n"]["diseases"], "")):
        for c, v in by.items():
            rows.append(line(name_of(c) + suffix, (n[c]["test"], n[c]["healthy"]), v["snt"], ci(v["new"]), v["snt"]))
        summarize(name, *([v[m]["tumor_detected_pct"] for c, v in by.items() if c != "GSE16515"] for m in ("snt", "new")))
    return detected, rows


def values():
    """Cifras del texto. Cada una sale de un resultado guardado: ninguna se escribe a mano."""
    def mean(v):
        v = list(v)
        return sum(v) / len(v)

    def f3(x):
        return f"{x:.3f}"

    def pct(x):
        return f"{x:.0f}"

    def low_high(v):
        v = list(v)
        return min(v), max(v)

    def band(v):
        return t("{:.3f} a {:.3f}", "{:.3f} to {:.3f}").format(*v)

    skin = ("psoriasis_GSE54456", "psoriasis_GSE121212", "atopic_dermatitis")
    groups_d, groups_i = DIS["D_diseases"]["by_group"], IBD["I1_by_study"]
    rest = [v for c, v in groups_d.items() if c not in skin]
    known = {c: max(v.values()) for c, v in DIS["known_gene_auc"].items()}
    s100 = {c: v["S100A8"] for c, v in IBD["markers_auc"].items()}
    amacr = low_high(v["AMACR"]["auc"] for v in MARKERS.values())
    thca = PAN["E4_variation_between_patients"]["THCA"]
    breast = low_high(v["with_any_pair_pct"] for v in PAN["E3_healthy_with_breast_reference"].values())
    moved = low_high(v["snt"]["healthy_flagged_pct"] for v in CPTAC["V5_tcga_reference_unchanged"].values())
    moved_p = low_high(v["snt"]["healthy_flagged_pct"] for v in PROST["S5_tcga_reference_unchanged"].values())
    steps = list(IBD["bank"]["rectum_colon"]["snt"]["B1"]["by_number_of_labs"].values())
    local = list(IBD["bank"]["rectum_colon"]["snt"]["B2"]["by_number_of_labs"].values())
    uniform = {(who, where): list(DIS["U_bank"][who][where]["snt"]["B1"]["by_number_of_labs"].values())[-1]
               for who in ("authors", "ncbi") for where in ("rectum_colon", "ileum")}
    gains = {"TCGA": TCGA["P3_selected_minus_snt"], "CPTAC": CPTAC["V2_new_minus_snt"],
             "PROST": PROST["S2_new_minus_snt"], "IBD": IBD["I2_new_minus_snt"],
             "DIS": DIS["D_diseases"]["new_minus_snt"], "PANC": DIS["P_pancreas"]["new_minus_snt"]}
    holm = [TCGA["p_holm"]["P3_selected_minus_snt"], CPTAC["p_holm"]["V2_new_minus_snt"],
            PROST["p_holm"]["S2_new_minus_snt"], IBD["p_holm"]["I2_new_minus_snt"], DIS["p_holm"]["D2"]]
    without = IBD_LINK["other_49_pairs"]
    single = PAN["H3_mean_auc_difference"]
    signs, kind = SIGNATURES["specificity"], PAN["E1_cancer_type"]
    others = low_high(v["positive_in_other_cancers_pct"] for v in signs.values())
    caught = dict(zip(("tcga", "cptac", "prost", "panc", "ibd"), (row[1] for row in groups()[0])))
    out = {
        "tcga_snt": f3(TCGA["P4_snt_link"]["real"]), "tcga_new": f3(TCGA["P1_link"]["real"]),
        "cptac_snt": f3(CPTAC["V1_mean_auc"]["snt"]), "cptac_new": f3(CPTAC["V1_mean_auc"]["new"]),
        "controles_tcga": sum(v["normal"] for v in PAN["n"].values()), "pares_trrust": f"{TCGA['n_edges']:,}",
        "pacientes_prostata": sum(v["test"] for v in PROST["n"].values()),
        "azar_real": f3(PAN["H2_random_networks"]["snt_mean_auc"]),
        "azar_media": f3(PAN["H2_random_networks"]["random_mean"]), "azar_p": f"{PAN['H2_random_networks']['p_value']:.2f}",
        "blancos_media": f3(TCGA["P2_targets"]["null_mean"]), "blancos_p": f"{TCGA['P2_targets']['p_value']:.2f}",
        "un_gen_min": f3(min(v[0] for v in single.values())), "un_gen_max": f3(max(v[0] for v in single.values())),
        "mama_min": pct(breast[0]), "mama_max": pct(breast[1]),
        "amacr_min": f3(amacr[0]), "amacr_max": f3(amacr[1]),
        "gse183019_ic": band(PROST["S1_by_study"]["GSE183019"]["snt"]["ci95"]),
        "cptac_pancreas": f3(CPTAC["V1_by_tissue"]["PANCREAS"]["snt"]["auc"]),
        "gse15471_ic": band(PANCREAS["GSE15471"]["snt"]["ci95"]),
        "ibd_sig": IBD["I1_mean_auc"]["snt"]["significant"], "dis_sig": DIS["D_diseases"]["mean_auc"]["snt"]["significant"],
        "quieto_recto": f3(IBD["not_inflamed_auc"]["snt"]["GSE193677_rectum"]),
        "quieto_ileon": f3(IBD["not_inflamed_auc"]["snt"]["GSE193677_ileum"]),
        "s100a8": f3(mean(s100.values())), "s100a8_gana": sum(s100[c] > v["snt"]["auc"] for c, v in groups_i.items()),
        "gen_gana": sum(known[c] > v["snt"]["auc"] for c, v in groups_d.items()),
        "piel": f"{mean(groups_d[c]['snt']['auc'] for c in skin):.2f}",
        "resto_snt": f3(mean(v["snt"]["auc"] for v in rest)), "resto_new": f3(mean(v["new"]["auc"] for v in rest)),
        "thca_auc": f3(PAN["H1_H4_by_tissue"]["THCA"]["auc"]), "thca_corte": thca["cut_pairs"],
        "thca_detectados": pct(thca["tumor_detected_pct"]),
        "vhl_antes": f3(IBD_LINK["I4_again"]["real"] - IBD_LINK["I4_again"]["null_mean"]),
        "vhl_despues": f3(without["real"] - without["null_mean"]), "vhl_p": f3(without["p_value"]),
        "d5_real": f3(DIS["D5_snt_link_without_peak"]["real"]), "d5_nula": f3(DIS["D5_snt_link_without_peak"]["null_mean"]),
        "d5_p": f"{DIS['D5_snt_link_without_peak']['p_value']:.2f}",
        "cptac_ventaja": f3(CPTAC["V3_link"]["real"] - CPTAC["V3_link"]["null_mean"]),
        "cptac_p": f3(CPTAC["V3_link"]["p_value"]), "cptac_holm": f3(CPTAC["p_holm"]["V3_link"]),
        "cptac_sin_pancreas_p": f"{CPTAC_LINK['mean_without_tissue']['PANCREAS']['p_value']:.2f}",
        "ibd_nula": f3(IBD["I4_snt_link"]["null_mean"]), "ibd_p": f3(IBD["I4_snt_link"]["p_value"]),
        "ibd_holm": f3(IBD["p_holm"]["I4_snt_link"]),
        "dis_nula": f3(DIS["D4_snt_link"]["null_mean"]), "dis_p": f"{DIS['D4_snt_link']['p_value']:.2f}",
        "ganancia_min": f3(min(v["difference"] for v in gains.values())),
        "ganancia_max": f3(max(v["difference"] for v in gains.values())), "ganancia_holm": f3(max(holm)),
        "ganancia_panc_p": f3(gains["PANC"]["p_value"]),
        **{f"ganancia_{k.lower()}": f3(v["difference"]) for k, v in gains.items()},
        "traslado_min": pct(moved[0]), "traslado_max": pct(moved[1]), "traslado_prost": pct(moved_p[0]),
        "banco_sanos_1": steps[0]["healthy_flagged_pct"]["mean"], "banco_sanos_4": steps[-1]["healthy_flagged_pct"]["mean"],
        "banco_enf_1": steps[0]["sick_detected_pct"]["mean"], "banco_enf_4": steps[-1]["sick_detected_pct"]["mean"],
        "local_sanos": local[-1]["healthy_flagged_pct"]["mean"], "local_enf": local[-1]["sick_detected_pct"]["mean"],
        "propia_enf": IBD["bank"]["rectum_colon"]["snt"]["own_reference"]["sick_detected_pct"]["mean"],
        "sin_degradadas": f3(PROST["without_degraded_samples"]["GSE183019"]["snt"]),
    }
    out |= {f"det_{k}": v for k, v in caught.items()}
    out |= {"firma_pulmon": signs["Lung_Adenocarcinoma"]["sensitivity_pct"],
            "firma_pulmon_otros": signs["Lung_Adenocarcinoma"]["positive_in_other_cancers_pct"],
            "firma_otros_min": others[0], "firma_otros_max": others[1],
            "firma_sanos": pct(SIGNATURES["pct_with_any_confirmed_signature_wilson95"]["NORMAL_HELDOUT"][0]),
            "tipo_acierto": kind["accuracy_pct"], "tipo_azar": kind["chance_pct"]}
    for (who, where), v in uniform.items():
        out[f"{who}_{where}_sanos"] = pct(v["healthy_flagged_pct"]["mean"])
        out[f"{who}_{where}_enf"] = pct(v["sick_detected_pct"]["mean"])
    for name, v in (("prost", PROST["S1_mean_auc"]), ("panc", DIS["P_pancreas"]["mean_auc"]), ("ibd", IBD["I1_mean_auc"]),
                    ("dis", DIS["D_diseases"]["mean_auc"])):
        out |= {f"{name}_snt": f3(v["snt"]["auc"]), f"{name}_ic": band(v["snt"]["ci95"])}
    out["dis_new"] = f3(DIS["D_diseases"]["mean_auc"]["new"]["auc"])
    for name, v in (("tcga", TCGA["coupling"]["snt"]["C2_loss_in_tumor"]), ("cptac", CPTAC["V6_snt_coupling"]["loss_in_tumor"]),
                    ("prost", PROST["snt_coupling"]["loss_in_tumor"])):
        out |= {f"perdida_{name}": f3(v["real"]).replace("-", "−"), f"perdida_{name}_nula": f3(v["null_mean"])}
    for study, (snt, new) in {"GSE183795": ("pairs_snt", "pairs_new")}.items():
        out |= {"medidos_panc_snt": DIS["n"]["pancreas"][study][snt], "medidos_panc_new": DIS["n"]["pancreas"][study][new]}
    out |= {"medidos_pulmon": DIS["n"]["diseases"]["pulmonary_fibrosis"]["pairs_snt"],
            "medidos_ileon": IBD["pairs_measured"]["GSE101794_ileum"]["new"]}

    # Mutación de TP53, actividad del hub y entrenamiento entre laboratorios
    def chance(v):
        return t("{:.3f}, de {:.3f} a {:.3f}", "{:.3f}, from {:.3f} to {:.3f}").format(
            v["random_mean"], v["random_min"], v["random_max"]).replace("-", "−")

    used = [v for v in MUT["n"].values() if v["used"]]
    m3 = sum(v["M3"] for v in MUT["pairs"].values())
    inside = {**ACT["descriptive"]["T1"]["cross_validated"], **ACT["descriptive"]["T2"]["cross_validated"]}
    out |= {
        "mut_tumores": f"{sum(v['wild_type'] + v['mutated'] for v in used):,}",
        "mut_canceres": MUT["M1"]["discovery"]["cancers"], "mut_canceres_conf": MUT["M1"]["confirmation"]["cancers"],
        "mut_d": f3(MUT["M1"]["discovery"]["D"]), "mut_azar": chance(MUT["M1"]["discovery"]),
        "mut_p": f"{MUT['M1']['discovery']['p']:.2f}",
        "mut_d_conf": f3(MUT["M1"]["confirmation"]["D"]), "mut_azar_conf": chance(MUT["M1"]["confirmation"]),
        "mut_p_conf": f"{MUT['M1']['confirmation']['p']:.2f}",
        "mut_mdm2_q": f"{MUT['pairs']['TP53→MDM2']['q_discovery']:.4f}",
        "mut_mdm2_p": f"{MUT['pairs']['TP53→MDM2']['p_confirmation']:.3f}",
        "mut_m3": m3, "mut_pares": len(MUT["pairs"]),
        "act_hubs": ACT["questions"]["T1"]["hubs"], "act_k1": f3(ACT["control"]["K1"]["activity"]["mean"]),
        "act_k1_rna": f3(ACT["control"]["K1"]["rna"]["mean"]),
        "act_pulmon": f3(ACT["questions"]["T1"]["auc_confirmation"]), "act_pulmon_ic": band(ACT["questions"]["T1"]["ci"]),
        "act_pulmon_revuelta": f3(ACT["questions"]["T1"]["rewired"]["mean"]),
        "act_pulmon_p": f3(ACT["questions"]["T1"]["rewired"]["p"]),
        "act_pulmon_gen": f3(ACT["questions"]["T1"]["A3"]["un gen (KRT5)"]["auc"]),
        "act_intestino_dentro": f3(ACT["questions"]["T2"]["auc_discovery"]),
        "act_intestino": f3(ACT["questions"]["T2"]["auc_confirmation"]), "act_intestino_ic": band(ACT["questions"]["T2"]["ci"]),
        "act_intestino_revuelta": f3(ACT["questions"]["T2"]["rewired"]["mean"]),
        "act_intestino_gen": f3(ACT["questions"]["T2"]["A3"]["un gen (S100A8)"]["auc"]),
        "act_dentro": band(low_high(inside.values())), "act_dentro_grupos": len(inside),
        "lab_m0": f3(LAB["part1"]["M0"]["auc"]), "lab_m1": f3(LAB["part1"][LAB["chosen"]]["auc"]),
        "lab_nuevos": f3(LAB["part2"]["auc"]), "lab_nuevos_ic": band(LAB["part2"]["ci"]),
        "lab_gen": f3(LAB["part2"]["C2_marker_only"]["auc"]),
        "lab_revueltas": f3(LAB["part2"]["C1_shuffled_labels"]["mean"]),
        "lab_personas": sum(LAB["n"][s]["A"] + LAB["n"][s]["B"] for s in NEW_LABS),
        "lab_rho": band(low_high(LAB["part2"]["C3_healthy_profiles"].values())),
    }
    return {k: str(v) for k, v in out.items()}


def blocks():
    data, counts = series(), totals()
    num = "{:,}".format
    quiet = sum(v.get("quiet", 0) for v in IBD["n"].values())
    total = sum(map(sum, counts.values())) + quiet
    rna, array = "RNA-seq", t("Microarreglo", "Microarray")
    info = (("TCGA", "TCGA", t("12 cánceres", "12 cancers"), "RNA-seq, GDC"),
            ("CPTAC", "CPTAC-3, REBC-THYR", t("9 cánceres", "9 cancers"), "RNA-seq, GDC"),
            ("PROST", "GSE201284, GSE183019, GSE237995", t("Cáncer de próstata", "Prostate cancer"), rna),
            ("PANC", "GSE183795, GSE15471, GSE16515", t("Cáncer de páncreas", "Pancreatic cancer"), array),
            ("IBD", "GSE193677, GSE109142, GSE117993, GSE111889, GSE165512, GSE101794, GSE137344",
             t("Colitis ulcerosa y enfermedad de Crohn", "Ulcerative colitis and Crohn's disease"), rna),
            ("DIS", "GSE54456, GSE121212, GSE150910, GSE141910, GSE89408",
             t("Piel, pulmón, corazón y articulación", "Skin, lung, heart and joint"), rna),
            ("CROSS", ", ".join(NEW_LABS),
             t("Crohn o colitis, prueba entre laboratorios", "Crohn's or colitis, cross-laboratory test"), rna))
    table1 = grid(t(["Fuente", "Enfermedad", "Técnica", "Enfermos", "Controles"],
                    ["Source", "Disease", "Technique", "Cases", "Controls"]),
                  [(src, what, tech, num(counts[k][0]), num(counts[k][1])) for k, src, what, tech in info],
                  t(f"**Tabla 1.** Muestras analizadas. Se suman {quiet} biopsias no inflamadas de GSE193677, "
                    f"usadas solo en un análisis secundario: {num(total)} en total. En cáncer, los controles son "
                    "tejido sin tumor.",
                    f"**Table 1.** Samples analysed. A further {quiet} non-inflamed biopsies from GSE193677 were used "
                    f"only in a secondary analysis, for a total of {num(total)}. In cancer, controls are non-tumour "
                    "tissue."), [5, 4, 3, 2, 2])
    names = list(data)
    rows = []
    for name, by, summary in (
            (t("TCGA, 12 cánceres", "TCGA, 12 cancers"), data[names[0]], (TCGA["P4_snt_link"]["real"], TCGA["P1_link"]["real"])),
            (t("CPTAC-3 y REBC-THYR, 9 cánceres", "CPTAC-3 and REBC-THYR, 9 cancers"), data[names[1]],
             (CPTAC["V1_mean_auc"]["snt"], CPTAC["V1_mean_auc"]["new"])),
            (t("Próstata, 3 estudios", "Prostate, 3 studies"), data[names[2]], PROST["S1_mean_auc"]),
            (t("Páncreas, 2 estudios*", "Pancreas, 2 studies*"),
             {k: v for k, v in data[names[3]].items() if k != "GSE16515"}, DIS["P_pancreas"]["mean_auc"]),
            (t("Intestino, 9 grupos", "Bowel, 9 groups"), data[names[4]], IBD["I1_mean_auc"]),
            (t("Otras enfermedades, 9 grupos", "Other diseases, 9 groups"), data[names[5]], DIS["D_diseases"]["mean_auc"])):
        row = [name]
        for k, m in enumerate(("snt", "new")):
            aucs = [v[k]["auc"] for v in by.values()]
            row += [f"{summary[k]:.3f}" if isinstance(summary, tuple) else ci(summary[m]), f"{min(aucs):.3f}", f"{max(aucs):.3f}"]
        rows.append(row)
    small = f"{PANCREAS['GSE16515']['snt']['auc']:.3f}", f"{PANCREAS['GSE16515']['new']['auc']:.3f}"
    table2 = grid(t(["Fuente", "SNT: media (IC 95 %)", "Mín.", "Máx.", "Elegidos: media (IC 95 %)", "Mín.", "Máx."],
                    ["Source", "SNT: mean (95% CI)", "Min.", "Max.", "Selected: mean (95% CI)", "Min.", "Max."]), rows,
                  t("**Tabla 2.** AUC por fuente: media entre grupos, mínimo y máximo. \\*GSE16515, con 16 controles, "
                    f"va aparte: {small[0]} y {small[1]}.",
                    "**Table 2.** AUC by source: mean across groups, minimum and maximum. \\*GSE16515, with 16 controls, "
                    f"is reported separately: {small[0]} and {small[1]}."), [5, 4, 2, 2, 4, 2, 2])
    rows = []
    for name, snt, new in links():
        rows.append([name] + [x for v in (snt, new) for x in
                              (f"{v['real']:.3f}", f"{v['null_mean']:.3f}", f"{v['p_value']:.3f}")])
    table4 = grid(t(["Fuente", "SNT real", "SNT revuelta", "p", "Elegidos real", "Elegidos revuelta", "p"],
                    ["Source", "SNT, real", "SNT, shuffled", "p", "Selected, real", "Selected, shuffled", "p"]), rows,
                  t("**Tabla 4.** AUC medio con las conexiones reales y con 1,000 redes revueltas. Valores p a una cola, "
                    "sin corregir.",
                    "**Table 4.** Mean AUC with the real connections and with 1,000 shuffled networks. One-sided, "
                    "uncorrected p values."), [4, 2, 2, 2, 2, 2, 2])
    detected, rows_s2 = groups()
    detection = grid(t(["Fuente", "SNT: media", "Mín.", "Máx.", "Elegidos: media", "Mín.", "Máx."],
                       ["Source", "SNT: mean", "Min.", "Max.", "Selected: mean", "Min.", "Max."]), detected,
                     t("**Tabla 3.** Porcentaje de enfermos detectados cuando el corte deja a lo más 5 % de los controles por "
                       "encima. El corte se fijó con esos mismos controles, así que las cifras son optimistas. En TCGA, los "
                       "datos son de los primeros 1,200 tumores y solo de la lista SNT; con la otra no se calculó. Páncreas "
                       "no incluye GSE16515.",
                       "**Table 3.** Percentage of cases detected when the cut-off leaves at most 5% of controls above it. "
                       "The cut-off was set on those same controls, so the figures are optimistic. For TCGA, data come from "
                       "the first 1,200 tumours and only from the SNT list; it was not computed for the other list. Pancreas "
                       "excludes GSE16515."), [5, 3, 2, 2, 3, 2, 2])
    s2 = grid(t(["Grupo", "Enfermos / controles", "AUC SNT (IC 95 %)", "AUC elegidos (IC 95 %)",
                 "Pares desviados, enfermos", "Pares desviados, controles", "Detectados"],
                ["Group", "Cases / controls", "AUC, SNT (95% CI)", "AUC, selected (95% CI)",
                 "Deviating pairs, cases", "Deviating pairs, controls", "Detected"]), rows_s2,
              t("**Tabla S2.** Resultados por grupo. Los pares desviados son de la lista SNT: mínimo / media / máximo. "
                "«Detectados» usa la lista SNT y el corte de la Tabla 3. En TCGA, los datos SNT son de los primeros 1,200 "
                "tumores y los de la lista elegida, de los otros 1,200, sin intervalo por tejido.",
                "**Table S2.** Results by group. Deviating pairs are from the SNT list: minimum / mean / maximum. "
                "“Detected” uses the SNT list and the cut-off of Table 3. For TCGA, SNT data come from the first 1,200 "
                "tumours and those of the selected list from the other 1,200, without intervals by tissue."),
              [5, 2, 4, 4, 3, 3, 2])
    snt_pairs = list(BASELINE_LOG2)
    new_pairs = [p.split("→") for p in TCGA["final_pairs_to_validate"]]
    if len(snt_pairs) != 50 or len(new_pairs) != 50:
        sys.exit(f"se esperaban 50 y 50 pares: {len(snt_pairs)} y {len(new_pairs)}")
    s1 = grid(t(["SNT", "SNT (sigue)", "Elegidos", "Elegidos (sigue)"], ["SNT", "SNT (cont.)", "Selected", "Selected (cont.)"]),
              [("→".join(snt_pairs[i]), "→".join(snt_pairs[i + 25]), "→".join(new_pairs[i]), "→".join(new_pairs[i + 25]))
               for i in range(25)],
              t("**Tabla S1.** Las dos listas de 50 pares (hub→satélite). La lista SNT usa los nombres del panel original: "
                "por ejemplo, MEK1 es MAP2K1, ERK1 es MAPK3 y PUMA es BBC3.",
                "**Table S1.** The two lists of 50 pairs (hub→satellite). The SNT list keeps the names of the original panel: "
                "for example, MEK1 is MAP2K1, ERK1 is MAPK3 and PUMA is BBC3."))
    v = values()
    table5 = grid(t(["Pregunta", "Respuesta", "En qué se basa"], ["Question", "Answer", "Basis"]), [
        (t("¿Separa tumor de tejido sin tumor?", "Does it separate tumour from non-tumour tissue?"),
         t("Sí, en la mayoría de los cánceres", "Yes, in most cancers"),
         t(f"AUC medio {v['tcga_snt']} en TCGA y {v['cptac_snt']} fuera",
           f"Mean AUC {v['tcga_snt']} in TCGA and {v['cptac_snt']} outside")),
        (t("¿Sirve en próstata y páncreas?", "Does it work in prostate and pancreas?"), t("Poco", "Poorly"),
         t(f"AUC medio {v['prost_snt']} y {v['panc_snt']} en GEO", f"Mean AUC {v['prost_snt']} and {v['panc_snt']} in GEO")),
        (t("¿Detecta enfermedades que no son cáncer?", "Does it detect non-cancer diseases?"),
         t("En parte: bien en piel, poco en las demás", "Partly: well in skin, poorly in the rest"),
         t(f"AUC medio {v['piel']} en piel, {v['resto_snt']} en pulmón, corazón y articulación, {v['ibd_snt']} en intestino",
           f"Mean AUC {v['piel']} in skin, {v['resto_snt']} in lung, heart and joint, {v['ibd_snt']} in bowel")),
        (t("¿Dice qué enfermedad es?", "Does it tell which disease it is?"),
         t("No con las firmas probadas", "Not with the signatures tested"),
         t(f"Cada firma salió en {v['firma_otros_min']} % a {v['firma_otros_max']} % de los otros cánceres (exploratorio)",
           f"Each signature appeared in {v['firma_otros_min']}% to {v['firma_otros_max']}% of the other cancers (exploratory)")),
        (t("¿Se debe a la conexión hub-satélite?", "Is it due to the hub–satellite connection?"),
         t("No se demostró", "Not shown"),
         t("Las redes revueltas rinden casi igual; la excepción no se repitió. Separar los tumores por mutación de "
           f"TP53 tampoco (p = {v['mut_p']})",
           "Shuffled networks perform almost equally; the exception was not replicated. Splitting tumours by TP53 "
           f"mutation did not help either (p = {v['mut_p']})")),
        (t("¿Distingue una enfermedad de otra?", "Does it separate one disease from another?"),
         t("Dentro de un estudio sí; al cambiar de laboratorio no", "Within one study yes; across laboratories no"),
         t(f"Midiendo al hub por sus satélites: AUC de {v['act_dentro']} en {v['act_dentro_grupos']} pares del mismo "
           f"tejido, y de {v['act_intestino_dentro']} a {v['act_intestino']} al cambiar de laboratorio (control previo "
           "no cumplido)",
           f"Measuring the hub through its satellites: AUC of {v['act_dentro']} in {v['act_dentro_grupos']} pairs from "
           f"the same tissue, and {v['act_intestino_dentro']} to {v['act_intestino']} across laboratories (prior "
           "control not met)")),
        (t("¿Sirve la referencia de otro laboratorio?", "Can another laboratory's reference be used?"),
         t("No; entrenar en varios a la vez ayuda en parte", "No; training on several at once helps in part"),
         t(f"Con la de TCGA se marcó de {v['traslado_min']} % a {v['traslado_max']} % del tejido sin tumor en CPTAC. "
           f"Con varios laboratorios, {v['lab_nuevos']} en dos estudios nuevos, sin alcanzar el criterio",
           f"With that of TCGA, {v['traslado_min']}% to {v['traslado_max']}% of non-tumour tissue in CPTAC was flagged. "
           f"With several laboratories, {v['lab_nuevos']} in two new studies, short of the criterion")),
        (t("¿Sirve para diagnosticar o detectar a tiempo?", "Is it useful for diagnosis or early detection?"),
         t("No se probó", "Not tested"), t("Estudio retrospectivo, con tejido ya clasificado",
                                           "Retrospective study, with tissue already classified"))],
        t("**Tabla 5.** Qué permiten decir los datos del puntaje con la lista SNT.",
          "**Table 5.** What the data allow us to say about the score with the SNT list."), [4, 4, 6])
    cancers = {"LUAD": ("Pulmón, adenocarcinoma", "Lung, adenocarcinoma"), "COAD": ("Colon", "Colon"),
               "GBM": ("Glioblastoma", "Glioblastoma"), "KIRC": ("Riñón, células claras", "Kidney, clear cell"),
               "SKCM": ("Melanoma", "Melanoma"), "PAAD": ("Páncreas", "Pancreas")}
    s3 = grid(t(["Firma", "Positiva en su cáncer", "Positiva en los otros cánceres"],
                ["Signature", "Positive in its own cancer", "Positive in the other cancers"]),
              [(t(*cancers[r["own"]]), percent(r["sensitivity_pct"]), percent(r["positive_in_other_cancers_pct"]))
               for r in SIGNATURES["specificity"].values()],
              t("**Tabla S3.** Firmas por enfermedad en 280 tumores de TCGA: 100 de mama y 30 de cada uno de estos seis "
                "cánceres. Análisis exploratorio, con referencia de mama para todos.",
                "**Table S3.** Disease signatures in 280 TCGA tumours: 100 breast and 30 of each of these six cancers. "
                "Exploratory analysis, with a breast reference for all."))
    return {"TABLA5": table5, "TABLAS3": s3, "TOTAL": num(total), "TABLA1": table1, "TABLA2": table2, "TABLA3": detection, "TABLA4": table4,
            "TABLAS1": s1, "TABLAS2": s2}


CSS = """<style>
@page { size: letter; margin: 22mm 20mm; }
body { font: 10.5pt/1.5 Georgia, 'Times New Roman', serif; color: #1f2937; max-width: 46em; margin: auto; }
h1.title { font-size: 19pt; line-height: 1.25; } h2 { font-size: 14pt; margin-top: 1.6em; } h3 { font-size: 11.5pt; }
.subtitle, .author, .date { margin: .2em 0; color: #4b5563; }
h2#material-suplementario, h2#supplementary-material { break-before: page; }
p:has(+ table) { break-after: avoid; } table { break-inside: avoid; }
h2#material-suplementario ~ table, h2#supplementary-material ~ table { break-inside: auto; }
table { border-collapse: collapse; width: 100%; font: 8.3pt/1.35 Arial, sans-serif; margin: .4em 0 1.4em; }
th, td { padding: .22em .3em; border-bottom: 1px solid #e5e7eb; overflow-wrap: break-word; } th { border-bottom: 1.5px solid #6b7280; }
tr { break-inside: avoid; } h2, h3 { break-after: avoid; }
figure { margin: 1em 0; break-inside: avoid; } img { width: 100%; }
figcaption { font-size: 9pt; color: #4b5563; }
</style>"""


def fill(text):
    """Sustituye cada {{clave}}. Una clave desconocida o una cifra que nadie usa detienen todo."""
    numbers, tables = values(), blocks()
    known = numbers | tables
    used = set(re.findall(r"\{\{(\w+)\}\}", text))
    if used - set(known) or set(known) - used:
        sys.exit(f"{LANG}: claves sin valor {sorted(used - set(known))}; valores sin usar {sorted(set(known) - used)}")
    return re.sub(r"\{\{(\w+)\}\}", lambda m: known[m[1]], text)


def check_citations(text):
    """Todas las referencias se citan, en orden de aparición."""
    body, refs = re.split(r"\n## (?:Referencias|References)\n", text)
    cited = []
    for group in re.findall(r"\[(\d[^\]]*)\]", body):
        for part in re.split(r"[,;]\s*", group):
            if m := re.fullmatch(r"(\d+)(?:–(\d+))?", part):
                cited += range(int(m[1]), int(m[2] or m[1]) + 1)
    listed = [int(n) for n in re.findall(r"^(\d+)\. ", refs, re.M)]
    if list(dict.fromkeys(cited)) != listed:
        sys.exit(f"{LANG}: citas {list(dict.fromkeys(cited))} y referencias {listed} no coinciden")


def build(lang):
    global LANG
    import pypandoc
    LANG = lang
    tail = t("", "_en")
    figure1(), figure2(), figure3()
    plt.close("all")
    text = fill((HERE / f"manuscrito{tail}.md").read_text())
    check_citations(text)
    source = OUT / f"paper{tail}.md"
    source.write_text(text)
    extra = [f"--resource-path={HERE}"]
    pypandoc.convert_file(source, "docx", outputfile=source.with_suffix(".docx"), extra_args=extra)
    html = source.with_suffix(".html")
    pypandoc.convert_file(source, "html", outputfile=html, extra_args=extra + [
        "--standalone", "--embed-resources", f"--include-in-header={OUT / 'estilo.html'}"])
    subprocess.run(["chromium", "--headless", "--no-sandbox", "--no-pdf-header-footer",
                    f"--print-to-pdf={source.with_suffix('.pdf')}", html.as_uri()], check=True, capture_output=True)


def main():
    OUT.mkdir(exist_ok=True)
    (OUT / "estilo.html").write_text(CSS)
    for lang in ("es", "en"):
        build(lang)
    print("listo:", *sorted(p.name for p in OUT.iterdir()))


if __name__ == "__main__":
    main()
