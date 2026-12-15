#!/usr/bin/env python3
"""
build_paper.py — Figuras, tablas y documento final desde los resultados guardados
=================================================================================
    python build_paper.py   # necesita matplotlib, pypandoc y Chromium
Las tablas y figuras salen de analysis/*/*.json; el texto, de manuscrito.md.
"""
import json
import logging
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


def read(path):
    return json.loads((A / path).read_text())


TCGA, PAN = read("pair_discovery/pair_discovery_summary.json"), read("pan_cancer/pan_cancer_summary.json")
CPTAC, PROST = read("external_validation/external_validation_summary.json"), read("prostate_validation/prostate_summary.json")
IBD, DIS = read("ibd_validation/ibd_summary.json"), read("disease_validation/disease_summary.json")

NAMES = {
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


def pick(by):
    return {NAMES.get(c, c): (v["snt"], v["new"]) for c, v in by.items()}


PANCREAS = {**DIS["P_pancreas"]["by_group"], **DIS["P_small_study"]["by_group"]}
SERIES = {
    "TCGA": {NAMES[p]: ({"auc": v["snt"]}, {"auc": v["selected"]}) for p, v in TCGA["auc_by_tissue"].items()},
    "CPTAC-3 y REBC-THYR": pick(CPTAC["V1_by_tissue"]), "Próstata, GEO": pick(PROST["S1_by_study"]),
    "Páncreas, GEO": pick(PANCREAS), "Enfermedad inflamatoria intestinal": pick(IBD["I1_by_study"]),
    "Otras enfermedades": pick(DIS["D_diseases"]["by_group"])}


def figure1():
    left, right = list(SERIES)[:3], list(SERIES)[3:]
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 7.4))
    for ax, names in zip(axes, (left, right)):
        y, ticks, labels = 0, [], []
        for name in names:
            ax.text(.385, y, name, weight="bold", va="center", zorder=4,
                    bbox={"fc": "white", "ec": "none", "pad": 1.5})
            y += 1
            for label, (snt, new) in sorted(SERIES[name].items(), key=lambda x: -x[1][0]["auc"]):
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
    fig.legend(marks, ["50 pares SNT", "50 pares elegidos con datos"], ncol=2, loc="lower center", frameon=False)
    fig.tight_layout(rect=(0, .045, 1, 1), w_pad=2)
    fig.savefig(HERE / "figura1.png", dpi=220)


LINKS = (("TCGA", TCGA["P4_snt_link"], TCGA["P1_link"]), ("CPTAC-3 y REBC-THYR", CPTAC["V4_snt_link"], CPTAC["V3_link"]),
         ("Próstata", PROST["S4_snt_link"], PROST["S3_link"]), ("Intestino", IBD["I4_snt_link"], IBD["I3_link"]),
         ("Otras enfermedades", DIS["D4_snt_link"], DIS["D3_link"]))


def figure2():
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 2.7), sharex=True, sharey=True)
    for ax, k, title, color in ((axes[0], 1, "50 pares SNT", SNT), (axes[1], 2, "50 pares elegidos con datos", NEW)):
        for y, row in enumerate(LINKS):
            v = row[k]
            gain = v["real"] - v["null_mean"]
            ax.barh(y, v["null_p95"] - v["null_mean"], height=.36, color="#d1d5db")
            ax.plot(gain, y, "o", ms=8, color=color, mec="white", mew=1)
            ax.text(.047, y, f"p = {v['p_value']:.3f}" if v["p_value"] < .05 else f"p = {v['p_value']:.2f}",
                    va="center", color=INK)
        ax.axvline(0, color=MUTED, lw=1)
        ax.set_title(title, loc="left", weight="bold", fontsize=9)
        ax.set_yticks(range(len(LINKS)), [r[0] for r in LINKS])
        ax.set(xlim=(-.025, .062), ylim=(4.6, -.6), xlabel="Ventaja en AUC sobre las conexiones revueltas")
        ax.set_xticks([-.02, 0, .02, .04])
    fig.tight_layout(w_pad=2)
    fig.savefig(HERE / "figura2.png", dpi=220)


def figure3():
    bank = IBD["bank"]["rectum_colon"]["snt"]
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 2.9), sharey=True)
    for ax, key, title in ((axes[0], "B1", "Banco sin ajuste"), (axes[1], "B2", "Con 10 controles locales")):
        steps = bank[key]["by_number_of_labs"]
        k = [int(x) for x in steps]
        for field, label, color, mark, line in (("sick_detected_pct", "Enfermos detectados", INK, "D", "-"),
                                          ("healthy_flagged_pct", "Controles marcados por error", "#9ca3af", "o", "--")):
            ax.plot(k, [s[field]["mean"] for s in steps.values()], marker=mark, ms=7, lw=2, ls=line, color=color,
                    mec="white", label=label)
        ax.set_title(title, loc="left", weight="bold", fontsize=9)
        ax.set(xticks=k, ylim=(0, 85), xlabel="Laboratorios en el banco")
        ax.grid(axis="y", color="#eef0f3")
        ax.set_axisbelow(True)
    axes[0].set_ylabel("% de muestras (media)")
    fig.legend(*axes[0].get_legend_handles_labels(), ncol=2, loc="lower center", frameon=False)
    fig.tight_layout(rect=(0, .09, 1, 1), w_pad=2)
    fig.savefig(HERE / "figura3.png", dpi=220)


def grid(head, rows, caption, widths=None):
    widths = widths or [3] + [2] * (len(head) - 1)
    rule = ["-" * 6 * widths[0]] + [":" + "-" * 6 * w + ":" for w in widths[1:]]
    lines = ["| " + " | ".join(head) + " |", "|" + "|".join(rule) + "|"]
    return "\n".join([caption, ""] + lines + ["| " + " | ".join(map(str, r)) + " |" for r in rows])


def ci(v):
    return f"{v['auc']:.3f} ({v['ci95'][0]:.3f}–{v['ci95'][1]:.3f})"


def totals():
    """Muestras distintas por fuente. En GSE121212, GSE150910, GSE141910 y GSE89408 se comparten controles."""
    n = DIS["n"]["diseases"]
    shared = ("atopic_dermatitis", "hypersensitivity_pneumonitis", "hypertrophic_cardiomyopathy", "osteoarthritis")
    return {"TCGA": (2 * 1200, 644),
            "CPTAC": tuple(sum(v[k] for v in CPTAC["n"].values()) for k in ("test", "healthy")),
            "PROST": tuple(sum(v[k] for v in PROST["n"].values()) for k in ("test", "healthy")),
            "IBD": tuple(sum(v[k] for v in IBD["n"].values()) for k in ("test", "healthy")),
            "DIS": (sum(v["test"] for v in n.values()), sum(v["healthy"] for c, v in n.items() if c not in shared)),
            "PANC": tuple(sum(v[k] for v in DIS["n"]["pancreas"].values()) for k in ("test", "healthy"))}


def groups():
    """Detección por fuente (Tabla 3) y resultados por grupo (Tabla S2)."""
    def spread(v):
        return f"{v['min']:.0f} / {v['mean']:.1f} / {v['max']:.0f}"

    def line(label, n, snt, new, counts):
        return [label, f"{n[0]} / {n[1]}", ci(snt), new, spread(counts["tumor"]), spread(counts["healthy"]),
                f"{counts['tumor_detected_pct']:.0f} %"]

    detected, rows = [], []
    def summarize(name, *lists):
        row = [name]
        for v in lists:
            row += [f"{sum(v) / len(v):.0f} %", f"{min(v):.0f} %", f"{max(v):.0f} %"] if v else ["—"] * 3
        detected.append(row)

    between = PAN["E4_variation_between_patients"]
    for p, v in PAN["H1_H4_by_tissue"].items():
        n = PAN["n"][p]
        rows.append(line(f"{NAMES[p]}, TCGA", (n["tumor"], n["normal"]), v,
                         f"{TCGA['auc_by_tissue'][p]['selected']:.3f}", between[p]))
    summarize("TCGA", [between[p]["tumor_detected_pct"] for p in PAN["H1_H4_by_tissue"]], [])
    for name, by, n, suffix in (
            ("CPTAC-3 y REBC-THYR", CPTAC["V1_by_tissue"], CPTAC["n"], ", CPTAC/REBC"),
            ("Próstata", PROST["S1_by_study"], PROST["n"], ", próstata"),
            ("Páncreas", PANCREAS, DIS["n"]["pancreas"], ", páncreas"),
            ("Intestino", IBD["I1_by_study"], IBD["n"], ""),
            ("Otras enfermedades", DIS["D_diseases"]["by_group"], DIS["n"]["diseases"], "")):
        for c, v in by.items():
            rows.append(line(NAMES.get(c, c) + suffix, (n[c]["test"], n[c]["healthy"]), v["snt"], ci(v["new"]), v["snt"]))
        summarize(name, *([v[m]["tumor_detected_pct"] for c, v in by.items() if c != "GSE16515"] for m in ("snt", "new")))
    return detected, rows


def blocks():
    t = totals()
    num = "{:,}".format
    quiet = sum(v.get("quiet", 0) for v in IBD["n"].values())
    total = sum(map(sum, t.values())) + quiet
    info = (("TCGA", "TCGA", "12 cánceres", "RNA-seq, GDC"),
            ("CPTAC", "CPTAC-3, REBC-THYR", "9 cánceres", "RNA-seq, GDC"),
            ("PROST", "GSE201284, GSE183019, GSE237995", "Cáncer de próstata", "RNA-seq"),
            ("PANC", "GSE183795, GSE15471, GSE16515", "Cáncer de páncreas", "Microarreglo"),
            ("IBD", "GSE193677, GSE109142, GSE117993, GSE111889, GSE165512, GSE101794, GSE137344",
             "Colitis ulcerosa y enfermedad de Crohn", "RNA-seq"),
            ("DIS", "GSE54456, GSE121212, GSE150910, GSE141910, GSE89408",
             "Piel, pulmón, corazón y articulación", "RNA-seq"))
    table1 = grid(["Fuente", "Enfermedad", "Técnica", "Enfermos", "Controles"],
                  [(src, what, tech, num(t[k][0]), num(t[k][1])) for k, src, what, tech in info],
                  f"**Tabla 1.** Muestras analizadas. Se suman {quiet} biopsias no inflamadas de GSE193677, "
                  f"usadas solo en un análisis secundario: {num(total)} en total. En cáncer, los controles son "
                  "tejido sin tumor.", [5, 4, 3, 2, 2])
    rows = []
    for name, by, summary in (
            ("TCGA, 12 cánceres", SERIES["TCGA"], (TCGA["P4_snt_link"]["real"], TCGA["P1_link"]["real"])),
            ("CPTAC-3 y REBC-THYR, 9 cánceres", SERIES["CPTAC-3 y REBC-THYR"],
             (CPTAC["V1_mean_auc"]["snt"], CPTAC["V1_mean_auc"]["new"])),
            ("Próstata, 3 estudios", SERIES["Próstata, GEO"], PROST["S1_mean_auc"]),
            ("Páncreas, 2 estudios*", {k: v for k, v in SERIES["Páncreas, GEO"].items() if k != "GSE16515"},
             DIS["P_pancreas"]["mean_auc"]),
            ("Intestino, 9 grupos", SERIES["Enfermedad inflamatoria intestinal"], IBD["I1_mean_auc"]),
            ("Otras enfermedades, 9 grupos", SERIES["Otras enfermedades"], DIS["D_diseases"]["mean_auc"])):
        row = [name]
        for k, m in enumerate(("snt", "new")):
            values = [v[k]["auc"] for v in by.values()]
            row += [f"{summary[k]:.3f}" if isinstance(summary, tuple) else ci(summary[m]), f"{min(values):.3f}", f"{max(values):.3f}"]
        rows.append(row)
    table2 = grid(["Fuente", "SNT: media (IC 95 %)", "Mín.", "Máx.", "Elegidos: media (IC 95 %)", "Mín.", "Máx."], rows,
                  "**Tabla 2.** AUC por fuente: media entre grupos, mínimo y máximo. \\*GSE16515, con 16 controles, "
                  f"va aparte: {PANCREAS['GSE16515']['snt']['auc']:.3f} y {PANCREAS['GSE16515']['new']['auc']:.3f}.", [5, 4, 2, 2, 4, 2, 2])
    rows = []
    for name, snt, new in LINKS:
        rows.append([name] + [x for v in (snt, new) for x in
                              (f"{v['real']:.3f}", f"{v['null_mean']:.3f}", f"{v['p_value']:.3f}")])
    links = grid(["Fuente", "SNT real", "SNT revuelta", "p", "Elegidos real", "Elegidos revuelta", "p"], rows,
                  "**Tabla 4.** AUC medio con las conexiones reales y con 1,000 redes revueltas. Valores p a una cola, "
                  "sin corregir.", [4, 2, 2, 2, 2, 2, 2])
    detected, rows_s2 = groups()
    detection = grid(["Fuente", "SNT: media", "Mín.", "Máx.", "Elegidos: media", "Mín.", "Máx."], detected,
                  "**Tabla 3.** Porcentaje de enfermos detectados cuando el corte deja a lo más 5 % de los controles por "
                  "encima. En TCGA, los datos son de los primeros 1,200 tumores y solo de la lista SNT; con la otra no se "
                  "calculó. Páncreas no incluye GSE16515.", [5, 3, 2, 2, 3, 2, 2])
    s2 = grid(["Grupo", "Enfermos / controles", "AUC SNT (IC 95 %)", "AUC elegidos (IC 95 %)",
               "Pares desviados, enfermos", "Pares desviados, controles", "Detectados"], rows_s2,
              "**Tabla S2.** Resultados por grupo. Los pares desviados son de la lista SNT: mínimo / media / máximo. "
              "«Detectados» usa la lista SNT y el corte de la Tabla 3. En TCGA, los datos SNT son de los primeros 1,200 "
              "tumores y los de la lista elegida, de los otros 1,200, sin intervalo por tejido.", [5, 2, 4, 4, 3, 3, 2])
    snt_pairs = list(BASELINE_LOG2)
    new_pairs = [p.split("→") for p in TCGA["final_pairs_to_validate"]]
    if len(snt_pairs) != 50 or len(new_pairs) != 50:
        sys.exit(f"se esperaban 50 y 50 pares: {len(snt_pairs)} y {len(new_pairs)}")
    s1 = grid(["SNT", "SNT (sigue)", "Elegidos", "Elegidos (sigue)"],
              [("→".join(snt_pairs[i]), "→".join(snt_pairs[i + 25]), "→".join(new_pairs[i]), "→".join(new_pairs[i + 25]))
               for i in range(25)],
              "**Tabla S1.** Las dos listas de 50 pares (hub→satélite). La lista SNT usa los nombres del panel original: "
              "por ejemplo, MEK1 es MAP2K1, ERK1 es MAPK3 y PUMA es BBC3.")
    return {"TOTAL": num(total), "TABLA1": table1, "TABLA2": table2, "TABLA3": detection, "TABLA4": links, "TABLAS1": s1, "TABLAS2": s2}


CSS = """<style>
@page { size: letter; margin: 22mm 20mm; }
body { font: 10.5pt/1.5 Georgia, 'Times New Roman', serif; color: #1f2937; max-width: 46em; margin: auto; }
h1.title { font-size: 19pt; line-height: 1.25; } h2 { font-size: 14pt; margin-top: 1.6em; } h3 { font-size: 11.5pt; }
.subtitle, .author, .date { margin: .2em 0; color: #4b5563; }
h2#material-suplementario { break-before: page; }
table { border-collapse: collapse; width: 100%; font: 8.3pt/1.35 Arial, sans-serif; margin: .4em 0 1.4em; }
th, td { padding: .22em .3em; border-bottom: 1px solid #e5e7eb; overflow-wrap: break-word; } th { border-bottom: 1.5px solid #6b7280; }
tr { break-inside: avoid; } h2, h3 { break-after: avoid; }
figure { margin: 1em 0; break-inside: avoid; } img { width: 100%; }
figcaption { font-size: 9pt; color: #4b5563; }
</style>"""


def main():
    import pypandoc
    OUT.mkdir(exist_ok=True)
    figure1(), figure2(), figure3()
    text = (HERE / "manuscrito.md").read_text()
    for key, value in blocks().items():
        text = text.replace("{{" + key + "}}", value)
    if "{{" in text:
        sys.exit("quedó un bloque sin llenar")
    (OUT / "paper.md").write_text(text)
    (OUT / "estilo.html").write_text(CSS)
    extra = [f"--resource-path={HERE}"]
    pypandoc.convert_file(OUT / "paper.md", "docx", outputfile=OUT / "paper.docx", extra_args=extra)
    html = OUT / "paper.html"
    pypandoc.convert_file(OUT / "paper.md", "html", outputfile=html, extra_args=extra + [
        "--standalone", "--embed-resources", f"--include-in-header={OUT / 'estilo.html'}"])
    subprocess.run(["chromium", "--headless", "--no-sandbox", "--no-pdf-header-footer",
                    f"--print-to-pdf={OUT / 'paper.pdf'}", html.as_uri()], check=True, capture_output=True)
    print("listo:", *sorted(p.name for p in OUT.iterdir()))


if __name__ == "__main__":
    main()
