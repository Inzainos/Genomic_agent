#!/usr/bin/env python3
"""plot_bands.py — Bandas de pares desviados por cáncer, desde pan_cancer_summary.json."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
NAMES = {"BRCA": "Mama", "KIRC": "Riñón, células claras", "LUAD": "Pulmón, adenocarcinoma",
         "THCA": "Tiroides", "PRAD": "Próstata", "LUSC": "Pulmón, escamoso", "LIHC": "Hígado",
         "HNSC": "Cabeza y cuello", "COAD": "Colon", "STAD": "Estómago", "UCEC": "Endometrio",
         "KIRP": "Riñón, papilar"}
COLORS = {"tumor": "#c2410c", "healthy": "#2563eb"}


def main():
    d = json.loads((HERE / "pan_cancer_summary.json").read_text())
    h1, e4 = d["H1_H4_by_tissue"], d["E4_variation_between_patients"]
    order = sorted(h1, key=lambda p: h1[p]["auc"])
    fig, ax = plt.subplots(figsize=(10, 8))
    for y, p in enumerate(order):
        for kind, dy in (("tumor", .18), ("healthy", -.18)):
            b, c = e4[p][kind], COLORS[kind]
            ax.barh(y + dy, b["max"] - b["min"], left=b["min"], height=.28, color=c, alpha=.22)
            ax.barh(y + dy, b["q3"] - b["q1"], left=b["q1"], height=.28, color=c, alpha=.65)
            ax.plot([b["mean"]] * 2, [y + dy - .14, y + dy + .14], color="black", lw=2)
            ax.plot(b["median"], y + dy, "o", ms=5, mfc="white", mec="black")
        ax.text(40.5, y, f"{h1[p]['auc']:.3f}", va="center")
    ax.text(40.5, len(order) - .35, "AUC", weight="bold")
    ax.set_yticks(range(len(order)), [NAMES[p] for p in order])
    ax.set(xlim=(-.5, 44), ylim=(-.6, len(order)), xlabel="Pares hub-satélite desviados (de 50)",
           title="Cada cáncer contra su propio tejido sano")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.grid(axis="x", alpha=.25)
    ax.set_axisbelow(True)
    handles = [plt.Rectangle((0, 0), 1, 1, color=COLORS[k], alpha=a) for k in COLORS for a in (.65, .22)]
    handles += [plt.Line2D([], [], color="black", lw=2),
                plt.Line2D([], [], marker="o", ls="", mfc="white", mec="black")]
    fig.legend(handles, ["Tumor, mitad central", "Tumor, mín.–máx.", "Sano, mitad central",
                         "Sano, mín.–máx.", "Media", "Mediana"], ncol=3, loc="lower center", frameon=False)
    fig.tight_layout(rect=(0, .07, 1, 1))
    fig.savefig(HERE / "bands.png", dpi=160)


if __name__ == "__main__":
    main()
