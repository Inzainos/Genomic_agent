"""Un TPM que no se puede leer es un dato que falta, no un cero medido (regla 8).

`load_cohort` de `analysis/snt_pipeline.py` lo convertía en 0.0 en silencio, y un gen
sin medir pasaba a contar como expresión nula en la media y la sd del baseline.
"""
import csv
import gzip
import importlib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _pipeline(tmp_path, monkeypatch):
    monkeypatch.setenv("TCGA_DATA_DIR", str(tmp_path / "tcga"))
    monkeypatch.setenv("SNT_OUT_DIR", str(tmp_path / "out"))
    monkeypatch.setenv("SNT_LOG_DIR", str(tmp_path / "logs"))
    monkeypatch.syspath_prepend(str(ROOT / "analysis"))
    sys.modules.pop("snt_pipeline", None)
    return importlib.import_module("snt_pipeline")


def _caso(directorio, nombre, filas):
    directorio.mkdir(parents=True, exist_ok=True)
    with gzip.open(directorio / f"{nombre}__x.csv.gz", "wt", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["gene_name", "tpm_unstranded"])
        w.writeheader()
        w.writerows({"gene_name": g, "tpm_unstranded": v} for g, v in filas)


def test_tpm_ilegible_o_ausente_no_se_cuenta_como_cero(tmp_path, monkeypatch):
    sp = _pipeline(tmp_path, monkeypatch)
    _caso(sp.COMP_DIR / "BRCA", "caso-1",
          [("MYC", "12.5"), ("TP53", ""), ("CDK4", "n/a"), ("E2F1", "0")])
    (paciente,) = sp.load_cohort("BRCA")
    assert paciente["genes"] == {"MYC": 12.5, "E2F1": 0.0}


def test_baseline_ignora_el_gen_que_falta(tmp_path, monkeypatch):
    sp = _pipeline(tmp_path, monkeypatch)
    for i, v in enumerate(["10", "20", "30", "40", "50", ""]):
        _caso(sp.COMP_DIR / "BRCA", f"caso-{i}", [("MYC", v)])
    base = sp.compute_baseline(sp.load_cohort("BRCA"))
    assert base["MYC"]["mean"] == 30.0
