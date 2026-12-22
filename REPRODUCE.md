# Reproducing the results

Every figure and number in the article comes from a script in `analysis/`. This file maps each
question to the script that answers it, in the order the scripts must run. Nothing here is a
summary of the results: those live in each study's `RESULTS.md`, and the criteria that decided
them were written in `PROTOCOL.md` **before** the scores were computed.

## Before anything

Two environments, because the article's toolchain needs a newer numpy than the analyses do.

```bash
# Analyses (Python 3.10)
python3.10 -m venv .venv-analysis
.venv-analysis/bin/pip install -r requirements-analysis.txt -r requirements-dev.txt \
    -r agent_core/requirements.txt -r mock_services/requirements.txt -r genomic_database/requirements.txt

# Article and the bands figure (Python 3.12, plus chromium on the PATH for the PDF)
python3.12 -m venv .venv-paper
.venv-paper/bin/pip install -r requirements-paper.txt
```

The three component files are not optional. Study 2 imports `agent_core/data_sanitizer.py`,
which needs `pandas`; without them `run_pan_cancer.py` stops on import, `tests/conftest.py`
stops on `pandas`, and the service tests on `fastapi` and `uvicorn`.

Run the test suite first. It needs no network and no credentials:

```bash
.venv-analysis/bin/python -m pytest tests -q -rs     # 235 passed, 0 skipped
```

**Data.** All of it is public and the scripts download it themselves, into `~/.cache/`:

| Cache | Source | Filled by |
|---|---|---|
| `snt_tcga_full/` | NIH GDC, open tier | `analysis/pan_cancer/download_cohorts.py` |
| `snt_geo/` | GEO | the first study that needs a series |
| `snt_networks/` | TRRUST v2 | `analysis/pair_discovery/run_pair_discovery.py` |
| `snt_cptac/` | NIH GDC (CPTAC-3) | `analysis/protein_link/prepare_cohorts.py` |

The downloads are the slow part; the analyses that follow are minutes, not hours. No file under
`~/.cache/` is part of this repository, and none of it is written back into it.

## The studies

Run each line from the repository root with `.venv-analysis/bin/python`. A `prepare_*` step
downloads and freezes a cohort and must finish before its `run_*` step. Studies are independent
of each other except where the table says otherwise.

| # | Question | Prepare | Run | Writes |
|---|---|---|---|---|
| 1 | Which 50 pairs does TCGA pick, and does the network matter? | — | `analysis/pair_discovery/run_pair_discovery.py` | `pair_discovery_summary.json`, `test_tumors.json` |
| 2 | Does the score separate tumour from non-tumour tissue in 12 cancers? | `analysis/pan_cancer/download_cohorts.py` | `analysis/pan_cancer/run_pan_cancer.py` | `pan_cancer_summary.json`, `cohorts.json`, `clinical.json` |
| 3 | Does it hold outside TCGA? | — | `analysis/external_validation/run_external_validation.py` | `external_validation_summary.json` |
| 4 | Prostate | — | `analysis/prostate_validation/run_prostate.py` | `prostate_summary.json` |
| 5 | Inflammatory bowel disease | — | `analysis/ibd_validation/run_ibd.py` | `ibd_summary.json` |
| 6 | Skin, lung, heart, joint, and pancreas | — | `analysis/disease_validation/run_diseases.py` | `disease_summary.json` |
| 7 | Do the pairs survive a peer review of the literature? | — | `analysis/pair_review/run_pair_review.py` | `pair_review_summary.json`, three `.csv` |
| 8 | Do the TP53 pairs work if tumours are split by mutation? | `analysis/tp53_status/prepare_status.py` | `analysis/tp53_status/run_tp53_status.py` | `tp53_status_summary.json`, `tp53_status.csv` |
| 9 | Does measuring the hub through its satellites separate diseases? | `analysis/hub_activity/prepare_network.py`, then `prepare_disease.py` | `analysis/hub_activity/run_hub_activity.py` | `hub_activity_summary.json`, `network.json`, `groups.json`, `.csv` |
| 10 | Does training on several laboratories fix the transfer? | `analysis/cross_lab/prepare_new.py` | `analysis/cross_lab/run_cross_lab.py` | `cross_lab_summary.json`, `groups.json`, `.csv` |

Study 10 is not independent: `run_cross_lab.py` imports `run_hub_activity` and reads
`hub_activity/network.json`, so study 9 must have run first.

### Checks added after seeing a result

These are marked *post hoc* in the article and are not part of any protocol:

| Script | What it checks |
|---|---|
| `analysis/ibd_validation/link_check.py` | Where the bowel advantage of the connection comes from (the VHL→HIF1A pair) |
| `analysis/external_validation/link_precision.py` | Whether the CPTAC advantage survives dropping pancreas |
| `analysis/prostate_validation/marker_check.py` | AMACR on its own, in the same prostate studies |

### Earlier work, not in the article's main results

| Script | What it produced |
|---|---|
| `analysis/validity_audit/run_validity_audit.py` | Whether the SNT signatures survive a peer review — `VALIDITY_AUDIT.md` |
| `analysis/validity_audit/run_engine_comparison.py` | Raw-ratio engine (v1) against the log2 engine (v2) |
| `analysis/baseline_derivation/derive_baseline_from_healthy.py` | The empirical baseline, replaced by the per-tissue references |
| `analysis/tissue_references/build_references.py` | `tissue_references.json`: 38 healthy references by tissue and laboratory |
| `analysis/real_patient_validation/run_real_validation.py`, `round2/run_round2_batch.py`, `scale_976/run_scale_validation.py` | The end-to-end runs on real TCGA tumours |
| `analysis/snt_pipeline.py` | The full pipeline over a TCGA corpus (`TCGA_DATA_DIR=... python analysis/snt_pipeline.py`) |
| `analysis/tcga_download_compress.py` | One-shot download of the 263 missing BRCA samples |
| `analysis/pan_cancer/plot_bands.py` | `bands.png`: deviating pairs per cancer, from `pan_cancer_summary.json`. Needs `.venv-paper` (matplotlib), not `.venv-analysis` |

`analysis/protein_link/prepare_cohorts.py` belongs to a second study that has **not** been run:
its protocol is frozen and it reads no values yet.

### Case identifiers

Every case in this repository is named `pseudo-<16 hex>`, never by its TCGA barcode.
The identifier is `sha256(SNT_PSEUDO_SALT + barcode)[:16]`, computed by `_pseudo_id()`
in `analysis/snt_pipeline.py` — the same function the pipeline applies to its own
output, so an identifier produced here and one produced by a fresh run match.

**This is not a privacy control and does not pretend to be one.** The data are the
GDC open tier: no patient data, no controlled access, nothing to protect. With the
default empty salt the mapping is reversible by anyone who hashes the public barcode
list. It exists so the repository names cases the one way it declares, everywhere.

Reproducibility does not depend on the barcode. Each record carries the GDC
`file_id` next to the case — `scale_976/tcga_case_file_ids.txt` and
`round2/tumor_round2_file_ids.txt` are `file_id<TAB>pseudo-id`, and
`real_validation_summary.json` carries `gdc_file_id`. The `file_id` is what
downloads the exact sample, and it is also how to recover the barcode, from the GDC
API, if traceability is ever needed.

## The article

```bash
cd paper && ../.venv-paper/bin/python build_paper.py
```

It writes `paper/salida/` in both languages: `.md`, `.docx`, `.html` and `.pdf`. Every figure in
the text comes from the `*_summary.json` files above, so the studies must have run first. The
build refuses to finish if a number in the manuscript has no value behind it, or if a reference
is cited out of order — those two checks are the reason no figure in the article is typed by hand.

```bash
.venv-analysis/bin/python -m pytest tests/test_paper.py -q    # both languages agree
```
