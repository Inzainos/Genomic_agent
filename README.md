# 🧬 SNT Genomic Topologic Analyzer Agent

> **Hub-satellite expression ratios compared with healthy tissue — research use, not a diagnosis.**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Docker](https://img.shields.io/badge/Docker-Compose-2496ED?logo=docker)](docker-compose.yml)
[![Python](https://img.shields.io/badge/Python-3.10-3776AB?logo=python)](https://python.org)
[![LLM](https://img.shields.io/badge/LLM-MiniMax%20M3.1%20Flash%20via%20OpenCode-6B48FF)](https://opencode.ai)

---

## Scope and data provenance

Independent academic research, self-funded, by Elán Zainos Corona. What this project is, and is not:

| | |
|---|---|
| **Data** | Public, de-identified repositories only: [TCGA/GDC](https://portal.gdc.cancer.gov) open tier, [GEO](https://www.ncbi.nlm.nih.gov/geo/), [CPTAC](https://proteomic.datacommons.cancer.gov) — used under their own terms. No controlled-access tier, no private samples, no re-identification of any kind. |
| **Patients** | None. No clinical recruitment, no patient contact, no personal data. Sample identifiers are the public accession numbers published by each repository. |
| **Use** | Method research on expression ratios. **Not a diagnostic, not a medical device, not clinical advice.** No clinical deployment is claimed or intended. |
| **Method** | Each analysis fixes its protocol in `PROTOCOL.md` *before* computing, then reports `RESULTS.md` as measured. Deviations are recorded in the protocol itself. |
| **Negative results** | Published as such. Most findings here are negative or partial: the hub-satellite mechanism remains unproven, and that is stated throughout. |
| **Biology** | Analysis of human gene expression data already published by others. No wet lab, no organisms, no sequences designed or synthesized. |

Work is in Spanish and English; the analysis notes are in Spanish.

---

## The Paradigm Shift

Traditional genomic diagnostics detect **structural mutations** — a wrong nucleotide, a deleted exon. The SNT Analyzer instead asks: *who stopped controlling whom?*

The hypothesis: when a master regulator (hub) loses control of its downstream genes (satellites), that loss of control leaves a signal in their expression ratio. Counting deviating pairs does separate diseased from healthy tissue in many tissues, but it has **not** been shown that the hub-satellite link is what detects, nor that it detects before a mutation: see [Estado medido](#estado-medido-2026-12-15).

| Dimension | Traditional Genomics | SNT Topology |
|---|---|---|
| Unit of analysis | Individual mutations (SNPs, CNVs) | Hub-satellite regulatory relationships |
| Signal type | Structural ("wrong letter") | Behavioural ("wrong control pattern") |
| Complexity | O(genome) per variant | O(K) for triage, O(chromosome) for scan |
| Novel discovery | Constrained to known variants | Lists deviating pairs outside known signatures; not validated as biomarkers |
| RAM footprint | Scales with genome width | Constant per chromosome block |

---

## Architecture Overview

```
┌─────────────────────────────────────────────────────────────────┐
│                    snt_network (Docker Bridge)                  │
│                                                                 │
│  ┌──────────────┐    ┌────────────────────┐    ┌────────────┐  │
│  │  db_builder  │───▶│    agent_core      │───▶│  /data     │  │
│  │  (SQLite)    │    │  Streamlit :8501   │    │  (volume)  │  │
│  └──────────────┘    │  agent_logic.py    │    └────────────┘  │
│                      │  app.py            │                     │
│  ┌──────────────┐    └────────┬───────────┘                     │
│  │mock_services │◀───────────┘                                  │
│  │  FastAPI     │    Jira / Slack / Email mocks                 │
│  │  :8081       │                                               │
│  └──────────────┘                                               │
│  ┌──────────────┐    AI report: agent_core ──▶ opencode         │
│  │   opencode   │    (internal only, password protected)        │
│  │  :4096       │───▶ NVIDIA API (MiniMax M3.1 Flash)           │
│  └──────────────┘                                               │
└─────────────────────────────────────────────────────────────────┘
                              │
                    Real Telegram API ──▶ 📱 Oncologist
```

### Four Modules

**`/genomic_database`** — The SNT Storage Layer
- SQLite: healthy references, patient RNA-seq expression, clinical disease oracle
- **38 healthy references** (`tissue_references.json`, 2,606 controls, 16 tissues): one per tissue **and** laboratory, each with the mean and spread of the 50 SNT pairs and of the 50 data-selected pairs, its healthy cut-off and its published detection rates. Built by `analysis/tissue_references/`; aggregates only, no patient data
- Original breast network (`BASELINE_NETWORK`), now the list of SNT pairs and chromosomes: **51 hub-satellite pairs, 14 hubs across 11 chromosomes** (MYC, TP53, BRCA1, EGFR, PIK3CA, KRAS, BRAF, NRAS, PTEN, RB1, APC, SMAD4, CDKN2A, VHL); **50/51 derived from n=40 real TCGA-BRCA normal-adjacent samples**, only `NRAS→PI3K` remains synthetic
- Disease oracle (`DISEASE_SNT_SIGNATURES`): **25 active signatures spanning 9 disease entries** — 7 solid tumors (TNBC, Lung Adenocarcinoma, Colorectal Cancer, Melanoma BRAF V600E, GBM, Renal Cell Carcinoma, PDAC) and 2 hereditary syndromes (Li-Fraumeni, HBOC). The 19 "5-Event Wall" signatures are kept in the table but **retired** (`active = 0`, with `retired_reason`): they have no baseline pair and do not derive from what the wall observed
- Alternate oracle `hpa_db_builder.py` (HPA/UniProt) additionally models HUB_OVERACTIVATION

**`/mock_services`** — Hospital Integration Layer (FastAPI :8081)
- `/jira/create_ticket` — Simulates Jira issue creation with realistic latency
- `/slack/notify_team` — Simulates Slack channel notification
- `/email/notify_reporter` — Simulates email dispatch to oncology team

**`/agent_core`** — Intelligence + UI (Streamlit :8501)
- `agent_logic.py` — Two-Level SNT Math Engine + LLM Orchestration
- `app.py` — Multimodal Streamlit interface (text + CSV upload)

**`/opencode`** — AI Gateway (OpenCode :4096, internal network only)
- Writes the AI report with MiniMax M3.1 Flash through NVIDIA. `agent_core` only uses the stateless text route: no session, and every tool is denied
- The route is marked experimental by OpenCode, so the version is pinned (2.5.1, checked by sha256)
- **Privacy:** the patient ID, the clinical notes and the results are sent to NVIDIA. Do not enter data that identifies a person. The SNT analysis itself is local and does not need the AI
- OpenRouter remains as an alternative (empty `OPENCODE_URL`); there is no automatic switch between providers

---

## Healthy Reference and Main Result

Every analysis needs the **tissue** of the sample and the **laboratory** that measured it. There is
no default: healthy kidney compared with breast comes out altered, and so does healthy tissue
measured by another laboratory. If a laboratory is not listed, no reference here is valid for it and
it needs its own healthy controls.

The main result is the number of pairs with |Z| > 2.5, compared with the cut-off that leaves at most
5 % of that laboratory's healthy controls above. Both lists are shown side by side:

| Result | Means | Does not mean |
|---|---|---|
| Above the cut-off | More altered than 95 % of those healthy controls | Which disease it is |
| Below the cut-off | Not distinguishable from healthy with this method | Healthy: prostate and pancreas are mostly missed |
| Inconclusive | The sample lacks genes that could change the answer | — |

The threshold slider and `--z-threshold` only affect Levels 1 and 2; the cut-offs hold at 2.5.

---

## Two-Level Analysis Engine

### Level 1 — Clinical Triage (milliseconds)

Complexity: **O(K)** where K = number of known disease-gene pairs.

The engine loads only the disease oracle signatures and cross-references them against patient expression. Each hub-satellite pair is scored:

```
Z = (L_patient - μ_healthy) / σ_healthy
where L = log2((TPM(satellite) + 0.01) / (TPM(hub) + 0.01))
```

A signature is confirmed when |Z| > 2.5 **and** Z has the sign its anomaly type implies (LEAPFROG > 0, SATELLITE_CAPTURE < 0, HUB_COLLAPSE either). A pair that deviates against its signature is reported by Level 2 instead. A gene absent from the panel is missing, never zero; a measured zero is scored. Output: signatures ranked by measured |Z|, each labelled with its **evidence tier** (`CURATED_LITERATURE` = curated from literature without cohort calibration). No invented confidence percentages (SNT v2.7.1 honesty rule).

A confirmed signature is a dysregulated hub-satellite pair, **not a diagnosis**: see [Estado medido](#estado-medido-2026-12-15).

> **Empirical healthy reference.** `μ_healthy` / `σ_healthy` are **not** synthetic: they come
> from the real healthy controls of the chosen reference. The original breast baseline (n=40,
> `analysis/baseline_derivation/`) remains in the database but no longer scores samples;
> `NRAS→PI3K`, its only synthetic pair, is never scored.

### Level 2 — Deep Block Scanner (background)

Iterates chromosome by chromosome. For each block:
1. Load hub-satellite pairs for that chromosome
2. Compute Z-Scores for all pairs present in patient expression
3. Flag pairs with |Z| > 2.5 as **Orphan Anomalies** (not explained by a confirmed signature)
4. Release block from RAM
5. Move to next chromosome

Output: other deviating pairs. They are not validated biomarkers.

---

## Three Anomaly Types

| Type | What it describes | Z-Score Direction |
|---|---|---|
| **LEAPFROG** | The satellite is high relative to its hub | Z >> +2.5 |
| **SATELLITE_CAPTURE** | The satellite is low relative to its hub | Z << -2.5 |
| **HUB_COLLAPSE** | Signature where the hub is expected to lose control (hypothesis) | Either sign, \|Z\| > 2.5 |

---

## Real-Data Validation

The pipeline has been validated end-to-end against **genuine, open-access TCGA
patient data** (NIH GDC API, de-identified), evaluated against the empirical
healthy baseline — no synthetic patient data in the scoring path. These rounds used the original
breast baseline (n=40), before the per-tissue references:

| Round | Cohort | Result |
|---|---|---|
| 1 | `pseudo-b83d7c602ac9b7c5` (1 case) | 0 exceptions; 5 confirmed / 7 orphan (log2 engine) |
| 2 | 8 TCGA-BRCA tumors | 0 exceptions; means 4.25 confirmed / 13 orphan / 2.12 ACO-A hubs (log2 engine) |
| Scale | **976 TCGA-BRCA tumors** (full cohort) | **976/976, 0 exceptions**; 0–38 deviating pairs per tumor, median 19 (log2 engine) |

Scripts, per-patient counts (no raw TPM/PHI), provenance, and reports live in
`analysis/real_patient_validation/` (`round2/`, `scale_976/`). The 5-Event Wall is
an exploratory analysis of 2,746 TCGA samples (`analysis/TCGA_SNT_ANALYSIS.md`);
it does not score patients.

---

## Estado medido (2026-12-17)

Esto es lo medido con el motor log2 y el baseline original (n=40) en 976 tumores de mama y 73
muestras sanas no usadas en él:

| Medido | Resultado |
|---|---|
| Separación tumor de mama / mama sana (AUC, pares desviados) | 0.990 (IC 95 % 0.984–0.995) |
| Contra un solo gen, PLK1 | +0.016 (0.004–0.028) |
| Sanas con alguna firma confirmada | 21.9 % (38.4 % con el motor anterior) |

Lo que todavía **no** cumple el diseño:

| Pendiente | Medido |
|---|---|
| Las firmas no distinguen un cáncer de otro | la de pulmón sale en 88 % de los tumores de mama |
| El baseline original solo sirve para mama | 15/15 pulmones y 15/15 riñones sanos dan alguna firma. **Resuelto:** el motor usa una referencia por tejido y laboratorio |
| ¿Aporta la estructura hub-satélite más que pares al azar? | sin demostrar: [no en TCGA](analysis/pair_discovery/RESULTS.md) (p=0.51), [señal débil fuera](analysis/external_validation/RESULTS.md) (p=0.042), [no en próstata](analysis/prostate_validation/RESULTS.md) (p=0.50); los 50 SNT, [sí en intestino](analysis/ibd_validation/RESULTS.md) (p=0.009), [sin repetirse](analysis/disease_validation/RESULTS.md) en 9 grupos (p=0.58) |
| ¿Se arregla el salto entre laboratorios? | [Mejora parcial](analysis/cross_lab/RESULTS.md): aprendiendo en varios laboratorios, Crohn contra colitis pasa de 0.597 a 0.679 en dos estudios nunca usados, y supera al gen de inflamación (0.548). El intervalo toca 0.50: falta tamaño |
| ¿Medir al hub por sus satélites distingue enfermedades? | [No fuera del laboratorio](analysis/hub_activity/RESULTS.md): Crohn contra colitis pasa de 0.791 a 0.597 al cambiar de estudio; en pulmón da 0.985 pero un solo gen hace lo mismo. Dentro de un mismo estudio sí separa (0.670 a 0.988) |
| ¿Los pares de TP53 funcionan si se separan por mutación? | [No](analysis/tp53_status/RESULTS.md): la conexión baja con la mutación, pero casi igual que con genes al azar (p = 0.28 y 0.43). 6 de 9 satélites sí bajan |
| ¿Con qué pares seguir? | [3 cumplen las reglas](analysis/pair_review/RESULTS.md) (EGFR→ERK2, BRCA1→FANCD2, PPARGC1A→MFN2); ninguno supera por sí solo al azar al corregir. [Literatura](analysis/pair_review/LITERATURE.md): correlación publicada en 24 de los 50 SNT |
| Cáncer de próstata | punto débil confirmado: AUC 0.655 en 270 pacientes de GEO; un solo gen (AMACR) da de 0.816 a 0.916 |
| Enfermedad inflamatoria intestinal | [señal parcial](analysis/ibd_validation/RESULTS.md): AUC 0.700 en 9 grupos; un solo gen (S100A8) da 0.830 |
| Enfermedades de piel, pulmón, corazón y articulación | [señal parcial](analysis/disease_validation/RESULTS.md): AUC 0.772; piel 0.99, las demás 0.661 |
| Cáncer de páncreas | punto débil confirmado: AUC 0.604 en microarreglos |
| Banco de tejido sano de varios laboratorios | no basta, ni con datos reprocesados por igual: bajan las falsas alarmas y también la detección |
| Usarlo en otro laboratorio sin recalibrar | no sirve: los 50 SNT, los del motor, marcan de 6.2 % a 100 % de los sanos; los 50 elegidos con datos, de 2.7 % a 85 % |
| "2,746 pacientes" del corpus TCGA | son archivos de muestra: ≈2,364 pacientes, 218 muestras sanas incluidas |

Detección con el corte que deja a lo más 5 % de sanos por encima, por grupo de estudios (media,
mínimo y máximo entre referencias; los elegidos no se miden en TCGA porque se escogieron ahí):

| Grupo | Referencias y enfermedades | 50 SNT detectan | 50 elegidos detectan |
|---|---|---|---|
| Otros cánceres, TCGA | 11 | 76 % (4–99) | — |
| Próstata (TCGA y 3 estudios) | 4 | 15 % (10–19) | 22 % (7–41) |
| Otros cánceres, CPTAC y REBC | 8 | 74 % (23–99) | 91 % (48–100) |
| Páncreas (CPTAC) | 1 | 3 % (3–3) | 32 % (32–32) |
| Intestino inflamado | 9 | 19 % (0–88) | 29 % (0–84) |
| Piel (psoriasis y dermatitis) | 3 | 95 % (90–100) | 96 % (90–100) |
| Pulmón, corazón y articulación (no cáncer) | 6 | 11 % (2–26) | 13 % (7–29) |

Con cada cáncer contra su propio tejido sano, los pares desviados separan tumor de sano en
los 12 tejidos (AUC 0.747 a 0.999): [`RESULTS.md`](analysis/pan_cancer/RESULTS.md).

Fuera de TCGA se repite en 9 de 9 cánceres (AUC medio 0.923):
[`RESULTS.md`](analysis/external_validation/RESULTS.md). Próstata, que no estaba en esa
validación, sale mal: [`RESULTS.md`](analysis/prostate_validation/RESULTS.md).

Detalle y método en [`VALIDITY_AUDIT.md`](analysis/validity_audit/VALIDITY_AUDIT.md).

**No usar como diagnóstico clínico.**

---

## Follow-up of One Person

Upload each sample under the same patient ID with its day (UI: "Day of this sample"; CLI: `--day 0`,
`--day 90`). The report shows the deviating pairs of every day, always against the same reference. How
much that count varies between two samples of one healthy person has **not** been measured, so a change is
not proof of improvement, worsening or response to treatment.

## Tests

```bash
# Python 3.10
pip install -r agent_core/requirements.txt -r mock_services/requirements.txt -r genomic_database/requirements.txt -r requirements-dev.txt
python -m pytest tests -q -rs
```

Usan una BD temporal, sin red externa ni credenciales. Al 2026-12-22: 235 pasan, 0 saltadas.
GitHub Actions las corre en cada PR y en cada push a `main` ([`.github/workflows/tests.yml`](.github/workflows/tests.yml)).

## Reproducir los resultados

Los análisis y el artículo necesitan dos entornos aparte del de la aplicación, porque el
artículo pide un numpy más nuevo que los análisis:

```bash
python3.10 -m venv .venv-analysis && .venv-analysis/bin/pip install -r requirements-analysis.txt -r requirements-dev.txt \
    -r agent_core/requirements.txt -r mock_services/requirements.txt -r genomic_database/requirements.txt
python3.12 -m venv .venv-paper   && .venv-paper/bin/pip install -r requirements-paper.txt
```

Qué correr para cada resultado, en qué orden y qué escribe cada script:
[REPRODUCE.md](REPRODUCE.md). El artículo se arma con `cd paper && ../.venv-paper/bin/python
build_paper.py`, y se niega a terminar si alguna cifra del texto no sale de un resultado
guardado.

---

## Quick Start

```bash
# 1. Clone
git clone https://github.com/Inzainos/Genomic_agent.git genomic_agent
cd genomic_agent
# El historial completo se preservó desde The-shadow-Node-Theory con
# git subtree split el 2026-10-20.

# 2. Configure
cp .env.example .env
# Edit .env: NVIDIA_API_KEY and OPENCODE_SERVER_PASSWORD (openssl rand -hex 24)

# 3. Launch — everything runs in containers, zero host dependencies
docker compose --env-file .env up --build

# 4. Open
# Streamlit UI  →  http://localhost:8501
# Mock Services →  http://localhost:8081/docs
```

For the complete step-by-step guide including demo walkthrough and CSV format, see [QUICKGUIDE.md](QUICKGUIDE.md).

---

## Security — Guardrails

Every user input is validated before reaching the LLM:

- **Injection pattern blacklist** — context-aware prompt-injection patterns in English and Spanish; clinical phrases such as "gastric bypass" are accepted
- **Length cap** — inputs over 4,000 characters are rejected
- **Empty input guard** — blank submissions are blocked at the API layer
- **No raw passthrough** — user text is wrapped in a structured medical prompt, never inserted as system instructions

See [AGENTS_USE.md](AGENTS_USE.md) for the full security model.

---

## Observability

All services log to both stdout (Docker logs) and shared `/data/*.log` files:

```
2026-12-16 01:17:01 | INFO | [PANEL] SNT vs TCGA-BRCA: 19/50 pairs deviate, cut-off 8, 2 missing → above the healthy cut-off
2026-12-16 01:17:01 | INFO | [LEVEL-1] chr10 | Disease=Glioblastoma_GBM                    Hub=PTEN     Sat=MTOR       Z=+7.670 ✓ CONFIRMED
2026-12-16 01:18:41 | INFO | [LLM] Diagnosis received (3900 chars).
2026-12-16 01:18:45 | INFO | [PIPELINE] Analysis complete for PID-46b45fd1 in 103.67 seconds.
```

Live logs are also visible in the **📋 Logs** tab of the Streamlit UI.

---

## Repository Structure

```
snt-genomic-analyzer/
├── docker-compose.yml          # Master orchestrator
├── .env.example                # Environment variable template
├── LICENSE                     # MIT
├── README.md
├── AGENTS_USE.md               # Agent use cases & security deep-dive
├── SCALING.md                  # Production scaling strategy
├── QUICKGUIDE.md               # Judge-facing 5-minute demo guide
├── REPRODUCE.md                # Qué correr para reproducir cada resultado del artículo
├── CHANGELOG.md                # Cronológico inverso; todo medido corriendo
├── requirements-analysis.txt   # Entorno de analysis/ (Python 3.10)
├── requirements-paper.txt      # Entorno de paper/ y de la figura de bandas (Python 3.12)
├── requirements-dev.txt        # pytest
├── genomic_database/
│   ├── Dockerfile
│   ├── requirements.txt
│   ├── db_builder.py           # Schema + healthy references + SNT pairs + disease oracle (active)
│   ├── tissue_references.json  # 38 healthy references by tissue and laboratory (aggregates)
│   └── hpa_db_builder.py       # Alternate HPA/UniProt oracle (adds HUB_OVERACTIVATION)
├── mock_services/
│   ├── Dockerfile
│   ├── requirements.txt
│   └── mock_main.py            # FastAPI mock integrations
├── opencode/
│   ├── Dockerfile              # OpenCode 2.5.1, pinned by sha256
│   └── opencode.json           # Model and denied tools
├── agent_core/
│   ├── Dockerfile
│   ├── requirements.txt
│   ├── agent_logic.py          # SNT math engine + LLM + notifications
│   ├── app.py                  # Streamlit multimodal UI
│   ├── data_sanitizer.py       # ETL heuristic sanitizer for raw RNA-seq (gene IDs, duplicates, TPM ranges)
│   └── run_ingesta.py          # Batch ingestion & load-test automation
├── docs/audits/                # Documentos contra código: qué se revisó y qué se corrigió
├── tests/                      # Regresión: motor log2, CSV, LLM, ACO-A, UI, secretos en logs
├── paper/                      # Borrador del paper: texto, figuras y script que lo arma
├── requirements-dev.txt
└── analysis/
    ├── TCGA_SNT_ANALYSIS.md    # 5-Event-Wall corpus report (2,746 samples, ≈2,364 patients; BRCA/LUAD/GBM/COAD)
    ├── snt_pipeline.py         # TCGA batch Z-score pipeline
    ├── tcga_download_compress.py
    ├── results/                # Aggregated pipeline outputs (no raw PHI)
    ├── baseline_derivation/    # Empirical BASELINE_NETWORK from n=40 healthy TCGA samples
    ├── validity_audit/         # Falsos positivos, AUC, especificidad y comparación de motores
    ├── disease_validation/     # Piel, pulmón, corazón, articulación, páncreas y banco uniforme
    ├── external_validation/    # CPTAC-3 y REBC-THYR: 1,452 pacientes fuera de TCGA
    ├── ibd_validation/         # Enfermedad intestinal y banco de tejido sano de varios laboratorios
    ├── pair_discovery/         # ¿Importa la conexión hub-satélite? Red publicada contra red revuelta
    ├── cross_lab/              # Pasar de un laboratorio a otro: mejora parcial (0.679)
    ├── hub_activity/           # Medir al hub por sus satélites: no distingue fuera del laboratorio
    ├── tp53_status/            # Los 9 pares de TP53, con y sin mutación
    ├── pair_review/            # Literatura de los 100 pares y con cuáles seguir según nuestros casos
    ├── protein_link/           # Protocolo: proteína del hub contra ARN del satélite (CPTAC); sin correr
    ├── prostate_validation/    # Próstata en tres estudios de GEO: punto débil confirmado
    ├── tissue_references/      # Arma tissue_references.json con los controles sanos de los estudios
    ├── pan_cancer/             # Protocolo y estudio en 12 cánceres, cada uno contra su tejido sano
    └── real_patient_validation/ # Round 1 (pseudo-b83d7c602ac9b7c5) + round2/ (8 patients) + scale_976/ (976 patients)
```
