# 🧬 SNT Genomic Topologic Analyzer Agent

> **Functional genomic diagnosis through hub-satellite network topology — not sequence.**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Docker](https://img.shields.io/badge/Docker-Compose-2496ED?logo=docker)](docker-compose.yml)
[![Python](https://img.shields.io/badge/Python-3.10-3776AB?logo=python)](https://python.org)
[![LLM](https://img.shields.io/badge/LLM-Claude%203.5%20Sonnet-6B48FF)](https://openrouter.ai)

---

## The Paradigm Shift

Traditional genomic diagnostics detect **structural mutations** — a wrong nucleotide, a deleted exon. The SNT Analyzer instead asks: *who stopped controlling whom?*

When a master regulator (hub) loses control of its downstream genes (satellites), that loss of control **is** the disease signal — often before a mutation is even detectable. This is **Functional Topological Diagnosis**.

| Dimension | Traditional Genomics | SNT Topology |
|---|---|---|
| Unit of analysis | Individual mutations (SNPs, CNVs) | Hub-satellite regulatory relationships |
| Signal type | Structural ("wrong letter") | Behavioural ("wrong control pattern") |
| Complexity | O(genome) per variant | O(K) for triage, O(chromosome) for scan |
| Novel discovery | Constrained to known variants | Orphan anomaly detection for new biomarkers |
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
└─────────────────────────────────────────────────────────────────┘
                              │
                    Real Telegram API ──▶ 📱 Oncologist
```

### Three Modules

**`/genomic_database`** — The SNT Storage Layer
- SQLite with 3 tables: healthy tissue reference network, patient RNA-seq expression, clinical disease oracle
- Healthy reference network (`BASELINE_NETWORK`): **51 hub-satellite pairs, 14 hubs across 11 chromosomes** (MYC, TP53, BRCA1, EGFR, PIK3CA, KRAS, BRAF, NRAS, PTEN, RB1, APC, SMAD4, CDKN2A, VHL); **50/51 derived from n=40 real TCGA-BRCA normal-adjacent samples**, only `NRAS→PI3K` remains synthetic
- Disease oracle (`DISEASE_SNT_SIGNATURES`): **44 signature rows spanning 17 disease entries** — 7 solid tumors (TNBC, Lung Adenocarcinoma, Colorectal Cancer, Melanoma BRAF V600E, GBM, Renal Cell Carcinoma, PDAC), 2 hereditary syndromes (Li-Fraumeni, HBOC) and 8 empirical TCGA "5-Event Wall" signatures (BRCA ×2, LUAD ×2, GBM ×2, COAD ×2)
- Alternate oracle `hpa_db_builder.py` (HPA/UniProt) additionally models HUB_OVERACTIVATION

**`/mock_services`** — Hospital Integration Layer (FastAPI :8081)
- `/jira/create_ticket` — Simulates Jira issue creation with realistic latency
- `/slack/notify_team` — Simulates Slack channel notification
- `/email/notify_reporter` — Simulates email dispatch to oncology team

**`/agent_core`** — Intelligence + UI (Streamlit :8501)
- `agent_logic.py` — Two-Level SNT Math Engine + LLM Orchestration
- `app.py` — Multimodal Streamlit interface (text + CSV upload)

---

## Two-Level Analysis Engine

### Level 1 — Clinical Triage (milliseconds)

Complexity: **O(K)** where K = number of known disease-gene pairs.

The engine loads only the disease oracle signatures and cross-references them against patient expression. Each hub-satellite pair is scored:

```
Z = (R_patient - μ_healthy) / σ_healthy
where R = TPM(satellite) / TPM(hub)
```

Pairs with |Z| > 2.5 are confirmed. Output: ranked list of matching diseases by measured |Z|, each labelled with its **evidence tier** (`EMPIRICAL_5EVENT` = signature derived from the 2,746-patient TCGA 5-Event-Wall batch; `CURATED_LITERATURE` = curated from literature without cohort calibration). No invented confidence percentages (SNT v2.7.1 honesty rule).

> **Empirical healthy baseline.** `μ_healthy` / `σ_healthy` are **not** synthetic:
> the reference network (`db_builder.BASELINE_NETWORK`) is derived from **n=40
> real TCGA-BRCA normal-adjacent RNA-seq samples** (50/51 hub-satellite pairs;
> only the unresolvable `NRAS→PI3K` pair remains synthetic). Derivation script
> and provenance in `analysis/baseline_derivation/`.

### Level 2 — Deep Block Scanner (background)

Iterates chromosome by chromosome. For each block:
1. Load hub-satellite pairs for that chromosome from the baseline
2. Compute Z-Scores for all pairs present in patient expression
3. Flag pairs with |Z| > 2.5 as **Orphan Anomalies** (not in any known disease)
4. Release block from RAM
5. Move to next chromosome

Output: novel topological anomalies — potential new biomarkers or undescribed disease subtypes.

---

## Three Anomaly Types

| Type | Biological Meaning | Z-Score Direction |
|---|---|---|
| **LEAPFROG** | Satellite decouples upward — activates independent pathways | Z >> +2.5 |
| **SATELLITE_CAPTURE** | Free gene drawn into hub dependency abnormally | Z << -2.5 |
| **HUB_COLLAPSE** | Master regulator loses control of its entire regulon | Hub TPM collapse |

---

## Real-Data Validation

The pipeline has been validated end-to-end against **genuine, open-access TCGA
patient data** (NIH GDC API, de-identified), evaluated against the empirical
healthy baseline — no synthetic patient data in the scoring path:

| Round | Cohort | Result |
|---|---|---|
| 1 | `TCGA-BH-A18H` (1 case) | Level 1→2→ACO-A run clean; 10 confirmed / 14 orphan |
| 2 | 8 TCGA-BRCA tumors | 0 exceptions; means 5.5 confirmed / 13.75 orphan / 2.5 ACO-A hubs |
| Scale | **976 TCGA-BRCA tumors** (full cohort) | **976/976, 0 exceptions**; stable, discriminant distributions |

Scripts, per-patient counts (no raw TPM/PHI), provenance, and reports live in
`analysis/real_patient_validation/` (`round2/`, `scale_976/`). The disease
oracle's 5-Event-Wall signatures are themselves derived from a 2,746-patient
TCGA batch analysis (`analysis/TCGA_SNT_ANALYSIS.md`).

---

## Estado medido (2026-12-15)

El resto de este README describe el diseño objetivo. Esto es lo que la auditoría
midió ejecutando y que todavía **no** cumple ese diseño:

| Pendiente | Medido |
|---|---|
| Firmas `EMPIRICAL_5EVENT` sin par en el baseline | 19 de 44 nunca se evalúan |
| "Confirmada" solo mira \|Z\|, no la dirección esperada | 12 de 28 firmas direccionales con signo contrario (9 pacientes TCGA) |
| Especificidad del oráculo | 89 % de 976 tumores de mama dan positivo a GBM; 38 % de 73 muestras sanas no vistas dan positivo a alguna enfermedad |
| Z sobre razón cruda | no puede detectar caídas en 35 de 51 pares |
| "2,746 pacientes" del corpus TCGA | son archivos de muestra: 2,364 pacientes únicos, 218 muestras sanas incluidas |

Detalle, método y lo que **sí** se sostiene (AUC 0.986 tumor de mama vs mama sana) en
[`VALIDITY_AUDIT.md`](analysis/validity_audit/VALIDITY_AUDIT.md).

Desde la regla 8 (2026-10-26) los huérfanos de las rondas 1 y 2 son 13 y 12.75
(antes 14 y 13.75). La cohorte de 976 no se ha vuelto a correr.

**No usar como diagnóstico clínico.**

---

## Tests

```bash
# Python 3.10
pip install -r agent_core/requirements.txt -r mock_services/requirements.txt -r requirements-dev.txt
python -m pytest tests -q -rs
```

Usan una BD temporal, sin red externa ni credenciales.

---

## Quick Start

```bash
# 1. Clone (o copia local desde /home/deamon/genomic_agent)
# Remote GitHub pendiente de crear por el operador; el historial completo
# (45 commits) se preservó desde The-shadow-Node-Theory con git subtree split
# el 2026-10-20.
cd genomic_agent

# 2. Configure
cp .env.example .env
# Edit .env with your OPENROUTER_API_KEY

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
2025-01-15 10:23:41 | INFO     | SNT.AgentLogic | [LEVEL-1] ✓ CONFIRMED | chr8 | Breast_Cancer_Basal_TNBC | Hub=MYC     Sat=CDK4     Z=+4.821
2025-01-15 10:23:41 | WARNING  | SNT.AgentLogic | [LEVEL-2] ORPHAN ANOMALY | chr12 | KRAS→ERK1 | Z=+3.104 | Type=LEAPFROG
2025-01-15 10:23:42 | INFO     | SNT.AgentLogic | [LLM] Diagnosis received (1842 chars).
2025-01-15 10:23:42 | INFO     | SNT.AgentLogic | [JIRA] ✅ Ticket created | Key=GENOMICS-4821
2025-01-15 10:23:42 | INFO     | SNT.AgentLogic | [TELEGRAM] Message sent successfully.
```

Live logs are also visible in the **System Logs** tab of the Streamlit UI.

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
├── genomic_database/
│   ├── Dockerfile
│   ├── requirements.txt
│   ├── db_builder.py           # Schema + empirical baseline (n=40 TCGA) + disease oracle (active)
│   └── hpa_db_builder.py       # Alternate HPA/UniProt oracle (adds HUB_OVERACTIVATION)
├── mock_services/
│   ├── Dockerfile
│   ├── requirements.txt
│   └── mock_main.py            # FastAPI mock integrations
├── agent_core/
│   ├── Dockerfile
│   ├── requirements.txt
│   ├── agent_logic.py          # SNT math engine + LLM + notifications
│   ├── app.py                  # Streamlit multimodal UI
│   ├── data_sanitizer.py       # ETL heuristic sanitizer for raw RNA-seq (gene IDs, duplicates, TPM ranges)
│   └── run_ingesta.py          # Batch ingestion & load-test automation
├── tests/                      # Regresión: CSV, LLM, ACO-A, tier, secretos en logs
├── requirements-dev.txt
└── analysis/
    ├── TCGA_SNT_ANALYSIS.md    # 5-Event-Wall corpus report (2,746 patients; BRCA/LUAD/GBM/COAD)
    ├── snt_pipeline.py         # TCGA batch Z-score pipeline
    ├── tcga_download_compress.py
    ├── results/                # Aggregated pipeline outputs (no raw PHI)
    ├── baseline_derivation/    # Empirical BASELINE_NETWORK from n=40 healthy TCGA samples
    └── real_patient_validation/ # Round 1 (TCGA-BH-A18H) + round2/ (8 patients) + scale_976/ (976 patients)
```
