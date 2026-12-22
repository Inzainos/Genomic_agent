# SCALING.md — SNT Genomic Analyzer: From 10 Patients to 10,000

## Current Architecture Limits

The current stack is a research demonstration for one institution, not for clinical use. At this scale:

- SQLite handles concurrent reads well, but writes wait for each other; the limit has not been measured here
- The Streamlit server handles one analysis thread at a time per worker process
- Mock services have no persistence — all notification history is in-memory logs
- The LLM call is synchronous and blocks the request thread

This document describes the evolution path from the current Docker Compose deployment to a production-grade hospital informatics platform.

---

## Phase 1 — Multi-Patient Concurrency (10 → 100 patients/day)

**Problem**: SQLite serialises writes. Each upload is one transaction, so data is not corrupted, but simultaneous uploads wait.

**Solution**: Replace SQLite with PostgreSQL.

```yaml
# docker-compose.production.yml addition
  postgres:
    image: postgres:16
    environment:
      POSTGRES_DB: snt_genomic
      POSTGRES_USER: snt_agent
      POSTGRES_PASSWORD: ${POSTGRES_PASSWORD}
    volumes:
      - pg_data:/var/lib/postgresql/data
```

The schema and queries use SQLite syntax (triggers, `INSERT OR IGNORE`, `?` parameters): they have to be
ported and tested against PostgreSQL. Not done yet.

**Problem**: Streamlit blocks on the LLM call (22–192 s per report, measured).

**Solution**: Introduce a task queue. Replace the synchronous `run_full_analysis()` call with a Celery task dispatched to a Redis broker.

```
User submits → FastAPI endpoint → Celery.delay(run_full_analysis) → Returns task_id
                                                   ↓
                                          Worker picks up task
                                                   ↓
                                     SSE stream result back to UI
```

---

## Phase 2 — High-Throughput Research (100 → 10,000 patients/day)

**Problem**: Level 2 Block Scanner is sequential per patient. At 10,000 patients × 11 chromosomes = 110,000 scan jobs/day. The whole scan takes milliseconds per patient, so measure before distributing it.

**Solution**: Replace the for-loop with a distributed chromosome job queue.

```
Kafka Topic: snt.chromosome_scan_jobs
  → Partition by chromosome (chr1...chr22, chrX, chrY)
  → Consumer group: snt-level2-workers (autoscale 1–20 pods)
  → Results sink to: snt.orphan_anomalies (Kafka) → PostgreSQL
```

Each Kafka partition maps to one chromosome. The 22 autosomes + sex chromosomes = 24 natural partitions. Each worker only ever loads one chromosome's baseline data at a time — the RAM-safety property of the block scanner is preserved.

**Problem**: 10,000 × LLM calls/day = significant cost and latency.

**Solution (implemented)**: two modes of the same model, chosen in `agent_logic.py::_write_report()`.

| Mode | Condition | Time measured |
|---|---|---|
| Fast (no reasoning) | No orphan anomalies and no follow-up | 22–33 s |
| Full (with reasoning) | Everything else | 100–192 s |

Every report is checked: no characters of another script, and no decimal figure that is missing from the
results. A fast report that fails is written again in full mode; a full one is shown with a note. The
check does not verify the meaning of the text. With OpenRouter there is a single mode.

---

## Phase 3 — National / Multi-Institutional Scale (10,000+ patients/day)

### Data Layer

Replace single PostgreSQL with a federated architecture:

```
Hospital A (EU)                 Hospital B (US)
  ├── Local patient_expression    ├── Local patient_expression
  └── Read replica baseline       └── Read replica baseline
                 ↓                              ↓
         Central baseline_network_reference (read-only)
         Central disease_snt_signatures      (read-only)
         Federated orphan_anomalies          (write from all)
```

The baseline and disease oracle tables are read-only reference data and can be cached at each institution. Only orphan anomalies discovered at each site need to propagate back to the central registry — this is the **scientific value accumulation loop**.

### Compute Layer

```
Kubernetes (GKE / EKS / AKS)
  ├── snt-db-service          PostgreSQL + PgBouncer (connection pooling)
  ├── snt-api (FastAPI)        Horizontal pod autoscaler: 2–50 replicas
  ├── snt-worker (Celery)      Autoscaler tied to Redis queue depth
  ├── snt-ui (Streamlit)       2–10 replicas behind nginx ingress
  └── snt-mock-services        Replace with real Jira/Slack webhooks
```

### Observability at Scale

Replace file-based logging with:

- **OpenTelemetry** spans for every pipeline stage
- **Prometheus** metrics: `snt_analyses_total`, `snt_anomalies_detected`, `snt_llm_latency_seconds`
- **Grafana** dashboard: real-time anomaly discovery rate, LLM cost tracker, per-chromosome scan throughput

The log format used in the current stack (`%(asctime)s | %(levelname)-8s | %(name)s | %(message)s`) is already structured and trivially convertible to JSON for ingestion into Loki or Elasticsearch.

---

## SNT-Specific Scaling Property

Unlike pipelines that scale linearly with genome size, the SNT Two-Level Architecture has a key **sub-linear scaling property**:

- Level 1 complexity is **O(K)** — it does not grow with genome size, only with the number of known diseases (currently 25 active signatures across 9 disease entries; 19 retired, a set that grows slowly)
- Level 2 complexity is **O(chromosomes × avg_pairs_per_chromosome)** — it is bounded and predictable; each chromosome block is processed independently and discarded

This means adding 100 new patients adds 100 Level 1 queries (fast) and 100 × 24 chromosome jobs (parallelisable). The system never loads the full genome for any single patient into RAM.

---

## Scaling Milestones Summary

| Scale | Bottleneck | Solution |
|---|---|---|
| 10 patients/day | None | Current Docker Compose |
| 100 patients/day | SQLite writes, Streamlit blocking | PostgreSQL + Celery/Redis |
| 1,000 patients/day | Sequential Level 2 scanner | Kafka-partitioned chromosome workers |
| 10,000 patients/day | LLM cost and latency | Model routing (Haiku vs Sonnet) |
| 100,000 patients/day | Single DB write path | Federated PostgreSQL + K8s HPA |


---

## TCGA Corpus & 5-Event Wall (SNT v30)

- **Corpus**: 2,746 muestras TCGA, ≈2,364 pacientes (BRCA/LUAD/GBM/COAD) analizados via pipeline SNT
- **Z-score mode**: gene-based (TPM individual vs baseline de cohorte, |Z|>2.5)
- **5-Event Wall**: ≥5 anomalías hub simultáneas. Top candidatos:
  - LUAD: `ATM|BRAF|BRCA2|PIK3CA|SMAD4` → 9 pacientes (1.5%)
  - COAD: `APC|ATM|KRAS|PIK3CA|PTEN` → 8 pacientes (1.5%)
  - BRCA: `BRCA2|BUB1|FANCD2|PLK1|RAD51` → 4 pacientes
  - GBM: `BRCA1|BUB1|CHEK2|E2F1|TOP2A` → 2 pacientes
- **F_bio**: promedio TPM de genes guardianes (TP53, BRCA1, BRCA2, MLH1, ATM, CHEK2, RAD51, FANCD2, RB1, PTEN) / 100
- **ATM_UP**: hub universal sensor en contextos multi-evento (LUAD 12/29, COAD 8/18)
- **Pipeline**: `genomic_agent/analysis/snt_pipeline.py`
- **Resultados**: `genomic_agent/analysis/results/`

### Dos modos Z-score
| Modo | Flag | Uso | Fórmula |
|------|------|-----|---------|
| ratio (clínico) | `--mode ratio` | Paciente individual con CSV | Z = (TPM_sat/TPM_hub − μ_ratio) / σ_ratio |
| gene (poblacional) | `--mode gene` | Análisis corpus TCGA | Z = (TPM_gene − μ_gene_cohorte) / σ_gene_cohorte |
