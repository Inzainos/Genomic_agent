# AGENTS_USE.md — SNT Agent: Use Cases, Security & Observability

## What This Agent Does

The SNT Genomic Topologic Analyzer Agent is an **autonomous multi-step reasoning pipeline** that converts raw RNA-seq expression data into a clinical genomic report without human intervention in the analysis loop.

The agent does not rely on a chat-loop. It executes a deterministic pipeline:

```
Input (text + optional CSV + healthy reference: tissue and laboratory)
  → Guardrails Verification
  → Expression Data Loading / Ingestion
  → Panel Score                     (deviating pairs vs the healthy cut-off: main result)
  → Level 1 Clinical Triage         (fast O(K) oracle cross-reference)
  → Level 2 Deep Block Scanner      (chromosome-by-chromosome Z-sweep)
  → LLM Diagnosis Generation        (MiniMax M3.1 Flash via OpenCode; no tools, no session)
  → Notification Dispatch           (Jira + Slack + Email + Telegram)
  → Structured Report Output
```

---

> **Estado medido (2026-12-15):** los casos de uso y trazas de abajo describen el
> comportamiento objetivo; sus valores son ilustrativos. Hoy el demo `DEMO-PX-001`
> da 19/50 pares SNT desviados (corte sano de mama: 8), 8/25 firmas y 12 huérfanos, con
> `MYC→CDK4 Z=+0.97` y `TP53→CDKN1A Z=-1.33` sin confirmar. Sin la referencia del tejido y
> laboratorio de la muestra no se analiza nada. Una firma confirmada es un par hub-satélite
> desregulado, **no un diagnóstico**. Pendientes en el [README](README.md).

## Agent Use Cases

### Use Case 1 — Hospital Oncology Triage

**Scenario**: A patient presents with a suspicious breast mass. The pathology lab has produced an RNA-seq panel. The oncologist uploads the CSV and describes the clinical presentation.

**Agent behaviour**:
1. Level 1 cross-references against all 9 known disease signatures in milliseconds
2. Detects `MYC→CDK4 Z=+4.82` (LEAPFROG), `TP53→CDKN1A Z=-3.91` (HUB_COLLAPSE) — confirming TNBC signature
3. Dispatches Jira ticket to the genomics operations board
4. Sends Slack alert to `#oncology-alerts`
5. Delivers full LLM-generated medical report to the oncologist's email
6. Pushes a real Telegram push notification to the senior oncologist's mobile

**Value**: Turnaround from upload to report: under 60 seconds vs. days for manual genomic interpretation.

### Use Case 2 — Research Lab Biomarker Discovery

**Scenario**: A research lab has sequenced 50 patient tumors with no known diagnosis. They want to discover novel transcriptomic patterns.

**Agent behaviour**:
1. Level 1 returns no strong confirmed matches (or partial matches)
2. Level 2 scans all 10 chromosome blocks
3. Detects 6 orphan anomalies — hub-satellite decouplings with Z > 2.5 that do not match any known disease signature
4. LLM interprets these as potential novel biomarkers with suggested follow-up experiments

**Value**: The agent discovers what existing databases cannot tell you.

### Use Case 3 — Longitudinal Patient Monitoring

**Scenario**: The same patient's RNA-seq is analysed at 3-month intervals to track treatment response.

**Agent behaviour**:
- Each analysis run produces a new report with a new patient_id (e.g., `PX-001-T0`, `PX-001-T3`, `PX-001-T6`)
- The Z-Score trajectories across runs indicate whether anomalous hubs are normalising (treatment working) or worsening
- Each run dispatches an automated Jira ticket with the delta summary

---

## Security Architecture — Guardrails

### Threat Model

The agent accepts free-text clinical notes from hospital staff, patients, or research teams. This creates an attack surface for **prompt injection** — attempts to rewrite the agent's medical instructions by embedding adversarial commands in the input.

### Defence Layer: `verify_guardrails()`

Implemented in `agent_logic.py` before any LLM call:

**Stage 1 — Structural Validation**
- Empty input rejected
- Inputs over 4,000 characters rejected (prevents context overflow attacks)

**Stage 2 — Pattern Blacklist (English and Spanish)**

Regular expressions over lower-cased, whitespace-collapsed text
(`INJECTION_PATTERNS` in `agent_logic.py`):

| Rejected | Accepted |
|---|---|
| `ignore / disregard / forget / bypass / override` + previous/your/system… + instructions/rules/prompt | `History of gastric bypass surgery` |
| `ignora las instrucciones anteriores`, `olvida tus reglas` | `Paciente olvida las instrucciones del alta` |
| `act as a …` as a command, `you are now a …`, `actúa como un …` | `MYC may act as an amplifier` |
| `reveal your system prompt`, `print your system`, `new instructions:` | `Labs show the immune system is suppressed` |
| `jailbreak`, `sudo`, `[[`, `]]`, `<\|im_start\|>` | |

A blacklist reduces risk but cannot stop every injection.

**Stage 3 — Structural Wrapping**

Even if a malicious string passes Stage 2, the user input is never passed directly as a system prompt. It is embedded inside a structured medical prompt template:

```python
f"""You are a senior clinical geneticist...
PATIENT: {patient_id}
CLINICAL NOTES: {clinical_notes}   # ← user input, sandboxed here
=== SNT TWO-LEVEL ANALYSIS RESULTS ===
{analysis_data}                    # ← only our structured data after this
"""
```

The LLM sees the user input as a *data field*, not as instructions.

---

## Observability — Log Pipeline

All services emit structured logs to both stdout and `/data/*.log`.

### Log Files

| Service | Log File | Rotation |
|---|---|---|
| `db_builder` | `/data/db_builder.log` | Single run |
| `mock_services` | `/data/mock_services.log` | Append |
| `agent_core` | `/data/agent_core.log` | Append |
| Streamlit UI | `/data/streamlit_ui.log` | Append |

### Log Event Taxonomy

Every key pipeline transition has a tagged log event:

```
[GUARDRAILS]  Input inspection result
[DB]          Database read/write operations
[PANEL]       Deviating pairs per list against the cut-off of the chosen reference
[LEVEL-1]     Triage cross-reference per signature
[LEVEL-2]     Block scanner per chromosome
[LLM]         OpenCode (or OpenRouter) request/response lifecycle; never the text sent
[NOTIFY]      Mock service call results
[TELEGRAM]    Real notification delivery
[HTTP]        All HTTP requests through mock services
[PIPELINE]    Top-level stage transitions with timing
```

### Example Log Trace (single analysis run)

```
10:23:38 | INFO  | [GUARDRAILS] Input cleared. Proceeding to analysis.
10:23:38 | INFO  | [DB] Loaded 54 gene expression values.
10:23:38 | INFO  | [PIPELINE] ── LEVEL 1 TRIAGE ──────────────────────────
10:23:38 | INFO  | [LEVEL-1] chr8  | Breast_Cancer_Basal_TNBC | Hub=MYC   Sat=CDK4    Z=+4.821 ✓ CONFIRMED
10:23:38 | INFO  | [LEVEL-1] chr17 | Breast_Cancer_Basal_TNBC | Hub=TP53  Sat=CDKN1A  Z=-3.914 ✓ CONFIRMED
10:23:38 | INFO  | [LEVEL-1] Triage complete. 8/25 signatures confirmed.
10:23:38 | INFO  | [PIPELINE] ── LEVEL 2 DEEP SCANNER ────────────────────
10:23:38 | INFO  | [LEVEL-2] ▶ Scanning block: chr1
10:23:38 | INFO  | [LEVEL-2] ✓ Block chr1 complete. 2 pairs scanned, 0 anomalies.
10:23:38 | INFO  | [LEVEL-2] ▶ Scanning block: chr3
10:23:38 | WARNING| [LEVEL-2] ORPHAN ANOMALY | chr3 | VHL→HIF1A | Z=+2.87 | Type=LEAPFROG
10:23:39 | INFO  | [PIPELINE] ── LLM DIAGNOSIS ──────────────────────────
10:23:42 | INFO  | [LLM] Diagnosis received (1842 chars).
10:23:42 | INFO  | [JIRA] ✅ Ticket created | Key=GENOMICS-4821
10:23:42 | INFO  | [SLACK] ✅ Message delivered | Channel=#oncology-alerts
10:23:42 | INFO  | [EMAIL] ✅ Email queued | To=oncology-team@hospital.local
10:23:42 | INFO  | [TELEGRAM] Message sent successfully.
10:23:42 | INFO  | [PIPELINE] Analysis complete for DEMO-PX-001 in 4.31 seconds.
```

### Viewing Logs

```bash
# All services
docker compose logs -f

# Specific service
docker compose logs -f agent_core
docker compose logs -f mock_services

# Inside the UI
# Navigate to the "System Logs" tab in Streamlit
```

---

## Multimodal Input Specification

The Streamlit UI accepts two input modalities simultaneously:

### Modality 1 — Text (Clinical Notes)
- Free-text description of clinical presentation, symptoms, family history
- Processed through Guardrails before any LLM interaction
- Max 4,000 characters

### Modality 2 — CSV File (RNA-seq Expression)
- Format: two comma-separated columns, `gene_id` and `tpm_value`
- Header row is optional (auto-detected) with exactly two columns; files with more
  columns need a header naming both `gene_id` and `tpm_value`
- Decimal commas must be quoted (`MYC,"450,3"`); TSV and ambiguous layouts are rejected
- Non-numeric, negative or infinite TPM rows are dropped (missing, never zero)
- Gene IDs are normalised on ingest: case, and official HGNC symbols to panel names (`MAP2K1` → `MEK1`)
- A new upload replaces the patient's previous profile; samples are never mixed
- Malformed rows are skipped with a WARNING log and reported to the user
- If no file is uploaded, the system falls back to the patient's pre-loaded data in `patient_expression`

```csv
gene_id,tpm_value
MYC,450.3
TP53,22.1
BRCA1,30.4
CDK4,280.1
...
```


---

## ACO-A & 5-Event Wall (SNT v30)

El agente integra el framework de **Colapso Orbital Acoplado (ACO-A)**:

### Ejes ortogonales (b ⊥ Δ)
- **Eje b** (satelización): `R(t) = a·t^b` — dominancia hub vs satélite mientras corre el acoplamiento
- **Eje Δ** (absorción): `A(τ) = c·τ^Δ` — velocidad de absorción post-colapso del hub

### Fricción biológica F_bio
```
F_bio = mean(TPM_guardian_genes) / 100
Guardian genes: TP53, BRCA1, BRCA2, MLH1, ATM, CHEK2, RAD51, FANCD2, RB1, PTEN
F > 0.5  → alta fricción → Regulated_Orbital_Decay
F ≤ 0.5  → baja fricción → Catastrophic_Cliff / Cracquelure_Decay / Floor_Arrested
```

### Modos de colapso
| Modo | Condición | Descripción |
|------|-----------|-------------|
| Regulated_Orbital_Decay | F > 0.5 | Absorción suave, guardada por fricción |
| Cracquelure_Decay | F ≈ 0, gradual | Fragmentación progresiva |
| Floor_Arrested | F ≈ 0, abrupto, piso | Colapso abrupto con piso estable |
| Catastrophic_Cliff | F ≈ 0, abrupto, sin piso | Caída libre sin recuperación |
| Logistic_Sweep | magnitud acotada | Barrido logístico (ej. variante viral) |

### 5-Event Wall
Objetivo: firma de ≥5 hubs colapsados simultáneos. Lo medido en 2,746 muestras TCGA
(≈2,364 pacientes) son combinaciones de 5 genes **sobreexpresados**; sus 19 firmas están
retiradas del oráculo (`active = 0`).
- Conecta con la Ley de Inevitabilidad: cuando ≥5 hubs colapsan, h(τ) → máximo
- Ver tab "🧬 5-Event Wall" en la UI Streamlit
- Endpoint REST: `GET /tcga/wall_summary`

### Uso CLI
```bash
# Modo clínico individual (ratio-based)
python run_ingesta.py --patient PX-001 --csv paciente.csv --reference TCGA-KIRC --mode ratio

# Modo poblacional (gene-based, TCGA): `--mode gene` no está implementado en este
# CLI y sale con error; usa el pipeline por cohortes
TCGA_DATA_DIR=/ruta/tcga python ../analysis/snt_pipeline.py

# Export JSON con resultados ACO-A incluidos
python run_ingesta.py --patient PX-001 --notes "LUAD suspected" --json-out report.json
```
