# AGENTS_USE.md — SNT Agent: Use Cases, Security & Observability

## What This Agent Does

The SNT Genomic Topologic Analyzer Agent is an **autonomous multi-step reasoning pipeline** that compares RNA-seq expression data with healthy tissue and writes a research report; a person must review it, and it is not a diagnosis.

The agent does not rely on a chat-loop. It executes a deterministic pipeline:

```
Input (text + optional CSV + healthy reference: tissue and laboratory)
  → Guardrails Verification
  → Expression Data Loading / Ingestion
  → Panel Score                     (deviating pairs vs the healthy cut-off: main result)
  → Level 1 Clinical Triage         (fast O(K) oracle cross-reference)
  → Level 2 Deep Block Scanner      (chromosome-by-chromosome Z-sweep)
  → AI Report Generation            (MiniMax M3.1 Flash via OpenCode; no tools, no session)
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

### Use Case 1 — Breast sample from a listed laboratory

**Scenario**: A research team has the RNA-seq of a breast sample processed like TCGA and uploads the CSV.

**Agent behaviour**:
1. Compares the sample with the healthy reference of that tissue and laboratory
2. Reports how many SNT pairs deviate against the healthy cut-off, with the known detection rate
   (TCGA-BRCA: 96% of 100 cases; 4.4% of 113 healthy controls also exceed the cut-off)
3. Lists the matched literature signatures, which do **not** identify the disease
4. Writes the AI report (2 to 4 minutes) and sends the notifications: Jira, Slack and email are
   simulated; Telegram is real if configured

**Limit**: below the cut-off does not rule out disease, and above it does not say which one.

### Use Case 2 — Exploring a research cohort

**Scenario**: A laboratory wants to see which pairs deviate in its tumours.

**Agent behaviour**:
1. Level 2 scans every chromosome block and lists the deviating pairs outside the matched signatures
2. The AI report describes them as deviating pairs, without calling them biomarkers

**Limit**: they are leads to test in other samples with correction for multiple comparisons. If the
laboratory is not in the list, it first needs its own healthy controls.

### Use Case 3 — Follow-up of one person

**Scenario**: The same person is sampled on several days, always by the same laboratory.

**Agent behaviour**:
1. Each CSV is uploaded under the same patient ID with its day (`--day 0`, `--day 90`; also in the UI)
2. The report compares the deviating pairs of every day, and the notifications carry the counts
3. ACO-A uses those samples as its time series. It only fits Δ if a hub falls below 10% of its healthy
   mean and there are three or more later samples

**Limits**: samples compared with different references are rejected. How much the count varies between
two samples of one healthy person has not been measured, so a change is not proof of improvement,
worsening or response to treatment.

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

## ACO-A y 5-Event Wall: exploratorios

**ACO-A (Colapso Orbital Acoplado) es un modelo teórico, sin calibrar ni probar con pacientes.** No
cuenta en el resultado principal. Se aplica a los hubs de firmas HUB_COLLAPSE que coinciden.

- **Eje Δ:** `A(τ) = c·τ^Δ`, ajustado sobre la serie de tiempo del hub. Con menos de tres puntos el
  ajuste no informa nada; con una sola muestra Δ no se puede medir.
- **F (proxy):** promedio de TPM de 10 genes guardianes / 100 (TP53, BRCA1, BRCA2, MLH1, ATM, CHEK2,
  RAD51, FANCD2, RB1, PTEN). El umbral 0.5 es de diseño.
- La serie de tiempo del demo es simulada.

| Etiqueta del modelo | Regla que la asigna |
|------|-----------|
| Regulated_Orbital_Decay | F > 0.5 |
| Logistic_Sweep | F ≤ 0.5 y cambio menor de 30 % en la serie |
| Cracquelure_Decay | F ≤ 0.5, gradual |
| Floor_Arrested | F ≤ 0.5, abrupto, con piso residual |
| Catastrophic_Cliff | F ≤ 0.5, abrupto, sin piso residual |
| Not_Collapsed | Con muestras por fecha, el hub nunca bajó de 10 % de su media sana |

Son nombres de la teoría, no estados observados en el paciente. Sin serie de tiempo, «abrupto» solo
significa |Z| > 4.

**5-Event Wall:** la hipótesis buscaba 5 o más hubs colapsados a la vez. Lo medido en 2,746 muestras
TCGA (≈2,364 pacientes) son combinaciones de 5 genes **sobreexpresados**, sin modelo nulo; sus 19
firmas están retiradas del oráculo (`active = 0`). Se ve en la pestaña "🧬 5-Event Wall" y en
`GET /tcga/wall_summary`.

### Uso CLI
```bash
# Modo clínico individual (ratio-based)
python run_ingesta.py --patient PX-001 --csv paciente.csv --reference TCGA-KIRC --mode ratio

# Modo poblacional (gene-based, TCGA): `--mode gene` no está implementado en este
# CLI y sale con error; usa el pipeline por cohortes
TCGA_DATA_DIR=/ruta/tcga python ../analysis/snt_pipeline.py

# Seguimiento: la misma persona en otra fecha, con la misma referencia
python run_ingesta.py --patient PX-001 --csv dia90.csv --day 90 --reference TCGA-KIRC

# Export JSON (ACO-A va en `aco_exploratory`; null = no se puede medir)
python run_ingesta.py --patient PX-001 --notes "LUAD suspected" --json-out report.json
```
