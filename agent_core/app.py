"""
app.py — SNT Genomic Topologic Analyzer | Streamlit Interface
=============================================================
Multimodal UI accepting:
  - Text : clinical notes / symptom description
  - File : RNA-seq CSV (gene_id, tpm_value) — runs through DataSanitizer ETL

Full pipeline:
  Input → Guardrails → DataSanitizer ETL → Level 1 Triage →
  Level 2 Deep Scan → LLM Diagnosis → Notifications → Report

Author  : SNT Genomic Analyzer Team
License : MIT
"""

import logging
import os
import sys
import time
from typing import Any

import pandas as pd
import streamlit as st

from agent_logic import (
    _DATA_DIR,
    DB_PATH,
    LLM_MODEL,
    Z_THRESHOLD,
    run_full_analysis,
    verify_guardrails,
    AnalysisReport,
    ACOAResult,
)
from data_sanitizer import DataSanitizer, SanitizationReport

# ── Logging ──────────────────────────────────────────────────────────────────
logging.basicConfig(
    level=logging.DEBUG,
    format="%(asctime)s | %(levelname)-8s | %(name)s | %(message)s",
    handlers=[
        logging.StreamHandler(sys.stdout),
        logging.FileHandler(str(_DATA_DIR / "streamlit_ui.log"), mode="a"),
    ],
)
logger = logging.getLogger("SNT.UI")


def _wall_rows(cohort: Any) -> list[tuple[list[str], int, float]]:
    """
    Normaliza una cohorte del 5-Event Wall a [(combo, n_pacientes, pct), …].
    Formatos: lista [combo, n, pct] (snt_pipeline.py) o v2 {top_combos: [[combo, n]]},
    que no trae pct por combo: se deriva del tamaño de cohorte implícito
    (n_multi / pct_multi).
    """
    if isinstance(cohort, list):
        return [(combo, n, pct) for combo, n, pct in cohort]
    per_patient = cohort["pct_multi"] / cohort["n_multi"] if cohort["n_multi"] else 0.0
    return [(combo, n, round(n * per_patient, 1)) for combo, n in cohort["top_combos"]]


# ── Singletons ────────────────────────────────────────────────────────────────
@st.cache_resource
def get_sanitizer() -> DataSanitizer:
    logger.info("[UI] Initialising DataSanitizer singleton...")
    return DataSanitizer()


# ── Page config ───────────────────────────────────────────────────────────────
st.set_page_config(
    page_title="SNT Genomic Topologic Analyzer",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded",
)

# ── CSS ───────────────────────────────────────────────────────────────────────
st.markdown("""
<style>
.snt-header {
    background: linear-gradient(135deg, #0d1b2a 0%, #1b263b 50%, #415a77 100%);
    padding: 2rem 2.5rem; border-radius: 12px; margin-bottom: 1.5rem; color: white;
}
.sanity-card {
    background: #1a2a1a; border: 1px solid #2d5a2d; border-radius: 8px;
    padding: 0.8rem 1.2rem; color: #90ee90; font-family: monospace; font-size: 0.82rem;
}
</style>
""", unsafe_allow_html=True)


# ── Session state ─────────────────────────────────────────────────────────────
for key in ("last_report", "last_threshold", "last_san_report", "last_clean_df"):
    if key not in st.session_state:
        st.session_state[key] = None


# ── Sidebar ───────────────────────────────────────────────────────────────────
with st.sidebar:
    st.markdown("## ⚙️ Configuration")

    patient_id = st.text_input(
        "Patient ID",
        value="DEMO-PX-001",
        help="Use DEMO-PX-001 for pre-loaded TNBC synthetic data.",
    )

    st.markdown("---")
    st.markdown("### 🔬 Analysis Thresholds")
    z_threshold = st.slider(
        "Z-Score Anomaly Threshold",
        min_value=1.5, max_value=4.0, step=0.1,
        value=min(4.0, max(1.5, Z_THRESHOLD)),
    )

    st.markdown("---")
    st.markdown("### 📊 System Status")
    db_ok   = DB_PATH.exists()
    st.markdown(f"Database:  {'✅ Ready'  if db_ok                            else '❌ Missing'}")
    st.markdown(f"LLM Key:   {'✅ Set'    if os.getenv('OPENROUTER_API_KEY')  else '⚠️  Not set'}")
    st.markdown(f"Telegram:  {'✅ Set'    if os.getenv('TELEGRAM_BOT_TOKEN')  else '⚠️  Not set'}")

    try:
        san   = get_sanitizer()
        rules = san.load_rules()
        st.markdown(f"ETL Rules: ✅ {len(rules)} active")
    except Exception:
        st.markdown("ETL Rules: ⚠️  Error")

    st.markdown("---")
    st.caption("SNT Genomic Analyzer v2.5.0 · Corpus v5 · MIT License")


# ── Header ────────────────────────────────────────────────────────────────────
st.markdown("""
<div class="snt-header">
    <h1 style="margin:0; font-size:2rem;">🧬 SNT Genomic Topologic Analyzer</h1>
    <p style="margin:0.4rem 0 0; opacity:0.8; font-size:1rem;">
        Satellite-Node Topology · Two-Level Scanning · ETL Auto-Healing · SNT v2.5.0
    </p>
</div>
""", unsafe_allow_html=True)

tab_analysis, tab_etl, tab_wall, tab_about, tab_logs = st.tabs(
    [
        "🔬 Analysis",
        "🧹 ETL Sanitizer",
        "🧪 5-Event Wall",
        "ℹ️ About SNT",
        "📋 Logs",
    ]
)


def run_analysis() -> None:
    """Valida, analiza y guarda el reporte. Si algo falla avisa y no deja reporte."""
    st.session_state.last_report = None
    # ── Validation ────────────────────────────────────────────────────
    if not clinical_notes.strip():
        st.error("Please enter clinical notes before running the analysis.")
        return

    is_safe, reason = verify_guardrails(clinical_notes)
    if not is_safe:
        st.error(f"🛡️ Security Guard: {reason}")
        logger.warning("[UI] Guardrails rejected: %s", reason)
        return

    active_patient = "DEMO-PX-001" if use_demo else patient_id.strip()
    csv_content    = None
    if not active_patient or (uploaded_file and active_patient == "DEMO-PX-001"):
        st.error("Write this patient's ID in the sidebar: DEMO-PX-001 is reserved for the demo.")
        return

    # ── ETL Sanitization ──────────────────────────────────────────────
    if uploaded_file:
        raw_csv = uploaded_file.read().decode("utf-8")
        logger.info("[UI] Running DataSanitizer on uploaded file...")

        sanitizer = get_sanitizer()
        with st.spinner("🧹 Running ETL Auto-Healing..."):
            clean_df, san_report = sanitizer.sanitize(raw_csv, active_patient)

        st.session_state.last_san_report = san_report
        st.session_state.last_clean_df   = clean_df

        if clean_df.empty:
            st.error("ETL produced an empty dataset. Check your CSV format.")
            return

        csv_content = DataSanitizer.to_csv_string(clean_df)
        logger.info("[UI] Sanitized CSV: %d genes ready.", len(clean_df))

        if san_report.repairs_made or san_report.rows_dropped:
            st.warning(
                f"🧹 ETL repaired **{san_report.repairs_made}** cells, "
                f"dropped **{san_report.rows_dropped}** rows. "
                "See **ETL Sanitizer** tab for details."
            )

    # ── Run pipeline ──────────────────────────────────────────────────
    with st.spinner("Running SNT Two-Level Analysis..."):
        progress = st.progress(0, text="Initialising pipeline...")
        time.sleep(0.2)
        progress.progress(15, text="⚡ Level 1 — Clinical Triage...")

        report: AnalysisReport = run_full_analysis(
            patient_id=active_patient,
            clinical_notes=clinical_notes,
            csv_content=csv_content,
            z_threshold=z_threshold,
        )

        progress.progress(65, text="🔬 Level 2 — Deep Block Scanner...")
        time.sleep(0.3)
        progress.progress(88, text="🤖 LLM Diagnosis generation...")
        time.sleep(0.3)
        progress.progress(100, text="✅ Complete!")

    if report.error:
        st.error(f"Analysis error: {report.error}")
        return
    st.session_state.last_report = report
    st.session_state.last_threshold = z_threshold


# ─────────────────────────────────────────────────────────────────────────────
# TAB 1 — ANALYSIS
# ─────────────────────────────────────────────────────────────────────────────
with tab_analysis:
    col_input, col_results = st.columns([1, 1], gap="large")

    with col_input:
        st.markdown("### 📝 Clinical Input")
        clinical_notes = st.text_area(
            "Clinical Notes / Symptoms",
            placeholder=(
                "e.g., 52-year-old female, triple-negative breast mass (2.3 cm), "
                "family history of BRCA1 mutation. FISH shows MYC amplification..."
            ),
            height=160,
        )

        st.markdown("#### 📁 RNA-seq Upload *(optional)*")
        uploaded_file = st.file_uploader(
            "Upload RNA-seq CSV",
            type=["csv"],
            help="Format: gene_id, tpm_value. ETL Auto-Healing runs automatically.",
        )

        if uploaded_file:
            try:
                df_prev = pd.read_csv(uploaded_file, nrows=8, header=None)
                st.dataframe(df_prev, use_container_width=True)
                uploaded_file.seek(0)
            except Exception as exc:
                st.error(f"Preview error: {exc}")

        # Con un CSV cargado se analiza el CSV: nunca el paciente demo en su lugar.
        use_demo = st.checkbox(
            "Use demo patient (DEMO-PX-001)",
            value=True,
            disabled=uploaded_file is not None,
            help="Loads pre-seeded TNBC synthetic data. Ignored when a CSV is uploaded.",
        ) and uploaded_file is None
        st.markdown("---")
        run_button = st.button(
            "🚀 Run SNT Analysis", type="primary", use_container_width=True
        )

    with col_results:
        st.markdown("### 📊 Analysis Results")

        if run_button:
            run_analysis()
        report: AnalysisReport | None = st.session_state.last_report

        if report:
            st.caption(
                f"Patient **{report.patient_id}** · |Z| > {st.session_state.last_threshold:g}"
            )
            st.warning(
                "The healthy reference is **breast tissue only**. In any other tissue, healthy "
                "samples also show deviations (91–100% of them in TCGA). Research use, not a diagnosis."
            )

            # ── Metrics ───────────────────────────────────────────────────────
            confirmed = [m for m in report.triage_matches if m.confirmed]
            tentative = [m for m in report.triage_matches if not m.confirmed]
            (m1, m2), (m3, m4) = st.columns(2), st.columns(2)
            m1.metric("✅ Confirmed Signatures", len(confirmed))
            m2.metric("⚪ Not Confirmed", len(tentative))
            m3.metric("🧬 Orphan Anomalies",   len(report.orphan_anomalies))
            sent = [i for i in report.notification_ids.values() if not i.startswith("MOCK_ERROR")]
            m4.metric("📨 Notifications Sent", f"{len(sent)}/{len(report.notification_ids)}")
            st.markdown("---")

            # ── Level 1 ───────────────────────────────────────────────────────
            with st.expander("⚡ Level 1 — Clinical Triage Results", expanded=True):
                if not report.triage_matches:
                    st.info("No triage matches found.")
                else:
                    rows = [
                        {
                            "Disease":    m.disease_name.replace("_", " "),
                            "Hub":        m.hub_gene,
                            "Satellite":  m.satellite_gene,
                            "Chr":        m.chromosome,
                            "Z-Score":    f"{m.detected_z_score:+.3f}",
                            "Type":       m.expected_anomaly,
                            "Status":     "✅ CONFIRMED" if m.confirmed else "⚪ Not confirmed",
                            "Evidence":   m.evidence_tier,
                        }
                        for m in sorted(
                            report.triage_matches,
                            key=lambda x: abs(x.detected_z_score),
                            reverse=True,
                        )
                    ]
                    st.dataframe(pd.DataFrame(rows), use_container_width=True, height=280)

            # ── Level 2 ───────────────────────────────────────────────────────
            with st.expander("🔬 Level 2 — Orphan Anomalies (Novel Discoveries)", expanded=True):
                if not report.orphan_anomalies:
                    st.success(
                        "No orphan anomalies detected. "
                        "Patient profile aligns with known disease patterns only."
                    )
                else:
                    rows = [
                        {
                            "Chr":       a.chromosome,
                            "Hub":       a.hub_gene,
                            "Satellite": a.satellite_gene,
                            "Z-Score":   f"{a.z_score:+.3f}",
                            "Type":      a.anomaly_type,
                            "R_Patient": f"{a.ratio_patient:.4f}",
                            "R_Healthy": f"{a.ratio_healthy:.4f}",
                        }
                        for a in sorted(
                            report.orphan_anomalies,
                            key=lambda x: abs(x.z_score),
                            reverse=True,
                        )
                    ]
                    st.dataframe(pd.DataFrame(rows), use_container_width=True, height=280)
                    st.info(
                        f"💡 **{len(report.orphan_anomalies)}** orphan anomalies detected — "
                        "deviating pairs not explained by a confirmed signature."
                    )

            # ── ACO-A Frame ───────────────────────────────────────────────────
            with st.expander("🌀 ACO-A — Orbital Collapse Analysis (b⊥Δ)", expanded=True):
                if not report.aco_results:
                    st.info("No HUB_COLLAPSE events confirmed — ACO-A analysis not triggered.")
                else:
                    st.markdown(
                        "**Marco ortogonal (b, Δ):** cada hub colapsado se ubica en el "
                        "espacio de satelización × absorción de la ACO-A. "
                        "La fricción biológica determina el modo de colapso."
                    )
                    MODE_ICONS = {
                        "Regulated_Orbital_Decay": "🟢",
                        "Cracquelure_Decay":        "🟡",
                        "Floor_Arrested":           "🟠",
                        "Catastrophic_Cliff":       "🔴",
                        "Logistic_Sweep":           "🔵",
                    }
                    aco_rows = []
                    for a in report.aco_results:
                        icon = MODE_ICONS.get(a.collapse_mode, "⚪")
                        delta_str = f"{a.delta:.3f} (R²={a.delta_r2:.2f})" if a.delta == a.delta else "N/A"
                        aco_rows.append({
                            "Hub":           a.hub_gene,
                            "Modo":          f"{icon} {a.collapse_mode.replace('_',' ')}",
                            "Δ (absorción)": delta_str,
                            "F (fricción, proxy)":  f"{a.friction_index:.2f}",
                            "Trigger":       a.trigger,
                            "Piso":          "✅" if a.has_floor else "❌",
                            "Absorbedor":    a.absorber_gene,
                            "ΔTPM abs":      f"+{a.absorber_delta_tpm:.1f}",
                        })
                    st.dataframe(pd.DataFrame(aco_rows), use_container_width=True)
                    f_val   = report.aco_results[0].friction_index
                    f_label = "🟢 Alta — Decaimiento Regulado probable" if f_val > 0.5                               else "🔴 Baja — Acantilado Catastrófico en riesgo"
                    st.metric("Índice de Fricción Biológica (F)", f"{f_val:.3f}")
                    st.markdown(f_label)
                    st.caption(
                        "Ref: SNT v2.5.0 · ACO-A · ssrn.com/abstract=6418778"
                    )

            # ── LLM ──────────────────────────────────────────────────────────
            with st.expander(f"🤖 AI Report ({LLM_MODEL})", expanded=True):
                if report.llm_diagnosis.startswith("⚠️"):
                    st.warning(report.llm_diagnosis)
                else:
                    st.markdown(report.llm_diagnosis)

            # ── Notifications ─────────────────────────────────────────────────
            with st.expander("📨 Notification Log"):
                icons = {"jira": "🎫", "slack": "💬", "email": "📧"}
                for svc, nid in report.notification_ids.items():
                    st.markdown(f"{icons.get(svc, '📌')} **{svc.upper()}** — `{nid}`")

        else:
            st.markdown("""
            <div style="text-align:center;padding:3rem;opacity:0.5;">
                <p style="font-size:3rem;">🧬</p>
                <p>Enter clinical notes and click <strong>Run SNT Analysis</strong>.</p>
            </div>
            """, unsafe_allow_html=True)


# ─────────────────────────────────────────────────────────────────────────────
# TAB 2 — ETL SANITIZER
# ─────────────────────────────────────────────────────────────────────────────
with tab_etl:
    st.markdown("### 🧹 ETL Auto-Healing Sanitizer")

    st.markdown("#### Active Healing Rules (live from DB)")
    try:
        san   = get_sanitizer()
        rules = san.load_rules(force_reload=True)
        if rules:
            rule_rows = [
                {
                    "P":         r.priority,
                    "Rule Name": r.rule_name,
                    "Column":    r.target_column,
                    "Type":      r.rule_type,
                    "Pattern":   r.pattern,
                    "Replace":   r.replacement or "(drop/transform)",
                }
                for r in rules
            ]
            st.dataframe(pd.DataFrame(rule_rows), use_container_width=True, height=350)
        else:
            st.warning("No active rules. Has db_builder completed?")
    except Exception as exc:
        st.error(f"Could not load rules: {exc}")

    st.markdown("---")

    # ── Last sanitization report ──────────────────────────────────────────────
    st.markdown("#### Last Sanitization Report")
    san_report: SanitizationReport | None = st.session_state.get("last_san_report")
    clean_df: pd.DataFrame | None         = st.session_state.get("last_clean_df")

    if san_report is None:
        st.info("No sanitization run yet. Upload a CSV in the Analysis tab.")
    else:
        c1, c2, c3, c4, c5 = st.columns(5)
        c1.metric("Input Rows",        san_report.input_rows)
        c2.metric("Output Rows",       san_report.output_rows)
        c3.metric("Repairs Made",      san_report.repairs_made)
        c4.metric("Rows Dropped",      san_report.rows_dropped)
        c5.metric("Deduped",           san_report.duplicates_removed)

        if san_report.out_of_range_clipped:
            st.warning(f"⚠️ {san_report.out_of_range_clipped} TPM values clipped.")
        for w in san_report.warnings:
            st.warning(f"⚠️ {w}")

        if clean_df is not None and not clean_df.empty:
            st.dataframe(clean_df.head(20), use_container_width=True)
            st.download_button(
                "⬇️ Download Cleaned CSV",
                data=DataSanitizer.to_csv_string(clean_df),
                file_name="cleaned_expression.csv",
                mime="text/csv",
            )

    st.markdown("---")
    st.markdown("#### 🧪 Live Sanitizer Test Pad")
    test_input = st.text_area(
        "Paste raw CSV to test the ETL pipeline",
        value="TPM-MYC,450.3\nNA,999\nCTRL_PROBE,0.1\nbrca1,30.4\nMYC,450.3\n",
        height=160,
    )
    if st.button("🧹 Run Sanitizer Test"):
        with st.spinner("Sanitizing..."):
            df_test, rep_test = get_sanitizer().sanitize(test_input, "TEST-PAD")
        st.markdown(
            f"<div class='sanity-card'>Input: {rep_test.input_rows} → "
            f"Output: {rep_test.output_rows} | "
            f"Repairs: {rep_test.repairs_made} | "
            f"Dropped: {rep_test.rows_dropped} | "
            f"Deduped: {rep_test.duplicates_removed}</div>",
            unsafe_allow_html=True,
        )
        if not df_test.empty:
            st.dataframe(df_test, use_container_width=True)


# ─────────────────────────────────────────────────────────────────────────────
# TAB 3 — 5-EVENT WALL
# ─────────────────────────────────────────────────────────────────────────────
with tab_wall:
    st.subheader("🧬 5-Event Wall — TCGA Corpus (2,746 muestras)")
    st.markdown(
        "Combinaciones de **≥5 anomalías hub simultáneas** (|Z|>2.5 vs baseline de cohorte) "
        "encontradas empíricamente en el corpus TCGA. El muro emerge de los datos — "
        "no está definido a priori."
    )

    import json as _json
    from pathlib import Path as _Path

    # Intentar cargar resultados TCGA
    _wall_paths = [
        _DATA_DIR / "five_event_wall_v2.json",
        _Path(__file__).parent.parent / "analysis" / "results" / "five_event_wall_v2.json",
        _Path(__file__).parent.parent.parent / "tcga_results" / "five_event_wall_v2.json",
    ]
    _wall_data = None
    for _p in _wall_paths:
        if _p.exists():
            try:
                _wall_data = _json.loads(_p.read_text())
                break
            except Exception:
                pass

    # Métricas globales
    col1, col2, col3, col4 = st.columns(4)
    col1.metric("Muestras (≈2,364 pacientes)", "2,746")
    col2.metric("% con ≥1 Anomalía", "~31%")
    col3.metric("% con ≥5 Eventos", "2–5%")
    col4.metric("Cohortes", "BRCA · LUAD · GBM · COAD")

    st.divider()

    _COHORT_INTERP = {
        "BRCA": (
            "**Checkpoint mitótico co-activado** (BUB1, PLK1, AURKB). "
            "Reparación DNA compensatoria (BRCA2, FANCD2, RAD51). "
            "Patrón: estrés de replicación + override mitótico."
        ),
        "LUAD": (
            "**ATM como hub universal saturado.** Co-activación oncogénica (BRAF, PIK3CA) "
            "+ pérdida de supresores (PTEN, SMAD4). "
            "Perfil de colapso multi-dominio — señal pre-invasiva candidata."
        ),
        "GBM": (
            "**Colapso de checkpoints DNA** (BRCA1, CHEK2) + replicación descontrolada "
            "(E2F1, TOP2A, BUB1). Posible perfil de catástrofe replicativa."
        ),
        "COAD": (
            "**APC como guardián WNT central.** Convergencia RAS-MAPK (KRAS) + "
            "PI3K (PIK3CA, PTEN) + sensor DNA (ATM). "
            "Oncogénesis colorrectal clásica + capa de inestabilidad DNA."
        ),
    }

    if _wall_data:
        _cohort = st.selectbox("Cohorte", ["LUAD", "COAD", "BRCA", "GBM"])
        _candidates = _wall_rows(_wall_data.get(_cohort, []))

        if _candidates:
            st.markdown(f"**Interpretación SNT — {_cohort}:** {_COHORT_INTERP.get(_cohort, '')}")
            st.markdown(f"**{len(_candidates)} combinaciones de 5 eventos encontradas:**")

            import pandas as _pd
            _rows = []
            for combo, n_patients, pct in _candidates[:20]:
                _rows.append({
                    "Combinación (5 genes hub)": " | ".join(combo),
                    "N Pacientes": n_patients,
                    "% Cohorte": f"{pct}%",
                })
            _df = _pd.DataFrame(_rows)
            st.dataframe(_df, use_container_width=True, hide_index=True)

            # Top combo detalle
            if _candidates:
                top_combo, top_n, top_pct = _candidates[0]
                st.info(
                    f"**Top combo — {_cohort}:** `{'  |  '.join(top_combo)}` "
                    f"→ {top_n} pacientes ({top_pct}%)"
                )
        else:
            st.warning(f"Sin candidatos para {_cohort} con el umbral actual.")
    else:
        st.info(
            "Resultados TCGA no disponibles en este entorno. "
            "Ejecuta `genomic_agent/analysis/snt_pipeline.py` para generar "
            "`five_event_wall_v2.json` y colócalo en `genomic_agent/analysis/results/`."
        )
        # Mostrar los hallazgos hardcodeados como fallback
        st.subheader("Hallazgos TCGA (hardcoded, 2,746 muestras)")
        _static = {
            "LUAD": [
                (["ATM_UP","BRAF_UP","BRCA2_UP","PIK3CA_UP","SMAD4_UP"], 9, 1.5),
                (["ATM_UP","BRAF_UP","BRCA2_UP","PTEN_UP","SMAD4_UP"],   9, 1.5),
                (["ATM_UP","BRAF_UP","PIK3CA_UP","PTEN_UP","SMAD4_UP"],  9, 1.5),
            ],
            "COAD": [
                (["APC_UP","ATM_UP","KRAS_UP","PIK3CA_UP","PTEN_UP"],    8, 1.5),
                (["APC_UP","ATM_UP","BRAF_UP","KRAS_UP","PIK3CA_UP"],    7, 1.3),
            ],
            "BRCA": [
                (["BRCA2_UP","BUB1_UP","FANCD2_UP","PLK1_UP","RAD51_UP"],4, 0.3),
                (["AURKB_UP","BRCA2_UP","BUB1_UP","FANCD2_UP","PLK1_UP"],4, 0.3),
            ],
            "GBM": [
                (["BRCA1_UP","BUB1_UP","CHEK2_UP","E2F1_UP","TOP2A_UP"], 2, 0.5),
            ],
        }
        for cohort_name, combos in _static.items():
            st.markdown(f"**{cohort_name}** — {_COHORT_INTERP.get(cohort_name, '')}")
            for combo, n, pct in combos:
                st.markdown(f"- `{'  |  '.join(combo)}` → {n} pacientes ({pct}%)")
            st.markdown("")


with tab_about:
    st.markdown("""
## 🧬 SNT — Shadow Node Theory (Genomic Module)

This application is the genomic implementation of the **Shadow Node Theory (SNT) v2.5.0**,
a universal framework for detecting structural collapse in complex systems through
hub-satellite topological analysis.

### Published Research

- **Preprint (SSRN):** [Shadow Node Theory — SSRN 6418778](https://ssrn.com/abstract=6418778)
- **Repository:** [github.com/Inzainos/The-shadow-Node-Theory](https://github.com/Inzainos/The-shadow-Node-Theory)
- **Zenodo:** [10.5281/zenodo.19446521](https://doi.org/10.5281/zenodo.19446521)
- **Corpus:** v5 · n=721 real cases · 89.3% statistically significant (p=2.5×10⁻⁹⁷)

### SNT Core Hypothesis

> When a master regulator (hub) loses control of its downstream genes (satellites),
> that loss of control **is** the collapse signal — detectable before structural mutations.

| Approach | Traditional Genomics | SNT Topology |
|---|---|---|
| Unit of analysis | Individual mutations | Hub-satellite relationships |
| What it detects | "Wrong letter in code" | "Who stopped controlling whom" |
| Corpus validated | N/A | n=721, ρ=−0.68, p=2.5×10⁻⁹⁷ |
| Novel discovery | Limited to known variants | Orphan anomaly detection |

### Anomaly Types

**🟡 LEAPFROG** — Satellite decouples upward from hub. Z >> +2.5. Oncogene candidate.

**🔵 SATELLITE CAPTURE** — Free gene drawn into hub dependency. Z << -2.5. Tumour suppressor reprogramming.

**🔴 HUB COLLAPSE** — Master regulator loses global control of its regulon. TP53 / BRCA1 / RB1 inactivation.

### Z-Score Formula
```
Z = (L_patient - μ_healthy) / σ_healthy
L = log2(TPM(satellite) / TPM(hub))    |    Threshold: |Z| > 2.5
Corpus: n=721 · n_sig=644 (89.3%) · Spearman ρ=−0.678 · p=2.50×10⁻⁹⁷
```

### ETL Auto-Healing Pipeline
```
Raw CSV → Parse → Regex Rules (DB) → Uppercase → TPM Clip → Drop Invalid → Deduplicate → Clean DF
```
    """)


# ─────────────────────────────────────────────────────────────────────────────
# TAB 4 — LOGS
# ─────────────────────────────────────────────────────────────────────────────
with tab_logs:
    st.markdown("### 📋 Live System Logs")
    log_file = str(_DATA_DIR / "agent_core.log")
    if os.path.exists(log_file):
        with open(log_file, "r") as f:
            lines = f.readlines()
        last = lines[-150:] if len(lines) > 150 else lines
        level_filter = st.selectbox(
            "Filter", ["ALL", "INFO", "WARNING", "ERROR", "CRITICAL", "DEBUG"], index=0
        )
        if level_filter != "ALL":
            last = [l for l in last if f"| {level_filter}" in l]
        st.text_area("Output", value="".join(last), height=500)
        if st.button("🔄 Refresh"):
            st.rerun()
    else:
        st.info("No log file yet. Run an analysis to populate logs.")
