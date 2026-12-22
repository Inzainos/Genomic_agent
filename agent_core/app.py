"""
app.py — SNT Genomic Topologic Analyzer | Streamlit Interface
=============================================================
Multimodal UI accepting:
  - Text : clinical notes / symptom description
  - File : RNA-seq CSV (gene_id, tpm_value) — runs through DataSanitizer ETL

Full pipeline:
  Input + healthy reference (tissue and laboratory) → Guardrails → DataSanitizer ETL →
  Deviating pairs vs the healthy cut-off → Level 1 Triage →
  Level 2 Deep Scan → LLM Diagnosis → Notifications → Report

Author  : SNT Genomic Analyzer Team
License : MIT
"""

import logging
import os
import sys
from typing import Any

import pandas as pd
import streamlit as st

from agent_logic import (
    _DATA_DIR,
    DB_PATH,
    DEMO_PATIENT,
    DEMO_REFERENCE,
    LLM_MODEL,
    PANELS,
    Z_THRESHOLD,
    analyze_sample,
    list_references,
    llm_status,
    load_performance,
    load_samples,
    verify_guardrails,
    write_report_and_notify,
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
for key in ("last_report", "last_threshold", "last_san_report", "last_clean_df",
            "pending_notes", "etl_note"):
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
        help="Applies to Levels 1 and 2. The main result always uses 2.5, the value its cut-offs "
             "were measured with.",
    )

    st.markdown("---")
    st.markdown("### 📊 System Status")
    db_ok   = DB_PATH.exists()
    st.markdown(f"Database:  {'✅ Ready'  if db_ok                            else '❌ Missing'}")
    llm_ready, llm_label = llm_status()
    st.markdown(f"AI: {'✅' if llm_ready else '⚠️ Not set —'} {llm_label}")
    st.markdown(f"Telegram:  {'✅ Set'    if os.getenv('TELEGRAM_BOT_TOKEN')  else '⚠️  Not set'}")

    try:
        references = list_references()
        st.markdown(f"References: ✅ {len(references)}")
    except Exception as exc:
        logger.error("[UI] Healthy references unavailable: %s", exc)
        references = []
        st.markdown("References: ❌ Missing — run db_builder")

    try:
        san   = get_sanitizer()
        rules = san.load_rules()
        st.markdown(f"ETL Rules: ✅ {len(rules)} active")
    except Exception:
        st.markdown("ETL Rules: ⚠️  Error")

    st.markdown("---")
    st.caption("SNT Genomic Analyzer · theory SNT v2.7.1 · MIT License")


# ── Header ────────────────────────────────────────────────────────────────────
st.markdown("""
<div class="snt-header">
    <h1 style="margin:0; font-size:2rem;">🧬 SNT Genomic Topologic Analyzer</h1>
    <p style="margin:0.4rem 0 0; opacity:0.8; font-size:1rem;">
        Shadow Node Theory · Two-Level Scanning · ETL Auto-Healing · SNT v2.7.1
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
    st.session_state.last_report = st.session_state.pending_notes = st.session_state.etl_note = None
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
    if reference_id is None:
        st.error("Choose the tissue of the sample and the laboratory that measured it.")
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
            st.session_state.etl_note = (
                f"🧹 ETL repaired **{san_report.repairs_made}** cells, "
                f"dropped **{san_report.rows_dropped}** rows. "
                "See **ETL Sanitizer** tab for details."
            )

    # ── Run pipeline ──────────────────────────────────────────────────
    with st.spinner("Running SNT Two-Level Analysis..."):
        report: AnalysisReport = analyze_sample(
            patient_id=active_patient,
            clinical_notes=clinical_notes,
            csv_content=csv_content,
            z_threshold=z_threshold,
            reference_id=reference_id,
            sample_day=sample_day,
        )

    if report.error:
        st.error(f"Analysis error: {report.error}")
        return
    st.session_state.last_report = report
    st.session_state.last_threshold = z_threshold
    st.session_state.pending_notes = clinical_notes   # el reporte de IA se escribe al final de la página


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
        st.caption("🔒 The patient ID, these notes and the results are sent to the AI provider "
                   "to write the report. Do not enter data that identifies a person.")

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

        sample_day = st.number_input(
            "Day of this sample (optional)", min_value=0, value=None, step=1,
            placeholder="Days since the first sample; 0 = the first",
            help="Keeps the sample and compares it with the same patient's other days. "
                 "All of them must use the same healthy reference.",
            key=f"day_{uploaded_file.file_id}",   # otro archivo, otro día: no heredar el anterior
        ) if uploaded_file else None
        if sample_day is not None and sample_day in {d for d, _ in load_samples(patient_id.strip())}:
            st.warning(f"This patient already has a sample on day {sample_day:g}. Running the analysis "
                       "replaces it.")

        # Con un CSV cargado se analiza el CSV: nunca el paciente demo en su lugar.
        use_demo = st.checkbox(
            "Use demo patient (DEMO-PX-001)",
            value=True,
            disabled=uploaded_file is not None,
            help="Loads pre-seeded TNBC synthetic data. Ignored when a CSV is uploaded.",
        ) and uploaded_file is None

        # ── Healthy reference ─────────────────────────────────────────────────
        # Sin valor por defecto: suponer un tejido marca muestras sanas de otro.
        st.markdown("#### 🧪 Healthy Reference")
        # Al cambiar de archivo estos campos desaparecen un momento y Streamlit los borraría.
        for key in [k for k in st.session_state if k == "tissue" or str(k).startswith("laboratory_")]:
            st.session_state[key] = st.session_state[key]
        if use_demo:
            reference_id = DEMO_REFERENCE
            st.caption(f"The demo is a breast sample: it uses {DEMO_REFERENCE}.")
        else:
            tissue = st.selectbox(
                "Tissue of the sample", sorted({r["tissue"] for r in references}),
                index=None, placeholder="Choose the tissue", key="tissue",
            )
            options = {r["reference_id"]: r for r in references if r["tissue"] == tissue}
            reference_id = st.selectbox(
                "Laboratory that measured it", list(options), index=None,
                placeholder="Choose the laboratory", disabled=not options, key=f"laboratory_{tissue}",
                format_func=lambda i: f"{i} · {options[i]['n_healthy']} healthy",
            )
            if reference_id:
                chosen = options[reference_id]
                st.caption(f"{chosen['control']} · {chosen['processing']}")
            st.info(
                "Both must match your sample. If your laboratory is not listed, no reference here is "
                "valid for it: healthy samples from another laboratory come out flagged. "
                "You would need healthy controls measured by your own laboratory."
            )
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
            if st.session_state.etl_note:
                st.warning(st.session_state.etl_note)
            st.caption(
                f"Patient **{report.patient_id}** · |Z| > {st.session_state.last_threshold:g}"
            )
            ref = report.reference
            st.info(
                f"Compared with **{ref.reference_id}**: {ref.n_healthy} {ref.tissue} controls from "
                f"{ref.source} ({ref.control.lower()}). Only valid for samples of that tissue measured "
                "by that laboratory. Research use, not a diagnosis."
            )

            # ── Main result ───────────────────────────────────────────────────
            st.markdown("#### Deviating pairs vs the healthy cut-off")
            for col, s in zip(st.columns(2), report.panel_scores):
                with col:
                    if s.missing == s.evaluable:
                        st.metric(PANELS[s.panel], "Not evaluated")
                        st.caption("The sample does not include the genes of this list.")
                        continue
                    st.metric(PANELS[s.panel], f"{s.deviated} of {s.evaluable}")
                    # Sin verde: quedar debajo del corte no significa estar sano.
                    show = {True: st.error, False: st.info, None: st.warning}[s.above_cut]
                    show(s.verdict[0].upper() + s.verdict[1:] + f" ({s.cut_pairs} pairs)")
                    if s.missing:
                        st.caption(f"{s.missing} pairs are missing from the sample.")
                    for p in s.performance:
                        st.caption(f"Here this list detects {p['detected_pct']:g}% of {p['disease']} "
                                   f"cases and misses {100 - p['detected_pct']:.3g}%.")
            st.dataframe(pd.DataFrame([
                {"List": PANELS[s.panel], "Group": group, "Above cut-off": f"{pct:g}%", "n": n,
                 "Pairs: mean (min–max)": f"{mean:g} ({low:g}–{high:g})"}
                for s in report.panel_scores
                for group, n, mean, low, high, pct in [
                    ("Healthy", ref.n_healthy, s.healthy_mean, s.healthy_min, s.healthy_max,
                     s.healthy_above_cut_pct),
                    *((p["disease"], p["n_cases"], p["cases_mean"], p["cases_min"], p["cases_max"],
                       p["detected_pct"]) for p in s.performance)]
            ]), use_container_width=True, hide_index=True)
            st.caption(
                "Pairs deviating in people of this same reference. Above the cut-off: more altered than "
                "95% of its healthy controls, without saying which disease. Below it does not rule out "
                "disease: the third column shows how many cases are detected."
                + ("" if report.panel_scores[1].performance else
                   " The data-selected list was chosen using these same tumours, so it has no unbiased "
                   "detection rate here.")
            )

            # ── Follow-up ─────────────────────────────────────────────────────
            if report.samples:
                st.markdown("#### Samples over time")
                st.dataframe(pd.DataFrame([
                    {"Day": f"{s.day:g}", **{
                        PANELS[p.panel]: "not evaluated" if p.missing == p.evaluable else
                        f"{p.deviated} of {p.evaluable}" + (f" ({p.missing} missing)" if p.missing else "")
                        + f" · {p.verdict}" for p in s.scores}}
                    for s in report.samples
                ]), use_container_width=True, hide_index=True)
                st.caption("Same person and same reference. How much the count varies between two samples of "
                           "one healthy person has not been measured: a change is not proof of improvement, "
                           "worsening or response to treatment.")
            elif report.sample_day is not None:
                st.caption(f"Saved as day {report.sample_day:g}. Upload another day of this same patient to "
                           "compare them.")

            # ── Metrics ───────────────────────────────────────────────────────
            confirmed = [m for m in report.triage_matches if m.confirmed]
            tentative = [m for m in report.triage_matches if not m.confirmed]
            (m1, m2), (m3, m4) = st.columns(2), st.columns(2)
            m1.metric("⚠️ Signature Pairs Matched", len(confirmed))
            m2.metric("⚪ Not Matched", len(tentative))
            m3.metric("🧬 Orphan Anomalies",   len(report.orphan_anomalies))
            sent = [i for i in report.notification_ids.values() if not i.startswith("MOCK_ERROR")]
            pending = st.session_state.pending_notes is not None
            m4.metric("📨 Notifications Sent",
                      "Pending" if pending else f"{len(sent)}/{len(report.notification_ids)}")
            st.markdown("---")

            # ── Level 1 ───────────────────────────────────────────────────────
            with st.expander("⚡ Level 1 — Literature Signatures", expanded=True):
                st.caption(
                    "Matched = that pair deviates in the direction the literature describes. It does "
                    "**not** identify the disease: other tumours and some healthy samples match too."
                )
                if not report.triage_matches:
                    st.info("No triage matches found.")
                else:
                    rows = [
                        {
                            "Signature":  m.disease_name.replace("_", " "),
                            "Hub":        m.hub_gene,
                            "Satellite":  m.satellite_gene,
                            "Chr":        m.chromosome,
                            "Z-Score":    f"{m.detected_z_score:+.3f}",
                            "Type":       m.expected_anomaly,
                            "Status":     "⚠️ Matched" if m.confirmed else "⚪ Not matched",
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
            with st.expander("🔬 Level 2 — Other Deviating Pairs (orphan anomalies)", expanded=True):
                if not report.orphan_anomalies:
                    st.success(
                        "No other SNT pair deviates."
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
                        "deviating pairs outside the matched signatures. They are not validated biomarkers."
                    )

            # ── ACO-A Frame ───────────────────────────────────────────────────
            with st.expander("🌀 ACO-A model — exploratory, not calibrated", expanded=False):
                if not report.aco_results:
                    st.info("Not applied: no matched signature of the HUB_COLLAPSE type.")
                else:
                    st.caption(
                        "Theoretical model, not a finding: its thresholds were set by design and have not been "
                        "calibrated or tested with patients. It does not count in the main result. "
                        "Without at least three time points, neither a trajectory nor its speed can be measured, "
                        "and the label comes only from those thresholds."
                        + (" The demo's time series is synthetic." if report.patient_id == DEMO_PATIENT else "")
                    )
                    aco_rows = []
                    for a in report.aco_results:
                        if a.delta != a.delta:
                            delta_str = "not measurable"
                        elif a.fit_is_informative:
                            delta_str = f"{a.delta:.3f} (R²={a.delta_r2:.2f}, {a.n_fit_points} points)"
                        else:
                            delta_str = f"{a.delta:.3f} ({a.n_fit_points} points: fit not informative)"
                        row = {
                            "Hub":                a.hub_gene,
                            "Model label":        a.collapse_mode.replace("_", " "),
                            "Time points":        len(a.tau_points),
                            "Δ":                  delta_str,
                            "F (proxy)":          f"{a.friction_index:.2f}",
                            "Trigger":            a.trigger,
                            "Residual floor":     "yes" if a.has_floor else "no",
                            "Absorber":           "none identified" if a.absorber_gene == "unknown"
                                                  else f"{a.absorber_gene} (+{a.absorber_delta_tpm:.1f} TPM)",
                        }
                        if row not in aco_rows:   # un hub puede venir de varias firmas
                            aco_rows.append(row)
                    st.dataframe(pd.DataFrame(aco_rows), use_container_width=True, hide_index=True)
                    st.caption("F = mean TPM of 10 guardian genes / 100; design threshold 0.5. "
                               "Theory: [SSRN 6418778](https://ssrn.com/abstract=6418778)")

            # ── LLM ──────────────────────────────────────────────────────────
            with st.expander(f"🤖 AI Report ({LLM_MODEL})", expanded=True):
                ai_slot = st.empty()
                if pending:
                    ai_slot.info("The tables above are complete. The AI report is being written.")
                elif not report.llm_diagnosis:
                    st.warning("The AI report was not completed. The tables are still valid; run the "
                               "analysis again to get it.")
                elif report.llm_diagnosis.startswith("⚠️"):
                    st.warning(report.llm_diagnosis)
                else:
                    st.markdown(report.llm_diagnosis)

            # ── Notifications ─────────────────────────────────────────────────
            with st.expander("📨 Notification Log"):
                if pending:
                    st.caption("They are sent when the AI report is ready.")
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
        "encontradas en el corpus TCGA."
    )
    st.warning(
        "**Exploratorio.** Cada combinación aparece en 2 a 9 muestras y no se ha validado en otros "
        "pacientes. Aquí solo se describe qué genes suben juntos: no es una prueba de detección ni "
        "de mecanismo, y no entra en el resultado de la pestaña Analysis."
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

    # Solo lo que muestran los datos: en las cuatro cohortes los genes están AL ALZA (*_UP).
    _COHORT_INTERP = {
        "BRCA": "Suben juntos genes de mitosis (BUB1, PLK1, AURKB) y de reparación del ADN "
                "(BRCA2, FANCD2, RAD51).",
        "LUAD": "Suben juntos ATM, BRAF, BRCA2 y PIK3CA con los supresores PTEN y SMAD4. "
                "Los supresores están al alza, no perdidos.",
        "GBM": "Suben juntos genes de control del ADN (BRCA1, CHEK2) y de replicación y división "
               "(E2F1, TOP2A, BUB1). Los de control están al alza, no colapsados.",
        "COAD": "Suben juntos APC, ATM, PTEN, KRAS, BRAF y PIK3CA.",
    }

    if _wall_data:
        _cohort = st.selectbox("Cohorte", ["LUAD", "COAD", "BRCA", "GBM"])
        _candidates = _wall_rows(_wall_data.get(_cohort, []))

        if _candidates:
            st.markdown(f"**Qué se observa — {_cohort}:** {_COHORT_INTERP.get(_cohort, '')}")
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

This application tests the **Shadow Node Theory (SNT)** on gene expression: it measures pairs
formed by a regulator (hub) and one of its target genes (satellite), and counts how many deviate
from healthy tissue.

### Hypothesis

> When a master regulator (hub) loses control of its downstream genes (satellites), that loss of
> control leaves a signal in their expression ratio.

### What the data show so far

| Question | Answer |
|---|---|
| Does counting deviating pairs separate diseased from healthy tissue? | In many tissues, yes. It is weak in prostate, pancreas, heart, joints, lung fibrosis and most intestine studies |
| Does it say **which** disease? | No. The literature signatures also match other tumours and healthy samples |
| Is the hub → satellite **link** what detects? | **Not shown.** Random pairs built from the same genes detect about as well |
| Does one healthy reference work for every laboratory? | No. Each one needs its own healthy controls |
| Does it detect before mutations, or before symptoms? | Not studied |

The detection rate of every tissue and laboratory is in the table at the end. Research use only,
not a diagnosis.

### Anomaly Types

Names describe the direction of the deviation; the biological reading is part of the hypothesis.

**🟡 LEAPFROG** — The satellite is high relative to its hub (Z > +2.5).

**🔵 SATELLITE CAPTURE** — The satellite is low relative to its hub (Z < -2.5).

**🔴 HUB COLLAPSE** — Signature where the hub is expected to lose control; accepts both directions.

### Z-Score Formula
```
Z = (L_patient - μ_healthy) / σ_healthy
L = log2((TPM(satellite) + 0.01) / (TPM(hub) + 0.01))    |    Pair deviates: |Z| > 2.5
μ and σ: healthy controls of the same tissue and the same laboratory
```

### Earlier work on the theory

- **Preprint (SSRN):** [Shadow Node Theory — SSRN 6418778](https://ssrn.com/abstract=6418778)
- **Repository:** [github.com/Inzainos/The-shadow-Node-Theory](https://github.com/Inzainos/The-shadow-Node-Theory)
- **Zenodo:** [10.5281/zenodo.19446521](https://doi.org/10.5281/zenodo.19446521)

That preprint reports its own corpus (v5, n=721, ρ=−0.678). Those figures are not a validation of
this genomic module.

### ETL Auto-Healing Pipeline
```
Raw CSV → Parse → Regex Rules (DB) → Uppercase → TPM Clip → Drop Invalid → Deduplicate → Clean DF
```
    """)
    if references:
        st.markdown("### Measured performance, by reference")
        st.caption(
            "Share of cases above the cut-off that leaves at most 5% of healthy controls above, and "
            "number of deviating pairs (mean, minimum and maximum) in each group."
        )
        st.dataframe(pd.DataFrame([
            {"List": PANELS[r["panel"]], "Tissue": r["tissue"], "Disease": r["disease"],
             "Reference": r["reference_id"], "Detected %": r["detected_pct"], "AUC": r["auc"],
             "Cases n": r["n_cases"], "Cases mean": r["cases_mean"], "Cases min": r["cases_min"],
             "Cases max": r["cases_max"], "Healthy n": r["n_healthy"], "Healthy mean": r["healthy_mean"],
             "Healthy min": r["healthy_min"], "Healthy max": r["healthy_max"]}
            for r in load_performance()
        ]), use_container_width=True, hide_index=True)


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


# ─────────────────────────────────────────────────────────────────────────────
# AI REPORT — al final, con todas las tablas y pestañas ya en pantalla
# ─────────────────────────────────────────────────────────────────────────────
if st.session_state.pending_notes is not None:
    with ai_slot.container():
        st.info("The tables above are complete. The AI report is being written: it can take a few minutes.")
        with st.spinner("🤖 Writing the AI report..."):
            # Se quita de pendientes justo antes: si algo falla, los avisos no salen dos veces.
            notes, st.session_state.pending_notes = st.session_state.pending_notes, None
            write_report_and_notify(report, notes, st.session_state.last_threshold)
    st.rerun()
