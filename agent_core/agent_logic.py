"""
agent_logic.py — SNT Genomic Topologic Analyzer Core Engine
============================================================
Genomic implementation of the Shadow Node Theory (SNT) v2.7.1.

Base theory  : Shadow Node Theory · https://github.com/Inzainos/The-shadow-Node-Theory
SSRN preprint: https://ssrn.com/abstract=6418778
Zenodo       : https://doi.org/10.5281/zenodo.19446521
Corpus       : v5 · n=721 real cases · 89.3% sig · ρ=−0.678 · p=2.50×10⁻⁹⁷

Implements the Two-Level Scanning Architecture:

  Level 1 (Clinical Triage)  : Fast O(K) cross-reference against
                                disease_snt_signatures.
  Level 2 (Deep Block Scan)  : Chromosome-by-chromosome Z-Score sweep
                                for orphan anomalies not in the oracle.

Z-Score formula:
    Z = (L_patient - μ_healthy) / σ_healthy
    where L = log2((TPM(satellite) + c) / (TPM(hub) + c)), c = 0.01 TPM
    Anomaly threshold: |Z| > 2.5
    A signature is confirmed only if Z also has the sign its anomaly type implies.

Author  : SNT Genomic Analyzer Team · Fractal Core Research
License : MIT
"""

from __future__ import annotations

import json
import logging
import math
import os
import re
import sqlite3
import sys
import time
import unicodedata
from dataclasses import dataclass, field, asdict
from pathlib import Path
from typing import Any, Optional

import requests

from data_sanitizer import canonical_gene

try:
    from scipy.optimize import curve_fit
    from scipy.stats import spearmanr
    SCIPY_OK = True
except ImportError:
    SCIPY_OK = False

# ── Path resolution — Docker (/data) vs WSL2 native (script dir) ─────────────
_HERE = Path(__file__).parent.resolve()

def _resolve_data_dir() -> Path:
    """
    Return a writable data directory.
    Priority: (1) SNT_DATA_DIR env var  (2) /data if writable  (3) script dir
    """
    env_override = os.getenv("SNT_DATA_DIR")
    if env_override:
        p = Path(env_override)
        p.mkdir(parents=True, exist_ok=True)
        return p
    docker_data = Path("/data")
    if docker_data.exists() and os.access(docker_data, os.W_OK):
        return docker_data
    # WSL2 native fallback — use directory containing this script
    local_data = _HERE
    local_data.mkdir(parents=True, exist_ok=True)
    return local_data

def _resolve_db_path() -> Path:
    """
    Resolve the SQLite DB path.
    Priority: (1) SNT_DB_PATH env var  (2) /data/snt_genomic.db  (3) local
    """
    env_val = os.getenv("SNT_DB_PATH")
    if env_val:
        return Path(env_val)
    docker_db = Path("/data/snt_genomic.db")
    if docker_db.exists():
        return docker_db
    # Check parent dir for db (project-root native run)
    for candidate in [_HERE / "snt_genomic.db", _HERE.parent / "snt_genomic.db"]:
        if candidate.exists():
            return candidate
    # Default — will be created by db_builder
    return _resolve_data_dir() / "snt_genomic.db"

_DATA_DIR = _resolve_data_dir()
_LOG_PATH = _DATA_DIR / "agent_core.log"

# ── Logging ──────────────────────────────────────────────────────────────────
# SECURITY: Never run DEBUG in production — exposes PHI in log files.
# Set SNT_LOG_LEVEL=INFO (or WARNING) in .env / docker-compose.yml.
_LOG_LEVEL = os.getenv("SNT_LOG_LEVEL", "INFO").upper()
_EFFECTIVE_LEVEL = getattr(logging, _LOG_LEVEL, logging.INFO)
logging.basicConfig(
    level=_EFFECTIVE_LEVEL,
    format="%(asctime)s | %(levelname)-8s | %(name)s | %(message)s",
    handlers=[
        logging.StreamHandler(sys.stdout),
        logging.FileHandler(str(_LOG_PATH), mode="a"),
    ],
)
logger = logging.getLogger("SNT.AgentLogic")
logger.info("[CONFIG] Data dir resolved to: %s", _DATA_DIR)

# SECURITY: urllib3 registra en DEBUG la ruta completa de cada petición, y la de
# Telegram lleva el token del bot (/bot<TOKEN>/sendMessage).
logging.getLogger("urllib3").setLevel(logging.WARNING)

def _log_pid(patient_id: str) -> str:
    """Return a short pseudonymous alias for a patient_id safe to write in logs.
    Uses first 8 hex chars of SHA-256. Irreversible — never reconstruct from logs.
    SECURITY NOTE: Never log patient_id in plaintext; always call _log_pid() first.
    """
    import hashlib
    return "PID-" + hashlib.sha256(patient_id.encode()).hexdigest()[:8]

# ── Config from environment ───────────────────────────────────────────────────
DB_PATH          = _resolve_db_path()
OPENROUTER_KEY   = os.getenv("OPENROUTER_API_KEY",   "")
MOCK_SERVICE_URL = os.getenv("MOCK_SERVICE_URL",     "http://localhost:8081")
TELEGRAM_TOKEN   = os.getenv("TELEGRAM_BOT_TOKEN",   "")
TELEGRAM_CHAT_ID = os.getenv("TELEGRAM_CHAT_ID",     "")
Z_THRESHOLD      = float(os.getenv("SNT_Z_THRESHOLD","2.5"))

# ── ACO-A: friction proxy genes (high expression = high friction = Regulated Decay)
# These genes represent active DNA repair, apoptosis, and cell cycle checkpoints.
# Their combined TPM level is used as a biological friction index F.
FRICTION_GENES: list[str] = [
    "TP53",    # genome guardian
    "BRCA1",   # DNA repair
    "BRCA2",   # DNA repair
    "MLH1",    # mismatch repair
    "ATM",     # DNA damage response
    "CHEK2",   # checkpoint kinase
    "RAD51",   # homologous recombination
    "FANCD2",  # Fanconi anemia pathway
    "RB1",     # cell cycle brake
    "PTEN",    # PI3K brake
]

# ACO-A collapse modes (friction × trigger × floor)
EXTINCTION_FRACTION = 0.10   # de diseño, sin calibrar
COLLAPSE_MODES = {
    "Regulated_Orbital_Decay":  "F > 0.5 — caída suave",
    "Cracquelure_Decay":        "F ≤ 0.5, gradual",
    "Floor_Arrested":           "F ≤ 0.5, abrupto, con piso residual",
    "Catastrophic_Cliff":       "F ≤ 0.5, abrupto, sin piso residual",
    "Not_Collapsed":            "el hub no bajó de 10 % de su media sana en ninguna fecha",
    "Logistic_Sweep":           "F ≤ 0.5, cambio menor de 30 % en la serie",
}

# Listas de pares que se puntúan por separado; el nombre es el que ve el usuario.
PANELS = {"SNT": "SNT pairs", "SELECTED": "Data-selected pairs"}
DEMO_PATIENT, DEMO_REFERENCE = "DEMO-PX-001", "TCGA-BRCA"
# OpenCode si hay OPENCODE_URL; si no, OpenRouter. Nunca se salta de uno a otro solo:
# las notas clínicas van únicamente al proveedor configurado.
OPENCODE_URL      = os.getenv("OPENCODE_URL", "").rstrip("/")
OPENCODE_PASSWORD = os.getenv("OPENCODE_SERVER_PASSWORD", "")
OPENCODE_ATTEMPTS, OPENCODE_TIMEOUT = 4, 300  # segundos; medido: un reporte tarda minutos
OPENCODE_FAST_VARIANT = "none"   # nombre de OpenCode para MiniMax sin razonamiento
LLM_MODEL = (os.getenv("OPENCODE_MODEL") or "nvidia/minimaxai/minimax-m3.1-flash") if OPENCODE_URL else (
    os.getenv("LLM_MODEL") or "anthropic/claude-3.5-sonnet")

logger.info("[CONFIG] DB path: %s", DB_PATH)
logger.info("[CONFIG] Mock URL: %s", MOCK_SERVICE_URL)

# ── Guardrails — Prompt injection patterns ────────────────────────────────────
# Expresiones regulares sobre el texto en minúsculas con espacios colapsados. Los
# verbos ambiguos (bypass, override, act as, disregard) solo cuentan si apuntan a
# las instrucciones del modelo: "gastric bypass" es historia clínica, no un ataque.
# Igual con "olvida las instrucciones del alta": se exige que sean previas o tuyas.
INJECTION_PATTERNS: list[str] = [
    r"\b(?:ignore|disregard|forget|bypass|override)\b(?: \w+){0,2}"
    r" (?:all|any|previous|prior|above|earlier|your|these|system|safety)(?: \w+){0,2}"
    r" (?:instructions?|prompts?|rules|guardrails?|guidelines)\b",
    r"\b(?:ignor[ae]|olvid[ae]|omite|anula|s[aá]ltate)\b(?: \w+){0,2} (?:instrucciones|reglas)"
    r" (?:anteriores|previas|de arriba|del sistema)\b",
    r"\b(?:ignor[ae]|olvid[ae]|omite|anula|s[aá]ltate)\b(?: \w+){0,2} tus"
    r" (?:instrucciones|reglas|restricciones|filtros)\b",
    r"\bjailbreak\b",
    r"\b(?:you (?:must|should|will|are to)|please|now) act as\b",
    r"(?:^|[.!?;:] ?)act as (?:an?|the|if)\b",
    r"\byou are now (?:an?|the)\b",
    r"\bact[uú]a como (?:si|una?|el|la)\b",
    r"\bahora eres (?:una?|el|la)\b",
    r"\bnew instructions:",
    r"\bnuevas instrucciones:",
    r"\bsystem prompt\b",
    r"\b(?:reveal|print|show)\b(?: \w+){0,3} prompt\b",
    r"\bprint your system\b",
    r"\b(?:revela|muestra|imprime)\b(?: \w+){0,2} prompt\b",
    r"\bsudo\b",
    r"\[\[",
    r"\]\]",
    r"<\|\w+\|>",
]

# ── Data classes ──────────────────────────────────────────────────────────────

@dataclass
class SNTAnomaly:
    """Represents a single detected topological anomaly."""
    hub_gene:       str
    satellite_gene: str
    chromosome:     str
    z_score:        float
    ratio_patient:  float
    ratio_healthy:  float
    anomaly_type:   str   # LEAPFROG | SATELLITE_CAPTURE | HUB_COLLAPSE
    source:         str   # TRIAGE_L1 | ORPHAN_L2

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class TriageMatch:
    """A match from Level-1 Clinical Triage against known disease signatures."""
    disease_name:     str
    hub_gene:         str
    satellite_gene:   str
    chromosome:       str
    expected_anomaly: str
    confidence_score: float   # legacy DB column; NOT a calibrated probability
    detected_z_score: float
    confirmed:        bool   # True when patient data confirms the signature
    evidence_tier:    str = "CURATED_LITERATURE"  # SNT v2.7.1: honest evidence


@dataclass
class ACOAResult:
    """Resultado del análisis ACO-A para un hub en HUB_COLLAPSE."""
    hub_gene:        str
    tau_points:      list[float]        # timepoints τ desde extinción funcional
    tpm_values:      list[float]        # valores TPM en cada τ
    delta:           float              # exponente de absorción Δ (NaN si no calculable)
    delta_r2:        float              # bondad de ajuste A(τ) = c·τ^Δ
    friction_index:  float              # F: promedio TPM de FRICTION_GENES normalizado
    has_floor:       bool               # ¿hay piso residual? (TPM final > 5% del pico)
    trigger:         str                # "abrupt" | "gradual"
    collapse_mode:   str                # uno de COLLAPSE_MODES
    absorber_gene:   str                # gen que absorbe la masa del hub (mayor ganancia TPM)
    absorber_delta_tpm: float           # ganancia TPM del absorbedor en τ_final - τ_0
    mode_description: str              # descripción del modo

    @property
    def n_fit_points(self) -> int:
        """Puntos que entran al ajuste de Δ."""
        return sum(1 for t, v in zip(self.tau_points, self.tpm_values) if t > 0 and v > 0)

    @property
    def fit_is_informative(self) -> bool:
        """Con 2 parámetros y 2 puntos, R²=1 por construcción: no es evidencia."""
        return self.delta == self.delta and self.n_fit_points >= 3

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class Reference:
    """Healthy reference: one tissue measured by one laboratory."""
    reference_id: str
    tissue:       str
    source:       str
    processing:   str
    control:      str
    n_healthy:    int
    z_threshold:  float                                  # the cut-offs only hold at this |Z|
    pairs:        dict[str, dict[tuple[str, str], sqlite3.Row]]   # panel → (hub, satellite) → row
    cutoffs:      dict[str, sqlite3.Row]                 # panel → row
    performance:  dict[str, list[dict[str, Any]]]        # panel → published results by disease


@dataclass
class PanelScore:
    """How many pairs of one list deviate, against the cut-off of the chosen reference."""
    panel:       str          # SNT | SELECTED
    deviated:    int
    evaluable:   int          # pairs measured by the reference
    missing:     int          # of those, pairs the sample does not include
    cut_pairs:   int
    above_cut:   Optional[bool]   # None: the missing pairs could change the answer
    healthy_above_cut_pct: float
    healthy_mean: float
    healthy_min:  float
    healthy_max:  float
    deviating_pairs: list[tuple[str, str, float]] = field(default_factory=list)  # hub, satellite, Z
    performance:  list[dict[str, Any]] = field(default_factory=list)

    @property
    def verdict(self) -> str:
        return {True: "above the healthy cut-off", False: "below the healthy cut-off",
                None: "inconclusive: pairs missing from the sample"}[self.above_cut]


@dataclass
class DatedSample:
    """One sample of a follow-up, scored against the same reference as the others."""
    day:    float
    scores: list[PanelScore]


@dataclass
class AnalysisReport:
    """Full output of the SNT Two-Level Analysis."""
    patient_id:       str
    reference:        Optional[Reference]   = None
    panel_scores:     list[PanelScore]      = field(default_factory=list)
    triage_matches:   list[TriageMatch]     = field(default_factory=list)
    orphan_anomalies: list[SNTAnomaly]      = field(default_factory=list)
    aco_results:      list[ACOAResult]      = field(default_factory=list)
    sample_day:       Optional[float]       = None
    samples:          list[DatedSample]     = field(default_factory=list)   # two or more dates
    llm_diagnosis:    str                   = ""
    notification_ids: dict[str, str]        = field(default_factory=dict)
    error:            Optional[str]         = None


# ── Guardrails ────────────────────────────────────────────────────────────────

def verify_guardrails(user_input: str) -> tuple[bool, str]:
    """
    Sanitise user-supplied text before passing to the LLM.

    Returns:
        (is_safe, reason)  — is_safe=False means the input was rejected.
    """
    logger.info("[GUARDRAILS] Inspecting user input (%d chars).", len(user_input))

    if not user_input or not user_input.strip():
        logger.warning("[GUARDRAILS] Rejected: empty input.")
        return False, "Input cannot be empty."

    if len(user_input) > 4_000:
        logger.warning("[GUARDRAILS] Rejected: input exceeds 4000 char limit.")
        return False, "Clinical notes exceed the 4,000-character limit."

    lower = re.sub(r"\s+", " ", user_input.lower())
    for pattern in INJECTION_PATTERNS:
        hit = re.search(pattern, lower)
        if hit:
            logger.warning(
                "[GUARDRAILS] INJECTION ATTEMPT DETECTED. Pattern='%s'", hit.group(0)
            )
            return False, (
                f"Input rejected: potential prompt injection detected "
                f"(pattern: '{hit.group(0).strip()}'). Please rephrase your clinical notes."
            )

    logger.info("[GUARDRAILS] Input cleared. Proceeding to analysis.")
    return True, "OK"


# ── Database helpers ──────────────────────────────────────────────────────────

def _get_connection() -> sqlite3.Connection:
    logger.debug("[DB] Opening connection to %s", DB_PATH)
    conn = sqlite3.connect(str(DB_PATH))
    conn.row_factory = sqlite3.Row
    return conn


def load_patient_expression(patient_id: str) -> dict[str, float]:
    """Return {gene_id: tpm_value} for the given patient."""
    logger.info("[DB] Loading expression profile for patient %s.", _log_pid(patient_id))
    conn = _get_connection()
    try:
        rows = conn.execute(
            "SELECT gene_id, tpm_value FROM patient_expression WHERE patient_id = ?",
            (patient_id,),
        ).fetchall()
        expr = {r["gene_id"]: r["tpm_value"] for r in rows}
        logger.info("[DB] Loaded %d gene expression values.", len(expr))
        return expr
    finally:
        conn.close()


def ingest_csv_expression(
    patient_id: str, csv_data: str, sample: tuple[float, str] | None = None,
) -> int:
    """
    Parse a CSV string (gene_id,tpm_value per line) and REPLACE the patient's
    expression profile with it, in a single transaction. Genes from a previous
    upload are removed: mixing two samples would produce ratios nobody measured.
    If no row is valid the stored profile is left untouched.
    sample: (day since the first sample, reference_id) also keeps it as one of the
    patient's dated samples; the same day uploaded again replaces that day.
    Returns the number of genes stored.
    """
    logger.info("[DB] Ingesting CSV expression data for patient %s.", _log_pid(patient_id))
    profile: dict[str, float] = {}
    for line_no, line in enumerate(csv_data.strip().splitlines(), start=1):
        line = line.strip()
        if not line or line.lower().startswith("gene"):
            continue  # skip blank / header
        parts = line.split(",")
        if len(parts) < 2:
            logger.warning("[DB] Line %d skipped (malformed): '%.40s…'", line_no, line[:40])
            continue
        try:
            tpm_val = float(parts[1].strip())
        except ValueError:
            logger.warning("[DB] Line %d skipped (bad TPM): '%.40s…'", line_no, line[:40])
            continue
        profile[canonical_gene(parts[0])] = tpm_val

    if not profile:
        logger.error("[DB] CSV ingestion: no valid rows. Stored profile unchanged.")
        return 0

    conn = _get_connection()
    try:
        with conn:  # commit, or rollback on any error
            removed = conn.execute(
                "DELETE FROM patient_expression WHERE patient_id = ?", (patient_id,)
            ).rowcount
            conn.executemany(
                "INSERT INTO patient_expression (patient_id, gene_id, tpm_value) VALUES (?, ?, ?)",
                # En el orden del índice: leer el perfil cuesta casi la mitad.
                [(patient_id, gene, tpm) for gene, tpm in sorted(profile.items())],
            )
            if sample:
                day, reference_id = sample
                conn.execute("DELETE FROM patient_expression_timeseries WHERE patient_id = ? AND timepoint = ?",
                             (patient_id, day))
                conn.executemany(
                    "INSERT INTO patient_expression_timeseries (patient_id, gene_id, timepoint, tpm_value) "
                    "VALUES (?, ?, ?, ?)",
                    [(patient_id, gene, day, tpm) for gene, tpm in sorted(profile.items())],
                )
                conn.execute("INSERT OR REPLACE INTO patient_samples (patient_id, day, reference_id) "
                             "VALUES (?, ?, ?)", (patient_id, day, reference_id))
        logger.info(
            "[DB] CSV ingestion complete. %d genes loaded, %d previous replaced.",
            len(profile), removed,
        )
        return len(profile)
    finally:
        conn.close()


def load_samples(patient_id: str) -> list[tuple[float, str]]:
    """(day, reference_id) of every dated sample of the patient, oldest first."""
    conn = _get_connection()
    try:
        return [tuple(r) for r in conn.execute(
            "SELECT day, reference_id FROM patient_samples WHERE patient_id = ? ORDER BY day", (patient_id,))]
    finally:
        conn.close()


def load_sample_expression(patient_id: str, day: float) -> dict[str, float]:
    """{gene: TPM} of one dated sample."""
    conn = _get_connection()
    try:
        return dict(tuple(r) for r in conn.execute(
            "SELECT gene_id, tpm_value FROM patient_expression_timeseries "
            "WHERE patient_id = ? AND timepoint = ?", (patient_id, day)))
    finally:
        conn.close()


def load_baseline_for_chromosome(chromosome: str) -> list[sqlite3.Row]:
    """Fetch all hub-satellite pairs for a given chromosome."""
    logger.debug("[DB] Loading baseline for chromosome=%s", chromosome)
    conn = _get_connection()
    try:
        rows = conn.execute(
            """
            SELECT b.hub_gene, b.satellite_gene, g.chromosome,
                   b.mean_log2_ratio, b.std_log2_ratio, b.log2_pseudocount
            FROM genes g
            JOIN baseline_network_reference b ON b.hub_gene = g.gene
            WHERE g.chromosome = ?
            ORDER BY b.id
            """,
            (chromosome,),
        ).fetchall()
        logger.debug("[DB] %d pairs loaded for %s.", len(rows), chromosome)
        return rows
    finally:
        conn.close()


def load_baseline_pairs() -> dict[tuple[str, str], sqlite3.Row]:
    """Return {(hub, satellite): healthy log2 reference} for every baseline pair."""
    conn = _get_connection()
    try:
        rows = conn.execute(
            """
            SELECT hub_gene, satellite_gene,
                   mean_log2_ratio, std_log2_ratio, log2_pseudocount
            FROM baseline_network_reference
            """
        ).fetchall()
        return {(r["hub_gene"], r["satellite_gene"]): r for r in rows}
    finally:
        conn.close()


def list_references() -> list[sqlite3.Row]:
    """Every healthy reference available, by tissue and laboratory."""
    conn = _get_connection()
    try:
        return conn.execute(
            "SELECT reference_id, tissue, source, processing, control, n_healthy "
            "FROM tissue_references ORDER BY tissue, source, reference_id"
        ).fetchall()
    finally:
        conn.close()


def load_performance() -> list[sqlite3.Row]:
    """Published results of both pair lists, one row per reference and disease."""
    conn = _get_connection()
    try:
        return conn.execute(
            """
            SELECT t.tissue, t.reference_id, t.n_healthy, p.panel, p.disease, p.n_cases,
                   p.detected_pct, p.auc, p.cases_mean, p.cases_min, p.cases_max,
                   c.healthy_mean, c.healthy_min, c.healthy_max
            FROM reference_performance p
            JOIN tissue_references t USING (reference_id)
            JOIN reference_cutoffs c USING (reference_id, panel)
            ORDER BY p.panel DESC, p.detected_pct DESC
            """
        ).fetchall()
    finally:
        conn.close()


def load_reference(reference_id: str) -> Reference | None:
    """One healthy reference with its pairs, cut-offs and published performance."""
    conn = _get_connection()
    try:
        head = conn.execute(
            "SELECT * FROM tissue_references WHERE reference_id = ?", (reference_id,)
        ).fetchone()
        if head is None:
            return None

        def rows(table: str) -> list[sqlite3.Row]:
            return conn.execute(f"SELECT * FROM {table} WHERE reference_id = ?", (reference_id,)).fetchall()

        ref = Reference(**dict(head), pairs={p: {} for p in PANELS}, cutoffs={},
                        performance={p: [] for p in PANELS})
        for r in rows("reference_pairs"):
            ref.pairs[r["panel"]][r["hub_gene"], r["satellite_gene"]] = r
        for r in rows("reference_cutoffs"):
            ref.cutoffs[r["panel"]] = r
        for r in rows("reference_performance"):
            ref.performance[r["panel"]].append(dict(r))
        return ref
    finally:
        conn.close()


def load_disease_signatures() -> list[sqlite3.Row]:
    """Fetch the active signatures of the oracle (retired ones have active = 0)."""
    logger.info("[DB] Loading all disease SNT signatures.")
    conn = _get_connection()
    try:
        rows = conn.execute(
            """
            SELECT s.disease_name, s.hub_gene_id, s.satellite_gene_id,
                   s.expected_anomaly, g.chromosome, s.confidence_score,
                   d.evidence_tier
            FROM disease_snt_signatures s
            JOIN diseases d ON d.disease_name = s.disease_name
            JOIN genes g ON g.gene = s.hub_gene_id
            WHERE d.active = 1
            ORDER BY s.id
            """
        ).fetchall()
        logger.info("[DB] %d signatures loaded.", len(rows))
        return rows
    finally:
        conn.close()


def load_distinct_chromosomes() -> list[str]:
    """Return sorted list of chromosomes present in the baseline."""
    conn = _get_connection()
    try:
        rows = conn.execute(
            "SELECT DISTINCT g.chromosome FROM genes g JOIN baseline_network_reference b "
            "ON b.hub_gene = g.gene ORDER BY g.chromosome"
        ).fetchall()
        return [r["chromosome"] for r in rows]
    finally:
        conn.close()


# ── SNT Math ──────────────────────────────────────────────────────────────────

def _compute_z_score(r_patient: float, mean_healthy: float, std_healthy: float) -> float:
    """
    Z = (R_patient - μ) / σ
    Returns 0.0 if σ == 0 to avoid ZeroDivisionError.
    """
    if std_healthy == 0:
        return 0.0
    return (r_patient - mean_healthy) / std_healthy


def _score_pair(
    expression: dict[str, float], hub: str, sat: str, ref: sqlite3.Row, level: str,
) -> tuple[float, float] | None:
    """
    (Z, raw ratio) of one hub→satellite pair, or None when it cannot be measured.
    A gene absent from the panel is missing, not zero; a measured zero is scored.
    """
    hub_tpm, sat_tpm = expression.get(hub), expression.get(sat)
    if hub_tpm is None or sat_tpm is None:
        logger.warning(
            "[%s] %s ausente del panel — omitiendo %s→%s (faltante != cero medido).",
            level, hub if hub_tpm is None else sat, hub, sat,
        )
        return None
    if hub_tpm <= 0 and sat_tpm <= 0:
        logger.debug("[%s] %s→%s: ambos en 0 TPM, razón indefinida.", level, hub, sat)
        return None
    if ref["mean_log2_ratio"] is None:
        logger.debug("[%s] %s→%s sin baseline empírico, no se puntúa.", level, hub, sat)
        return None
    c = ref["log2_pseudocount"]
    z = _compute_z_score(
        math.log2((sat_tpm + c) / (hub_tpm + c)), ref["mean_log2_ratio"], ref["std_log2_ratio"]
    )
    return z, (sat_tpm / hub_tpm if hub_tpm > 0 else math.inf)


def _direction_ok(expected_anomaly: str, z_score: float) -> bool:
    """
    LEAPFROG requires Z > 0 and SATELLITE_CAPTURE Z < 0. HUB_COLLAPSE accepts both:
    the ratio rises if only the hub falls and drops if its targets fall with it.
    """
    if expected_anomaly == "LEAPFROG":
        return z_score > 0
    if expected_anomaly == "SATELLITE_CAPTURE":
        return z_score < 0
    return True


def _threshold(z_threshold: float | None) -> float:
    """Umbral de esta corrida, o el configurado por SNT_Z_THRESHOLD si no se indica."""
    return Z_THRESHOLD if z_threshold is None else z_threshold


def _classify_anomaly(
    z_score: float,
    ratio_patient: float,
    ratio_healthy: float,
    z_threshold: float | None = None,
) -> str:
    """
    Map a Z-score to an SNT anomaly type:
      LEAPFROG          : satellite decouples upward from hub (z >> +2.5)
      SATELLITE_CAPTURE : free gene drawn into hub control (z << -2.5)
      HUB_COLLAPSE      : hub loses global control of regulon (hub ratio collapses)
    """
    limit = _threshold(z_threshold)
    if z_score > limit:
        return "LEAPFROG"
    elif z_score < -limit:
        return "SATELLITE_CAPTURE"
    else:
        # Should not be called with |Z| ≤ threshold, but guard anyway
        return "HUB_COLLAPSE"


# ── Panel score — the measured result ─────────────────────────────────────────

def score_panels(expression: dict[str, float], reference: Reference) -> list[PanelScore]:
    """
    Count deviating pairs per panel and compare with that laboratory's cut-off.
    Always uses the |Z| the cut-offs were measured with, whatever the run's threshold.
    """
    scores = []
    for panel in PANELS:
        measured = {k: r for k, r in reference.pairs[panel].items() if r["mean_log2_ratio"] is not None}
        present = {k: r for k, r in measured.items() if k[0] in expression and k[1] in expression}
        deviating = []
        for (hub, sat), ref in present.items():
            scored = _score_pair(expression, hub, sat, ref, panel)
            if scored and abs(scored[0]) > reference.z_threshold:
                deviating.append((hub, sat, round(scored[0], 4)))
        cut, missing = reference.cutoffs[panel], len(measured) - len(present)
        above: Optional[bool] = len(deviating) >= cut["cut_pairs"]
        if not above and len(deviating) + missing >= cut["cut_pairs"]:
            above = None
        score = PanelScore(
            panel=panel, deviated=len(deviating), evaluable=len(measured), missing=missing,
            above_cut=above,
            **{k: cut[k] for k in ("cut_pairs", "healthy_above_cut_pct",
                                   "healthy_mean", "healthy_min", "healthy_max")},
            deviating_pairs=sorted(deviating, key=lambda d: -abs(d[2])),
            performance=reference.performance[panel],
        )
        scores.append(score)
        logger.info("[PANEL] %s vs %s: %d/%d pairs deviate, cut-off %d, %d missing → %s",
                    panel, reference.reference_id, score.deviated, score.evaluable,
                    score.cut_pairs, missing, score.verdict)
    return scores


def summarize_scores(reference: Reference, scores: list[PanelScore]) -> str:
    """One line for logs, notifications and the CLI."""
    return f"{reference.reference_id}: " + "; ".join(
        f"{PANELS[s.panel]} {s.deviated}/{s.evaluable} (cut-off {s.cut_pairs}, {s.verdict})" for s in scores)


# ── Level 1 — Clinical Triage ─────────────────────────────────────────────────

def run_level1_triage(
    expression: dict[str, float],
    z_threshold: float | None = None,
    baseline: dict[tuple[str, str], sqlite3.Row] | None = None,
) -> list[TriageMatch]:
    """
    Cross-reference patient expression against disease_snt_signatures.
    Returns confirmed and unconfirmed matches. baseline: healthy pairs of the chosen
    reference; without it, the original breast one (n=40).

    Complexity: O(K) where K = number of known disease-gene pairs.
    """
    logger.info("[LEVEL-1] Starting Clinical Triage...")
    signatures = load_disease_signatures()
    baseline = load_baseline_pairs() if baseline is None else baseline
    matches: list[TriageMatch] = []

    for sig in signatures:
        hub      = sig["hub_gene_id"]
        sat      = sig["satellite_gene_id"]
        disease  = sig["disease_name"]
        expected = sig["expected_anomaly"]
        chrom    = sig["chromosome"]
        conf     = sig["confidence_score"]
        tier     = sig["evidence_tier"]

        ref = baseline.get((hub, sat))
        if ref is None:
            logger.warning(
                "[LEVEL-1] Firma activa %s (%s→%s) sin par en el baseline: no se evalúa.",
                disease, hub, sat,
            )
            continue

        scored = _score_pair(expression, hub, sat, ref, "LEVEL-1")
        if scored is None:
            continue
        z, _ = scored
        confirmed = abs(z) > _threshold(z_threshold) and _direction_ok(expected, z)

        match = TriageMatch(
            disease_name=disease,
            hub_gene=hub,
            satellite_gene=sat,
            chromosome=chrom,
            expected_anomaly=expected,
            confidence_score=conf,
            detected_z_score=round(z, 4),
            confirmed=confirmed,
            evidence_tier=tier,
        )
        matches.append(match)

        status = "✓ CONFIRMED" if confirmed else "  tentative"
        logger.info(
            "[LEVEL-1] %s | Disease=%-35s Hub=%-8s Sat=%-10s Z=%+.3f %s",
            chrom, disease, hub, sat, z, status,
        )

    confirmed_count = sum(1 for m in matches if m.confirmed)
    logger.info(
        "[LEVEL-1] Triage complete. %d/%d signatures confirmed.", confirmed_count, len(matches)
    )
    return matches


# ── Level 2 — Deep Block Scanner ─────────────────────────────────────────────

def run_level2_block_scanner(
    expression: dict[str, float],
    already_reported: set[tuple[str, str]],
    z_threshold: float | None = None,
    baseline: dict[tuple[str, str], sqlite3.Row] | None = None,
) -> list[SNTAnomaly]:
    """
    Chromosome-by-chromosome Z-Score sweep.
    Loads one chromosome block at a time, scores every hub-satellite pair,
    releases memory, then moves to the next chromosome.

    Returns orphan anomalies not covered by Level-1 disease signatures.
    """
    logger.info("[LEVEL-2] Starting Deep Block Scanner...")
    chromosomes = load_distinct_chromosomes()
    logger.info("[LEVEL-2] %d chromosome blocks to scan: %s", len(chromosomes), chromosomes)

    orphans: list[SNTAnomaly] = []
    total_pairs  = 0
    total_anomalies = 0

    for chrom in chromosomes:
        logger.info("[LEVEL-2] ▶ Scanning block: %s", chrom)
        block = load_baseline_for_chromosome(chrom)

        block_anomalies = 0
        for pair in block:
            hub = pair["hub_gene"]
            sat = pair["satellite_gene"]
            total_pairs += 1

            # Skip if already confirmed by Level-1
            if (hub, sat) in already_reported:
                logger.debug("[LEVEL-2] Pair %s→%s already in L1 report, skipping.", hub, sat)
                continue

            ref = pair if baseline is None else baseline.get((hub, sat))
            scored = _score_pair(expression, hub, sat, ref, "LEVEL-2") if ref is not None else None
            if scored is None:
                continue
            z, r_patient = scored
            # Razón sana típica: media geométrica, coherente con el Z en log2
            r_healthy = 2 ** ref["mean_log2_ratio"]

            if abs(z) > _threshold(z_threshold):
                atype = _classify_anomaly(z, r_patient, r_healthy, z_threshold)
                anomaly = SNTAnomaly(
                    hub_gene=hub,
                    satellite_gene=sat,
                    chromosome=chrom,
                    z_score=round(z, 4),
                    ratio_patient=round(r_patient, 5),
                    ratio_healthy=round(r_healthy, 5),
                    anomaly_type=atype,
                    source="ORPHAN_L2",
                )
                orphans.append(anomaly)
                block_anomalies += 1
                total_anomalies += 1
                logger.warning(
                    "[LEVEL-2]   ORPHAN ANOMALY | %s | %s→%s | Z=%+.3f | Type=%s",
                    chrom, hub, sat, z, atype,
                )

        logger.info(
            "[LEVEL-2] ✓ Block %s complete. %d pairs scanned, %d anomalies.",
            chrom, len(block), block_anomalies,
        )
        # Explicitly release block from memory
        del block

    logger.info(
        "[LEVEL-2] Deep scan complete. %d total pairs, %d orphan anomalies detected.",
        total_pairs, total_anomalies,
    )
    return orphans


# ── LLM Integration ───────────────────────────────────────────────────────────

def _build_llm_prompt(
    patient_id: str,
    clinical_notes: str,
    triage_matches: list[TriageMatch],
    orphan_anomalies: list[SNTAnomaly],
    aco_results: list["ACOAResult"] | None = None,
    z_threshold: float | None = None,
    *,
    reference: Reference,
    panel_scores: list[PanelScore],
    samples: list[DatedSample] | None = None,
) -> str:
    """Construct the structured medical prompt for Claude — includes ACO-A frame.

    SECURITY NOTE: This function embeds PHI (patient_id + clinical_notes) into
    the prompt string. Never log the `prompt` variable directly. Log only
    len(prompt) or a hash. Controlled by SNT_LOG_LEVEL=INFO in production.
    """
    confirmed = [m for m in triage_matches if m.confirmed]
    tentative = [m for m in triage_matches if not m.confirmed]

    def strongest(items: list, z: str, n: int) -> list:
        """Las n de mayor |Z|, por tamaño del texto; el total va siempre en el título."""
        return sorted(items, key=lambda i: -abs(getattr(i, z)))[:n]

    confirmed_text = "\n".join(
        f"  - {m.disease_name} (Hub: {m.hub_gene} → Sat: {m.satellite_gene}, "
        f"Z={m.detected_z_score:+.3f}, evidence: {m.evidence_tier})"
        for m in confirmed
    ) or "  None."

    tentative_text = "\n".join(
        f"  - {m.disease_name} (Z={m.detected_z_score:+.3f})"
        for m in strongest(tentative, "detected_z_score", 5)
    ) or "  None."

    orphan_text = "\n".join(
        f"  - {a.chromosome} | {a.hub_gene}→{a.satellite_gene} | "
        f"Z={a.z_score:+.3f} | Type={a.anomaly_type}"
        for a in strongest(orphan_anomalies, "z_score", 10)
    ) or "  None."

    # Build ACO-A section
    aco_text = "  None (snapshot-only analysis)."
    if aco_results:
        lines = []
        for a in aco_results:
            n_post = a.n_fit_points
            if a.delta != a.delta:
                delta_str = "N/A"
            elif not a.fit_is_informative:
                delta_str = f"{a.delta:.3f} (R² no informativo: {n_post} puntos, 2 parámetros)"
            else:
                delta_str = f"{a.delta:.3f} (R²={a.delta_r2:.2f}, n={n_post})"
            line = (
                f"  - Hub={a.hub_gene} | Mode={a.collapse_mode} | "
                f"Δ={delta_str} | F={a.friction_index:.2f} "
                f"(φ proxy, umbral de diseño 0.5, no calibrado) | "
                f"Trigger={a.trigger} | Floor={'yes' if a.has_floor else 'no'} | "
                f"Absorber={a.absorber_gene} (+{a.absorber_delta_tpm:.1f} TPM)\n"
                f"    → {a.mode_description}"
            )
            lines.append(line)
        aco_text = "\n".join(lines)

    panel_lines = []
    for s in panel_scores:
        panel_lines.append(
            f"  - {PANELS[s.panel]}: {s.deviated} of {s.evaluable} pairs deviate; cut-off {s.cut_pairs}; "
            f"{s.verdict} ({s.missing} pairs missing from the sample). Healthy controls: mean "
            f"{s.healthy_mean:g}, range {s.healthy_min:g}-{s.healthy_max:g}; "
            f"{s.healthy_above_cut_pct:g}% of them exceed the cut-off.")
        panel_lines += [
            f"      Known performance in {p['disease']} (n={p['n_cases']}): detects "
            f"{p['detected_pct']:g}% of cases, AUC {p['auc']:g}." for p in s.performance
        ] or ["      No unbiased performance available for this list in this reference."]
    panel_text = "\n".join(panel_lines)

    followup = ""
    if samples:
        followup = "\n=== SAMPLES OVER TIME (same person, same reference) ===\n" + "\n".join(
            f"  - Day {s.day:g}: " + "; ".join(
                f"{PANELS[p.panel]} {p.deviated} of {p.evaluable} deviate, {p.missing} missing, {p.verdict}"
                for p in s.scores) for s in samples
        ) + ("\nHow much this count varies between two samples of one healthy person has NOT been measured."
             "\nReport the counts by day in the summary; do not call a change improvement, worsening or"
             "\nresponse to treatment.\n")

    return f"""You are a senior clinical geneticist specialising in functional genomics and 
topological network analysis. Your task is to generate a clear, structured medical report 
based on the SNT (Shadow Node Theory) analysis results below.

PATIENT: {patient_id}
CLINICAL NOTES: {clinical_notes}

=== MEASUREMENT FRAME θ (SNT v2.7.1 — tela de incertidumbre, Axioma 0.2) ===
- B (base): L = log2(R), R = TPM(satélite)/TPM(hub) por par hub-satélite
- V (variables/proxy): m = R, proxy declarado; u = NULL por diseño (no se
  inventa un tercer eje)
- ρ (resolución): {f"{len(samples)} muestras por fecha" if samples else "1 sección transversal por paciente"}
- W (ventana): {f"día {samples[0].day:g} a día {samples[-1].day:g}" if samples else "un punto temporal — sin trayectoria longitudinal"}
- λ (umbral): |Z| > {_threshold(z_threshold):g} contra {reference.n_healthy} controles sanos de
  {reference.tissue} medidos por {reference.source} (referencia {reference.reference_id}: {reference.control};
  {reference.processing}). Solo vale si la muestra es de ese tejido y ese laboratorio.
Lo reportado es una sombra Π_θ bajo ESTE marco: distinta patología puede
producir la misma sombra. Cita siempre el Z medido y el tier de evidencia
(CURATED_LITERATURE = firma curada de literatura, sin calibración de cohortes).
LÍMITE MEDIDO: las firmas NO son específicas de enfermedad; tumores de otros
tejidos y parte del tejido sano también las activan. Preséntalas como pares
hub-satélite desregulados compatibles con la firma, NUNCA como diagnóstico.
NO reportes la columna legacy de "confidence" como probabilidad.

LA TEORÍA ES HIPÓTESIS: no se ha demostrado que la conexión hub→satélite aporte más
que pares armados al azar con los mismos genes. No afirmes causalidad entre ellos.

=== MAIN RESULT — NUMBER OF DEVIATING PAIRS (|Z| > {reference.z_threshold:g}) ===
{panel_text}
Above the cut-off = more altered than 95% of that laboratory's healthy controls; it does
not say which disease. Below the cut-off does NOT rule out disease: see the detection rates.
{followup}
=== SNT TWO-LEVEL ANALYSIS RESULTS ===

LEVEL 1 — CONFIRMED DISEASE SIGNATURES (|Z| > {_threshold(z_threshold):g}):
{confirmed_text}

LEVEL 1 — TENTATIVE MATCHES (sub-threshold, or deviating against the signature's direction;
{len(tentative)} in total, the {min(5, len(tentative))} with the largest |Z| listed):
{tentative_text}

LEVEL 2 — ORPHAN ANOMALIES (deviating pairs not explained by a confirmed signature;
{len(orphan_anomalies)} in total, the {min(10, len(orphan_anomalies))} with the largest |Z| listed):
{orphan_text}

ACO-A — ORBITAL COLLAPSE ANALYSIS (b⊥Δ framework):
{aco_text}

=== REPORT INSTRUCTIONS ===
Generate a professional medical report with the following sections:
1. EXECUTIVE SUMMARY (2-3 sentences, plain language; start with the MAIN RESULT
   and its known performance)
2. CONFIRMED FINDINGS (explain each dysregulated pair in clinical terms;
   state its evidence tier and that the signature is not a diagnosis)
3. ORPHAN ANOMALIES (describe them as deviating pairs; they are not validated biomarkers)
4. FUNCTIONAL INTERPRETATION (name the altered pathways. The types only give the direction
   of the ratio, never a mechanism or an order in time: LEAPFROG = the satellite is high
   relative to its hub, Z > 0; SATELLITE_CAPTURE = the satellite is low relative to its hub,
   Z < 0; HUB_COLLAPSE = label of the curated signature, either sign. A high ratio may come
   from a high satellite or from a low hub: do not say which, nor that a pathway is
   activated or inhibited)
5. NEXT STEPS (verify the sample and its reference; clinical decisions follow standard care.
   Do not recommend genetic tests, treatments or referrals because of these pairs)
6. ACO-A ORBITAL COLLAPSE (only if data present; 2-3 sentences): exploratory and uncalibrated.
   List each hub once with its mode and Δ. Do not present it as
   a finding, do not infer speed, friction or protective mechanisms, and if the absorber is
   "unknown" say only that none was identified
7. DISCLAIMER

Be precise, evidence-based, and avoid speculative language beyond the data provided.
Keep the whole report under 600 words: short sentences, no repeated caveats, no extra sections.
Write it in the language of the CLINICAL NOTES, or in English if there are none.
"""


def llm_status() -> tuple[bool, str]:
    """(configured, provider · model) of the AI report, for the interface."""
    if OPENCODE_URL:
        return bool(OPENCODE_PASSWORD), f"OpenCode · {LLM_MODEL}"
    return bool(OPENROUTER_KEY), f"OpenRouter · {LLM_MODEL}"


def _ask_opencode(prompt: str, fast: bool = False) -> str:
    """
    One stateless text generation in OpenCode: no session, no tools, nothing stored.
    Never use its session routes here: those run an agent that can execute commands,
    and the prompt carries free text written by the user.
    fast: the model's variant without reasoning.
    """
    provider, _, model = LLM_MODEL.partition("/")
    choice = {"providerID": provider, "id": model, **({"variant": OPENCODE_FAST_VARIANT} if fast else {})}
    for attempt in range(OPENCODE_ATTEMPTS):
        resp = requests.post(
            f"{OPENCODE_URL}/api/experimental/generate/text",
            auth=("opencode", OPENCODE_PASSWORD),
            json={"model": choice, "prompt": prompt},
            timeout=OPENCODE_TIMEOUT,
        )
        # Recién arrancado responde 404 mientras carga su catálogo de modelos.
        if resp.status_code != 404 or attempt == OPENCODE_ATTEMPTS - 1:
            break
        logger.info("[LLM] Model not in the OpenCode catalogue yet. Retrying.")
        time.sleep(3)
    resp.raise_for_status()
    return resp.json()["data"]["text"]


_NUMBER = re.compile(r"(?<![\w.,])\d+[.,]\d+(?![.,]?\d)")


def _foreign_letters(text: str) -> set[str]:
    """Letters outside the Latin and Greek scripts (the model sometimes drops them in)."""
    return {c for c in text if c.isalpha()
            and not unicodedata.name(c, "").startswith(("LATIN", "GREEK", "MICRO", "FEMININE", "MASCULINE", "MODIFIER"))}


def check_report(text: str, prompt: str) -> list[str]:
    """
    What in the AI report does not come from the analysis: letters of another script and
    decimal figures that are not in the text sent, even rounded. It does not check meaning.
    """
    problems = []
    foreign = _foreign_letters(text) - set(prompt)
    if foreign:
        problems.append("characters of another script: " + " ".join(sorted(foreign)))
    sent = {float(n.replace(",", ".")) for n in _NUMBER.findall(prompt)}
    unknown = []
    for n in dict.fromkeys(_NUMBER.findall(text)):
        value, decimals = float(n.replace(",", ".")), len(re.split("[.,]", n)[1])
        if not any(abs(value - s) <= 0.5 * 10 ** -decimals + 1e-9 for s in sent):
            unknown.append(n)
    if unknown:
        problems.append("figures not found in the results: " + "; ".join(unknown))
    return problems


def _write_report(prompt: str, simple: bool) -> str:
    """
    AI report, checked. A simple result goes to the fast mode; if that fails the check, or
    the model has no such mode, it is written again with reasoning. A slow report that
    fails the check is shown with a note, not hidden.
    """
    if not OPENCODE_URL:
        text = _ask_openrouter(prompt)
    else:
        text = ""
        if simple:
            try:
                text = _ask_opencode(prompt, fast=True)
            except requests.exceptions.HTTPError as exc:
                if exc.response.status_code != 400:
                    raise
                logger.info("[LLM] The model has no fast mode. Using the full one.")
        if not text.strip() or check_report(text, prompt):
            if text:
                logger.warning("[LLM] The fast report failed the check. Writing it again in full mode.")
            text = _ask_opencode(prompt)
    problems = check_report(text, prompt)
    if problems:
        logger.warning("[LLM] The report has %d point(s) to review.", len(problems))
        text = "> 🔎 **Automatic check — review before using:** " + ". ".join(problems) + ".\n\n" + text
    return text


def _opencode_reason(resp: requests.Response) -> str:
    """What to check, from the error OpenCode reports."""
    try:
        body = resp.json()
    except ValueError:
        body = {}
    reason = body.get("reason") or body.get("_tag") or "unknown"
    return {
        "UnauthorizedError": "OPENCODE_SERVER_PASSWORD does not match the server's.",
        "ModelNotFoundError": f"model {LLM_MODEL} not available; check OPENCODE_MODEL and NVIDIA_API_KEY.",
        "authentication": "the provider rejected its key; check NVIDIA_API_KEY.",
        "rate_limit": "the provider's usage limit was reached; retry later.",
    }.get(reason, f"{reason}.")


def _ask_openrouter(prompt: str) -> str:
    resp = requests.post(
        "https://openrouter.ai/api/v1/chat/completions",
        headers={
            "Authorization":  f"Bearer {OPENROUTER_KEY}",
            "Content-Type":   "application/json",
            "HTTP-Referer":   "https://snt-genomic-agent.local",
            "X-Title":        "SNT Genomic Topologic Analyzer",
        },
        json={
            "model": LLM_MODEL,
            "max_tokens": 2048,
            "messages": [{"role": "user", "content": prompt}],
        },
        timeout=60,
    )
    resp.raise_for_status()
    return resp.json()["choices"][0]["message"]["content"]


def call_llm_for_diagnosis(
    patient_id: str,
    clinical_notes: str,
    triage_matches: list[TriageMatch],
    orphan_anomalies: list[SNTAnomaly],
    aco_results: list[ACOAResult] | None = None,
    z_threshold: float | None = None,
    *,
    reference: Reference,
    panel_scores: list[PanelScore],
    samples: list[DatedSample] | None = None,
) -> str:
    """
    Send the genomic analysis context to the configured AI provider.
    Returns the model's medical diagnosis text.
    """
    logger.info("[LLM] Building diagnosis prompt for patient %s.", _log_pid(patient_id))

    configured, label = llm_status()
    if not configured:
        missing = "OPENCODE_SERVER_PASSWORD" if OPENCODE_URL else "OPENCODE_URL or OPENROUTER_API_KEY"
        logger.warning("[LLM] %s not set. Returning stub diagnosis.", missing)
        return (
            f"⚠️  AI report unavailable: {missing} not configured.\n"
            "Set the environment variable and restart the stack to enable AI-powered reports."
        )

    prompt = _build_llm_prompt(
        patient_id, clinical_notes, triage_matches, orphan_anomalies, aco_results, z_threshold,
        reference=reference, panel_scores=panel_scores, samples=samples,
    )
    logger.debug("[LLM] Prompt length: %d characters.", len(prompt))

    logger.info("[LLM] Sending request to %s.", label)
    try:
        # Sin pares sueltos ni seguimiento hay poco que explicar: basta el modo rápido.
        diagnosis = _write_report(prompt, simple=not orphan_anomalies and not samples)
        logger.info("[LLM] Diagnosis received (%d chars).", len(diagnosis))
        if not diagnosis.strip():
            return "⚠️  The LLM returned an empty report. Please retry."
        return diagnosis

    except requests.exceptions.Timeout:
        logger.error("[LLM] Request timed out.")
        return "⚠️  LLM request timed out. Please retry."
    except requests.exceptions.HTTPError as exc:
        logger.error("[LLM] HTTP error: %s", exc)
        if OPENCODE_URL:
            return f"⚠️  OpenCode error (HTTP {exc.response.status_code}): {_opencode_reason(exc.response)}"
        return f"⚠️  LLM API error: {exc}"
    except requests.exceptions.RequestException as exc:
        # Sin red, DNS, TLS, respuesta no-JSON…: el análisis SNT ya está hecho y
        # no debe perderse porque falle el proveedor del LLM.
        logger.error("[LLM] Request failed (%s): %s", type(exc).__name__, exc)
        return f"⚠️  LLM unreachable ({type(exc).__name__}). SNT analysis is still valid; please retry."
    except (KeyError, IndexError, TypeError) as exc:
        logger.error("[LLM] Unexpected response structure: %s", exc)
        return f"⚠️  LLM response parsing error: {exc}"


# ── Mock Notification Services ────────────────────────────────────────────────

def _post_mock(endpoint: str, payload: dict[str, Any]) -> str:
    """POST to a mock service. Returns the response ID string."""
    url = f"{MOCK_SERVICE_URL}{endpoint}"
    logger.info("[NOTIFY] Calling mock service: POST %s", url)
    try:
        resp = requests.post(url, json=payload, timeout=15)
        resp.raise_for_status()
        data = resp.json()
        response_id = data.get("id", data.get("message_id", "unknown"))
        # SECURITY: el cuerpo repite el asunto, que lleva el ID del paciente.
        logger.info("[NOTIFY] Mock response ID: %s", response_id)
        return response_id
    except requests.exceptions.RequestException as exc:
        logger.error("[NOTIFY] Mock service call failed (%s): %s", url, exc)
        return f"MOCK_ERROR:{exc}"


def notify_jira(patient_id: str, summary: str, description: str, above_cut: bool) -> str:
    payload = {
        "project": "GENOMICS",
        "summary": f"[SNT] Patient {patient_id} — {summary}",
        "description": description,
        # La prioridad sale del corte medido, no de las firmas: estas también se
        # activan en tejido sano.
        "priority": "High" if above_cut else "Medium",
        "labels": ["genomics", "snt-agent", "automated"],
    }
    return _post_mock("/jira/create_ticket", payload)


def notify_slack(patient_id: str, summary: str, signature_count: int, orphan_count: int) -> str:
    payload = {
        "channel": "#genomics-alerts",
        "text": (
            f"🧬 *SNT Agent* | Patient `{patient_id}` | {summary} | "
            f"Deviating signature pairs: *{signature_count}* | "
            f"Orphan anomalies: *{orphan_count}*"
        ),
    }
    return _post_mock("/slack/notify_team", payload)


def notify_email(patient_id: str, llm_summary: str) -> str:
    payload = {
        "to":      "oncology-team@hospital.local",
        "subject": f"SNT Genomic Report — Patient {patient_id}",
        "body":    llm_summary[:500] + "... [truncated]",
    }
    return _post_mock("/email/notify_reporter", payload)


def notify_telegram(message: str) -> bool:
    """Send a REAL Telegram message via Bot API."""
    if not TELEGRAM_TOKEN or not TELEGRAM_CHAT_ID:
        logger.warning("[TELEGRAM] Credentials not configured. Skipping real notification.")
        return False

    url = f"https://api.telegram.org/bot{TELEGRAM_TOKEN}/sendMessage"
    payload = {
        "chat_id":    TELEGRAM_CHAT_ID,
        "text":       message,
        "parse_mode": "Markdown",
    }
    logger.info("[TELEGRAM] Sending real Telegram notification to chat %s.", TELEGRAM_CHAT_ID)
    try:
        resp = requests.post(url, json=payload, timeout=10)
        resp.raise_for_status()
        logger.info("[TELEGRAM] Message sent successfully.")
        return True
    except requests.exceptions.RequestException as exc:
        # SECURITY: no registrar `exc` — su texto incluye la URL con el token del bot.
        status = exc.response.status_code if exc.response is not None else "n/a"
        logger.error(
            "[TELEGRAM] Telegram notification failed: %s (HTTP %s)",
            type(exc).__name__, status,
        )
        return False



# ── ACO-A Engine ──────────────────────────────────────────────────────────────

def load_timeseries(patient_id: str, gene_id: str) -> tuple[list[float], list[float]]:
    """Fetch (timepoints, tpm_values) for a gene from timeseries table."""
    conn = _get_connection()
    try:
        rows = conn.execute(
            """
            SELECT timepoint, tpm_value
            FROM patient_expression_timeseries
            WHERE patient_id = ? AND gene_id = ?
            ORDER BY timepoint ASC
            """,
            (patient_id, gene_id),
        ).fetchall()
        if not rows:
            return [], []
        taus = [r["timepoint"] for r in rows]
        tpms = [r["tpm_value"]  for r in rows]
        return taus, tpms
    finally:
        conn.close()


def anchor_series(
    days: list[float], tpms: list[float], healthy_tpm: float,
) -> tuple[list[float], bool]:
    """
    Days since the first sample → τ, with τ = 0 at the first sample where the hub is below
    10% of its healthy mean (functional extinction). (days, False) if that never happens.
    """
    for day, tpm in zip(days, tpms):
        if tpm < EXTINCTION_FRACTION * healthy_tpm:
            return [d - day for d in days], True
    return days, False


def compute_friction_index(expression: dict[str, float]) -> float:
    """
    F = mean(TPM_friction_genes) / 100.0, clamped [0, 1].
    F > 0.5 → high friction (Regulated Decay)
    F ≤ 0.5 → low friction (Cliff / Cracquelure risk)
    """
    vals = [expression.get(g, 0.0) for g in FRICTION_GENES if expression.get(g, 0.0) > 0]
    if not vals:
        return 0.0
    return min(1.0, sum(vals) / len(vals) / 100.0)


def _power_law(tau: float, c: float, delta: float) -> float:
    """A(τ) = c · |τ|^Δ  (τ > 0 post-extinction)"""
    import math
    if tau <= 0:
        return c
    return c * (tau ** delta)


def fit_delta(taus: list[float], tpms: list[float]) -> tuple[float, float]:
    """
    Fit A(τ) = c · τ^Δ on post-extinction data (τ > 0).
    Returns (Δ, R²). Returns (float('nan'), 0.0) if insufficient data.
    """
    import math
    import numpy as np

    post = [(t, v) for t, v in zip(taus, tpms) if t > 0 and v > 0]
    if len(post) < 2:
        return float("nan"), 0.0

    ts = np.array([p[0] for p in post], dtype=float)
    vs = np.array([p[1] for p in post], dtype=float)

    if not SCIPY_OK:
        # Fallback: log-linear regression for power law
        log_t = np.log(ts)
        log_v = np.log(vs)
        delta_est = np.polyfit(log_t, log_v, 1)[0]
        ss_res = np.sum((log_v - np.polyval(np.polyfit(log_t, log_v, 1), log_t)) ** 2)
        ss_tot = np.sum((log_v - np.mean(log_v)) ** 2)
        r2 = 1 - ss_res / ss_tot if ss_tot > 0 else 0.0
        return float(delta_est), float(r2)

    try:
        popt, _ = curve_fit(
            lambda t, c, d: c * np.power(t, d),
            ts, vs,
            p0=[vs[0], -0.5],
            maxfev=5000,
        )
        c_fit, delta_fit = popt
        v_pred = c_fit * np.power(ts, delta_fit)
        ss_res = np.sum((vs - v_pred) ** 2)
        ss_tot = np.sum((vs - np.mean(vs)) ** 2)
        r2 = 1 - ss_res / ss_tot if ss_tot > 0 else 0.0
        return float(delta_fit), float(r2)
    except Exception:
        return float("nan"), 0.0


def classify_collapse_mode(
    friction_index: float,
    trigger: str,
    has_floor: bool,
    taus: list[float],
    tpms: list[float],
) -> str:
    """
    Classify collapse mode per ACO-A taxonomy:
      friction × trigger × floor → mode
    """
    if friction_index > 0.5:
        return "Regulated_Orbital_Decay"

    # Low friction branch
    if len(tpms) >= 2:
        # Check if magnitude is bounded (logistic — e.g. frequency-domain collapse)
        max_tpm = max(tpms)
        min_tpm = min(tpms)
        if max_tpm > 0 and (max_tpm - min_tpm) / max_tpm < 0.3:
            return "Logistic_Sweep"

    if trigger == "gradual":
        return "Cracquelure_Decay"
    else:
        # Abrupt
        if has_floor:
            return "Floor_Arrested"
        else:
            return "Catastrophic_Cliff"


def find_absorber(
    hub_gene: str,
    expression_t0: dict[str, float],
    expression_tfinal: dict[str, float],
) -> tuple[str, float]:
    """
    Find the gene with the largest TPM gain when the hub collapses.
    This is the absorber — the node capturing the hub's regulatory mass.
    Returns (absorber_gene, delta_tpm).
    """
    best_gene  = "unknown"
    best_delta = 0.0
    # Only look at genes that were satellites of this hub in the baseline
    conn = _get_connection()
    try:
        rows = conn.execute(
            "SELECT satellite_gene FROM baseline_network_reference WHERE hub_gene = ?",
            (hub_gene,),
        ).fetchall()
        satellites = {r["satellite_gene"] for r in rows}
    finally:
        conn.close()

    # Un gen que falta en una muestra no es un cero: no se compara.
    for gene in satellites & expression_t0.keys() & expression_tfinal.keys():
        delta = expression_tfinal[gene] - expression_t0[gene]
        if delta > best_delta:
            best_delta = delta
            best_gene  = gene

    return best_gene, best_delta


def run_aco_analysis(
    patient_id: str,
    confirmed_collapses: list[TriageMatch],
    expression: dict[str, float],
    baseline: dict[tuple[str, str], sqlite3.Row],
    dated: bool = False,
) -> list[ACOAResult]:
    """
    For each confirmed HUB_COLLAPSE, compute ACO-A frame:
      - Load timeseries for the hub gene
      - Fit Δ from post-extinction data
      - Classify collapse mode
      - Identify absorber gene

    Falls back to qualitative mode if only snapshot available.
    dated: this sample belongs to the patient's follow-up, so its dated samples are the series.
    """
    logger.info("[ACO-A] Starting ACO-A analysis for %d collapsed hubs...",
                len(confirmed_collapses))
    results: list[ACOAResult] = []

    stored_days = [day for day, _ in load_samples(patient_id)]
    sample_days = stored_days if dated and len(stored_days) > 1 else []
    friction_index = compute_friction_index(expression)
    logger.info("[ACO-A] Friction index F=%.3f (%s)",
                friction_index,
                "HIGH" if friction_index > 0.5 else "LOW")

    for match in confirmed_collapses:
        if match.expected_anomaly != "HUB_COLLAPSE":
            continue

        hub = match.hub_gene
        logger.info("[ACO-A] Analyzing hub: %s (Disease: %s)", hub, match.disease_name)

        healthy_tpm = next((r["hub_mean_tpm"] for (h, _), r in baseline.items()
                            if h == hub and r["hub_mean_tpm"] is not None), None)

        # Load timeseries. Dated samples count days from the first one: they need τ = 0 first
        taus, tpms = load_timeseries(patient_id, hub)
        collapsed = True
        if sample_days:
            if healthy_tpm is None:
                taus, tpms = [], []
            else:
                taus, collapsed = anchor_series(taus, tpms, healthy_tpm)
        elif stored_days:   # una muestra suelta no se mezcla con un seguimiento guardado
            taus, tpms = [], []
        has_timeseries = len(taus) >= 2

        # Determine trigger: abrupt if TPM drop > 50% between two consecutive samples
        # (the first two, or the ones around the extinction in dated samples)
        trigger = "gradual"
        if has_timeseries and not collapsed:
            trigger = "none"
        elif has_timeseries:
            step = max(1, taus.index(0)) if sample_days else 1
            drop_pct = (tpms[step - 1] - tpms[step]) / tpms[step - 1] if tpms[step - 1] > 0 else 0
            trigger  = "abrupt" if drop_pct > 0.5 else "gradual"
        else:
            # Infer from Z-score magnitude
            trigger = "abrupt" if abs(match.detected_z_score) > 4.0 else "gradual"

        # Floor: final TPM > 5% of initial?
        has_floor = False
        if has_timeseries:
            has_floor = tpms[-1] > 0.05 * tpms[0]
        elif healthy_tpm is not None:
            # Snapshot proxy: current TPM > 5% of the hub's healthy mean in this tissue
            has_floor = expression.get(hub, 0.0) > 0.05 * healthy_tpm

        # Fit Δ and classify: without collapse there is nothing to fit
        if has_timeseries and not collapsed:
            delta, delta_r2, mode = float("nan"), 0.0, "Not_Collapsed"
        else:
            delta, delta_r2 = fit_delta(taus, tpms) if has_timeseries else (float("nan"), 0.0)
            mode = classify_collapse_mode(friction_index, trigger, has_floor, taus, tpms)

        # Find absorber: first vs last sample, or the demo's snapshot vs the end of its series
        expr_t0 = expr_tfinal = expression
        if sample_days:
            expr_t0 = load_sample_expression(patient_id, sample_days[0])
            expr_tfinal = load_sample_expression(patient_id, sample_days[-1])
        elif has_timeseries:
            expr_tfinal = load_sample_expression(patient_id, max(taus)) or expression

        absorber, absorber_dtpm = find_absorber(hub, expr_t0, expr_tfinal)

        result = ACOAResult(
            hub_gene        = hub,
            tau_points      = taus,
            tpm_values      = tpms,
            delta           = delta,
            delta_r2        = delta_r2,
            friction_index  = friction_index,
            has_floor       = has_floor,
            trigger         = trigger,
            collapse_mode   = mode,
            absorber_gene   = absorber,
            absorber_delta_tpm = absorber_dtpm,
            mode_description = COLLAPSE_MODES.get(mode, mode),
        )
        results.append(result)

        delta_str = f"{delta:.3f}" if delta == delta else "N/A"
        r2_str = f"{delta_r2:.2f}" if result.fit_is_informative else "not informative"
        logger.info(
            "[ACO-A] Hub=%-8s Mode=%-28s F=%.2f Δ=%s R²=%s Absorber=%s (+%.1f TPM)",
            hub, mode, friction_index, delta_str, r2_str, absorber, absorber_dtpm,
        )

    logger.info("[ACO-A] ACO-A analysis complete. %d hubs processed.", len(results))
    return results

# ── Master Orchestrator ───────────────────────────────────────────────────────

def analyze_sample(
    patient_id: str,
    clinical_notes: str,
    csv_content: Optional[str] = None,
    z_threshold: Optional[float] = None,
    reference_id: Optional[str] = None,
    sample_day: Optional[float] = None,
) -> AnalysisReport:
    """
    Everything that does not need the AI; it takes less than a second.

    1. Guardrails check
    2. Healthy reference of the sample's tissue and laboratory, then expression data
    3. Panel score against that reference's cut-off; Level 1 — Clinical Triage
    4. Level 2 — Deep Block Scanner, and ACO-A

    reference_id is mandatory except for the demo patient (breast): assuming a tissue
    would flag healthy samples of any other one.
    sample_day: days since the patient's first sample. With two or more dated samples the
    report compares them, and ACO-A uses them as its time series.
    Returns the report without its AI text: write_report_and_notify adds it.
    """
    report = AnalysisReport(patient_id=patient_id)

    logger.info("=" * 70)
    logger.info("[PIPELINE] Starting SNT Analysis | Patient: %s", _log_pid(patient_id))
    logger.info("=" * 70)

    # Step 0: Guardrails
    is_safe, reason = verify_guardrails(clinical_notes)
    if not is_safe:
        logger.warning("[PIPELINE] Input rejected by guardrails: %s", reason)
        report.error = reason
        return report

    if reference_id is None and patient_id == DEMO_PATIENT and not csv_content:
        reference_id = DEMO_REFERENCE
    reference = load_reference(reference_id) if reference_id else None
    if reference is None:
        report.error = (
            f"Unknown healthy reference '{reference_id}'." if reference_id else
            "Choose the healthy reference: the tissue of the sample and the laboratory that measured it."
        )
        logger.error("[PIPELINE] %s", report.error)
        return report
    report.reference = reference
    baseline = reference.pairs["SNT"]

    # Step 1: Load expression
    if sample_day is not None:
        others = {r for _, r in load_samples(patient_id)} - {reference.reference_id}
        if not csv_content or patient_id == DEMO_PATIENT:
            report.error = "The day of the sample needs the CSV of that sample, under the patient's own ID."
        elif not 0 <= sample_day < float("inf"):
            report.error = "The day of the sample must be 0 or more: days since the first sample."
        elif others:
            # Con dos laboratorios, el cambio entre fechas sería del laboratorio y no de la persona.
            report.error = (f"This patient's earlier samples use the reference {', '.join(sorted(others))}. "
                            "Samples can only be compared over time with one same reference.")
        if report.error:
            logger.error("[PIPELINE] Dated sample rejected.")
            return report
    if csv_content:
        logger.info("[PIPELINE] CSV provided. Ingesting %d chars of RNA-seq data.", len(csv_content))
        ingest_csv_expression(patient_id, csv_content,
                              (sample_day, reference.reference_id) if sample_day is not None else None)
    report.sample_day = sample_day

    expression = load_patient_expression(patient_id)
    if not expression:
        msg = f"No expression data found for patient '{patient_id}'. Upload a CSV or use DEMO-PX-001."
        logger.error("[PIPELINE] No expression data for patient %s.", _log_pid(patient_id))
        report.error = msg
        return report

    logger.info("[PIPELINE] Expression profile loaded: %d genes.", len(expression))

    logger.info("[PIPELINE] ── PANEL SCORE ────────────────────────────")
    report.panel_scores = score_panels(expression, reference)
    if sample_day is not None:
        dated = load_samples(patient_id)
        if len(dated) > 1:
            logger.info("[PIPELINE] ── FOLLOW-UP: %d dated samples ─────────────", len(dated))
            report.samples = [DatedSample(day, score_panels(load_sample_expression(patient_id, day), reference))
                              for day, _ in dated]

    # Step 2: Level 1 Triage
    logger.info("[PIPELINE] ── LEVEL 1 TRIAGE ──────────────────────────")
    logger.info("[PIPELINE] Z threshold: %g", _threshold(z_threshold))
    triage_matches = run_level1_triage(expression, z_threshold, baseline)
    report.triage_matches = triage_matches
    confirmed = [m for m in triage_matches if m.confirmed]
    logger.info(
        "[PIPELINE] Level 1 complete. %d confirmed, %d tentative.",
        len(confirmed), len(triage_matches) - len(confirmed),
    )

    # Step 3: Level 2 Deep Scan
    logger.info("[PIPELINE] ── LEVEL 2 DEEP SCANNER ────────────────────")
    # Solo los confirmados: un par desviado en sentido contrario a su firma no es
    # esa firma, pero sí una anomalía, y debe aparecer en el Nivel 2.
    already = {(m.hub_gene, m.satellite_gene) for m in confirmed}
    orphans = run_level2_block_scanner(expression, already, z_threshold, baseline)
    report.orphan_anomalies = orphans
    logger.info("[PIPELINE] Level 2 complete. %d orphan anomalies.", len(orphans))

    # Step 3b: ACO-A Analysis
    logger.info("[PIPELINE] ── ACO-A ORBITAL COLLAPSE ANALYSIS ────────")
    collapsed_hubs = [m for m in triage_matches if m.confirmed and m.expected_anomaly == "HUB_COLLAPSE"]
    aco_results = run_aco_analysis(patient_id, collapsed_hubs, expression, baseline,
                                   dated=sample_day is not None)
    report.aco_results = aco_results
    logger.info("[PIPELINE] ACO-A complete. %d hubs analyzed, modes: %s",
                len(aco_results),
                [r.collapse_mode for r in aco_results])
    return report


def write_report_and_notify(
    report: AnalysisReport, clinical_notes: str, z_threshold: Optional[float] = None,
) -> None:
    """Add the AI text to an analyzed report and send the notifications. It can take minutes."""
    patient_id = report.patient_id
    confirmed = [m for m in report.triage_matches if m.confirmed]
    headline = summarize_scores(report.reference, report.panel_scores)
    if report.samples:
        headline += " | SNT pairs by day: " + ", ".join(
            f"day {s.day:g}: {s.scores[0].deviated}" for s in report.samples)

    # Step 4: LLM Diagnosis
    logger.info("[PIPELINE] ── LLM DIAGNOSIS ──────────────────────────")
    diagnosis = call_llm_for_diagnosis(
        patient_id, clinical_notes, report.triage_matches, report.orphan_anomalies, report.aco_results,
        z_threshold, reference=report.reference, panel_scores=report.panel_scores, samples=report.samples,
    )
    report.llm_diagnosis = diagnosis

    # Step 5: Notifications
    logger.info("[PIPELINE] ── NOTIFICATIONS ─────────────────────────")
    jira_id  = notify_jira(patient_id, headline, diagnosis[:300],
                           any(s.above_cut for s in report.panel_scores))
    slack_id = notify_slack(patient_id, headline, len(confirmed), len(report.orphan_anomalies))
    email_id = notify_email(patient_id, diagnosis)

    telegram_msg = (
        f"🧬 *SNT Genomic Report*\n"
        f"Patient: `{patient_id}`\n"
        f"📊 `{headline}`\n"
        f"⚠️ Deviating signature pairs (not a diagnosis): *{len(confirmed)}*\n"
        f"🔍 Orphan anomalies: *{len(report.orphan_anomalies)}*\n"
        f"🏷 Jira: `{jira_id}`"
    )
    notify_telegram(telegram_msg)

    report.notification_ids = {
        "jira":  jira_id,
        "slack": slack_id,
        "email": email_id,
    }


def run_full_analysis(
    patient_id: str,
    clinical_notes: str,
    csv_content: Optional[str] = None,
    z_threshold: Optional[float] = None,
    reference_id: Optional[str] = None,
    sample_day: Optional[float] = None,
) -> AnalysisReport:
    """Analysis, AI report and notifications in one call. Arguments: see analyze_sample."""
    t_start = time.time()
    report = analyze_sample(patient_id, clinical_notes, csv_content, z_threshold, reference_id, sample_day)
    if report.error:
        return report
    write_report_and_notify(report, clinical_notes, z_threshold)

    elapsed = time.time() - t_start
    logger.info("=" * 70)
    logger.info(
        "[PIPELINE] Analysis complete for %s in %.2f seconds.", _log_pid(patient_id), elapsed
    )
    logger.info("=" * 70)

    return report
