"""
db_builder.py — SNT Genomic Database Builder
============================================
Constructs the three-table SQLite schema that powers the SNT Genomic
Topologic Analyzer Agent.

Tables:
  - baseline_network_reference : healthy tissue hub-satellite ratios (reference)
  - patient_expression          : patient RNA-seq TPM values (runtime ingestion)
  - disease_snt_signatures      : clinical oracle for Level-1 Triage

Run once before launching the agent stack:
    python db_builder.py

Author  : SNT Genomic Analyzer Team
License : MIT
"""

import json
import logging
import os
import sqlite3
import sys
from pathlib import Path


# ── Path resolvers ───────────────────────────────────────────────────────────
def _resolve_db_path() -> Path:
    env = os.getenv("SNT_DB_PATH")
    if env:
        return Path(env)
    # Docker
    docker = Path("/data/snt_genomic.db")
    if Path("/data").exists() and os.access("/data", os.W_OK):
        return docker
    # WSL2 native — put db next to this script
    return Path(__file__).parent / "snt_genomic.db"


def _resolve_log() -> str:
    if Path("/data").exists() and os.access("/data", os.W_OK):
        return "/data/db_builder.log"
    return str(Path(__file__).parent / "db_builder.log")


# ── Logging ─────────────────────────────────────────────────────────────────
logging.basicConfig(
    level=logging.DEBUG,
    format="%(asctime)s | %(levelname)-8s | %(name)s | %(message)s",
    handlers=[
        logging.StreamHandler(sys.stdout),
        logging.FileHandler(_resolve_log(), mode="w"),
    ],
)
logger = logging.getLogger("SNT.DBBuilder")

# ── Constants ────────────────────────────────────────────────────────────────
DB_PATH = _resolve_db_path()

# ── Empirical reference data — healthy breast tissue ─────────────────────────
# mean_ratio    = mean of R = TPM(satellite) / TPM(hub) across a healthy cohort
#                 (same ratio the scanner computes per patient);
# std_dev_ratio = population std of that ratio (floored at 5% of the mean).
# Derived from n=40 TCGA-BRCA "Solid Tissue Normal" (normal-adjacent) RNA-seq
# samples (STAR-Counts, tpm_unstranded) via the NIH GDC public API.
# See analysis/baseline_derivation/ for the derivation script and provenance.
# The single NRAS→PI3K pair retains a synthetic value (PI3K is a pathway/gene
# family, not a single HGNC symbol, so it cannot be resolved in the TSV).

# Pseudoconteo (TPM) del log2 de la razón: permite medir un gen en 0.
LOG2_PSEUDOCOUNT = 0.01

BASELINE_NETWORK = [
    # hub_gene,   satellite_gene,  mean_ratio, std_dev_ratio, chromosome
    ("MYC",       "CDK4",        0.3867,     0.2195,       "chr8"),
    ("MYC",       "E2F1",        0.0476,     0.0311,       "chr8"),
    ("MYC",       "CCND1",       1.5908,     1.4986,       "chr8"),
    ("MYC",       "MCM2",        0.0684,     0.0325,       "chr8"),
    ("MYC",       "MCM7",        0.5291,     0.2816,       "chr8"),
    ("MYC",       "PCNA",        1.0856,     0.5936,       "chr8"),
    ("MYC",       "TOP2A",       0.0925,     0.1401,       "chr8"),
    ("MYC",       "AURKB",       0.0211,     0.0193,       "chr8"),
    ("MYC",       "BUB1",        0.0159,     0.0145,       "chr8"),
    ("MYC",       "PLK1",        0.0174,     0.0131,       "chr8"),
    # TP53 regulon
    ("TP53",      "CDKN1A",      4.3226,     4.8878,       "chr17"),
    ("TP53",      "MDM2",        0.4362,     0.3254,       "chr17"),
    ("TP53",      "BAX",         0.6222,     0.222,        "chr17"),
    ("TP53",      "PUMA",        0.1175,     0.0646,       "chr17"),
    ("TP53",      "GADD45A",     1.416,      1.3275,       "chr17"),
    ("TP53",      "TIGAR",       0.0577,     0.0415,       "chr17"),
    ("TP53",      "DDB2",        0.5188,     0.1337,       "chr17"),
    ("TP53",      "SESN1",       1.264,      2.8766,       "chr17"),
    # BRCA1 regulon
    ("BRCA1",     "RAD51",       0.5411,     0.1932,       "chr17"),
    ("BRCA1",     "FANCD2",      0.879,      0.3288,       "chr17"),
    ("BRCA1",     "RPA1",        18.8988,    5.8493,       "chr17"),
    ("BRCA1",     "RFC1",        11.3046,    3.1212,       "chr17"),
    # EGFR regulon
    ("EGFR",      "GRB2",        2.0703,     0.8599,       "chr7"),
    ("EGFR",      "SOS1",        0.7069,     0.2279,       "chr7"),
    ("EGFR",      "PIK3CA",      0.2153,     0.0694,       "chr7"),
    ("EGFR",      "AKT1",        0.5523,     0.2182,       "chr7"),
    ("EGFR",      "STAT3",       2.1193,     0.8766,       "chr7"),
    ("EGFR",      "ERK2",        1.7737,     0.5524,       "chr7"),
    # PIK3CA regulon (chr3)
    ("PIK3CA",    "MTOR",        2.3484,     0.8328,       "chr3"),
    ("PIK3CA",    "AKT1",        2.7632,     1.3337,       "chr3"),
    ("PIK3CA",    "S6K1",        1.823,      0.4729,       "chr3"),
    ("PIK3CA",    "4EBP1",       7.4626,     5.821,        "chr3"),
    # Additional chromosomal coverage for Level-2 block scanner
    ("KRAS",      "RAF1",        1.2588,     0.7142,       "chr12"),
    ("KRAS",      "MEK1",        2.8108,     1.3451,       "chr12"),
    ("KRAS",      "ERK1",        4.466,      1.7973,       "chr12"),
    ("NRAS",      "RAF1",        0.5571,     0.5665,       "chr1"),
    ("NRAS",      "PI3K",        0.67,       0.12,         "chr1"),  # synthetic (PI3K = pathway, not a single gene)
    ("BRAF",      "MEK1",        8.4672,     5.0665,       "chr7"),
    ("BRAF",      "MEK2",        8.0629,     5.5846,       "chr7"),
    ("PTEN",      "AKT1",        0.6047,     0.2341,       "chr10"),
    ("PTEN",      "MTOR",        0.5393,     0.2902,       "chr10"),
    ("RB1",       "E2F1",        0.1542,     0.1076,       "chr13"),
    ("RB1",       "CCND1",       4.3527,     2.4879,       "chr13"),
    ("VHL",       "HIF1A",       2.5523,     0.8837,       "chr3"),
    ("VHL",       "VEGFA",       0.6451,     0.4469,       "chr3"),
    ("CDKN2A",    "CDK4",        33.6911,    64.6066,      "chr9"),
    ("CDKN2A",    "CDK6",        11.3661,    15.1154,      "chr9"),
    ("APC",       "CTNNB1",      12.8712,    5.9081,       "chr5"),
    ("APC",       "TCF4",        1.156,      0.4239,       "chr5"),
    ("SMAD4",     "TGFb1",       1.499,      0.8211,       "chr18"),
    ("SMAD4",     "TGFb2",       0.4732,     0.2487,       "chr18"),
]

# Media y desviación (muestral) de log2((sat + c) / (hub + c)) en las mismas 40
# muestras sanas. Es lo que usa el motor para Z: la razón cruda es tan asimétrica
# que en 35 de 51 pares no podía dar Z < -2.5 ni con el satélite en 0.
# NRAS→PI3K no aparece: no tiene datos reales y por eso no se puntúa.
BASELINE_LOG2 = {
    ("MYC", "CDK4"):           ( -1.5543, 0.7240),
    ("MYC", "E2F1"):           ( -4.7019, 1.0143),
    ("MYC", "CCND1"):          (  0.2089, 1.1427),
    ("MYC", "MCM2"):           ( -4.0433, 0.7535),
    ("MYC", "MCM7"):           ( -1.0814, 0.6925),
    ("MYC", "PCNA"):           ( -0.0714, 0.7564),
    ("MYC", "TOP2A"):          ( -4.3186, 1.5735),
    ("MYC", "AURKB"):          ( -6.0632, 1.2608),
    ("MYC", "BUB1"):           ( -6.4505, 1.2281),
    ("MYC", "PLK1"):           ( -6.2606, 1.1885),
    ("TP53", "CDKN1A"):        (  1.4741, 1.3496),
    ("TP53", "MDM2"):          ( -1.4163, 0.7363),
    ("TP53", "BAX"):           ( -0.7744, 0.5212),
    ("TP53", "PUMA"):          ( -3.3317, 0.9159),
    ("TP53", "GADD45A"):       (  0.1531, 0.9766),
    ("TP53", "TIGAR"):         ( -4.4242, 0.9734),
    ("TP53", "DDB2"):          ( -1.0021, 0.4276),
    ("TP53", "SESN1"):         ( -0.3588, 1.0239),
    ("BRCA1", "RAD51"):        ( -0.9688, 0.5023),
    ("BRCA1", "FANCD2"):       ( -0.3469, 0.8078),
    ("BRCA1", "RPA1"):         (  4.1630, 0.4774),
    ("BRCA1", "RFC1"):         (  3.4366, 0.4248),
    ("EGFR", "GRB2"):          (  0.9359, 0.5706),
    ("EGFR", "SOS1"):          ( -0.5618, 0.4123),
    ("EGFR", "PIK3CA"):        ( -2.2787, 0.4275),
    ("EGFR", "AKT1"):          ( -0.9894, 0.6703),
    ("EGFR", "STAT3"):         (  0.9842, 0.5252),
    ("EGFR", "ERK2"):          (  0.7696, 0.3957),
    ("PIK3CA", "MTOR"):        (  1.1421, 0.5143),
    ("PIK3CA", "AKT1"):        (  1.2893, 0.7538),
    ("PIK3CA", "S6K1"):        (  0.8192, 0.3691),
    ("PIK3CA", "4EBP1"):       (  2.6597, 0.7516),
    ("KRAS", "RAF1"):          (  0.2248, 0.4831),
    ("KRAS", "MEK1"):          (  1.3543, 0.6131),
    ("KRAS", "ERK1"):          (  2.0510, 0.5601),
    ("NRAS", "RAF1"):          ( -1.0627, 0.6191),
    ("BRAF", "MEK1"):          (  2.8849, 0.7299),
    ("BRAF", "MEK2"):          (  2.7620, 0.8264),
    ("PTEN", "AKT1"):          ( -0.8697, 0.7188),
    ("PTEN", "MTOR"):          ( -1.0169, 0.5675),
    ("RB1", "E2F1"):           ( -3.0017, 0.9486),
    ("RB1", "CCND1"):          (  1.9091, 0.8627),
    ("VHL", "HIF1A"):          (  1.2626, 0.5326),
    ("VHL", "VEGFA"):          ( -0.8339, 0.7038),
    ("CDKN2A", "CDK4"):        (  4.3885, 1.1050),
    ("CDKN2A", "CDK6"):        (  2.7747, 1.3660),
    ("APC", "CTNNB1"):         (  3.5351, 0.6872),
    ("APC", "TCF4"):           (  0.1054, 0.5676),
    ("SMAD4", "TGFb1"):        (  0.3699, 0.8119),
    ("SMAD4", "TGFb2"):        ( -1.3089, 0.8777),
}

# ── Disease SNT Signatures (Clinical Oracle) ──────────────────────────────────
# Defines the topological fingerprint of known diseases.
# expected_anomaly: LEAPFROG | SATELLITE_CAPTURE | HUB_COLLAPSE

DISEASE_SNT_SIGNATURES = [
    # Breast Cancer — Basal subtype (TNBC)
    ("Breast_Cancer_Basal_TNBC",    "MYC",    "CDK4",    "LEAPFROG",          "chr8",  0.92),
    ("Breast_Cancer_Basal_TNBC",    "TP53",   "CDKN1A",  "HUB_COLLAPSE",      "chr17", 0.88),
    ("Breast_Cancer_Basal_TNBC",    "BRCA1",  "RAD51",   "SATELLITE_CAPTURE", "chr17", 0.85),
    # Lung Adenocarcinoma
    ("Lung_Adenocarcinoma",         "EGFR",   "STAT3",   "LEAPFROG",          "chr7",  0.90),
    ("Lung_Adenocarcinoma",         "KRAS",   "RAF1",    "SATELLITE_CAPTURE", "chr12", 0.87),
    ("Lung_Adenocarcinoma",         "TP53",   "MDM2",    "HUB_COLLAPSE",      "chr17", 0.82),
    # Colorectal Cancer
    ("Colorectal_Cancer",           "APC",    "CTNNB1",  "HUB_COLLAPSE",      "chr5",  0.89),
    ("Colorectal_Cancer",           "KRAS",   "MEK1",    "SATELLITE_CAPTURE", "chr12", 0.83),
    ("Colorectal_Cancer",           "SMAD4",  "TGFb1",   "HUB_COLLAPSE",      "chr18", 0.78),
    # Melanoma
    ("Melanoma_BRAF_V600E",         "BRAF",   "MEK1",    "SATELLITE_CAPTURE", "chr7",  0.95),
    ("Melanoma_BRAF_V600E",         "BRAF",   "MEK2",    "SATELLITE_CAPTURE", "chr7",  0.91),
    ("Melanoma_BRAF_V600E",         "PTEN",   "AKT1",    "HUB_COLLAPSE",      "chr10", 0.80),
    # Glioblastoma
    ("Glioblastoma_GBM",            "EGFR",   "PIK3CA",  "SATELLITE_CAPTURE", "chr7",  0.88),
    ("Glioblastoma_GBM",            "PTEN",   "MTOR",    "HUB_COLLAPSE",      "chr10", 0.85),
    ("Glioblastoma_GBM",            "RB1",    "CCND1",   "HUB_COLLAPSE",      "chr13", 0.79),
    # Renal Cell Carcinoma
    ("Renal_Cell_Carcinoma",        "VHL",    "HIF1A",   "HUB_COLLAPSE",      "chr3",  0.93),
    ("Renal_Cell_Carcinoma",        "VHL",    "VEGFA",   "HUB_COLLAPSE",      "chr3",  0.90),
    ("Renal_Cell_Carcinoma",        "PTEN",   "AKT1",    "LEAPFROG",          "chr10", 0.75),
    # Pancreatic Ductal Adenocarcinoma
    ("Pancreatic_PDAC",             "KRAS",   "ERK1",    "SATELLITE_CAPTURE", "chr12", 0.91),
    ("Pancreatic_PDAC",             "CDKN2A", "CDK4",    "HUB_COLLAPSE",      "chr9",  0.87),
    ("Pancreatic_PDAC",             "SMAD4",  "TGFb2",   "HUB_COLLAPSE",      "chr18", 0.84),

    # ── TCGA 5-Event Wall — Empirical (2,746 muestras, |Z|>2.5, Fractal Core Research 2026) ──
    # RETIRADAS del triage el 2026-12-15: ver RETIRED_REASON.
    # LUAD: ATM as universal hub sensor — co-activation with oncogenic axis
    ("LUAD_5EW_ATM_hub",            "ATM",   "BRAF",    "LEAPFROG",          "chr11", 0.91),
    ("LUAD_5EW_ATM_hub",            "ATM",   "BRCA2",   "LEAPFROG",          "chr11", 0.89),
    ("LUAD_5EW_ATM_hub",            "ATM",   "PIK3CA",  "LEAPFROG",          "chr11", 0.87),
    ("LUAD_5EW_multipath",          "BRAF",  "SMAD4",   "HUB_COLLAPSE",      "chr7",  0.85),
    ("LUAD_5EW_multipath",          "BRAF",  "PTEN",    "HUB_COLLAPSE",      "chr7",  0.83),
    # COAD: APC as WNT gatekeeper hub — co-events in RAS-MAPK + PI3K + DNA sensor
    ("COAD_5EW_APC_hub",            "APC",   "KRAS",    "HUB_COLLAPSE",      "chr5",  0.92),
    ("COAD_5EW_APC_hub",            "APC",   "BRAF",    "HUB_COLLAPSE",      "chr5",  0.89),
    ("COAD_5EW_APC_hub",            "APC",   "PTEN",    "HUB_COLLAPSE",      "chr5",  0.87),
    ("COAD_5EW_multipath",          "ATM",   "PIK3CA",  "LEAPFROG",          "chr11", 0.85),
    ("COAD_5EW_multipath",          "KRAS",  "PIK3CA",  "SATELLITE_CAPTURE", "chr12", 0.83),
    # BRCA: mitotic checkpoint co-activation + DNA repair compensatory overexpression
    ("BRCA_5EW_mitotic",            "BUB1",  "PLK1",    "LEAPFROG",          "chr2",  0.90),
    ("BRCA_5EW_mitotic",            "AURKB", "PLK1",    "LEAPFROG",          "chr17", 0.88),
    ("BRCA_5EW_dna_repair",         "BRCA2", "BUB1",    "LEAPFROG",          "chr13", 0.86),
    ("BRCA_5EW_dna_repair",         "BRCA2", "FANCD2",  "LEAPFROG",          "chr13", 0.84),
    ("BRCA_5EW_dna_repair",         "BRCA2", "RAD51",   "LEAPFROG",          "chr13", 0.82),
    # GBM: DNA repair checkpoint collapse + replication factor overactivation
    ("GBM_5EW_checkpoint",          "BRCA1", "CHEK2",   "HUB_COLLAPSE",      "chr17", 0.83),
    ("GBM_5EW_checkpoint",          "BUB1",  "E2F1",    "LEAPFROG",          "chr2",  0.81),
    ("GBM_5EW_replication",         "BRAF",  "BRCA2",   "LEAPFROG",          "chr7",  0.79),
    ("GBM_5EW_replication",         "PLK1",  "RAD51",   "LEAPFROG",          "chr16", 0.78),

    # Li-Fraumeni Syndrome (germline TP53)
    ("Li_Fraumeni_Syndrome",        "TP53",   "BAX",     "HUB_COLLAPSE",      "chr17", 0.96),
    ("Li_Fraumeni_Syndrome",        "TP53",   "PUMA",    "HUB_COLLAPSE",      "chr17", 0.94),
    # Hereditary Breast-Ovarian Cancer (BRCA1)
    ("HBOC_BRCA1_Syndrome",         "BRCA1",  "FANCD2",  "HUB_COLLAPSE",      "chr17", 0.91),
    ("HBOC_BRCA1_Syndrome",         "BRCA1",  "RAD51",   "HUB_COLLAPSE",      "chr17", 0.89),
]

# Firmas retiradas del triage (siguen en la BD con active=0, migración forward-only).
RETIRED_PATTERN = "%_5EW_%"
RETIRED_REASON = (
    "Sin baseline sano para el par y sin respaldo en el 5-Event Wall, que observó "
    "sobreexpresión por gen y no razones hub-satélite (VALIDITY_AUDIT.md, 2026-12-15)"
)

# ── Patient Expression — Demo Sample ─────────────────────────────────────────
# Simulates a TNBC patient (MYC overexpression, TP53 loss)
DEMO_PATIENT_EXPRESSION: list[tuple[str, float]] = [
    ("MYC",    450.3),   # Highly overexpressed hub
    ("CDK4",   280.1),   # Elevated satellite → LEAPFROG candidate
    ("E2F1",   310.7),
    ("CCND1",  240.5),
    ("MCM2",   390.2),
    ("MCM7",   375.6),
    ("PCNA",   330.9),
    ("TOP2A",  185.4),
    ("AURKB",  220.3),
    ("BUB1",    95.2),
    ("PLK1",   198.7),
    ("TP53",    22.1),   # Severely suppressed hub → HUB_COLLAPSE
    ("CDKN1A",  18.4),
    ("MDM2",    15.0),
    ("BAX",     10.2),
    ("PUMA",     8.9),
    ("GADD45A",  9.3),
    ("TIGAR",    7.8),
    ("DDB2",    11.2),
    ("SESN1",   12.5),
    ("BRCA1",   30.4),   # Reduced → DNA repair compromise
    ("RAD51",   45.7),
    ("FANCD2",  38.2),
    ("RPA1",    55.3),
    ("RFC1",    49.1),
    ("EGFR",   145.0),
    ("GRB2",   130.2),
    ("SOS1",   120.5),
    ("PIK3CA", 160.3),
    ("AKT1",   175.8),
    ("STAT3",  155.9),
    ("ERK2",   148.4),
    ("PIK3CA", 160.3),
    ("MTOR",   145.7),
    ("KRAS",    88.4),
    ("RAF1",    92.1),
    ("MEK1",    78.3),
    ("ERK1",    85.2),
    ("NRAS",    72.1),
    ("PI3K",    68.9),
    ("BRAF",    95.3),
    ("MEK2",    89.7),
    ("PTEN",    15.2),   # Tumor suppressor silenced
    ("RB1",     19.3),
    ("E2F1",   310.7),   # Freed from RB1 repression
    ("CCND1",  240.5),
    ("VHL",     28.4),
    ("HIF1A",   82.3),
    ("VEGFA",   95.1),
    ("CDKN2A",  12.3),
    ("CDK6",   220.5),
    ("APC",     18.9),
    ("CTNNB1", 215.3),
    ("TCF4",   198.4),
    ("SMAD4",   14.2),
    ("TGFb1",   25.3),
    ("TGFb2",   22.1),
]


# ── Auto-Healing Patterns (ETL Rules) ────────────────────────────────────────
# These rules are loaded at runtime by DataSanitizer from the DB.
# rule_type options: regex_replace | drop_row | uppercase | clip_value
# priority: lower number = applied first

AUTO_HEALING_PATTERNS: list[tuple] = [
    # priority, rule_name, target_column, pattern, replacement, rule_type, active
    (1,  "strip_tpm_prefix",       "gene_id",   r"^TPM[-_]",           "",         "regex_replace", 1),
    (2,  "strip_ens_version",      "gene_id",   r"\.\d+$",             "",         "regex_replace", 1),
    (3,  "replace_comma_decimal",  "tpm_value", r",",                  ".",        "regex_replace", 1),
    (4,  "strip_gene_whitespace",  "gene_id",   r"\s+",                "",         "regex_replace", 1),
    (5,  "remove_special_chars",   "gene_id",   r"[^A-Za-z0-9_\-\.]", "",         "regex_replace", 1),
    (6,  "drop_na_gene_rows",      "gene_id",   r"^(NA|NAN|NULL|nan)$","",         "drop_row",      1),
    (7,  "drop_control_probes",    "gene_id",   r"^CTRL_",             "",         "drop_row",      1),
    (8,  "drop_empty_gene_id",     "gene_id",   r"^\s*$",              "",         "drop_row",      1),
    (9,  "normalise_gene_case",    "gene_id",   r".*",                 "",         "uppercase",     1),
    (10, "clip_tpm_range",         "tpm_value", r".*",                 "",         "clip_value",    1),
    (11, "strip_tpm_suffix",       "gene_id",   r"_TPM$",              "",         "regex_replace", 1),
    (12, "fix_ensg_prefix",        "gene_id",   r"^ensg",              "ENSG",     "regex_replace", 1),
    (13, "drop_deprecated_probes", "gene_id",   r"^DEPRECATED_",       "",         "drop_row",      1),
    (14, "strip_quotes",           "gene_id",   r"[\"']",              "",         "regex_replace", 1),
    (15, "strip_bracket_annot",    "gene_id",   r"\[.*?\]",            "",         "regex_replace", 1),
]


# Cada dato vive en una sola tabla: lo de la enfermedad en `diseases`, el cromosoma en `genes`.
# Las columnas repetidas de antes se conservan (migración forward-only) como copia: los
# triggers las mantienen iguales y rechazan editarlas por separado.
NORMALIZED_SCHEMA = """
CREATE TABLE IF NOT EXISTS diseases (
    disease_name   TEXT PRIMARY KEY,
    evidence_tier  TEXT NOT NULL DEFAULT 'CURATED_LITERATURE',
    active         INTEGER NOT NULL DEFAULT 1 CHECK(active IN (0, 1)),
    retired_reason TEXT
);
CREATE TABLE IF NOT EXISTS genes (
    gene       TEXT PRIMARY KEY,
    chromosome TEXT              -- NULL: no se conoce; solo está documentado el de los hubs
);
CREATE TABLE IF NOT EXISTS patients (
    patient_id TEXT PRIMARY KEY,
    created_at TEXT DEFAULT (datetime('now'))
);
CREATE INDEX IF NOT EXISTS ix_genes_chromosome ON genes(chromosome);

-- Datos que ya estaban
INSERT OR IGNORE INTO diseases
    SELECT disease_name, evidence_tier, active, retired_reason
    FROM disease_snt_signatures ORDER BY id;
INSERT INTO genes SELECT hub_gene, chromosome FROM baseline_network_reference
    WHERE true ORDER BY chromosome = 'unknown', id ON CONFLICT DO NOTHING;
INSERT INTO genes SELECT hub_gene_id, chromosome FROM disease_snt_signatures
    WHERE true ORDER BY chromosome = 'unknown', id ON CONFLICT DO NOTHING;
INSERT OR IGNORE INTO genes(gene) SELECT satellite_gene FROM baseline_network_reference;
INSERT OR IGNORE INTO genes(gene) SELECT satellite_gene_id FROM disease_snt_signatures;
INSERT OR IGNORE INTO patients(patient_id) SELECT DISTINCT patient_id FROM patient_expression;
INSERT OR IGNORE INTO patients(patient_id) SELECT DISTINCT patient_id FROM patient_expression_timeseries;

-- Altas
CREATE TRIGGER IF NOT EXISTS tr_signature_insert AFTER INSERT ON disease_snt_signatures BEGIN
    INSERT INTO diseases VALUES (NEW.disease_name, NEW.evidence_tier, NEW.active, NEW.retired_reason)
        ON CONFLICT DO NOTHING;
    INSERT INTO genes VALUES (NEW.hub_gene_id, NEW.chromosome) ON CONFLICT(gene) DO UPDATE
        SET chromosome = excluded.chromosome WHERE COALESCE(chromosome, 'unknown') = 'unknown';
    INSERT INTO genes(gene) VALUES (NEW.satellite_gene_id) ON CONFLICT DO NOTHING;
    UPDATE disease_snt_signatures SET
        (evidence_tier, active, retired_reason) =
            (SELECT evidence_tier, active, retired_reason FROM diseases WHERE disease_name = NEW.disease_name),
        chromosome = (SELECT chromosome FROM genes WHERE gene = NEW.hub_gene_id)
        WHERE id = NEW.id;
END;
CREATE TRIGGER IF NOT EXISTS tr_baseline_insert AFTER INSERT ON baseline_network_reference BEGIN
    INSERT INTO genes VALUES (NEW.hub_gene, NEW.chromosome) ON CONFLICT(gene) DO UPDATE
        SET chromosome = excluded.chromosome WHERE COALESCE(chromosome, 'unknown') = 'unknown';
    INSERT INTO genes(gene) VALUES (NEW.satellite_gene) ON CONFLICT DO NOTHING;
    UPDATE baseline_network_reference SET chromosome = (SELECT chromosome FROM genes WHERE gene = NEW.hub_gene)
        WHERE id = NEW.id;
END;
CREATE TRIGGER IF NOT EXISTS tr_expression_insert AFTER INSERT ON patient_expression
WHEN NOT EXISTS (SELECT 1 FROM patients WHERE patient_id = NEW.patient_id) BEGIN
    INSERT INTO patients(patient_id) VALUES (NEW.patient_id);
END;
CREATE TRIGGER IF NOT EXISTS tr_timeseries_insert AFTER INSERT ON patient_expression_timeseries
WHEN NOT EXISTS (SELECT 1 FROM patients WHERE patient_id = NEW.patient_id) BEGIN
    INSERT INTO patients(patient_id) VALUES (NEW.patient_id);
END;

-- Cambios: se hacen en la tabla dueña del dato y llegan a la copia
CREATE TRIGGER IF NOT EXISTS tr_disease_update AFTER UPDATE ON diseases BEGIN
    UPDATE disease_snt_signatures SET evidence_tier = NEW.evidence_tier, active = NEW.active,
        retired_reason = NEW.retired_reason WHERE disease_name = NEW.disease_name;
END;
CREATE TRIGGER IF NOT EXISTS tr_gene_update AFTER UPDATE OF chromosome ON genes BEGIN
    UPDATE baseline_network_reference SET chromosome = COALESCE(NEW.chromosome, 'unknown')
        WHERE hub_gene = NEW.gene;
    UPDATE disease_snt_signatures SET chromosome = COALESCE(NEW.chromosome, 'unknown')
        WHERE hub_gene_id = NEW.gene;
END;
CREATE TRIGGER IF NOT EXISTS tr_signature_copy BEFORE UPDATE OF evidence_tier, active, retired_reason, chromosome
ON disease_snt_signatures
WHEN NOT EXISTS (SELECT 1 FROM diseases WHERE disease_name = NEW.disease_name AND active = NEW.active
                 AND evidence_tier = NEW.evidence_tier AND retired_reason IS NEW.retired_reason)
  OR NEW.chromosome <> (SELECT COALESCE(chromosome, 'unknown') FROM genes WHERE gene = NEW.hub_gene_id)
BEGIN SELECT RAISE(ABORT, 'columna copiada: edita diseases o genes'); END;
CREATE TRIGGER IF NOT EXISTS tr_baseline_copy BEFORE UPDATE OF chromosome ON baseline_network_reference
WHEN NEW.chromosome <> (SELECT COALESCE(chromosome, 'unknown') FROM genes WHERE gene = NEW.hub_gene)
BEGIN SELECT RAISE(ABORT, 'columna copiada: edita genes'); END;

-- Iguala las copias de una BD anterior y fija el nivel de evidencia
UPDATE diseases SET evidence_tier = CASE WHEN disease_name LIKE '%_5EW_%'
    THEN 'EMPIRICAL_5EVENT' ELSE 'CURATED_LITERATURE' END;
UPDATE genes SET chromosome = chromosome WHERE chromosome IS NOT NULL;
"""

# Referencias sanas por tejido Y laboratorio (analysis/tissue_references/). Sustituyen a
# baseline_network_reference (solo mama) como fuente de media y desviación; esa tabla
# sigue siendo la lista de pares y cromosomas del panel SNT.
REFERENCES_PATH = Path(__file__).resolve().parent / "tissue_references.json"
REFERENCE_SCHEMA = """
CREATE TABLE IF NOT EXISTS tissue_references (
    reference_id TEXT PRIMARY KEY,
    tissue       TEXT NOT NULL,
    source       TEXT NOT NULL,      -- estudio o laboratorio: no intercambiable con otro
    processing   TEXT NOT NULL,
    control      TEXT NOT NULL,      -- qué se usó como sano
    n_healthy    INTEGER NOT NULL CHECK(n_healthy > 1),
    z_threshold  REAL NOT NULL       -- el corte solo vale con este umbral
);
CREATE TABLE IF NOT EXISTS reference_pairs (
    reference_id     TEXT NOT NULL REFERENCES tissue_references(reference_id),
    panel            TEXT NOT NULL CHECK(panel IN ('SNT', 'SELECTED')),
    hub_gene         TEXT NOT NULL,
    satellite_gene   TEXT NOT NULL,
    mean_log2_ratio  REAL,           -- NULL: ese laboratorio no midió el par
    std_log2_ratio   REAL CHECK(std_log2_ratio > 0),
    hub_mean_tpm     REAL,
    log2_pseudocount REAL NOT NULL,
    PRIMARY KEY (reference_id, panel, hub_gene, satellite_gene)
) WITHOUT ROWID;
CREATE TABLE IF NOT EXISTS reference_cutoffs (
    reference_id          TEXT NOT NULL REFERENCES tissue_references(reference_id),
    panel                 TEXT NOT NULL CHECK(panel IN ('SNT', 'SELECTED')),
    cut_pairs             INTEGER NOT NULL,
    healthy_above_cut_pct REAL NOT NULL,
    healthy_mean REAL NOT NULL, healthy_min REAL NOT NULL, healthy_max REAL NOT NULL,
    PRIMARY KEY (reference_id, panel)
) WITHOUT ROWID;
CREATE TABLE IF NOT EXISTS reference_performance (
    reference_id TEXT NOT NULL REFERENCES tissue_references(reference_id),
    panel        TEXT NOT NULL CHECK(panel IN ('SNT', 'SELECTED')),
    disease      TEXT NOT NULL,
    n_cases      INTEGER NOT NULL,
    auc REAL NOT NULL, auc_low REAL NOT NULL, auc_high REAL NOT NULL,
    cut_pairs    INTEGER NOT NULL,
    detected_pct REAL NOT NULL,
    cases_mean REAL NOT NULL, cases_min REAL NOT NULL, cases_max REAL NOT NULL,
    PRIMARY KEY (reference_id, panel, disease)
) WITHOUT ROWID;
"""


def create_schema(conn: sqlite3.Connection) -> None:
    """Create the SNT tables, indexes and triggers if they do not exist."""
    logger.info("Creating SNT database schema...")
    cursor = conn.cursor()

    logger.debug("Creating table: baseline_network_reference")
    cursor.execute("""
        CREATE TABLE IF NOT EXISTS baseline_network_reference (
            id             INTEGER PRIMARY KEY AUTOINCREMENT,
            hub_gene       TEXT    NOT NULL,
            satellite_gene TEXT    NOT NULL,
            mean_ratio     REAL    NOT NULL,
            std_dev_ratio  REAL    NOT NULL,
            chromosome     TEXT    NOT NULL DEFAULT 'unknown',
            created_at     TEXT    DEFAULT (datetime('now')),
            UNIQUE(hub_gene, satellite_gene)
        )
    """)

    # Migración forward-only: Z sobre log2 de la razón (2026-12-15).
    cols = {r[1] for r in cursor.execute("PRAGMA table_info(baseline_network_reference)")}
    for col in ("mean_log2_ratio", "std_log2_ratio", "log2_pseudocount"):
        if col not in cols:
            cursor.execute(f"ALTER TABLE baseline_network_reference ADD COLUMN {col} REAL")

    logger.debug("Creating table: patient_expression")
    cursor.execute("""
        CREATE TABLE IF NOT EXISTS patient_expression (
            id          INTEGER PRIMARY KEY AUTOINCREMENT,
            patient_id  TEXT NOT NULL DEFAULT 'DEMO-PX-001',
            gene_id     TEXT NOT NULL,
            tpm_value   REAL NOT NULL,
            loaded_at   TEXT DEFAULT (datetime('now')),
            UNIQUE(patient_id, gene_id)
        )
    """)

    logger.debug("Creating table: disease_snt_signatures")
    cursor.execute("""
        CREATE TABLE IF NOT EXISTS disease_snt_signatures (
            id              INTEGER PRIMARY KEY AUTOINCREMENT,
            disease_name    TEXT NOT NULL,
            hub_gene_id     TEXT NOT NULL,
            satellite_gene_id TEXT NOT NULL,
            expected_anomaly TEXT NOT NULL
                CHECK(expected_anomaly IN ('LEAPFROG','SATELLITE_CAPTURE','HUB_COLLAPSE')),
            chromosome      TEXT NOT NULL DEFAULT 'unknown',
            confidence_score REAL NOT NULL DEFAULT 0.80,
            evidence_tier   TEXT NOT NULL DEFAULT 'CURATED_LITERATURE',
            created_at      TEXT DEFAULT (datetime('now'))
        )
    """)
    # Migración forward-only (regla 5 del workspace): la columna existe desde
    # SNT v2.7.1; las DBs de volúmenes previos la reciben por ALTER.
    cols = {r[1] for r in cursor.execute(
        "PRAGMA table_info(disease_snt_signatures)").fetchall()}
    if "evidence_tier" not in cols:
        cursor.execute(
            "ALTER TABLE disease_snt_signatures ADD COLUMN evidence_tier "
            "TEXT NOT NULL DEFAULT 'CURATED_LITERATURE'")
        logger.info("Migration: added evidence_tier to disease_snt_signatures")
    if "active" not in cols:
        cursor.execute("ALTER TABLE disease_snt_signatures ADD COLUMN active INTEGER NOT NULL DEFAULT 1")
        cursor.execute("ALTER TABLE disease_snt_signatures ADD COLUMN retired_reason TEXT")
    # BUG FIX (2026-10-25, medido: 176/44 filas duplicadas tras 4 builds):
    # el INSERT OR IGNORE sin restricción UNIQUE nunca ignoraba — cada
    # arranque re-sembraba las 44 firmas. Dedup (conserva el id mínimo)
    # + índice único; a partir de aquí el OR IGNORE tiene contra qué chocar.
    cursor.execute("""
        DELETE FROM disease_snt_signatures WHERE id NOT IN (
            SELECT MIN(id) FROM disease_snt_signatures
            GROUP BY disease_name, hub_gene_id, satellite_gene_id)
    """)
    cursor.execute("""
        CREATE UNIQUE INDEX IF NOT EXISTS ux_disease_signature
        ON disease_snt_signatures(disease_name, hub_gene_id,
                                   satellite_gene_id)
    """)

    logger.debug("Creating table: auto_healing_patterns")
    cursor.execute("""
        CREATE TABLE IF NOT EXISTS auto_healing_patterns (
            rule_id        INTEGER PRIMARY KEY AUTOINCREMENT,
            priority       INTEGER NOT NULL DEFAULT 99,
            rule_name      TEXT    NOT NULL UNIQUE,
            target_column  TEXT    NOT NULL
                CHECK(target_column IN ('gene_id','tpm_value','both')),
            pattern        TEXT    NOT NULL,
            replacement    TEXT    NOT NULL DEFAULT '',
            rule_type      TEXT    NOT NULL
                CHECK(rule_type IN ('regex_replace','drop_row','uppercase','clip_value')),
            active         INTEGER NOT NULL DEFAULT 1,
            created_at     TEXT    DEFAULT (datetime('now'))
        )
    """)

    # ── ACO-A: serie de tiempo para cálculo de Δ ─────────────────────────
    logger.debug("Creating table: patient_expression_timeseries")
    cursor.execute("""
        CREATE TABLE IF NOT EXISTS patient_expression_timeseries (
            id          INTEGER PRIMARY KEY AUTOINCREMENT,
            patient_id  TEXT    NOT NULL,
            gene_id     TEXT    NOT NULL,
            timepoint   REAL    NOT NULL,  -- τ en unidades relativas (0 = extinción funcional del hub)
            tpm_value   REAL    NOT NULL,
            time_unit   TEXT    NOT NULL DEFAULT 'days',
            loaded_at   TEXT    DEFAULT (datetime('now')),
            UNIQUE(patient_id, gene_id, timepoint)
        )
    """)

    # Muestras reales de una persona por fecha. Su timepoint son días desde la primera muestra;
    # las series sin fila aquí (el demo) ya vienen con τ = 0 en la extinción del hub.
    cursor.execute("""
        CREATE TABLE IF NOT EXISTS patient_samples (
            patient_id   TEXT NOT NULL,
            day          REAL NOT NULL CHECK(day >= 0),
            reference_id TEXT NOT NULL,
            loaded_at    TEXT DEFAULT (datetime('now')),
            PRIMARY KEY(patient_id, day)
        ) WITHOUT ROWID
    """)

    # Solo las consultas que el UNIQUE de su tabla no cubre. No correr ANALYZE aquí: con un
    # único paciente demo, SQLite cree que patient_id no filtra y recorre la tabla completa.
    cursor.execute("CREATE INDEX IF NOT EXISTS ix_timeseries_patient_timepoint "
                   "ON patient_expression_timeseries(patient_id, timepoint)")
    conn.commit()
    conn.executescript("BEGIN;" + NORMALIZED_SCHEMA + REFERENCE_SCHEMA + "COMMIT;")
    logger.info("Schema created successfully (13 tables).")



def seed_timeseries(conn: sqlite3.Connection) -> int:
    """Seed ACO-A longitudinal demo data. Returns rows inserted."""
    logger.info(
        f"Seeding patient_expression_timeseries with {len(DEMO_TIMESERIES)} records..."
    )
    cursor = conn.cursor()
    inserted = 0
    for row in DEMO_TIMESERIES:
        try:
            cursor.execute(
                """
                INSERT OR IGNORE INTO patient_expression_timeseries
                    (patient_id, gene_id, timepoint, tpm_value, time_unit)
                VALUES (?, ?, ?, ?, ?)
                """,
                row,
            )
            if cursor.rowcount > 0:
                inserted += 1
                logger.debug(
                    f"  [TIMESERIES] {row[0]} | {row[1]:<10} τ={row[2]:+.1f}d TPM={row[3]:.1f}"
                )
        except sqlite3.Error as exc:
            logger.error(f"  [TIMESERIES] Insert failed for {row[:3]}: {exc}")
    conn.commit()
    logger.info(f"Timeseries seeding complete. Inserted {inserted} records.")
    return inserted

def seed_healing_patterns(conn: sqlite3.Connection) -> int:
    """Insert auto-healing ETL rules. Returns rows inserted."""
    logger.info(
        f"Seeding auto_healing_patterns with {len(AUTO_HEALING_PATTERNS)} rules..."
    )
    cursor = conn.cursor()
    inserted = 0
    for row in AUTO_HEALING_PATTERNS:
        priority, rule_name, target_col, pattern, replacement, rule_type, active = row
        try:
            cursor.execute(
                """
                INSERT OR IGNORE INTO auto_healing_patterns
                    (priority, rule_name, target_column, pattern,
                     replacement, rule_type, active)
                VALUES (?, ?, ?, ?, ?, ?, ?)
                """,
                (priority, rule_name, target_col, pattern, replacement, rule_type, active),
            )
            if cursor.rowcount > 0:
                inserted += 1
                logger.debug(
                    "  [RULE] P%02d %-30s type=%-15s col=%s",
                    priority, rule_name, rule_type, target_col,
                )
        except sqlite3.Error as exc:
            logger.error(f"  [RULE] Insert failed for '{rule_name}': {exc}")

    conn.commit()
    logger.info(f"Healing patterns seeding complete. Inserted {inserted} rules.")
    return inserted


def seed_baseline(conn: sqlite3.Connection) -> int:
    """Insert healthy tissue reference network. Returns rows inserted."""
    logger.info(f"Seeding baseline_network_reference with {len(BASELINE_NETWORK)} records...")
    cursor = conn.cursor()
    inserted = 0
    for row in BASELINE_NETWORK:
        try:
            cursor.execute(
                """
                INSERT OR IGNORE INTO baseline_network_reference
                    (hub_gene, satellite_gene, mean_ratio, std_dev_ratio, chromosome)
                VALUES (?, ?, ?, ?, ?)
                """,
                row,
            )
            if cursor.rowcount > 0:
                inserted += 1
                logger.debug(
                    f"  [BASELINE] Hub={row[0]:<10} Sat={row[1]:<10} "
                    f"μ={row[2]:.3f} σ={row[3]:.3f} chr={row[4]}"
                )
        except sqlite3.Error as exc:
            logger.error(f"  [BASELINE] Insert failed for {row[:2]}: {exc}")

    # UPDATE aparte del INSERT: alcanza también a las BD sembradas antes del log2.
    cursor.executemany(
        """
        UPDATE baseline_network_reference
        SET mean_log2_ratio = ?, std_log2_ratio = ?, log2_pseudocount = ?
        WHERE hub_gene = ? AND satellite_gene = ?
        """,
        [(m, sd, LOG2_PSEUDOCOUNT, hub, sat) for (hub, sat), (m, sd) in BASELINE_LOG2.items()],
    )

    conn.commit()
    logger.info(f"Baseline seeding complete. Inserted {inserted} records.")
    return inserted


def seed_tissue_references(conn: sqlite3.Connection) -> int:
    """Load every tissue/laboratory reference. Returns how many. Safe to repeat."""
    data = json.loads(REFERENCES_PATH.read_text(encoding="utf-8"))
    c, z = data["log2_pseudocount"], data["z_threshold"]
    rows = {"tissue_references": [], "reference_pairs": [], "reference_cutoffs": [],
            "reference_performance": []}
    for r in data["references"]:
        rid = r["id"]
        rows["tissue_references"].append(
            (rid, r["tissue"], r["source"], r["processing"], r["control"], r["n_healthy"], z))
        rows["reference_pairs"] += [(rid, *pair, c) for pair in r["pairs"]]
        rows["reference_cutoffs"] += [
            (rid, panel, cut["cut_pairs"], cut["healthy_above_cut_pct"],
             *(cut["healthy"][k] for k in ("mean", "min", "max"))) for panel, cut in r["cuts"].items()]
        rows["reference_performance"] += [
            (rid, p["panel"], p["disease"], p["n_cases"], p["auc"], *p["ci95"], p["cut_pairs"],
             p["detected_pct"], *(p["cases"][k] for k in ("mean", "min", "max"))) for p in r["performance"]]
    with conn:  # todo o nada: el archivo es la fuente, la BD su copia
        for table in reversed(rows):
            conn.execute(f"DELETE FROM {table}")
        for table, values in rows.items():
            conn.executemany(f"INSERT INTO {table} VALUES ({','.join('?' * len(values[0]))})", values)
    logger.info("Tissue references seeded: %d.", len(data["references"]))
    return len(data["references"])


def seed_disease_signatures(conn: sqlite3.Connection) -> int:
    """Insert clinical oracle disease signatures. Returns rows inserted."""
    logger.info(
        f"Seeding disease_snt_signatures with {len(DISEASE_SNT_SIGNATURES)} records..."
    )
    cursor = conn.cursor()
    inserted = 0
    for row in DISEASE_SNT_SIGNATURES:
        tier = "EMPIRICAL_5EVENT" if "_5EW_" in row[0] else "CURATED_LITERATURE"
        try:
            cursor.execute(
                """
                INSERT OR IGNORE INTO disease_snt_signatures
                    (disease_name, hub_gene_id, satellite_gene_id,
                     expected_anomaly, chromosome, confidence_score,
                     evidence_tier)
                VALUES (?, ?, ?, ?, ?, ?, ?)
                """,
                row + (tier,),
            )
            if cursor.rowcount > 0:
                inserted += 1
                logger.debug(
                    f"  [DISEASE] {row[0]:<35} Hub={row[1]:<8} "
                    f"Sat={row[2]:<10} Anomaly={row[3]}"
                )
        except sqlite3.Error as exc:
            logger.error(f"  [DISEASE] Insert failed for {row[:3]}: {exc}")

    cursor.execute(
        "UPDATE diseases SET active = 0, retired_reason = ? WHERE disease_name LIKE ?",
        (RETIRED_REASON, RETIRED_PATTERN),
    )
    logger.info(f"Retired diseases (active=0): {cursor.rowcount}")

    conn.commit()
    logger.info(f"Disease signature seeding complete. Inserted {inserted} records.")
    return inserted


def seed_demo_patient(conn: sqlite3.Connection, patient_id: str = "DEMO-PX-001") -> int:
    """Insert demo patient RNA-seq data. Returns rows inserted."""
    logger.info(
        f"Seeding demo patient expression for patient_id='{patient_id}' "
        f"({len(DEMO_PATIENT_EXPRESSION)} genes)..."
    )
    cursor = conn.cursor()
    inserted = 0
    for gene_id, tpm in DEMO_PATIENT_EXPRESSION:
        try:
            cursor.execute(
                """
                INSERT OR REPLACE INTO patient_expression
                    (patient_id, gene_id, tpm_value)
                VALUES (?, ?, ?)
                """,
                (patient_id, gene_id, tpm),
            )
            if cursor.rowcount > 0:
                inserted += 1
                logger.debug(f"  [PATIENT] {patient_id} | {gene_id:<12} TPM={tpm:.1f}")
        except sqlite3.Error as exc:
            logger.error(f"  [PATIENT] Insert failed for {gene_id}: {exc}")

    conn.commit()
    logger.info(f"Demo patient seeding complete. Inserted {inserted} records.")
    return inserted


def verify_database(conn: sqlite3.Connection) -> None:
    """Run quick sanity checks and log row counts."""
    logger.info("Running database verification...")
    cursor = conn.cursor()

    tables = ["baseline_network_reference", "patient_expression", "disease_snt_signatures", "auto_healing_patterns", "patient_expression_timeseries", "diseases", "genes", "patients",
              "tissue_references", "reference_pairs", "reference_cutoffs", "reference_performance", "patient_samples"]
    for table in tables:
        cursor.execute(f"SELECT COUNT(*) FROM {table}")
        count = cursor.fetchone()[0]
        logger.info(f"  ✓ Table [{table}] → {count} rows")

    # Spot-check: list distinct diseases
    cursor.execute("SELECT DISTINCT disease_name FROM disease_snt_signatures ORDER BY disease_name")
    diseases = [r[0] for r in cursor.fetchall()]
    logger.info(f"  ✓ Diseases in oracle: {', '.join(diseases)}")

    # Spot-check: distinct chromosomes in baseline
    cursor.execute(
        "SELECT DISTINCT chromosome FROM baseline_network_reference ORDER BY chromosome"
    )
    chroms = [r[0] for r in cursor.fetchall()]
    logger.info(f"  ✓ Chromosomes in baseline: {', '.join(chroms)}")

    logger.info("Database verification passed.")



# ── ACO-A Demo Timeseries ─────────────────────────────────────────────────────
# Simulates 4 longitudinal biopsies for DEMO-PX-001 (TNBC progression)
# timepoint τ: -30d (pre-collapse), 0 (functional extinction), +15d, +30d post
# τ=0 anchored at TP53 functional extinction (TPM drops below 10% of healthy μ)
DEMO_TIMESERIES: list[tuple] = [
    # patient_id, gene_id, timepoint, tpm_value, time_unit
    # ── TP53 (hub in HUB_COLLAPSE) — Regulated Orbital Decay (high friction: MMR active)
    ("DEMO-PX-001", "TP53",    -30.0,  95.2, "days"),   # pre-collapse: near-healthy
    ("DEMO-PX-001", "TP53",      0.0,  22.1, "days"),   # τ=0: functional extinction
    ("DEMO-PX-001", "TP53",     15.0,   8.4, "days"),   # post: absorption phase
    ("DEMO-PX-001", "TP53",     30.0,   3.1, "days"),   # late: power-law decay
    # ── MYC (overactivated hub — LEAPFROG absorbing TP53 mass)
    ("DEMO-PX-001", "MYC",    -30.0, 180.5, "days"),
    ("DEMO-PX-001", "MYC",      0.0, 450.3, "days"),   # τ=0: peak absorption
    ("DEMO-PX-001", "MYC",     15.0, 512.7, "days"),
    ("DEMO-PX-001", "MYC",     30.0, 538.1, "days"),
    # ── BRCA1 (gradual collapse, high friction: RAD51/FANCD2 still present)
    ("DEMO-PX-001", "BRCA1",  -30.0, 110.3, "days"),
    ("DEMO-PX-001", "BRCA1",    0.0,  30.4, "days"),
    ("DEMO-PX-001", "BRCA1",   15.0,  14.2, "days"),
    ("DEMO-PX-001", "BRCA1",   30.0,   6.8, "days"),
    # ── CDKN1A (TP53 satellite — collapses with hub, no floor)
    ("DEMO-PX-001", "CDKN1A", -30.0,  82.1, "days"),
    ("DEMO-PX-001", "CDKN1A",   0.0,  18.4, "days"),
    ("DEMO-PX-001", "CDKN1A",  15.0,   5.1, "days"),
    ("DEMO-PX-001", "CDKN1A",  30.0,   1.2, "days"),   # → Catastrophic Cliff (no floor)
    # ── PTEN (tumor suppressor — floor ~0, no friction)
    ("DEMO-PX-001", "PTEN",   -30.0,  78.4, "days"),
    ("DEMO-PX-001", "PTEN",     0.0,  15.2, "days"),
    ("DEMO-PX-001", "PTEN",    15.0,   2.1, "days"),
    ("DEMO-PX-001", "PTEN",    30.0,   0.3, "days"),   # → Catastrophic Cliff
]


def build_database() -> None:
    """Orchestrate the full build pipeline."""
    logger.info("=" * 60)
    logger.info("SNT GENOMIC DATABASE BUILDER — START")
    logger.info(f"Target path: {DB_PATH}")
    logger.info("=" * 60)

    # Ensure data directory exists
    DB_PATH.parent.mkdir(parents=True, exist_ok=True)
    logger.debug(f"Data directory ensured: {DB_PATH.parent}")

    try:
        conn = sqlite3.connect(str(DB_PATH))
        logger.info(f"Connected to SQLite database: {DB_PATH}")

        create_schema(conn)
        seed_baseline(conn)
        seed_tissue_references(conn)
        seed_disease_signatures(conn)
        seed_demo_patient(conn)
        seed_timeseries(conn)
        seed_healing_patterns(conn)
        verify_database(conn)

        conn.close()
        logger.info("=" * 60)
        logger.info("SNT GENOMIC DATABASE BUILDER — COMPLETE ✓")
        logger.info(f"Database ready at: {DB_PATH}")
        logger.info("=" * 60)

    except sqlite3.Error as exc:
        logger.critical(f"FATAL: Database build failed: {exc}", exc_info=True)
        sys.exit(1)


if __name__ == "__main__":
    build_database()
