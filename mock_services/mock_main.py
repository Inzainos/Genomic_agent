"""
mock_main.py — SNT Mock Integration Services
============================================
Simulates hospital SRE integrations:
  POST /jira/create_ticket
  POST /slack/notify_team
  POST /email/notify_reporter
  GET  /health

Each endpoint logs the incoming payload, simulates network latency,
and returns a synthetic response ID.

Author  : SNT Genomic Analyzer Team
License : MIT
"""

from __future__ import annotations

import logging
import sys
import time
import random
import string
import uuid
from datetime import datetime
from pathlib import Path
from typing import Any, Optional

import uvicorn
from fastapi import FastAPI, Request, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from pydantic import BaseModel

# ── Logging ──────────────────────────────────────────────────────────────────
import os as _os
_log_dir  = _os.path.dirname(_os.path.abspath(__file__))
_log_file = "/data/mock_services.log" if _os.path.exists("/data") and _os.access("/data", _os.W_OK) \
            else _os.path.join(_log_dir, "mock_services.log")

logging.basicConfig(
    level=logging.DEBUG,
    format="%(asctime)s | %(levelname)-8s | %(name)s | %(message)s",
    handlers=[
        logging.StreamHandler(sys.stdout),
        logging.FileHandler(_log_file, mode="a"),
    ],
)
logger = logging.getLogger("SNT.MockServices")

# ── FastAPI app ───────────────────────────────────────────────────────────────
app = FastAPI(
    title="SNT Mock Integration Services",
    description=(
        "Simulated hospital/SRE integrations for the SNT Genomic Analyzer. "
        "Returns synthetic IDs and logs every call for observability."
    ),
    version="1.0.0",
)

app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_methods=["*"],
    allow_headers=["*"],
)

# ── Request/Response Models ───────────────────────────────────────────────────

class JiraTicketRequest(BaseModel):
    project:     str
    summary:     str
    description: Optional[str] = ""
    priority:    Optional[str] = "Medium"
    labels:      Optional[list[str]] = []


class JiraTicketResponse(BaseModel):
    id:         str
    key:        str
    status:     str
    url:        str
    created_at: str


class SlackNotifyRequest(BaseModel):
    channel: str
    text:    str
    blocks:  Optional[list[dict[str, Any]]] = None


class SlackNotifyResponse(BaseModel):
    message_id: str
    channel:    str
    ok:         bool
    ts:         str


class EmailNotifyRequest(BaseModel):
    to:      str
    subject: str
    body:    str
    cc:      Optional[list[str]] = []


class EmailNotifyResponse(BaseModel):
    id:          str
    to:          str
    subject:     str
    queued_at:   str
    status:      str


# ── Helpers ───────────────────────────────────────────────────────────────────

def _random_id(prefix: str, length: int = 6) -> str:
    suffix = "".join(random.choices(string.digits, k=length))
    return f"{prefix}-{suffix}"


# SECURITY: PHI fields (patient_id, clinical content) are redacted before logging.
_PHI_FIELDS = {'patient_id', 'to', 'body', 'summary', 'text', 'subject', 'description'}
_SAFE_HEADERS = {'content-type', 'content-length', 'host', 'user-agent', 'accept'}

def _redact_phi(payload: Any) -> dict:
    """Mask PHI keys and truncate large string values before logging."""
    d = payload if isinstance(payload, dict) else (payload.dict() if hasattr(payload, 'dict') else {})
    redacted = {}
    for k, v in d.items():
        if k in _PHI_FIELDS:
            redacted[k] = '[REDACTED]'
        elif isinstance(v, str) and len(v) > 60:
            redacted[k] = v[:60] + '…'
        else:
            redacted[k] = v
    return redacted


def _log_request(service: str, payload: Any) -> None:
    logger.info("[%s] Incoming request: %s", service, _redact_phi(payload))


def _simulate_latency(service: str, min_ms: int = 80, max_ms: int = 400) -> None:
    delay = random.randint(min_ms, max_ms) / 1000
    logger.debug("[%s] Simulating network latency: %.0f ms", service, delay * 1000)
    time.sleep(delay)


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


# ── Middleware — Request logging ──────────────────────────────────────────────

@app.middleware("http")
async def log_all_requests(request: Request, call_next):
    safe_headers = {k: v for k, v in request.headers.items() if k.lower() in _SAFE_HEADERS}
    logger.debug(
        "[HTTP] %s %s | Headers: %s",
        request.method,
        request.url.path,
        safe_headers,  # SECURITY: only safe headers logged — Authorization excluded
    )
    response = await call_next(request)
    logger.debug("[HTTP] Response status: %d", response.status_code)
    return response


# ── Endpoints ─────────────────────────────────────────────────────────────────

@app.get("/health")
def health_check() -> dict[str, str]:
    """Health probe — used by Docker healthcheck and the agent."""
    logger.debug("[HEALTH] Health check ping received.")
    return {"status": "ok", "service": "snt-mock-services", "time": datetime.utcnow().isoformat()}


@app.post("/jira/create_ticket", response_model=JiraTicketResponse)
def create_jira_ticket(payload: JiraTicketRequest) -> JiraTicketResponse:
    """
    Simulate Jira ticket creation.
    Logs the full payload and returns a synthetic issue key.
    """
    _log_request("JIRA", payload.dict())
    _simulate_latency("JIRA", 150, 500)

    issue_id  = _random_id("GENOMICS", 5)
    issue_key = f"GENOMICS-{random.randint(1000, 9999)}"

    logger.info(
        "[JIRA] ✅ Ticket created | Key=%s | Priority=%s", issue_key, payload.priority,
    )

    return JiraTicketResponse(
        id=issue_id,
        key=issue_key,
        status="Open",
        url=f"https://jira.hospital.local/browse/{issue_key}",
        created_at=datetime.utcnow().isoformat(),
    )


@app.post("/slack/notify_team", response_model=SlackNotifyResponse)
def notify_slack_team(payload: SlackNotifyRequest) -> SlackNotifyResponse:
    """
    Simulate Slack message delivery to an oncology channel.
    """
    _log_request("SLACK", payload.dict())
    _simulate_latency("SLACK", 80, 300)

    ts = f"{int(time.time())}.{random.randint(100000, 999999)}"
    msg_id = str(uuid.uuid4())[:8].upper()

    logger.info(
        "[SLACK] ✅ Message delivered | Channel=%s | MsgID=%s", payload.channel, msg_id,
    )

    return SlackNotifyResponse(
        message_id=msg_id,
        channel=payload.channel,
        ok=True,
        ts=ts,
    )


@app.post("/email/notify_reporter", response_model=EmailNotifyResponse)
def notify_reporter_email(payload: EmailNotifyRequest) -> EmailNotifyResponse:
    """
    Simulate email dispatch to the oncology reporting team.
    """
    _log_request("EMAIL", payload.dict())
    _simulate_latency("EMAIL", 100, 400)

    email_id = f"MSG-{uuid.uuid4().hex[:12].upper()}"

    logger.info(
        "[EMAIL] ✅ Email queued | ID=%s", email_id,
    )

    return EmailNotifyResponse(
        id=email_id,
        to=payload.to,
        subject=payload.subject,
        queued_at=datetime.utcnow().isoformat(),
        status="queued",
    )


# ── Entry point ───────────────────────────────────────────────────────────────
@app.get("/tcga/wall_summary", tags=["TCGA"])
async def tcga_wall_summary():
    """
    Returns top 5-Event Wall candidates per cohort from TCGA corpus (2,746 samples).
    Source: SNT genomic pipeline, Fractal Core Research 2026.
    """
    import json as _json
    from pathlib import Path as _Path

    _wall_paths = [
        _Path("/data/five_event_wall_v2.json"),
        _Path(__file__).parent.parent / "analysis" / "results" / "five_event_wall_v2.json",
    ]
    for _p in _wall_paths:
        if _p.exists():
            try:
                data = _json.loads(_p.read_text())
                # Return top 3 per cohort
                summary = {}
                for cohort, candidates in data.items():
                    summary[cohort] = [
                        {"combo": c[0], "n_patients": c[1], "pct": c[2]}
                        for c in _wall_rows(candidates)[:3]
                    ]
                logger.info("[TCGA] wall_summary served from %s", _p)
                return {"source": str(_p), "corpus_n": 2746, "cohorts": summary}
            except Exception as e:
                logger.error("[TCGA] Failed to load wall data: %s", e)
                raise HTTPException(status_code=500, detail=f"Failed to load TCGA data: {e}")

    # Fallback — hardcoded from TCGA analysis
    logger.info("[TCGA] wall_summary served from hardcoded fallback")
    return {
        "source": "hardcoded_fallback",
        "corpus_n": 2746,
        "note": "Run snt_pipeline.py to generate five_event_wall_v2.json",
        "cohorts": {
            "LUAD": [{"combo": ["ATM_UP","BRAF_UP","BRCA2_UP","PIK3CA_UP","SMAD4_UP"], "n_patients": 9, "pct": 1.5}],
            "COAD": [{"combo": ["APC_UP","ATM_UP","KRAS_UP","PIK3CA_UP","PTEN_UP"],    "n_patients": 8, "pct": 1.5}],
            "BRCA": [{"combo": ["BRCA2_UP","BUB1_UP","FANCD2_UP","PLK1_UP","RAD51_UP"],"n_patients": 4, "pct": 0.3}],
            "GBM":  [{"combo": ["BRCA1_UP","BUB1_UP","CHEK2_UP","E2F1_UP","TOP2A_UP"], "n_patients": 2, "pct": 0.5}],
        },
    }


if __name__ == "__main__":
    logger.info("=" * 60)
    logger.info("SNT Mock Services starting on port 8081...")
    logger.info("=" * 60)
    uvicorn.run(app, host="0.0.0.0", port=8081, log_level="debug")
