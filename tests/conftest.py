"""Entorno aislado: BD y logs temporales, sin credenciales ni red."""
import os
import sqlite3
import sys
import tempfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
_TMP = Path(tempfile.mkdtemp(prefix="snt_tests_"))

# Debe ocurrir ANTES de importar los módulos: resuelven rutas y claves al importar.
os.environ["SNT_DB_PATH"] = str(_TMP / "snt_genomic.db")
os.environ["SNT_DATA_DIR"] = str(_TMP)
os.environ["SNT_Z_THRESHOLD"] = "2.5"
for _var in ("OPENCODE_URL", "OPENCODE_SERVER_PASSWORD", "OPENCODE_MODEL", "OPENROUTER_API_KEY", "TELEGRAM_BOT_TOKEN", "TELEGRAM_CHAT_ID"):
    os.environ[_var] = ""
sys.path[:0] = [str(ROOT / "agent_core"), str(ROOT / "genomic_database"),
                str(ROOT / "mock_services")]

import agent_logic  # noqa: E402
import db_builder  # noqa: E402


@pytest.fixture(autouse=True)
def fresh_db():
    """BD recién sembrada para cada test."""
    path = Path(os.environ["SNT_DB_PATH"])
    path.unlink(missing_ok=True)
    db_builder.build_database()
    return path


@pytest.fixture
def db(fresh_db):
    conn = sqlite3.connect(fresh_db)
    yield conn
    conn.close()


class FakeHTTP:
    """Sustituye requests.post: registra llamadas y permite forzar el fallo del LLM."""

    def __init__(self):
        self.calls = {}
        self.llm_error = None
        self.mock_body = {"id": "MOCK-1"}
        self.llm_body = {"choices": [{"message": {"content": "diagnóstico"}}]}

    def post(self, url, **kwargs):
        self.calls[url] = kwargs
        is_llm = "openrouter.ai" in url
        if is_llm and self.llm_error:
            raise self.llm_error
        body = self.llm_body if is_llm else self.mock_body

        class _Resp:
            def raise_for_status(self):
                pass

            def json(self):
                return body

        return _Resp()

    @property
    def prompt(self):
        call = next(v for k, v in self.calls.items() if "openrouter.ai" in k)
        return call["json"]["messages"][0]["content"]


@pytest.fixture
def http(monkeypatch):
    fake = FakeHTTP()
    monkeypatch.setattr(agent_logic.requests, "post", fake.post)
    return fake
