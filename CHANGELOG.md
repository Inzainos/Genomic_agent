# CHANGELOG — SNT Genomic Topologic Analyzer

Cronológico, inverso. Todo lo listado fue **medido corriendo**, no leído.

---

## 2026-12-15 — Auditoría punta a punta: subida de CSV, LLM, ACO-A y token

### Fixed
- **Ningún CSV se podía analizar** (UI ni CLI, incluido el ejemplo del
  QUICKGUIDE): la regla `replace_comma_decimal` convertía `tpm_value` a texto y
  `_clip_tpm` reventaba con `TypeError: '>=' … 'str' and 'float'`. Los scripts de
  validación no lo detectaron porque insertan directo en SQLite. Ahora las reglas
  corren sobre texto y la conversión a número va después; `"450,3"` ya se lee 450.3.
- **Columnas corridas**: un CSV de 3 columnas tomaba el TPM como nombre de gen.
  Con 3+ columnas se exige encabezado `gene_id`/`tpm_value`; lo ambiguo (TSV, coma
  decimal sin comillas) se rechaza con aviso.
- **Regla 8 en el ETL**: TPM negativo se volvía 0 "medido" e infinito 1,000,000.
  Ahora la fila se descarta con aviso y el gen queda como faltante.
- **CSV inexistente o rechazado en el CLI** analizaba los datos previos del
  paciente (o el demo). Ahora no corre nada y sale con código 1; también sale con 1
  cualquier análisis individual con error. `--watch` renombra a `.error`.
- **Token de Telegram en los logs**: el texto de la excepción incluye la URL con el
  token. Se registra solo tipo de error y código HTTP, y `urllib3` queda en WARNING.
- **ACO-A no llegaba al LLM**: se calculaba pero el prompt decía siempre "None".
  Con menos de 3 puntos post-extinción el prompt declara el R² no informativo
  (2 parámetros sobre 2 puntos dan R²=1 por construcción).
- **`evidence_tier` no se leía de la BD**: el SELECT lo omitía y el fallback
  etiquetaba todo `CURATED_LITERATURE`. Fallback eliminado: una BD sin migrar falla
  explícitamente (correr `db_builder.py`).
- **Sin red hacia OpenRouter el pipeline reventaba** y se perdía el análisis. Ahora
  devuelve aviso y conserva triage, huérfanos y notificaciones.

### Added
- `tests/` (28 tests) y `requirements-dev.txt`. Sin red ni credenciales.

### Verificación (medida, no leída)
- 28/28 verdes con las versiones fijadas (Python 3.10). Validado por mutación:
  revertir `agent_logic.py`, `data_sanitizer.py` o `run_ingesta.py` tumba 9, 14 y
  2 tests respectivamente.
- UI Streamlit con `/data` montado: demo, Test Pad y subida de CSV sin excepciones.
- NO verificado: build de Docker (servicio apagado), OpenRouter y Telegram reales.

### Pendiente
- Ver "Estado medido" en el README.

---

## 2026-10-26 — Regla 8: satélite ausente del panel no se cuenta como TPM cero

### Fixed
- **`sat_tpm = expression.get(sat, 0.0)` eliminado** en Level 1 (`run_level1_triage`) y Level 2 (`run_level2_block_scanner`). Un gen satélite ausente del panel del paciente se convertía en TPM 0 "medido" → Z falso muy negativo → confirmaba `SATELLITE_CAPTURE` (o orphan en L2) sin dato real. Medido: 8/25 firmas y 16/51 pares del baseline disparaban falso con el satélite ausente (p. ej. "Glioblastoma_GBM Z=-3.102" solo por faltar PIK3CA).
- Ahora `sat_tpm = expression.get(sat)`; si es `None` se omite con `WARNING` ("faltante != cero medido"). TPM=0 real sigue computándose normalmente.
- El hub ya tenía guard (`hub_tpm <= 0 → skip`); no se toca.

### Verificación (medida, no leída)
- Panel sano sin PIK3CA → 0 falsos (antes 1: GBM Z=-3.102).
- Expresión sana → 1/25 confirmadas (banda 0-3 esperada).
- CDK4 ×12 → TNBC `MYC→CDK4` confirmada Z=+19.379, tier intacto.
- PIK3CA=0 medido → computado (no omitido).
- Servicios `snt_agent_core`/`snt_mock_services` healthy (loopback 127.0.0.1:8501/:8081, HTTP 200).

## 2026-10-25 — Alineación con SNT v2.7.1 (tela de incertidumbre) + 3 bugs

### Alineación con el marco (SNT v2.7.1 / marco v34)
- **Fin de la "confianza" inventada** (regla 8): los `confidence_score`
  hardcodeados (0.92, 0.95…) ya NO se muestran como "Conf: 92%" al LLM ni
  en la UI. Eran valores decorativos sin calibración de cohortes — el
  mismo patrón que Titan retiró ("asertividad 99.9%").
- **`evidence_tier` nuevo** (migración forward-only): `EMPIRICAL_5EVENT`
  (19 firmas del muro de 5 eventos, n=2,746 pacientes TCGA) vs
  `CURATED_LITERATURE` (25 firmas curadas de literatura). El triage
  reporta Z medido + tier; el ranking de la UI ordena por |Z|.
- **Marco de medición θ en el prompt LLM** (Axioma 0.2): B (razón R por
  par), V (proxy declarado m=R; u=NULL por diseño), ρ (1 sección
  transversal), W (un punto temporal), λ (|Z|>2.5 contra baseline n=40).
  El prompt declara que el diagnóstico es una sombra Π_θ — distinta
  patología puede producir la misma sombra.
- **φ honesto**: el índice de fricción F se etiqueta en el prompt como
  "φ proxy, umbral de diseño 0.5, no calibrado" (marco v34: φ postulado,
  no medido).
- README: ranking por |Z| + tier de evidencia, sin porcentajes inventados.

### Bugs corregidos (todos medidos antes del fix)
1. **Firmas duplicadas 4×** en la DB del volumen (176 filas / 44
   distintas): `INSERT OR IGNORE` sin restricción UNIQUE nunca ignoraba —
   cada `compose up` re-sembraba. Fix: dedup (id mínimo) + índice único
   `ux_disease_signature`. Verificado idempotente: 44/44 tras rebuild.
   (timeseries auditada por el mismo defecto: 20/20 correcta — 5 pares ×
   4 timepoints, sin bug.)
2. **DNS embebido de Docker roto en WSL2** (apt exit 100 en ambos
   builds; medido: `getent hosts deb.debian.org` FAIL dentro del
   contenedor, OK con `--dns 8.8.8.8` y OK con `--network=host`): builds
   del compose con `network: host` documentado en el propio compose.
3. **`.env.fractal` sin gitignore** (archivo cifrado FRCTL3, 600): el
   patrón `*.env` no matchea. Añadido `.env.fractal`/`.env.*` al
   `.gitignore` (verificado con `git check-ignore`).

### Verificación punta a punta
- DB construida local + en volumen: migración tier + dedup ✓ (19
  EMPIRICAL / 25 CURATED / 44 totales, idempotente).
- Triage smoke: expresión sana (medias del baseline) → ~0-3
  confirmaciones de banda; perturbada (CDK4 12×) → TNBC confirmada con
  tier y Z.
- Prompt LLM verificado programáticamente: `Conf:` ELIMINADO, marco θ
  PRESENTE, `u = NULL` PRESENTE, φ proxy PRESENTE (con resultado ACO).
- Servicios: `snt_agent_core` y `snt_mock_services` healthy, loopback
  127.0.0.1:8501/:8081, HTTP 200 ambos.

---

## 2026-10-20 — Separación como proyecto independiente

- Migrado de `The-shadow-Node-Theory/genomic_agent/` con 45 commits
  preservados (`git subtree split`); docker compose solo loopback;
  alineado con release 2.5.2 / marco v34 / auditoría v32.
