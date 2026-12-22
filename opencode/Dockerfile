FROM debian:trixie-slim

RUN apt-get update && apt-get install -y --no-install-recommends ca-certificates curl \
    && rm -rf /var/lib/apt/lists/*

# Versión y huella fijas: la ruta que usa el motor es experimental y puede cambiar.
ARG OPENCODE_VERSION=2.5.1
ARG OPENCODE_SHA256=44fb9fb3de611c98ea42a1f5b5fc016952044f69afafd392b86f867b64291def
RUN curl -fsSL -o /tmp/opencode.tar.gz \
      "https://github.com/anomalyco/opencode/releases/download/v${OPENCODE_VERSION}/opencode-linux-x64.tar.gz" \
    && echo "${OPENCODE_SHA256}  /tmp/opencode.tar.gz" | sha256sum -c - \
    && tar -xzf /tmp/opencode.tar.gz -C /usr/local/bin opencode \
    && rm /tmp/opencode.tar.gz

# Sin volúmenes ni archivos del equipo: solo recibe texto y devuelve texto.
RUN useradd -m -u 1000 sntuser
USER sntuser
WORKDIR /home/sntuser
COPY --chown=sntuser:sntuser opencode.json .config/opencode/opencode.json

EXPOSE 4096

HEALTHCHECK --interval=15s --timeout=10s --start-period=20s --retries=5 \
    CMD curl -fsS -u "opencode:${OPENCODE_SERVER_PASSWORD}" http://localhost:4096/api/info >/dev/null || exit 1

CMD ["opencode", "serve", "--hostname", "0.0.0.0", "--port", "4096"]
