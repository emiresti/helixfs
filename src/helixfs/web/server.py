"""Zero-dependency HTTP server and REST API router for the HelixFS Web Laboratory."""

from __future__ import annotations

from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import mimetypes
from pathlib import Path
from typing import Any
from urllib.parse import urlparse
import webbrowser

from helixfs import __version__
from helixfs.channel import ChannelConfig, simulate_channel
from helixfs.codec import decode_fasta, encode_text, parse_fasta
from helixfs.constraints import analyze_oligo, analyze_pool

STATIC_DIR = Path(__file__).resolve().parent / "static"
MAX_BODY_BYTES = 2 * 1024 * 1024  # 2 MiB guard

PRESETS: list[dict[str, str]] = [
    {
        "id": "franklin",
        "name_en": "Rosalind Franklin (Photo 51)",
        "name_tr": "Rosalind Franklin (Fotoğraf 51)",
        "text": (
            "Science and everyday life cannot and should not be separated. "
            "-- Rosalind Franklin, King's College London (1952), X-ray diffraction Photo 51."
        ),
    },
    {
        "id": "genome_json",
        "name_en": "Mini-Genome Plasmid JSON",
        "name_tr": "Mini-Genom Plazmid JSON",
        "text": json.dumps(
            {
                "construct": "pHelixFS-CRISPRa-v1",
                "organism": "Escherichia coli K-12",
                "promoter": "J23119",
                "length_bp": 4286,
                "gc_target": "50.0%",
                "checksum_mode": "CRC32+GF2-XOR",
                "vault_temp_c": 4,
            },
            indent=2,
        ),
    },
    {
        "id": "turkish_archive",
        "name_en": "Turkish Bio-Archive (UTF-8)",
        "name_tr": "Türkçe Biyo-Arşiv (UTF-8)",
        "text": (
            "İstanbul Biyoinformatik Laboratuvarı: Sentetik DNA veri depolama havuzu, "
            "homopolimer içermeyen Goldman üçlü kodlaması ile yüzyıllar boyu "
            "ğ, ü, ş, ı, ö, ç karakterlerini bit-birebir korur!"
        ),
    },
    {
        "id": "homopolymer_stress",
        "name_en": "Homopolymer Stress Test",
        "name_tr": "Homopolimer Stres Testi",
        "text": "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA00000000000000000000000000000000",
    },
]


def _parse_json_body(body: bytes | None) -> tuple[dict[str, Any] | None, str | None]:
    if not body:
        return None, "Request body must be non-empty JSON."
    try:
        parsed = json.loads(body.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        return None, f"Invalid JSON payload: {exc}"
    if not isinstance(parsed, dict):
        return None, "JSON body must be an object."
    return parsed, None


def handle_api_request(
    method: str,
    path: str,
    body: bytes | None = None,
) -> tuple[int, dict[str, Any]]:
    """Pure, socket-free API router returning `(status_code, response_dict)`."""
    route = urlparse(path).path.rstrip("/")

    if method == "GET" and route == "/api/health":
        return 200, {
            "status": "ok",
            "service": "helixfs",
            "version": __version__,
        }

    if method == "GET" and route == "/api/presets":
        return 200, {"presets": PRESETS}

    if method == "POST" and route == "/api/encode":
        data, err = _parse_json_body(body)
        if err or data is None:
            return 400, {"error": err or "Invalid request."}

        text = data.get("text")
        if not isinstance(text, str):
            return 400, {"error": "'text' field must be a string."}
        if len(text.encode("utf-8")) > 16_384:
            return 400, {"error": "Payload exceeds 16 KiB interactive lab limit."}

        try:
            redundancy = float(data.get("redundancy", 0.5))
            chunk_size = int(data.get("chunk_size", 16))
            compress = bool(data.get("compress", True))
            pool = encode_text(
                text,
                redundancy=redundancy,
                chunk_size=chunk_size,
                compress=compress,
            )
        except (TypeError, ValueError) as exc:
            return 400, {"error": str(exc)}

        return 200, {
            "pool": pool.to_dict(include_oligos=True),
            "fasta": pool.to_fasta(),
        }

    if method == "POST" and route == "/api/qc":
        data, err = _parse_json_body(body)
        if err or data is None:
            return 400, {"error": err or "Invalid request."}

        seq = data.get("sequence")
        fasta = data.get("fasta")

        if isinstance(seq, str) and seq.strip():
            rep = analyze_oligo(seq)
            return 200, {
                "mode": "single",
                "qc": rep.to_dict(),
            }

        if isinstance(fasta, str) and fasta.strip():
            records = parse_fasta(fasta)
            if not records:
                return 400, {"error": "No valid sequences found in FASTA."}
            pool_qc = analyze_pool([s for _, s in records])
            return 200, {
                "mode": "pool",
                "summary": pool_qc.to_dict(include_per_oligo=False),
                "sequences": [
                    {"name": name, "qc": analyze_oligo(s).to_dict()}
                    for name, s in records
                ],
            }

        return 400, {"error": "Provide a non-empty 'sequence' or 'fasta' field."}

    if method == "POST" and route == "/api/simulate":
        data, err = _parse_json_body(body)
        if err or data is None:
            return 400, {"error": err or "Invalid request."}

        text = data.get("text")
        if not isinstance(text, str):
            return 400, {"error": "'text' field must be a string."}
        if len(text.encode("utf-8")) > 16_384:
            return 400, {"error": "Payload exceeds 16 KiB interactive lab limit."}

        try:
            redundancy = float(data.get("redundancy", 0.5))
            chunk_size = int(data.get("chunk_size", 16))
            compress = bool(data.get("compress", True))
            years = float(data.get("years", 150.0))
            temperature_c = float(data.get("temperature_c", 20.0))
            platform = str(data.get("platform", "illumina")).lower()
            coverage = int(data.get("coverage", 10))
            seed = int(data.get("seed", 42))

            pool = encode_text(
                text,
                redundancy=redundancy,
                chunk_size=chunk_size,
                compress=compress,
            )
            cfg = ChannelConfig(
                years=years,
                temperature_c=temperature_c,
                platform=platform,
                coverage=coverage,
                seed=seed,
            )
            sim = simulate_channel(pool, cfg)
        except (TypeError, ValueError) as exc:
            return 400, {"error": str(exc)}

        return 200, {
            "pool": pool.to_dict(include_oligos=True),
            "fasta": pool.to_fasta(),
            "simulation": sim.to_dict(include_per_oligo=True),
        }

    if method == "POST" and route == "/api/decode":
        data, err = _parse_json_body(body)
        if err or data is None:
            return 400, {"error": err or "Invalid request."}

        fasta = data.get("fasta")
        if not isinstance(fasta, str) or not fasta.strip():
            return 400, {"error": "'fasta' field must be a non-empty string."}

        res = decode_fasta(fasta)
        return 200, {"result": res.to_dict()}

    return 404, {"error": f"Unknown API endpoint: {method} {route}"}


class HelixFSRequestHandler(BaseHTTPRequestHandler):
    """HTTP handler serving static frontend assets and `/api/*` JSON routes."""

    server_version = f"HelixFS/{__version__}"

    def log_message(self, format: str, *args: object) -> None:
        # Clean concise request logs on stdout.
        print(f"[HelixFS] {self.address_string()} - {format % args}")

    def _send_json(self, status_code: int, payload: dict[str, Any]) -> None:
        encoded = json.dumps(payload, ensure_ascii=False).encode("utf-8")
        self.send_response(status_code)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(encoded)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(encoded)

    def _serve_static(self, req_path: str) -> None:
        clean = urlparse(req_path).path
        if clean in ("", "/"):
            clean = "/index.html"
        rel = clean.lstrip("/")
        candidate = (STATIC_DIR / rel).resolve()

        # Prevent directory traversal outside STATIC_DIR.
        if STATIC_DIR.resolve() not in candidate.parents and candidate != STATIC_DIR.resolve():
            self.send_error(HTTPStatus.FORBIDDEN, "Forbidden")
            return
        if not candidate.is_file():
            self.send_error(HTTPStatus.NOT_FOUND, "Not Found")
            return

        content = candidate.read_bytes()
        ctype, _ = mimetypes.guess_type(str(candidate))
        if ctype is None:
            ctype = "application/octet-stream"
        if ctype.startswith("text/") or ctype in ("application/javascript", "application/json"):
            ctype = f"{ctype}; charset=utf-8"

        self.send_response(HTTPStatus.OK)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(content)))
        self.send_header("Cache-Control", "no-cache")
        self.end_headers()
        self.wfile.write(content)

    def do_GET(self) -> None:  # noqa: N802
        if urlparse(self.path).path.startswith("/api/"):
            status, payload = handle_api_request("GET", self.path, None)
            self._send_json(status, payload)
        else:
            self._serve_static(self.path)

    def do_POST(self) -> None:  # noqa: N802
        if not urlparse(self.path).path.startswith("/api/"):
            self.send_error(HTTPStatus.NOT_FOUND, "Not Found")
            return

        try:
            content_len = int(self.headers.get("Content-Length", "0"))
        except ValueError:
            self._send_json(400, {"error": "Invalid Content-Length header."})
            return

        if content_len < 0 or content_len > MAX_BODY_BYTES:
            self._send_json(413, {"error": "Request body exceeds maximum size."})
            return

        raw_body = self.rfile.read(content_len) if content_len > 0 else b""
        status, payload = handle_api_request("POST", self.path, raw_body)
        self._send_json(status, payload)


def run_server(
    host: str = "127.0.0.1",
    port: int = 8765,
    open_browser: bool = True,
) -> None:
    """Start the HelixFS interactive wet-lab web server."""
    server = ThreadingHTTPServer((host, port), HelixFSRequestHandler)
    url = f"http://{host}:{port}/"
    print(f"HelixFS Web Laboratory v{__version__} listening on {url}")
    print("Press Ctrl+C to stop.")
    if open_browser:
        webbrowser.open(url)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nShutting down HelixFS Web Laboratory...")
    finally:
        server.server_close()
