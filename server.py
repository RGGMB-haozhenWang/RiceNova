"""RiceNova local HTTP adapter. All application routing works without a socket."""
from __future__ import annotations

import json
import re
import os
import shutil
from http import HTTPStatus
from typing import Optional
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any
from urllib.parse import parse_qsl, unquote, urlsplit

from engine.bam_store import BamCheckStore, DEFAULT_STATE_DIR
from engine.chat_engine import _local_endpoint, handle_chat_query, ping_local_qwen
from engine.curated_kb import FILES, get_kb
from engine.breeder_tools import parse_table, stack
from engine.v21_kb import FILES as V21_FILES, get_v21
from engine.reporter import build_custom_parent_report, build_parent_report, render_report
from engine.schema import TIER_DEFINITIONS
from engine.stats import DatasetStore

APP_ROOT = Path(__file__).resolve().parent
DEFAULT_DATA_DIR = APP_ROOT / "data" / "mock_private"
WEB_ROOT = APP_ROOT / "web"
MAX_BODY = 256 * 1024
STATIC = {"index.html": "text/html", "styles.css": "text/css",
          "app.js": "text/javascript", "charts.js": "text/javascript"}
SVG_ASSETS = frozenset({"/assets/logo.svg", "/assets/hero-rice-genome.svg",
                        "/assets/evidence-architecture.svg", "/assets/empty-bam.svg"})
REPORT_TYPES = {"md": "text/markdown", "tsv": "text/tab-separated-values", "json": "application/json"}
Response = tuple[int, str, bytes, dict[str, str]]


def load_or_create_store(data_dir: Path = DEFAULT_DATA_DIR) -> DatasetStore:
    if not (data_dir / "dataset_manifest.json").exists():
        raise ValueError(f"Missing panel manifest in {data_dir}")
    return DatasetStore(data_dir)


def _json(data: Any, status: int = 200) -> Response:
    payload = json.dumps(data, ensure_ascii=False, allow_nan=False).encode()
    return status, "application/json; charset=utf-8", payload, {}


def _download(name: str, mime: str, data: bytes) -> Response:
    return 200, mime + "; charset=utf-8", data, {"Content-Disposition": f'attachment; filename="{name}"'}


def _export(report: dict, fmt: str) -> Response:
    text = render_report(report, fmt)
    name = re.sub(r"[^A-Za-z0-9_-]", "_", report["sample"]["sample_id"])
    return _download(f"RiceNova_{name}_QTN_report.{fmt}", REPORT_TYPES[fmt], text.encode())


def _get(store: DatasetStore, path: str, args: dict[str, str], web_root: Path, kb, checks, llm_url, v21) -> Response:
    static = path[1:] or "index.html"
    if static in STATIC and (web_root / static).is_file():
        return 200, STATIC[static] + "; charset=utf-8", (web_root / static).read_bytes(), {}
    if path in SVG_ASSETS:
        asset = web_root / static
        if not asset.parent.is_symlink() and not asset.is_symlink() and asset.is_file():
            return 200, "image/svg+xml; charset=utf-8", asset.read_bytes(), {}
    if path == "/api/bam-checks":
        return _json(checks.list_checks())
    match = re.fullmatch(r"/api/bam-checks/([^/]+)(/export)?", path)
    if match:
        report = checks.get_check(match[1])
        if not report:
            return _json({"error": "未找到亲本检查"}, 404)
        return _export(report, args.get("format", "md")) if match[2] else _json(report)
    if path == "/api/health":
        return _json({"status": "ok", "version": 3, "storage": "flat_files",
                      "v21_genes": v21.summary["genes"], "v21_tiers": v21.summary["by_evidence_tier"], "dataset_id": store.manifest["dataset_id"],
                      "bam_checks_count": checks.count(), "kb_genes": kb.summary["genes"],
                      "kb_sites": kb.summary["exact_sites"], "kb_sha256": kb.sha256,
                      "samtools_available": bool(shutil.which("samtools")),
                      "bcftools_available": bool(shutil.which("bcftools")), "llm_url": llm_url})
    if path == "/api/summary":
        return _json({**store.get_summary(), "tier_definitions": TIER_DEFINITIONS})
    if path == "/api/genes":
        return _json({"is_synthetic": bool(store.manifest.get("is_synthetic", True)), "genes": store.list_genes_overview()})
    if path.startswith("/api/genes/"):
        gene = path.removeprefix("/api/genes/")
        detail = store.get_gene_detail(gene, args.get("subpop", "All"))
        if detail:
            return _json(detail)
    if path == "/api/accessions":
        parents = args.get("parents_only", "").lower() in ("1", "true", "yes")
        term = args.get("q", "").casefold()
        items = [{**a, "phenotypes": store.phenotypes.get(a["sample_id"], {})}
                 for a in store.accessions if (not parents or a["is_parent"])
                 and term in (a["sample_id"] + " " + a["name"]).casefold()]
        return _json({"is_synthetic": bool(store.manifest.get("is_synthetic", True)), "accessions": items, "total": len(items)})
    if path.startswith(("/api/report/", "/api/export/")):
        report = build_parent_report(store, path.split("/", 3)[3])
        if report:
            if path.startswith("/api/export/"):
                return _export(report, args.get("format", "md"))
            return _json(report)
    if path == "/api/v21/summary":
        return _json(v21.summary)
    if path == "/api/v21/search":
        return _json(v21.search(q=args.get("q", ""), evidence_tier=args.get("evidence_tier", "All"),
                                has_bam_bed=args.get("has_bam_bed", "all"), vclass=args.get("vclass", "All"),
                                limit=int(args.get("limit", 40)), offset=int(args.get("offset", 0))))
    if path.startswith("/api/v21/gene/"):
        detail = v21.gene_detail(path.removeprefix("/api/v21/gene/"))
        if detail:
            return _json(detail)
    if path == "/api/kb/summary":
        return _json(kb.summary)
    if path == "/api/kb/search":
        return _json(kb.search(args.get("q", ""), args.get("vclass", "All"),
                                     int(args.get("limit", 40)), int(args.get("offset", 0))))
    if path.startswith("/api/kb/gene/"):
        detail = kb.gene_detail(path.removeprefix("/api/kb/gene/"))
        if detail:
            return _json(detail)
    if path.startswith("/api/kb/download/"):
        key = path.removeprefix("/api/kb/download/")
        for kind, name in V21_FILES.items():
            if key in (kind, "v21_" + kind, name, name.removesuffix(".tsv")):
                mime = "application/json" if kind == "manifest" else "text/tab-separated-values"
                return _download(name, mime, v21.files[kind])
        for kind, name in FILES.items():
            if key in (kind, name) or (kind == "haplotypes" and key in ("tsv", "hap")):
                mime = "text/plain" if kind == "txt" else "text/tab-separated-values"
                return _download(name, mime, kb.files[kind])
    return _json({"error": "未找到该资源"}, 404)


def _post(store: DatasetStore, path: str, args: dict[str, str], raw: bytes, kb, checks, llm_url, v21) -> Response:
    if path not in ("/api/chat", "/api/llm/ping", "/api/report/custom",
                    "/api/breeder/parse-table", "/api/breeder/stack"):
        return _json({"error": "未找到该接口"}, 404)
    body = json.loads(raw or b"{}")
    if not isinstance(body, dict):
        raise ValueError("请提交 JSON 对象")

    def field(key: str, default: str = "", limit: int = 160) -> str:
        value = body.get(key, default)
        if not isinstance(value, str) or len(value) > limit or any(c in value for c in "\0\t\r\n"):
            raise ValueError(f"字段格式错误 · {key}")
        return value.strip() or default

    if path == "/api/breeder/parse-table":
        result = parse_table(body.get("text"), v21, kb)
        if args.get("format") == "tsv":
            return _download("RiceNova_observations.tsv", REPORT_TYPES["tsv"], result["standardized_tsv"].encode())
        return _json(result)
    if path == "/api/breeder/stack":
        return _json(stack(store, body.get("targets"), body.get("sample_ids")))
    if path == "/api/report/custom":
        calls = body.get("site_calls", {})
        if not isinstance(calls, dict) or any(not isinstance(c, dict) for c in calls.values()):
            raise ValueError("site_calls 应为按位点编号组织的 JSON 对象")
        report = build_custom_parent_report(
            store, field("sample_id", "CUSTOM-01"), field("name", "自定义亲本"),
            field("subpopulation", "Unknown"), calls)
        return _export(report, args["format"]) if "format" in args else _json(report)
    url = field("base_url", llm_url or "http://127.0.0.1:11434/v1", 500)
    model = field("model", "qwen2.5:7b")
    if path == "/api/llm/ping":
        return _json(ping_local_qwen(url, model=model, llm_url=llm_url))
    query = field("query", limit=1000)
    if not query:
        raise ValueError("请输入查询内容")
    return _json(handle_chat_query(store, query, field("mode", "local"), url, model,
                                   kb=kb, checks=checks, llm_url=llm_url, v21=v21))


def dispatch_request(store: DatasetStore, method: str, raw_path: str, raw_body: bytes = b"",
                     web_root: Path = WEB_ROOT, *, state_dir: Optional[Path] = None,
                     kb_dir: Optional[Path] = None, llm_url: Optional[str] = None,
                     checks: Optional[BamCheckStore] = None, v21_dir: Optional[Path] = None) -> Response:
    """Return status, MIME type, encoded body and additional headers."""
    try:
        kb = get_kb(kb_dir)
        v21 = get_v21(v21_dir, kb_dir)
        checks = checks or BamCheckStore(state_dir or DEFAULT_STATE_DIR)
        url = urlsplit(raw_path)
        args = dict(parse_qsl(url.query, max_num_fields=32))
        path = unquote(url.path, errors="strict")
        if not path.startswith("/") or url.netloc or url.scheme:
            return _json({"error": "无效路径"}, 400)
        if method == "GET":
            return _get(store, path, args, web_root, kb, checks, llm_url, v21)
        if method == "POST":
            if len(raw_body) > MAX_BODY:
                return _json({"error": "请求过大"}, 413)
            return _post(store, path, args, raw_body, kb, checks, llm_url, v21)
        return _json({"error": "不支持该方法"}, 405)
    except (json.JSONDecodeError, RecursionError, UnicodeError):
        return _json({"error": "JSON 或字符编码无效"}, 400)
    except ValueError as error:
        return _json({"error": str(error)}, 400)


HEADERS = {
    "Cache-Control": "no-store", "X-Content-Type-Options": "nosniff",
    "Content-Security-Policy": "default-src 'self'; img-src 'self' data:; style-src 'self' 'unsafe-inline'; "
                               "object-src 'none'; base-uri 'none'; frame-ancestors 'none'",
}


def make_handler(store: DatasetStore, web_root: Path = WEB_ROOT, **config):
    class Handler(BaseHTTPRequestHandler):
        def _handle(self) -> None:
            try:
                size = int(self.headers.get("Content-Length", "0"))
            except ValueError:
                size = -1
            if size < 0 or size > MAX_BODY:
                self.send_error(413 if size > MAX_BODY else 400)
                return
            raw = self.rfile.read(size) if self.command == "POST" else b""
            status, mime, data, extra = dispatch_request(store, self.command, self.path, raw, web_root, **config)
            self.send_response(status)
            self.send_header("Content-Type", mime)
            self.send_header("Content-Length", str(len(data)))
            for key, value in {**HEADERS, **extra}.items():
                self.send_header(key, value)
            self.end_headers()
            self.wfile.write(data)

        do_GET = do_POST = _handle
    return Handler


def _prepare(data_dir, state_dir, kb_dir, llm_url, v21_dir):
    llm_url = llm_url or os.getenv("RICENOVA_LLM_URL") or None
    if llm_url:
        _local_endpoint(llm_url, "chat/completions", llm_url)
    get_v21(v21_dir, kb_dir)
    checks = BamCheckStore(state_dir)
    checks.count()
    return load_or_create_store(data_dir), dict(kb_dir=kb_dir, v21_dir=v21_dir, checks=checks, llm_url=llm_url)


def create_wsgi_app(data_dir: Path = DEFAULT_DATA_DIR, state_dir: Path = DEFAULT_STATE_DIR,
                    kb_dir: Optional[Path] = None, llm_url: Optional[str] = None, v21_dir: Optional[Path] = None):
    store, config = _prepare(data_dir, state_dir, kb_dir, llm_url, v21_dir)

    def application(environ, start_response):
        method = environ["REQUEST_METHOD"]
        try:
            size = int(environ.get("CONTENT_LENGTH") or 0)
        except ValueError:
            size = -1
        if not 0 <= size <= MAX_BODY:
            result = _json({"error": "请求长度错误"}, 413 if size > MAX_BODY else 400)
        else:
            # WSGI has already decoded the path as ISO-8859-1. Requote once for dispatch.
            from urllib.parse import quote_from_bytes
            path = quote_from_bytes(environ["PATH_INFO"].encode("latin1"))
            url = path + "?" + environ.get("QUERY_STRING", "")
            raw = environ["wsgi.input"].read(size) if size and method == "POST" else b""
            result = dispatch_request(store, method, url, raw, **config)
        status, mime, data, extra = result
        headers = {"Content-Type": mime, "Content-Length": str(len(data)), **HEADERS, **extra}
        start_response(f"{status} {HTTPStatus(status).phrase}", list(headers.items()))
        return [data]

    return application


def create_server(host: str = "127.0.0.1", port: int = 8650, data_dir: Path = DEFAULT_DATA_DIR,
                  state_dir: Path = DEFAULT_STATE_DIR, kb_dir: Optional[Path] = None,
                  llm_url: Optional[str] = None, v21_dir: Optional[Path] = None) -> tuple[ThreadingHTTPServer, DatasetStore]:
    store, config = _prepare(data_dir, state_dir, kb_dir, llm_url, v21_dir)
    return ThreadingHTTPServer((host, port), make_handler(store, **config)), store


def run_server(host: str = "127.0.0.1", port: int = 8650, data_dir: Path = DEFAULT_DATA_DIR,
               state_dir: Path = DEFAULT_STATE_DIR, kb_dir: Optional[Path] = None,
               llm_url: Optional[str] = None, production: bool = False, v21_dir: Optional[Path] = None) -> None:
    if production:
        try:
            from waitress import serve
        except ImportError:
            print("Waitress unavailable, falling back to ThreadingHTTPServer", flush=True)
        else:
            app = create_wsgi_app(data_dir, state_dir, kb_dir, llm_url, v21_dir)
            print(f"RiceNova v3 · Waitress · http://{host}:{port}/", flush=True)
            serve(app, host=host, port=port, max_request_body_size=MAX_BODY)
            return
    server, _ = create_server(host, port, data_dir, state_dir, kb_dir, llm_url, v21_dir)
    with server:
        print(f"RiceNova v3 · http://{host}:{server.server_port}/", flush=True)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass


if __name__ == "__main__":
    import sys
    from cli import main
    raise SystemExit(main(["serve", *sys.argv[1:]]))
