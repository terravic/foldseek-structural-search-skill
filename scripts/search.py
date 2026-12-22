#!/usr/bin/env python3
# Copyright 2026 Google LLC
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#
# Modifications Notice (Apache License 2.0, Section 4(b)):
# Extended from the baseline foldseek_structural_search search.py script to add
# workspace license notification enforcement, deterministic --mock offline mode,
# --dashboard standalone HTML5 visualization generation, and modular alignment
# normalization while preserving backward-compatible CLI arguments and stdout
# Markdown formatting.
# /// script
# requires-python = ">=3.10"
# dependencies = [
#   "polite-http",
# ]
# ///

"""Core Foldseek 3Di+AA REST API client, license guard, and Markdown/JSON emitter."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path
import re
import sys
import time
from typing import Any
import urllib.error
import urllib.parse
import urllib.request
import uuid

_SCRIPTS_DIR = Path(__file__).resolve().parent
_SKILL_ROOT = _SCRIPTS_DIR.parent
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

import generate_dashboard  # noqa: E402
import visualize_alignments  # noqa: E402
import visualize_structure  # noqa: E402

class _HttpsOnlyRedirectHandler(urllib.request.HTTPRedirectHandler):
    """Reject redirects that downgrade from HTTPS or leave the origin host."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        resolved = urllib.parse.urljoin(req.full_url, newurl)
        target = urllib.parse.urlparse(resolved)
        origin = urllib.parse.urlparse(req.full_url)
        if (
            target.scheme.lower() != "https"
            or target.netloc.lower() != origin.netloc.lower()
        ):
            raise urllib.error.URLError(f"Blocked unsafe redirect to {newurl!r}")
        return super().redirect_request(req, fp, code, msg, headers, resolved)


try:
    from polite_http import HttpError  # type: ignore[import-not-found]
    from polite_http import http_client as _polite_http_client  # type: ignore[import-not-found]
except ModuleNotFoundError:  # pragma: no cover - fallback for bare system Python without uv

    class HttpError(Exception):
        """Fallback HTTP error matching polite_http.HttpError."""

        def __init__(
            self,
            message: str,
            *,
            status_code: int | None = None,
            body: bytes | None = None,
            url: str | None = None,
        ) -> None:
            super().__init__(message)
            self.status_code = status_code
            self.body = body
            self.url = url

    _polite_http_client = None  # type: ignore[assignment]


class _FallbackHttpClient:
    """Rate-limited stdlib urllib fallback matching polite_http.HttpClient."""

    def __init__(self, base_url: str, qps: float = 1.0) -> None:
        self.base_url = base_url
        self.min_interval = 1.0 / max(qps, 0.01)
        self._last_call = 0.0

    def fetch_json(
        self,
        url: str,
        *,
        method: str = "GET",
        headers: dict[str, str] | None = None,
        data: bytes | None = None,
        timeout: float = 30.0,
    ) -> Any:
        parsed = urllib.parse.urlparse(url)
        if parsed.scheme.lower() != "https" or not parsed.netloc:
            raise ValueError(f"Only HTTPS URLs are permitted: {url!r}")
        elapsed = time.monotonic() - self._last_call
        if elapsed < self.min_interval:
            time.sleep(self.min_interval - elapsed)
        self._last_call = time.monotonic()
        req_headers = {"User-Agent": "foldseek-structural-search/1.0"}
        if headers:
            req_headers.update(headers)
        req = urllib.request.Request(url, data=data, headers=req_headers, method=method)
        opener = urllib.request.build_opener(
            urllib.request.ProxyHandler({}),
            _HttpsOnlyRedirectHandler(),
        )
        try:
            with opener.open(req, timeout=timeout) as resp:  # noqa: S310
                raw = resp.read().decode("utf-8")
                return json.loads(raw)
        except urllib.error.HTTPError as exc:
            try:
                err_body = exc.read()
            finally:
                exc.close()
            raise HttpError(
                f"HTTP Error {exc.code} while fetching {url}",
                status_code=exc.code,
                body=err_body,
                url=url,
            ) from exc
        except (urllib.error.URLError, OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
            raise HttpError(f"Network error fetching {url}: {exc}", url=url) from exc


_HttpClient = (
    _polite_http_client.HttpClient
    if _polite_http_client is not None
    else _FallbackHttpClient
)

FOLDSEEK_API_BASE = "https://search.foldseek.com"
ALLOWED_DATABASES: list[str] = [
    "afdb50",
    "afdb-swissprot",
    "pdb100",
    "BFVD",
    "mgnify_esm30",
    "cath50",
    "gmgcl_id",
    "bfmd",
    "afdb-proteome",
]
ALLOWED_EXTENSIONS: set[str] = set(visualize_structure.ALLOWED_EXTENSIONS)
MAX_ALIGNMENT_HITS: int = visualize_alignments.MAX_ALIGNMENT_HITS
DEFAULT_EVALUE: float = visualize_alignments.DEFAULT_EVALUE
DEFAULT_DATABASES: str = "pdb100,afdb50"

CLIENT = _HttpClient(FOLDSEEK_API_BASE, qps=1)

LICENSE_REL_PATH = Path(".licenses") / "foldseek_structural_search_LICENSE.txt"
LICENSE_NOTICE_LINE = (
    "Notification: Please review the Foldseek terms of use and licensing at "
    f"{generate_dashboard.FOLDSEEK_SERVER_URL} and {generate_dashboard.FOLDSEEK_GITHUB_URL} "
    "before using structural search results."
)


def resolve_workspace_root() -> Path:
    """Resolve workspace root directory for `.licenses/` storage without hardcoded paths."""
    if "FOLDSEEK_WORKSPACE_ROOT" in os.environ:
        env_override = os.environ["FOLDSEEK_WORKSPACE_ROOT"].strip()
        if not env_override:
            raise ValueError(
                "FOLDSEEK_WORKSPACE_ROOT is set but empty; provide a valid directory path."
            )
        resolved = Path(env_override).expanduser().resolve()
        if resolved.exists() and not resolved.is_dir():
            raise ValueError(
                f"FOLDSEEK_WORKSPACE_ROOT '{resolved}' is not a directory."
            )
        return resolved

    # Check if installed inside `<monorepo>/skills/foldseek_structural_search`
    monorepo_candidate = _SKILL_ROOT.parent.parent
    if (
        _SKILL_ROOT.parent.name == "skills"
        and (monorepo_candidate / "SKILL_LICENSES.md").is_file()
    ):
        return monorepo_candidate

    return _SKILL_ROOT


def ensure_license_notification(workspace_root: Path | None = None) -> Path:
    """Verify `.licenses/foldseek_structural_search_LICENSE.txt` exists; notify and create if absent."""
    root = workspace_root or resolve_workspace_root()
    license_file = root / LICENSE_REL_PATH
    generate_dashboard.validate_output_file_path(
        license_file,
        "License marker path",
        "FOLDSEEK_WORKSPACE_ROOT",
    )
    if license_file.is_file():
        return license_file

    timestamp_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    content = f"{LICENSE_NOTICE_LINE}\nTimestamp: {timestamp_utc}\n"

    print(
        "\n[LICENSE NOTIFICATION] " + LICENSE_NOTICE_LINE + "\n",
        file=sys.stderr,
    )
    generate_dashboard.write_text_safely(
        license_file,
        content,
        label="License marker path",
        flag="FOLDSEEK_WORKSPACE_ROOT",
    )
    return license_file


def validate_databases(databases_arg: str) -> list[str]:
    """Validate comma-separated database names against ALLOWED_DATABASES."""
    selected = [db.strip() for db in (databases_arg or "").split(",") if db.strip()]
    if not selected:
        raise ValueError(
            "No target databases specified. Allowed databases: "
            + ", ".join(ALLOWED_DATABASES)
        )

    invalid = [db for db in selected if db not in ALLOWED_DATABASES]
    if invalid:
        raise ValueError(
            f"Unsupported Foldseek database(s): {', '.join(invalid)}. "
            f"Allowed databases are: {', '.join(ALLOWED_DATABASES)}"
        )

    return list(dict.fromkeys(selected))


_TICKET_ID_RE = re.compile(r"^[A-Za-z0-9._\-]{1,128}$")
_ANSI_ESCAPE_RE = re.compile(
    r"\x1b(?:\][^\x07\x1b\r\n]*(?:\x07|\x1b\\)|\[[0-?]*[ -/]*[@-~]|[@-Z\\-_])"
    r"|\x9b[0-?]*[ -/]*[@-~]"
    r"|\x9d[^\x07\x9c\x9d\r\n]*(?:\x07|\x9c)"
)
_MD_LINEBREAK_RE = re.compile("[\r\n\x0b\x0c\x85\u2028\u2029]+")
_MD_CONTROL_RE = re.compile(r"[\x00-\x1f\x7f-\x9f]")
_BACKTICK_RUN_RE = re.compile(r"`+")
_MD_INLINE_ESCAPE_TABLE = str.maketrans(
    {
        "\\": "\\\\",
        "`": "\\`",
        "[": "\\[",
        "]": "\\]",
        "<": "&lt;",
        ">": "&gt;",
    }
)


def _strip_terminal_and_linebreaks(value: Any) -> str:
    """Strip ANSI/OSC escapes and C0/C1 control chars while collapsing line breaks to spaces."""
    text = _ANSI_ESCAPE_RE.sub("", str(value))
    text = _MD_LINEBREAK_RE.sub(" ", text).replace("\t", " ")
    return _MD_CONTROL_RE.sub("", text)


def sanitize_markdown_inline(value: Any) -> str:
    """Sanitize untrusted text for safe single-line plain Markdown and terminal output."""
    return _strip_terminal_and_linebreaks(value).translate(_MD_INLINE_ESCAPE_TABLE)


def escape_markdown_cell(value: Any) -> str:
    """Sanitize untrusted text for safe embedding inside a Markdown table cell."""
    return sanitize_markdown_inline(value).replace("|", "\\|")


def format_markdown_code_span(value: Any, *, in_table_cell: bool = False) -> str:
    """Wrap untrusted text in a CommonMark-safe inline code span."""
    text = _strip_terminal_and_linebreaks(value)
    if in_table_cell and "|" in text:
        parts = text.split("|")
        escaped_parts: list[str] = []
        for part in parts[:-1]:
            trailing_bs = len(part) - len(part.rstrip("\\"))
            escaped_parts.append(part + ("\\" * trailing_bs) + r"\|")
        escaped_parts.append(parts[-1])
        text = "".join(escaped_parts)
    if not text:
        return ""
    max_ticks = max((len(m.group(0)) for m in _BACKTICK_RUN_RE.finditer(text)), default=0)
    fence = "`" * (max_ticks + 1)
    needs_pad = (
        text.startswith("`")
        or text.endswith("`")
        or ((text.startswith(" ") or text.endswith(" ")) and bool(text.strip(" ")))
    )
    if needs_pad:
        return f"{fence} {text} {fence}"
    return f"{fence}{text}{fence}"


def _sanitize_header_token(value: str) -> str:
    """Remove CR, LF, backslash, and double-quote characters from multipart header parameters."""
    return re.sub(r'[\r\n"\\]+', "_", value)


def build_multipart_payload(
    fields: dict[str, str | list[str]],
    files: dict[str, str | Path | tuple[str, bytes]],
) -> tuple[bytes, str]:
    """Construct an RFC 7578 `multipart/form-data` byte body and Content-Type header."""
    boundary = f"----FoldseekSkillBoundary{uuid.uuid4().hex}"
    chunks: list[bytes] = []

    for field_name, raw_val in fields.items():
        safe_field = _sanitize_header_token(str(field_name))
        values = raw_val if isinstance(raw_val, list) else [raw_val]
        for val in values:
            chunks.append(f"--{boundary}\r\n".encode("utf-8"))
            chunks.append(
                f'Content-Disposition: form-data; name="{safe_field}"\r\n\r\n'.encode(
                    "utf-8"
                )
            )
            chunks.append(f"{val}\r\n".encode("utf-8"))

    for file_field, file_spec in files.items():
        if isinstance(file_spec, tuple):
            raw_filename, file_bytes = file_spec
        else:
            path_obj = Path(file_spec)
            raw_filename = path_obj.name
            file_bytes = path_obj.read_bytes()
        safe_file_field = _sanitize_header_token(str(file_field))
        safe_filename = _sanitize_header_token(raw_filename)
        chunks.append(f"--{boundary}\r\n".encode("utf-8"))
        chunks.append(
            (
                f'Content-Disposition: form-data; name="{safe_file_field}"; '
                f'filename="{safe_filename}"\r\n'
                "Content-Type: application/octet-stream\r\n\r\n"
            ).encode("utf-8")
        )
        chunks.append(file_bytes)
        chunks.append(b"\r\n")

    chunks.append(f"--{boundary}--\r\n".encode("utf-8"))
    content_type = f"multipart/form-data; boundary={boundary}"
    return (b"".join(chunks), content_type)


def load_mock_results(selected_dbs: list[str]) -> dict[str, Any]:
    """Load deterministic offline synthetic Foldseek results for `--mock` execution."""
    mock_path = _SKILL_ROOT / "sample_data" / "sample_foldseek_results.json"
    if not mock_path.is_file():
        raise FileNotFoundError(
            f"Synthetic mock results fixture missing at '{mock_path}'."
        )
    raw: dict[str, Any] = json.loads(mock_path.read_text(encoding="utf-8"))
    all_groups = raw.get("results", [])
    if not isinstance(all_groups, list) or not selected_dbs:
        return raw

    filtered_groups = [
        grp for grp in all_groups if isinstance(grp, dict) and grp.get("db") in selected_dbs
    ]
    present = {grp.get("db") for grp in filtered_groups}
    for db in selected_dbs:
        if db not in present:
            filtered_groups.append({"db": db, "alignments": []})
    return {"query": raw.get("query", {}), "results": filtered_groups}


def _resolve_max_poll_seconds(max_poll_secs: float | None) -> float:
    if max_poll_secs is not None:
        source_label = "max_poll_secs"
        raw_val: Any = max_poll_secs
    elif "FOLDSEEK_MAX_POLL_SECONDS" in os.environ:
        source_label = "FOLDSEEK_MAX_POLL_SECONDS"
        raw_val = os.environ["FOLDSEEK_MAX_POLL_SECONDS"].strip()
    else:
        return 600.0

    if isinstance(raw_val, bool):
        raise ValueError(
            f"Invalid {source_label}={raw_val!r}: expected a positive finite number."
        )
    try:
        effective = float(raw_val)
    except (TypeError, ValueError) as exc:
        raise ValueError(
            f"Invalid {source_label}={raw_val!r}: expected a positive finite number."
        ) from exc
    if not math.isfinite(effective) or effective <= 0:
        raise ValueError(
            f"Invalid {source_label} ({effective!r}): must be > 0 and finite."
        )
    return effective


def submit_and_poll_foldseek(
    structure_path: Path,
    selected_dbs: list[str],
    *,
    structure_bytes: bytes | None = None,
    client: Any = None,
    poll_interval_secs: float = 10.0,
    finalization_wait_secs: float = 3.0,
    max_poll_secs: float | None = None,
) -> dict[str, Any]:
    """Submit structure file to Foldseek API in `3diaa` mode, poll ticket, and return JSON."""
    http = client or CLIENT
    effective_max_poll = _resolve_max_poll_seconds(max_poll_secs)

    if structure_bytes is None:
        validated_path, payload_bytes = visualize_structure.read_validated_structure_bytes(
            structure_path
        )
        upload_name = validated_path.name
    else:
        if not structure_bytes:
            raise ValueError(f"Coordinate payload for '{structure_path}' is empty (0 bytes).")
        payload_bytes = structure_bytes
        upload_name = Path(structure_path).name

    body_bytes, content_type = build_multipart_payload(
        fields={"mode": "3diaa", "database[]": selected_dbs},
        files={"q": (upload_name, payload_bytes)},
    )

    ticket_url = f"{FOLDSEEK_API_BASE}/api/ticket"
    ticket_resp = http.fetch_json(
        ticket_url,
        method="POST",
        headers={"Content-Type": content_type},
        data=body_bytes,
        timeout=30,
    )
    if not isinstance(ticket_resp, dict) or ticket_resp.get("id") in (None, ""):
        raise RuntimeError(
            f"Unexpected Foldseek ticket response payload: {ticket_resp!r}"
        )

    raw_ticket_id = ticket_resp["id"]
    if not isinstance(raw_ticket_id, str):
        raise RuntimeError(
            f"Invalid Foldseek ticket identifier received: {raw_ticket_id!r}"
        )
    ticket_id = raw_ticket_id.strip()
    if not _TICKET_ID_RE.match(ticket_id) or ticket_id == "." or ".." in ticket_id:
        raise RuntimeError(f"Invalid Foldseek ticket identifier received: {ticket_id!r}")
    encoded_ticket_id = urllib.parse.quote(ticket_id, safe="")
    status_url = f"{FOLDSEEK_API_BASE}/api/ticket/{encoded_ticket_id}"
    started = time.monotonic()

    while True:
        status_resp = http.fetch_json(status_url, timeout=20)
        status = (
            str(status_resp.get("status", "")).upper()
            if isinstance(status_resp, dict)
            else ""
        )
        if status == "COMPLETE":
            break
        if status == "ERROR":
            raise RuntimeError(
                f"Foldseek server returned ERROR status for ticket '{ticket_id}'."
            )
        elapsed = time.monotonic() - started
        if elapsed >= effective_max_poll:
            raise TimeoutError(
                f"Timed out waiting for Foldseek ticket '{ticket_id}' after {effective_max_poll:.0f}s."
            )
        if poll_interval_secs > 0:
            time.sleep(min(poll_interval_secs, max(0.0, effective_max_poll - elapsed)))

    if finalization_wait_secs > 0:
        time.sleep(finalization_wait_secs)

    result_url = f"{FOLDSEEK_API_BASE}/api/result/{encoded_ticket_id}/0"
    result_payload = http.fetch_json(result_url, timeout=120)
    if not isinstance(result_payload, dict):
        raise RuntimeError("Foldseek result endpoint did not return a JSON object.")
    return result_payload


def format_markdown_matches_table(
    raw_json: dict[str, Any],
    max_hits: int = MAX_ALIGNMENT_HITS,
    include_citation: bool = True,
    *,
    hits: list[dict[str, Any]] | None = None,
) -> str:
    """Format Foldseek JSON payload into the canonical Markdown alignment table."""
    resolved_hits = (
        hits[: max(0, max_hits)]
        if hits is not None
        else visualize_alignments.extract_and_normalize_hits(raw_json, max_hits=max_hits)
    )
    lines = [
        "### All Structural Matches",
        "| Target ID | Q-Cov | Prob | E-value | Seq Identity | Aln Length |",
        "|---|---|---|---|---|---|",
    ]
    for hit in resolved_hits:
        lines.append(
            f"| {escape_markdown_cell(hit['target_id'])} "
            f"| {escape_markdown_cell(hit['q_cov_display'])} "
            f"| {escape_markdown_cell(hit['prob_display'])} "
            f"| {escape_markdown_cell(hit['evalue_display'])} "
            f"| {escape_markdown_cell(hit['seq_identity_display'])} "
            f"| {escape_markdown_cell(hit['aln_len'])} |"
        )

    if include_citation:
        lines.extend(
            [
                "",
                "---",
                f"**Citation:** {generate_dashboard.FOLDSEEK_CITATION_TEXT}",
            ]
        )
    return "\n".join(lines) + "\n"


def run_foldseek_query(
    input_file: str | Path,
    databases: str = DEFAULT_DATABASES,
    *,
    mock: bool = False,
    client: Any = None,
    workspace_root: Path | None = None,
) -> tuple[Path, dict[str, Any], dict[str, Any]]:
    """Validate structure/databases, enforce license notice, and execute Foldseek search or mock."""
    validated_structure, structure_bytes = (
        visualize_structure.read_validated_structure_bytes(input_file)
    )
    # Verify non-zero coordinate records on the exact bytes that will be uploaded.
    query_meta = visualize_structure.parse_structure_metadata_from_bytes(
        validated_structure,
        structure_bytes,
    )
    selected_dbs = validate_databases(databases)

    ensure_license_notification(workspace_root=workspace_root)

    if mock:
        raw_results = load_mock_results(selected_dbs)
    else:
        raw_results = submit_and_poll_foldseek(
            validated_structure,
            selected_dbs,
            structure_bytes=structure_bytes,
            client=client,
        )
    return (validated_structure, query_meta, raw_results)


def execute_search(
    input_file: str | Path,
    output_json: str | Path = "foldseek_results.json",
    databases: str = DEFAULT_DATABASES,
    dashboard_path: str | Path | None = None,
    mock: bool = False,
    *,
    client: Any = None,
    workspace_root: Path | None = None,
) -> tuple[dict[str, Any], str]:
    """Validate inputs, run Foldseek search (or mock), write outputs, and return `(json_dict, markdown)`."""
    out_json_path = generate_dashboard.validate_output_file_path(
        output_json, "Output JSON path", "--output"
    )
    dash_out_path = (
        generate_dashboard.validate_output_file_path(
            dashboard_path, "Dashboard output path", "--dashboard"
        )
        if dashboard_path is not None
        else None
    )

    validated_structure, query_meta, raw_results = run_foldseek_query(
        input_file,
        databases=databases,
        mock=mock,
        client=client,
        workspace_root=workspace_root,
    )

    generate_dashboard.write_text_safely(
        out_json_path,
        json.dumps(raw_results, indent=2) + "\n",
        label="Output JSON path",
        flag="--output",
    )

    precomputed_hits: list[dict[str, Any]] | None = None
    if dash_out_path is not None:
        analytics = visualize_alignments.build_alignment_analytics(
            raw_json=raw_results,
            fallback_query_len=query_meta["residue_count"],
            max_hits=MAX_ALIGNMENT_HITS,
        )
        precomputed_hits = analytics["hits"]
        generate_dashboard.build_dashboard(
            input_structure=validated_structure,
            results_json=raw_results,
            output_html=dash_out_path,
            query_meta=query_meta,
            analytics=analytics,
        )

    markdown_report = format_markdown_matches_table(
        raw_results,
        max_hits=MAX_ALIGNMENT_HITS,
        include_citation=True,
        hits=precomputed_hits,
    )
    return (raw_results, markdown_report)


def build_arg_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser compatible with baseline `scripts/search.py`."""
    parser = argparse.ArgumentParser(
        description=(
            "Submit a 3D protein coordinate file (.pdb, .cif, or .mmcif) to the "
            "Foldseek REST API in 3diaa mode and output sorted structural alignments."
        )
    )
    parser.add_argument(
        "input_file",
        help="Path to physical 3D protein structure file (.pdb, .cif, or .mmcif).",
    )
    parser.add_argument(
        "-o",
        "--output",
        default="foldseek_results.json",
        help="Path to save the raw Foldseek JSON payload (default: foldseek_results.json).",
    )
    parser.add_argument(
        "--databases",
        default=DEFAULT_DATABASES,
        help=(
            f"Comma-separated Foldseek databases (default: {DEFAULT_DATABASES}). "
            f"Allowed: {', '.join(ALLOWED_DATABASES)}"
        ),
    )
    parser.add_argument(
        "--dashboard",
        default=None,
        help="Optional path to generate a standalone interactive HTML5 dashboard.",
    )
    parser.add_argument(
        "--mock",
        action="store_true",
        help="Run offline using deterministic synthetic Foldseek alignment data.",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint for Foldseek structural search."""
    parser = build_arg_parser()
    args = parser.parse_args(argv)

    try:
        _raw_json, markdown_table = execute_search(
            input_file=args.input_file,
            output_json=args.output,
            databases=args.databases,
            dashboard_path=args.dashboard,
            mock=args.mock,
        )
    except (
        FileNotFoundError,
        ValueError,
        RuntimeError,
        TimeoutError,
        HttpError,
        OSError,
    ) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1

    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    sys.stdout.write(markdown_table)
    return 0


if __name__ == "__main__":
    sys.exit(main())
