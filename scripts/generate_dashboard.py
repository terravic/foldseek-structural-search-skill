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
# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///

"""Standalone HTML5 and WebGL Foldseek dashboard compiler."""

from __future__ import annotations

import argparse
import base64
from datetime import datetime, timezone
import errno
import hashlib
import html
import json
import logging
import os
from pathlib import Path
import re
import stat
import subprocess
import sys
from typing import Any

_SCRIPTS_DIR = Path(__file__).resolve().parent
_SKILL_ROOT = _SCRIPTS_DIR.parent
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

import visualize_alignments  # noqa: E402
import visualize_structure  # noqa: E402

LOGGER = logging.getLogger(__name__)
DEFAULT_TEMPLATE_PATH = _SKILL_ROOT / "assets" / "dashboard_template.html"

_APP_SCRIPT_RE = re.compile(
    r'<script\s+id="foldseek-dashboard-app"[^>]*>(.*?)</script>',
    flags=re.DOTALL,
)
_TEMPLATE_TOKEN_RE = re.compile(
    r"__DASHBOARD_TITLE__|__DASHBOARD_PAYLOAD_JSON__|__DASHBOARD_SCRIPT_CSP_HASH__"
)

FOLDSEEK_CITATION_TEXT = (
    "van Kempen, M., Kim, S.S., Tumescheit, C., Mirdita, M., Lee, J., "
    "Gilchrist, C.L.M., Soding, J., & Steinegger, M. (2023). Fast and accurate "
    "protein structure search with Foldseek. Nature Biotechnology, 41(12), "
    "1673-1682. doi:10.1038/s41587-023-01773-0."
)
FOLDSEEK_SERVER_URL = "https://search.foldseek.com/search"
FOLDSEEK_GITHUB_URL = "https://github.com/steineggerlab/foldseek"
RESEARCH_DISCLAIMER = (
    "Provided AS-IS for scientific research and structural bioinformatics analysis. "
    "Verify structural homology hypotheses experimentally before clinical or therapeutic use."
)


def detect_host_system_theme() -> str:
    """Detect native host operating system light or dark appearance preference."""
    env_theme = os.environ.get("GTK_THEME", "").lower()
    if "dark" in env_theme:
        return "dark"

    colorfgbg = os.environ.get("COLORFGBG", "")
    if ";" in colorfgbg:
        bg_token = colorfgbg.rsplit(";", 1)[-1].strip()
        if bg_token.isdigit() and int(bg_token) in {0, 8}:
            return "dark"

    try:
        proc = subprocess.run(
            ["gsettings", "get", "org.gnome.desktop.interface", "color-scheme"],
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=1.5,
            check=False,
        )
        if proc.returncode == 0 and "dark" in proc.stdout.lower():
            return "dark"
    except (OSError, subprocess.SubprocessError):
        pass

    try:
        kde_cfg = Path.home() / ".config" / "kdeglobals"
        if kde_cfg.is_file():
            if "dark" in kde_cfg.read_text(encoding="utf-8", errors="ignore").lower():
                return "dark"
    except (OSError, RuntimeError):
        pass

    return "light"


def _resolve_results_json(results_data: dict[str, Any] | str | Path | None) -> dict[str, Any]:
    if results_data is None:
        return {"results": []}
    if isinstance(results_data, (str, Path)):
        return visualize_alignments.load_results_json(results_data)
    if isinstance(results_data, dict):
        return results_data
    raise ValueError("results_data must be a dict, path to a JSON file, or None.")


def build_dashboard_payload(
    input_structure: str | Path,
    results_data: dict[str, Any] | str | Path | None = None,
    title: str | None = None,
    *,
    query_meta: dict[str, Any] | None = None,
    analytics: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Assemble and validate the normalized dashboard payload dictionary.

    Args:
        input_structure: Path to the query `.pdb`, `.cif`, or `.mmcif` coordinate file.
        results_data: Optional parsed Foldseek JSON dictionary or path to `.json` file.
        title: Optional custom dashboard title.
        query_meta: Optional pre-parsed structure metadata from `visualize_structure`.
        analytics: Optional pre-computed alignment analytics from `visualize_alignments`.

    Returns:
        Normalized payload dictionary conforming to `assets/dashboard_payload_schema.json`.
    """
    resolved_query_meta = (
        query_meta
        if query_meta is not None
        else visualize_structure.parse_structure_metadata(input_structure)
    )
    if analytics is not None:
        resolved_analytics = analytics
    else:
        raw_json = _resolve_results_json(results_data)
        resolved_analytics = visualize_alignments.build_alignment_analytics(
            raw_json=raw_json,
            fallback_query_len=resolved_query_meta["residue_count"],
        )

    resolved_title = (title or "").strip() or "Foldseek Structural Homology"

    payload: dict[str, Any] = {
        "title": resolved_title,
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "system_theme": detect_host_system_theme(),
        "query_structure": resolved_query_meta,
        "summary_kpis": resolved_analytics["summary_kpis"],
        "hits": resolved_analytics["hits"],
        "coverage_profile": resolved_analytics["coverage_profile"],
        "database_breakdown": resolved_analytics["database_breakdown"],
        "functional_clusters": resolved_analytics["functional_clusters"],
        "provenance": {
            "citation_text": FOLDSEEK_CITATION_TEXT,
            "foldseek_url": FOLDSEEK_SERVER_URL,
            "github_url": FOLDSEEK_GITHUB_URL,
            "disclaimer": RESEARCH_DISCLAIMER,
        },
    }
    return payload


def _safe_json_for_script_tag(data: dict[str, Any]) -> str:
    """Serialize JSON safely for embedding inside an HTML `<script type="application/json">` tag."""
    raw = json.dumps(data, ensure_ascii=True, allow_nan=False, separators=(",", ":"))
    return raw.replace("<", "\\u003c").replace(">", "\\u003e")


def compute_app_script_csp_hash(template_html: str) -> str:
    """Compute a CSP `'sha256-...'` source token for the inline dashboard application script."""
    match = _APP_SCRIPT_RE.search(template_html)
    if not match:
        return "'self'"
    digest = hashlib.sha256(match.group(1).encode("utf-8")).digest()
    encoded = base64.b64encode(digest).decode("ascii")
    return f"'sha256-{encoded}'"


def validate_output_file_path(
    path: str | Path,
    label: str,
    flag: str,
    *,
    dir_fd: int | None = None,
) -> Path:
    """Validate that an output file path is non-empty, NUL-free, not a symlink, and regular if present."""
    raw = str(path)
    if "\x00" in raw:
        raise ValueError(f"{label} ({flag}) contains an embedded NUL byte.")
    if not raw.strip():
        raise ValueError(f"{label} ({flag}) must be a non-empty file path.")
    resolved = Path(raw)
    if dir_fd is not None:
        leaf_name = resolved.name
        if not leaf_name or leaf_name in (".", ".."):
            raise ValueError(f"{label} '{path}' must specify a file name.")
        lstat_target: str | Path = leaf_name
    else:
        lstat_target = resolved
    try:
        st = os.lstat(lstat_target, dir_fd=dir_fd)
    except FileNotFoundError:
        return resolved
    if stat.S_ISLNK(st.st_mode):
        raise ValueError(f"{label} '{path}' must not be a symbolic link.")
    if stat.S_ISDIR(st.st_mode):
        raise ValueError(f"{label} '{path}' exists and is a directory.")
    if not stat.S_ISREG(st.st_mode):
        raise ValueError(
            f"{label} '{path}' exists and is not a regular file (special file or device)."
        )
    return resolved


def write_text_safely(
    path: str | Path,
    content: str,
    *,
    label: str = "Output path",
    flag: str = "--output",
    newline: str | None = None,
    dir_fd: int | None = None,
) -> Path:
    """Write UTF-8 text via a symlink- and special-file-safe file descriptor."""
    out_path = validate_output_file_path(path, label, flag, dir_fd=dir_fd)
    if dir_fd is None:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        open_target: str | Path = out_path
    else:
        open_target = out_path.name
    open_flags = (
        os.O_WRONLY
        | os.O_CREAT
        | getattr(os, "O_NOFOLLOW", 0)
        | getattr(os, "O_NONBLOCK", 0)
        | getattr(os, "O_CLOEXEC", 0)
    )
    try:
        fd = os.open(open_target, open_flags, 0o644, dir_fd=dir_fd)
    except OSError as exc:
        if exc.errno in (errno.ELOOP, getattr(errno, "EMLINK", errno.ELOOP)):
            raise ValueError(f"{label} '{out_path}' must not be a symbolic link.") from exc
        if exc.errno in (errno.ENXIO, errno.EISDIR):
            raise ValueError(f"{label} '{out_path}' is not a regular writable file.") from exc
        raise
    try:
        st = os.fstat(fd)
        if not stat.S_ISREG(st.st_mode):
            raise ValueError(
                f"{label} '{out_path}' is not a regular file (special file or device)."
            )
    except BaseException:
        os.close(fd)
        raise
    with os.fdopen(fd, "w", encoding="utf-8", newline=newline) as handle:
        handle.truncate(0)
        handle.write(content)
    return out_path


def build_dashboard(
    input_structure: str | Path,
    results_json: dict[str, Any] | str | Path | None = None,
    output_html: str | Path = "dashboard.html",
    title: str | None = None,
    template_path: Path | None = None,
    *,
    query_meta: dict[str, Any] | None = None,
    analytics: dict[str, Any] | None = None,
    dir_fd: int | None = None,
) -> Path:
    """Compile query coordinates and Foldseek alignments into a standalone HTML5 dashboard.

    Args:
        input_structure: Path to query `.pdb`, `.cif`, or `.mmcif` coordinate file.
        results_json: Optional parsed Foldseek JSON dict or path to saved Foldseek JSON file.
        output_html: Destination `.html` file path.
        title: Optional custom heading title.
        template_path: Optional override path to `dashboard_template.html`.
        query_meta: Optional pre-parsed structure metadata to avoid duplicate disk parsing.
        analytics: Optional pre-computed alignment analytics to avoid duplicate normalization.
        dir_fd: Optional pinned parent directory file descriptor on POSIX platforms.

    Returns:
        Path to the written standalone `.html` dashboard file.
    """
    out_path = validate_output_file_path(
        output_html,
        "Output HTML path",
        "--output",
        dir_fd=dir_fd,
    )

    if template_path is not None:
        if not str(template_path).strip():
            raise ValueError("Template path (template_path) must be a non-empty file path.")
        tpl_file = Path(template_path)
    else:
        tpl_file = DEFAULT_TEMPLATE_PATH
    if not tpl_file.is_file():
        raise FileNotFoundError(f"Dashboard HTML template missing at '{tpl_file}'.")

    payload = build_dashboard_payload(
        input_structure=input_structure,
        results_data=results_json,
        title=title,
        query_meta=query_meta,
        analytics=analytics,
    )

    template_html = tpl_file.read_text(encoding="utf-8")
    escaped_title = html.escape(payload["title"], quote=True)
    safe_json = _safe_json_for_script_tag(payload)
    script_csp_hash = compute_app_script_csp_hash(template_html)

    replacements = {
        "__DASHBOARD_TITLE__": escaped_title,
        "__DASHBOARD_PAYLOAD_JSON__": safe_json,
        "__DASHBOARD_SCRIPT_CSP_HASH__": script_csp_hash,
    }
    rendered_html = _TEMPLATE_TOKEN_RE.sub(
        lambda m: replacements[m.group(0)],
        template_html,
    )

    write_text_safely(
        out_path,
        rendered_html,
        label="Output HTML path",
        flag="--output",
        newline="\n",
        dir_fd=dir_fd,
    )
    LOGGER.info("Generated standalone Foldseek dashboard at %s", out_path)
    return out_path


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint for standalone dashboard compilation."""
    parser = argparse.ArgumentParser(
        description="Compile query 3D coordinates and optional Foldseek JSON results into a standalone HTML5 dashboard."
    )
    parser.add_argument(
        "--input_structure",
        required=True,
        help="Path to the query .pdb, .cif, or .mmcif coordinate file.",
    )
    parser.add_argument(
        "--results_json",
        required=False,
        default=None,
        help="Optional path to the Foldseek JSON results file.",
    )
    parser.add_argument(
        "--title",
        default=None,
        help="Optional custom dashboard title.",
    )
    parser.add_argument(
        "-o",
        "--output",
        required=True,
        help="Destination path for standalone dashboard HTML file.",
    )
    args = parser.parse_args(argv)

    try:
        build_dashboard(
            input_structure=args.input_structure,
            results_json=args.results_json,
            output_html=args.output,
            title=args.title,
        )
    except (FileNotFoundError, ValueError, json.JSONDecodeError, UnicodeDecodeError, OSError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
