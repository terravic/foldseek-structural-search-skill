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
# dependencies = [
#   "polite-http",
# ]
# ///

"""Unified end-to-end Foldseek structural search, Markdown synthesis, and dashboard pipeline."""

from __future__ import annotations

import argparse
from collections.abc import Iterator
import contextlib
import errno
from functools import lru_cache, partial
import http.server
import json
import os
from pathlib import Path
import stat
import sys
from typing import Any

_SCRIPTS_DIR = Path(__file__).resolve().parent
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

import generate_dashboard  # noqa: E402
import search  # noqa: E402
import visualize_alignments  # noqa: E402


def compose_synthesis_markdown(
    query_meta: dict[str, Any],
    analytics: dict[str, Any],
    raw_json: dict[str, Any],
) -> str:
    """Compose a comprehensive Markdown structural homology report and full alignment table."""
    kpis = analytics["summary_kpis"]
    hits: list[dict[str, Any]] = analytics["hits"]
    clusters: list[dict[str, Any]] = analytics["functional_clusters"]
    md_cell = search.escape_markdown_cell
    md_inline = search.sanitize_markdown_inline
    md_code = search.format_markdown_code_span
    md_code_cell = partial(search.format_markdown_code_span, in_table_cell=True)

    lines: list[str] = [
        f"# Foldseek 3D Structural Search Report: {md_code(query_meta['filename'])}",
        "",
        "## 1. Executive Summary",
        "",
        "| Metric | Value |",
        "|---|---|",
        f"| Query Coordinate File | {md_code_cell(query_meta['filename'])} ({md_code_cell(query_meta['extension'])}) |",
        f"| Detected Chains / Length | {md_cell(', '.join(query_meta['chains']) or 'A')} ({kpis['query_len']} residues, {query_meta['atom_count']} atoms) |",
        f"| Mean Query B-factor / pLDDT | {query_meta['mean_bfactor']:.2f} (range {query_meta['min_bfactor']:.2f} - {query_meta['max_bfactor']:.2f}) |",
        f"| Searched Databases | {md_cell(', '.join(kpis['databases_searched']) or 'N/A')} |",
        f"| Total Structural Hits | {kpis['total_hits']} |",
        f"| High-Confidence Homologs (`Prob >= 0.90`) | {kpis['high_confidence_hits']} |",
        f"| Remote Twilight-Zone Homologs (`Prob >= 0.80`, `Seq ID < 30%`) | {kpis['twilight_zone_hits']} |",
        f"| Best Hit (`Rank 1`) | {md_code_cell(kpis['best_hit_accession'])} (E-value {md_code_cell(kpis['best_hit_evalue'])}) |",
        "",
        "## 2. Top Structural Homologues",
        "",
    ]

    top_hits = hits[:5]
    if not top_hits:
        lines.append("No significant structural alignments were returned for this query.")
    else:
        for h in top_hits:
            lines.append(
                f"- **Rank {h['rank']}: {md_code(h['accession'])}** ({md_code(h['database'])}) - "
                f"{md_inline(h['description'])}. "
                f"`Prob = {h['prob_display']}`, `Q-Cov = {h['q_cov_display']}` "
                f"(residues {h['q_start']}-{h['q_end']}), "
                f"`E-value = {h['evalue_display']}`, `Seq Identity = {h['seq_identity_display']}`, "
                f"Regime: *{h['homology_regime']}*."
            )

    twilight_hits = [
        h
        for h in hits
        if h["homology_regime"] == visualize_alignments.REGIME_TWILIGHT_ZONE
    ][:5]
    lines.extend(["", "## 3. Remote Twilight-Zone Structural Homologues", ""])
    if not twilight_hits:
        lines.append(
            "No remote twilight-zone homologues (`Prob >= 0.80` with `Seq Identity < 30%`) detected."
        )
    else:
        for h in twilight_hits:
            lines.append(
                f"- **{md_code(h['accession'])}** ({md_code(h['database'])}): {md_inline(h['description'])} - "
                f"`Prob = {h['prob_display']}`, `Seq Identity = {h['seq_identity_display']}`, "
                f"`Q-Cov = {h['q_cov_display']}`, `E-value = {h['evalue_display']}`."
            )

    lines.extend(["", "## 4. Functional Family & Domain Cluster Breakdown", ""])
    if not clusters:
        lines.append("Insufficient target descriptions to derive recurring functional clusters.")
    else:
        lines.extend(
            [
                "| Functional Theme / Protein Family | Hit Count | Mean Prob | Representative Target |",
                "|---|---|---|---|",
            ]
        )
        for cl in clusters:
            lines.append(
                f"| {md_cell(cl['label'])} | {cl['count']} | {cl['mean_prob']:.3f} | {md_code_cell(cl.get('top_accession', ''))} |"
            )

    lines.extend(
        [
            "",
            search.format_markdown_matches_table(
                raw_json,
                max_hits=search.MAX_ALIGNMENT_HITS,
                include_citation=True,
                hits=hits,
            ).rstrip("\n"),
            "",
        ]
    )
    return "\n".join(lines)


@contextlib.contextmanager
def _open_safe_output_dir(out_dir: Path) -> Iterator[int | None]:
    """Create `out_dir` if absent, reject symlinks/non-dirs, and pin via `dir_fd` on POSIX."""
    if out_dir.is_symlink():
        raise ValueError(f"Output directory '{out_dir}' must not be a symbolic link.")
    try:
        out_dir.mkdir(parents=True, exist_ok=True)
    except FileExistsError as exc:
        raise ValueError(f"Output directory '{out_dir}' exists and is not a directory.") from exc
    st = os.lstat(out_dir)
    if stat.S_ISLNK(st.st_mode):
        raise ValueError(f"Output directory '{out_dir}' must not be a symbolic link.")
    if not stat.S_ISDIR(st.st_mode):
        raise ValueError(f"Output directory '{out_dir}' exists and is not a directory.")

    if (
        os.open in os.supports_dir_fd
        and os.lstat in os.supports_dir_fd
        and hasattr(os, "O_DIRECTORY")
        and hasattr(os, "O_NOFOLLOW")
    ):
        dir_flags = (
            os.O_RDONLY
            | os.O_DIRECTORY
            | os.O_NOFOLLOW
            | getattr(os, "O_CLOEXEC", 0)
        )
        try:
            dir_fd = os.open(out_dir, dir_flags)
        except OSError as exc:
            if exc.errno in (errno.ELOOP, getattr(errno, "EMLINK", errno.ELOOP)):
                raise ValueError(
                    f"Output directory '{out_dir}' must not be a symbolic link."
                ) from exc
            if exc.errno == errno.ENOTDIR:
                raise ValueError(
                    f"Output directory '{out_dir}' exists and is not a directory."
                ) from exc
            raise
        try:
            yield dir_fd
        finally:
            os.close(dir_fd)
    else:
        yield None


def run_pipeline(
    input_file: str | Path,
    output_dir: str | Path,
    databases: str = search.DEFAULT_DATABASES,
    mock: bool = False,
    title: str | None = None,
    *,
    workspace_root: Path | None = None,
) -> dict[str, Path]:
    """Execute full Foldseek search, Markdown synthesis, and dashboard generation pipeline."""
    raw_out_dir = str(output_dir)
    if "\x00" in raw_out_dir:
        raise ValueError("Output directory (--output_dir) contains an embedded NUL byte.")
    if not raw_out_dir.strip():
        raise ValueError("Output directory (--output_dir) must be a non-empty path.")
    out_dir = Path(raw_out_dir)
    if out_dir.is_symlink():
        raise ValueError(f"Output directory '{output_dir}' must not be a symbolic link.")
    if out_dir.exists() and not out_dir.is_dir():
        raise ValueError(f"Output directory '{output_dir}' exists and is not a directory.")

    dashboard_path = generate_dashboard.validate_output_file_path(
        out_dir / "dashboard.html",
        "Output HTML path",
        "--output_dir",
    )
    raw_input = str(input_file).strip()
    if raw_input and "\x00" not in raw_input:
        pre_stem = Path(raw_input).stem
        if pre_stem:
            generate_dashboard.validate_output_file_path(
                out_dir / f"{pre_stem}_foldseek_results.json",
                "Output JSON path",
                "--output_dir",
            )
            generate_dashboard.validate_output_file_path(
                out_dir / f"{pre_stem}_foldseek_results.md",
                "Output Markdown path",
                "--output_dir",
            )

    validated_structure, query_meta, raw_results = search.run_foldseek_query(
        input_file,
        databases=databases,
        mock=mock,
        workspace_root=workspace_root,
    )

    stem = validated_structure.stem
    json_path = out_dir / f"{stem}_foldseek_results.json"
    md_path = out_dir / f"{stem}_foldseek_results.md"

    with _open_safe_output_dir(out_dir) as out_dir_fd:
        generate_dashboard.write_text_safely(
            json_path,
            json.dumps(raw_results, indent=2) + "\n",
            label="Output JSON path",
            flag="--output_dir",
            dir_fd=out_dir_fd,
        )

        analytics = visualize_alignments.build_alignment_analytics(
            raw_json=raw_results,
            fallback_query_len=query_meta["residue_count"],
        )
        md_content = compose_synthesis_markdown(query_meta, analytics, raw_results)
        generate_dashboard.write_text_safely(
            md_path,
            md_content,
            label="Output Markdown path",
            flag="--output_dir",
            dir_fd=out_dir_fd,
        )

        generate_dashboard.build_dashboard(
            input_structure=validated_structure,
            results_json=raw_results,
            output_html=dashboard_path,
            title=title,
            query_meta=query_meta,
            analytics=analytics,
            dir_fd=out_dir_fd,
        )

    return {
        "json": json_path,
        "markdown": md_path,
        "dashboard": dashboard_path,
    }


@lru_cache(maxsize=2)
def _cached_local_http_csp(tpl_path_str: str, mtime_ns: int, size_bytes: int) -> str:
    del mtime_ns, size_bytes  # Cache invalidation keys when template changes on disk.
    script_src = generate_dashboard.compute_app_script_csp_hash(
        Path(tpl_path_str).read_text(encoding="utf-8")
    )
    return _format_local_http_csp(script_src)


def _format_local_http_csp(script_src: str) -> str:
    return (
        "default-src 'none'; "
        f"script-src 'self' {script_src}; "
        "style-src 'self' 'unsafe-inline'; "
        "img-src 'self' data: blob:; "
        "font-src 'self' data:; "
        "connect-src 'self' https://search.foldseek.com https://files.rcsb.org https://alphafold.ebi.ac.uk; "
        "base-uri 'none'; "
        "form-action 'none'; "
        "object-src 'none'; "
        "frame-ancestors 'none'"
    )


def _build_local_http_csp() -> str:
    """Build hash-locked HTTP CSP matching the inline dashboard application script."""
    tpl_path = generate_dashboard.DEFAULT_TEMPLATE_PATH
    try:
        st = tpl_path.stat()
        return _cached_local_http_csp(str(tpl_path), st.st_mtime_ns, st.st_size)
    except OSError:
        return _format_local_http_csp("'self'")


class _HardenedDashboardHandler(http.server.SimpleHTTPRequestHandler):
    """Static file handler emitting defensive security headers and blocking directory listings."""

    csp_header: str | None = None
    timeout = 30

    def __init__(self, *args: Any, csp_header: str | None = None, **kwargs: Any) -> None:
        if csp_header is not None:
            self.csp_header = csp_header
        super().__init__(*args, **kwargs)

    def end_headers(self) -> None:
        csp = self.csp_header or _build_local_http_csp()
        self.send_header("Content-Security-Policy", csp)
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("X-Frame-Options", "DENY")
        self.send_header("Referrer-Policy", "no-referrer")
        self.send_header("Cross-Origin-Opener-Policy", "same-origin")
        self.send_header("Permissions-Policy", "camera=(), microphone=(), geolocation=()")
        super().end_headers()

    def list_directory(self, path: str) -> Any:
        self.send_error(403, "Directory listing is disabled")
        return None


class _LocalDashboardServer(http.server.ThreadingHTTPServer):
    """Multi-threaded loopback HTTP server with platform-safe address reuse."""

    daemon_threads = True
    allow_reuse_address = os.name != "nt"


def _serve_directory(directory: Path, port: int) -> None:
    """Serve the output directory over local HTTP for browser inspection."""
    handler = partial(
        _HardenedDashboardHandler,
        directory=str(directory),
        csp_header=_build_local_http_csp(),
    )
    with _LocalDashboardServer(("127.0.0.1", port), handler) as httpd:
        bound_port = httpd.server_address[1]
        print(f"Serving dashboard at http://127.0.0.1:{bound_port}/dashboard.html (Ctrl+C to stop)")
        try:
            httpd.serve_forever()
        except KeyboardInterrupt:
            pass


def build_arg_parser() -> argparse.ArgumentParser:
    """Construct CLI parser for `run_pipeline.py`."""
    parser = argparse.ArgumentParser(
        description=(
            "Run the end-to-end Foldseek 3D structural search pipeline, emitting JSON, "
            "Markdown functional synthesis, and standalone HTML5 dashboard artifacts."
        )
    )
    parser.add_argument(
        "input_file",
        help="Path to query 3D protein coordinate file (.pdb, .cif, or .mmcif).",
    )
    parser.add_argument(
        "-o",
        "--output_dir",
        "--output-dir",
        dest="output_dir",
        required=True,
        help="Output directory where JSON, Markdown, and dashboard.html will be saved.",
    )
    parser.add_argument(
        "--databases",
        default=search.DEFAULT_DATABASES,
        help=(
            f"Comma-separated Foldseek databases (default: {search.DEFAULT_DATABASES}). "
            f"Allowed: {', '.join(search.ALLOWED_DATABASES)}"
        ),
    )
    parser.add_argument(
        "--mock",
        action="store_true",
        help="Execute deterministically offline using synthetic Foldseek results.",
    )
    parser.add_argument(
        "--title",
        default=None,
        help="Optional custom title for the generated HTML5 dashboard.",
    )
    parser.add_argument(
        "--serve",
        action="store_true",
        help="Start a local HTTP server in --output_dir after generating artifacts.",
    )
    parser.add_argument(
        "--port",
        type=int,
        default=8765,
        help="Local HTTP port when --serve is enabled (default: 8765).",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint for unified Foldseek pipeline."""
    parser = build_arg_parser()
    args = parser.parse_args(argv)

    if args.serve and not (1 <= args.port <= 65535):
        print(
            f"Error: Invalid HTTP port {args.port}; expected an integer between 1 and 65535.",
            file=sys.stderr,
        )
        return 1

    try:
        outputs = run_pipeline(
            input_file=args.input_file,
            output_dir=args.output_dir,
            databases=args.databases,
            mock=args.mock,
            title=args.title,
        )
    except (
        FileNotFoundError,
        ValueError,
        RuntimeError,
        TimeoutError,
        search.HttpError,
        OSError,
    ) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1

    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    print("Foldseek structural search pipeline completed.")
    print(f"  JSON payload:      {outputs['json']}")
    print(f"  Markdown report:   {outputs['markdown']}")
    print(f"  HTML5 dashboard:   {outputs['dashboard']}")
    print(f"  Citation:          {generate_dashboard.FOLDSEEK_CITATION_TEXT}")

    if args.serve:
        try:
            _serve_directory(Path(args.output_dir).resolve(), args.port)
        except OSError as exc:
            print(f"Error: {exc}", file=sys.stderr)
            return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
