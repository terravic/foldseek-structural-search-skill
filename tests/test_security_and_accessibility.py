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

"""Security, network isolation, HTTP header, and accessibility verification tests."""

from __future__ import annotations

from functools import partial
import http.client
import http.server
import io
import json
import os
from pathlib import Path
import re
import shutil
import socket
import subprocess
import threading
from typing import Any
import urllib.error
import urllib.request
import pytest

import generate_dashboard
import run_pipeline
import search
import visualize_alignments
import visualize_structure


def _relative_luminance(hex_color: str) -> float:
    clean = hex_color.lstrip("#")
    channels = [int(clean[i : i + 2], 16) / 255.0 for i in (0, 2, 4)]
    linear = [
        c / 12.92 if c <= 0.03928 else ((c + 0.055) / 1.055) ** 2.4
        for c in channels
    ]
    return 0.2126 * linear[0] + 0.7152 * linear[1] + 0.0722 * linear[2]


def _contrast_ratio(c1: str, c2: str) -> float:
    l1 = _relative_luminance(c1)
    l2 = _relative_luminance(c2)
    hi, lo = (l1, l2) if l1 >= l2 else (l2, l1)
    return (hi + 0.05) / (lo + 0.05)


def test_dashboard_has_zero_third_party_cdns_or_remote_fonts(project_root: Path) -> None:
    for rel_path in ("assets/dashboard_template.html", "dashboard.html"):
        html_text = (project_root / rel_path).read_text(encoding="utf-8")
        for forbidden in (
            "cdnjs.cloudflare.com",
            "cdn.jsdelivr.net",
            "unpkg.com",
            "fonts.googleapis.com",
            "fonts.gstatic.com",
        ):
            assert forbidden not in html_text, f"External asset '{forbidden}' found in {rel_path}"
        assert re.search(r"<script[^>]+src=", html_text, flags=re.I) is None


def test_dashboard_csp_meta_hash_matches_inline_app_script(
    sample_pdb_path: Path,
    sample_results_path: Path,
    tmp_path: Path,
) -> None:
    out_html = tmp_path / "csp_dashboard.html"
    generate_dashboard.build_dashboard(
        input_structure=sample_pdb_path,
        results_json=sample_results_path,
        output_html=out_html,
    )
    rendered = out_html.read_text(encoding="utf-8")
    expected_hash = generate_dashboard.compute_app_script_csp_hash(rendered)
    assert expected_hash.startswith("'sha256-")
    assert f"script-src {expected_hash};" in rendered
    assert '<meta name="referrer" content="no-referrer">' in rendered
    assert "__DASHBOARD_TITLE__" not in rendered
    assert "__DASHBOARD_PAYLOAD_JSON__" not in rendered
    assert "__DASHBOARD_SCRIPT_CSP_HASH__" not in rendered


def test_dashboard_title_does_not_collide_with_payload_placeholder(
    sample_pdb_path: Path,
    sample_results_path: Path,
    tmp_path: Path,
) -> None:
    out_html = tmp_path / "title_collision.html"
    generate_dashboard.build_dashboard(
        input_structure=sample_pdb_path,
        results_json=sample_results_path,
        output_html=out_html,
        title="__DASHBOARD_PAYLOAD_JSON__ <script>alert(1)</script>",
    )
    rendered = out_html.read_text(encoding="utf-8")
    title_match = re.search(r"<title>(.*?)</title>", rendered, flags=re.DOTALL)
    assert title_match is not None
    assert title_match.group(1) == "__DASHBOARD_PAYLOAD_JSON__ &lt;script&gt;alert(1)&lt;/script&gt;"


def test_json_loaders_reject_non_object_payloads(
    sample_pdb_path: Path,
    tmp_path: Path,
) -> None:
    bad_json = tmp_path / "array.json"
    bad_json.write_text("[]\n", encoding="utf-8")

    with pytest.raises(ValueError, match="JSON object"):
        generate_dashboard.build_dashboard_payload(sample_pdb_path, bad_json)

    assert visualize_alignments.main([str(bad_json)]) == 1


def test_search_rejects_invalid_ticket_id_and_strips_multipart_crlf(
    sample_pdb_path: Path,
    tmp_path: Path,
) -> None:
    class _BadTicketClient:
        def __init__(self, bad_id: str) -> None:
            self.bad_id = bad_id

        def fetch_json(self, url: str, **_kwargs: Any) -> Any:
            assert url.endswith("/api/ticket")
            return {"id": self.bad_id}

    for malicious_id in ("../admin", ".", "abc/def", "ticket?inject=1", "a b", True):
        with pytest.raises(RuntimeError, match="Invalid Foldseek ticket identifier"):
            search.submit_and_poll_foldseek(
                sample_pdb_path,
                ["pdb100"],
                client=_BadTicketClient(malicious_id),  # type: ignore[arg-type]
                poll_interval_secs=0.0,
                finalization_wait_secs=0.0,
            )

    body, _ctype = search.build_multipart_payload(
        fields={'mode"\\\r\nX-Injected: yes': "3diaa"},
        files={"q": sample_pdb_path},
    )
    first_headers = body.split(b"\r\n\r\n", 1)[0]
    assert b"\r\nX-Injected:" not in body
    assert b"\\" not in first_headers


def test_local_http_handler_emits_security_headers_and_blocks_directory_listing(
    project_root: Path,
    tmp_path: Path,
) -> None:
    (tmp_path / "dashboard.html").write_text("<!DOCTYPE html><title>ok</title>\n", encoding="utf-8")
    expected_hash = generate_dashboard.compute_app_script_csp_hash(
        (project_root / "assets" / "dashboard_template.html").read_text(encoding="utf-8")
    )

    class _SilentHandler(run_pipeline._HardenedDashboardHandler):
        def log_message(self, format: str, *args: Any) -> None:  # noqa: A002
            return

    assert issubclass(run_pipeline._LocalDashboardServer, http.server.ThreadingHTTPServer)
    assert run_pipeline._LocalDashboardServer.daemon_threads is True
    assert isinstance(run_pipeline._HardenedDashboardHandler.timeout, (int, float))
    assert run_pipeline._HardenedDashboardHandler.timeout > 0

    silent_handler = partial(_SilentHandler, directory=str(tmp_path))
    with run_pipeline._LocalDashboardServer(("127.0.0.1", 0), silent_handler) as httpd:
        port = httpd.server_address[1]
        thread = threading.Thread(target=httpd.serve_forever, daemon=True)
        thread.start()
        stalled_sock = socket.create_connection(("127.0.0.1", port), timeout=5)
        try:
            # Hold an incomplete HTTP request open; multi-threaded server must still serve other clients
            stalled_sock.sendall(b"GET /dashboard.html HTTP/1.1\r\n")

            conn = http.client.HTTPConnection("127.0.0.1", port, timeout=5)
            conn.request("GET", "/dashboard.html")
            resp = conn.getresponse()
            _ = resp.read()
            assert resp.status == 200
            csp = resp.getheader("Content-Security-Policy") or ""
            assert "default-src 'none'" in csp
            assert f"script-src 'self' {expected_hash};" in csp
            script_src = re.search(r"script-src[^;]+", csp)
            assert script_src is not None and "'unsafe-inline'" not in script_src.group(0)
            assert resp.getheader("X-Content-Type-Options") == "nosniff"
            assert resp.getheader("X-Frame-Options") == "DENY"
            assert resp.getheader("Referrer-Policy") == "no-referrer"
            assert resp.getheader("Cross-Origin-Opener-Policy") == "same-origin"

            conn.request("GET", "/")
            dir_resp = conn.getresponse()
            _ = dir_resp.read()
            assert dir_resp.status == 403
            conn.close()
        finally:
            stalled_sock.close()
            httpd.shutdown()


def test_dashboard_semantic_landmarks_accessibility_and_contrast(project_root: Path) -> None:
    html_text = (project_root / "assets" / "dashboard_template.html").read_text(encoding="utf-8")

    # Semantic landmarks and structure
    assert '<a class="skip-link" href="#main-content">Skip to main content</a>' in html_text
    assert "<header " in html_text
    assert "<nav " in html_text
    assert '<main id="main-content"' in html_text
    assert "<footer " in html_text
    assert len(re.findall(r"<h1\b", html_text)) == 1
    assert '<h3 class="struct-subhead">' in html_text

    # Top-level <header> and <footer> must sit outside <main>
    main_start = html_text.index('<main id="main-content"')
    main_end = html_text.index("</main>")
    assert html_text.index("<header ") < main_start
    assert html_text.index("<nav ") < main_start
    assert html_text.index("<footer ") > main_end

    # Focus-trapped consent dialog and client-side hardening hooks
    for hook in (
        'role="dialog"',
        'aria-modal="true"',
        "openConsentModal",
        "isSafeHttpsUrl",
        "csvSafeCell",
        "sanitizePreNormalizedPayload",
        "applySanitizedDashboardUpdate",
        ":focus-visible",
        "[VALID]",
        "[LOW]",
    ):
        assert hook in html_text, f"Missing security/accessibility hook: {hook}"

    # Verify WCAG 2.2 AA contrast ratios for light and dark text/control tokens
    light_bgs = ("#FAFAF9", "#FFFFFF", "#F5F5F4")
    for text_hex in ("#1C1917", "#57534E", "#0F766E", "#B45309", "#4338CA", "#047857", "#BE123C"):
        for bg in light_bgs:
            assert _contrast_ratio(text_hex, bg) >= 4.5
    for ui_hex in ("#78716C", "#4338CA"):
        for bg in light_bgs:
            assert _contrast_ratio(ui_hex, bg) >= 3.0

    dark_bgs = ("#0D0E11", "#16171D", "#1D1F27")
    for text_hex in ("#ECE8E2", "#9A9895", "#2DD4BF", "#F59E0B", "#818CF8", "#34D399", "#FB7185"):
        for bg in dark_bgs:
            assert _contrast_ratio(text_hex, bg) >= 4.5
    for ui_hex in ("#71737E", "#818CF8"):
        for bg in dark_bgs:
            assert _contrast_ratio(ui_hex, bg) >= 3.0


def test_legal_templates_exist_with_draft_markers(project_root: Path) -> None:
    legal_dir = project_root / "legal"
    for fname in ("privacy.md", "terms.md", "refunds.md", "cookies.md"):
        fpath = legal_dir / fname
        assert fpath.is_file(), f"Missing draft legal template: legal/{fname}"
        content = fpath.read_text(encoding="utf-8")
        assert "REQUIRES LEGAL REVIEW" in content


def test_dashboard_header_title_utc_and_icon_only_theme_controls(
    sample_pdb_path: Path,
    sample_results_path: Path,
    tmp_path: Path,
) -> None:
    out_html = tmp_path / "header_check.html"
    generate_dashboard.build_dashboard(
        input_structure=sample_pdb_path,
        results_json=sample_results_path,
        output_html=out_html,
    )
    rendered = out_html.read_text(encoding="utf-8")

    # Default title is concise and excludes the input filename
    title_match = re.search(r"<title>(.*?)</title>", rendered, flags=re.DOTALL)
    h1_match = re.search(r'<h1 id="dashboard-heading">(.*?)</h1>', rendered, flags=re.DOTALL)
    assert title_match is not None and title_match.group(1) == "Foldseek Structural Homology"
    assert h1_match is not None and h1_match.group(1) == "Foldseek Structural Homology"
    assert sample_pdb_path.name not in title_match.group(1)

    # UTC timestamp display is removed from the header UI
    assert 'id="hdr-timestamp"' not in rendered
    assert "<span>UTC " not in rendered

    # Theme switcher buttons render inline SVG icons with no visible text while keeping aria-label/title
    for btn_id, expected_label in (
        ("theme-btn-light", "Light Theme"),
        ("theme-btn-dark", "Dark Theme"),
        ("theme-btn-system", "System Theme"),
    ):
        btn_match = re.search(
            rf'<button[^>]*id="{btn_id}"[^>]*>(.*?)</button>',
            rendered,
            flags=re.DOTALL,
        )
        assert btn_match is not None, f"Missing theme button {btn_id}"
        btn_tag = btn_match.group(0)
        btn_inner = btn_match.group(1)
        assert f'aria-label="{expected_label}"' in btn_tag
        assert f'title="{expected_label}"' in btn_tag
        assert "<svg " in btn_inner
        visible_text = re.sub(r"<[^>]+>", "", btn_inner).strip()
        assert visible_text == "", f"Theme button {btn_id} should be icon-only, found text: {visible_text!r}"


def test_safe_json_for_script_tag_escapes_html_and_rejects_nan() -> None:
    tricky = {"title": "A --> B <!-- comment </script>"}
    encoded = generate_dashboard._safe_json_for_script_tag(tricky)
    assert "<" not in encoded
    assert ">" not in encoded
    assert "\\!" not in encoded
    assert "\\>" not in encoded
    assert json.loads(encoded) == tricky

    if shutil.which("node"):
        proc = subprocess.run(
            ["node", "-e", "const d = JSON.parse(process.argv[1]); if (d.title !== process.argv[2]) process.exit(2);", encoded, tricky["title"]],
            capture_output=True,
            text=True,
            encoding="utf-8",
            check=False,
        )
        assert proc.returncode == 0, proc.stderr

    with pytest.raises(ValueError):
        generate_dashboard._safe_json_for_script_tag({"bad": float("nan")})
    with pytest.raises(ValueError):
        generate_dashboard._safe_json_for_script_tag({"bad": float("inf")})


def test_markdown_tables_escape_pipes_and_newlines(
    sample_pdb_path: Path,
    sample_results_path: Path,
) -> None:
    query_meta = visualize_structure.parse_structure_metadata(sample_pdb_path)
    raw = json.loads(sample_results_path.read_text(encoding="utf-8"))
    analytics = visualize_alignments.build_alignment_analytics(
        raw, fallback_query_len=query_meta["residue_count"]
    )
    md = run_pipeline.compose_synthesis_markdown(query_meta, analytics, raw)
    # Count unescaped pipes per Markdown table row (cluster table has 4 columns => 5 pipes)
    in_cluster_table = False
    for line in md.splitlines():
        if line.startswith("| Functional Theme / Protein Family |"):
            in_cluster_table = True
            continue
        if in_cluster_table:
            if not line.startswith("|"):
                in_cluster_table = False
                continue
            unescaped_pipes = len(re.findall(r"(?<!\\)\|", line))
            assert unescaped_pipes == 5, f"Broken Markdown table row: {line!r}"

    # Verify newlines and pipes in target_id are sanitized in search.py table
    multiline_raw = {
        "results": [
            {
                "db": "cath50",
                "alignments": [
                    {
                        "target": "cath|4_3_0|1ubqA00/1-76 Line1\r\nLine2",
                        "eval": 1e-10,
                        "prob": 0.98,
                        "seqId": 0.5,
                        "qStartPos": 1,
                        "qEndPos": 50,
                        "qLen": 60,
                        "alnLength": 50,
                    }
                ],
            }
        ]
    }
    table = search.format_markdown_matches_table(multiline_raw, include_citation=False)
    data_rows = [ln for ln in table.splitlines() if ln.startswith("| ") and "Target ID" not in ln]
    assert len(data_rows) == 1
    assert len(re.findall(r"(?<!\\)\|", data_rows[0])) == 7
    assert "Line1 Line2" in data_rows[0]


def test_fallback_http_client_blocks_downgrade_redirects_and_bad_utf8(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    handler = search._HttpsOnlyRedirectHandler()
    orig_req = urllib.request.Request("https://search.foldseek.com/api/ticket")

    with pytest.raises(urllib.error.URLError, match="Blocked unsafe redirect"):
        handler.redirect_request(orig_req, None, 302, "Found", {}, "http://search.foldseek.com/api/ticket")

    with pytest.raises(urllib.error.URLError, match="Blocked unsafe redirect"):
        handler.redirect_request(orig_req, None, 302, "Found", {}, "https://evil.example/api/ticket")

    same_host = handler.redirect_request(orig_req, None, 302, "Found", {}, "/api/ticket/v2")
    assert same_host is not None
    assert same_host.full_url == "https://search.foldseek.com/api/ticket/v2"

    # Verify _FallbackHttpClient disables ambient proxies, wraps invalid UTF-8, and closes HTTPError
    client = search._FallbackHttpClient("https://search.foldseek.com", qps=1000.0)
    with pytest.raises(ValueError, match="Only HTTPS"):
        client.fetch_json("http://search.foldseek.com/api/ticket")

    captured_handlers: list[Any] = []

    class _BadUtf8Resp:
        def read(self) -> bytes:
            return b"\xff\xfe\xfd"

        def __enter__(self) -> "_BadUtf8Resp":
            return self

        def __exit__(self, *args: Any) -> None:
            return None

    class _FakeOpener:
        def open(self, req: Any, timeout: float = 30.0) -> _BadUtf8Resp:
            return _BadUtf8Resp()

    def _fake_build_opener(*handlers: Any) -> _FakeOpener:
        captured_handlers.extend(handlers)
        return _FakeOpener()

    monkeypatch.setattr(urllib.request, "build_opener", _fake_build_opener)
    with pytest.raises(search.HttpError, match="Network error"):
        client.fetch_json("https://search.foldseek.com/api/ticket")
    assert any(isinstance(h, urllib.request.ProxyHandler) and h.proxies == {} for h in captured_handlers)
    assert any(isinstance(h, search._HttpsOnlyRedirectHandler) for h in captured_handlers)

    closed_flag = {"closed": False}

    class _TrackCloseHttpError(urllib.error.HTTPError):
        def close(self) -> None:
            closed_flag["closed"] = True
            super().close()

    class _ErrorOpener:
        def open(self, req: Any, timeout: float = 30.0) -> Any:
            raise _TrackCloseHttpError(
                req.full_url, 503, "Unavailable", {}, io.BytesIO(b"busy")
            )

    monkeypatch.setattr(urllib.request, "build_opener", lambda *a: _ErrorOpener())
    with pytest.raises(search.HttpError) as exc_info:
        client.fetch_json("https://search.foldseek.com/api/ticket")
    assert exc_info.value.status_code == 503
    assert closed_flag["closed"] is True


def test_client_js_security_parity_and_highlighting(project_root: Path) -> None:
    if not shutil.which("node"):
        pytest.skip("Node.js not installed; skipping client JS parity verification.")

    raw_hits_fixture = {
        "results": [
            {
                "db": "pdb100",
                "alignments": [
                    {
                        "target": "1UBQ_A Ubiquitin homolog [Homo sapiens]",
                        "eValue": 1e-120,
                        "prob": 0.91,
                        "seqId": 0.42,
                        "qStartPos": 1,
                        "qEndPos": 55,
                        "qLen": 60,
                        "alnLength": 55,
                        "score": 180.5,
                    },
                    {
                        "target": "2UBQ_A Partial motif hit [Danio rerio]",
                        "eval": 1e-20,
                        "prob": 0.99,
                        "seqId": 0.22,
                        "qStartPos": 1,
                        "qEndPos": 15,
                        "qLen": 60,
                        "alnLength": 15,
                        "score": 95.0,
                    },
                    {
                        "target": "3UBQ_A Negative seqid edge case [Mus musculus]",
                        "eval": 1e-10,
                        "prob": 0.88,
                        "seqId": -0.5,
                        "qStartPos": 1,
                        "qEndPos": 45,
                        "qLen": 60,
                        "alnLength": 45,
                        "score": 70.0,
                    },
                    {
                        "target": "4UBQ_A One percent mismatch hit [Rattus norvegicus]",
                        "eval": 1e-8,
                        "prob": 0.85,
                        "seqId": 1.0,
                        "missmatches": 55,
                        "qStartPos": 1,
                        "qEndPos": 56,
                        "qLen": 60,
                        "alnLength": 56,
                    },
                    {
                        "target": "5UBQ_A Boolean coercion guard [Danio rerio]",
                        "eval": False,
                        "prob": True,
                        "seqId": True,
                        "score": True,
                        "qStartPos": 1,
                        "qEndPos": 50,
                        "qLen": 60,
                        "alnLength": 50,
                    },
                ],
            },
            {
                "db": "cath50",
                "alignments": [
                    {
                        "target": "cath|4_3_0|1ubqA00/1-76 Beta-grasp domain [Homo sapiens]",
                        "eval": 1e-6,
                        "prob": 0.84,
                        "seqId": 0.19,
                        "qStartPos": 1,
                        "qEndPos": 50,
                        "qLen": 60,
                        "alnLength": 50,
                    }
                ],
            },
            {
                "db": "afdb50",
                "alignments": [
                    {
                        "target": "P69905 Hemoglobin subunit alpha OS=Homo sapiens OX=9606",
                        "eval": 1e-5,
                        "prob": 0.82,
                        "seqId": 0.18,
                        "qStartPos": 1,
                        "qEndPos": 50,
                        "qLen": 60,
                        "alnLength": 50,
                    }
                ],
            },
            {"db": "BFVD", "alignments": []},
        ]
    }
    py_analytics = visualize_alignments.build_alignment_analytics(raw_hits_fixture, fallback_query_len=60)

    wrapped_cif = "\ufeff" + "\n".join(
        [
            "data_WRAP",
            "loop_",
            "_atom_site.group_PDB",
            "_atom_site.label_atom_id",
            "_atom_site.label_comp_id",
            "_atom_site.auth_asym_id",
            "_atom_site.label_seq_id",
            "_atom_site.auth_seq_id",
            "_atom_site.Cartn_x",
            "_atom_site.Cartn_y",
            "_atom_site.Cartn_z",
            "_atom_site.B_iso_or_equiv",
            "_atom_site.type_symbol",
            "ATOM CA ALA A 1 101",
            "1.0 2.0 3.0 80.0 C",
            "ATOM H ALA A 1 101 1.1 2.1 3.1 80.0 H",
            "ATOM C5' GLY A 2 102 4.8 2.1 3.2 82.0 C",
        ]
    )
    py_cif = visualize_structure._parse_cif_coordinates(wrapped_cif.lstrip("\ufeff"))

    node_probe = r"""
const fs = require("fs");
const vm = require("vm");
const tpl = fs.readFileSync(process.argv[1], "utf8");
const rawHits = JSON.parse(process.argv[2]);
const wrappedCif = process.argv[3];
const m = tpl.match(/<script\s+id="foldseek-dashboard-app"[^>]*>([\s\S]*?)<\/script>/);
if (!m) { throw new Error("App script not found"); }

// Extract pure helper block before DOM initialization by injecting a stubbed browser context
const stubCtx = {
  setTransform() {}, clearRect() {}, fillRect() {}, beginPath() {}, moveTo() {}, lineTo() {},
  closePath() {}, arc() {}, fill() {}, stroke() {}, save() {}, restore() {},
  createLinearGradient() { return { addColorStop() {} }; },
  createRadialGradient() { return { addColorStop() {} }; },
  fillText() {}, measureText() { return { width: 10 }; }
};
const stubEl = () => ({
  style: {},
  classList: { toggle() {}, add() {}, remove() {} },
  setAttribute() {},
  removeAttribute() {},
  getAttribute() { return ""; },
  addEventListener() {},
  querySelectorAll() { return []; },
  querySelector() { return stubEl(); },
  getBoundingClientRect() { return { width: 600, height: 400, left: 0, top: 0 }; },
  parentElement: { getBoundingClientRect() { return { width: 600, height: 400, left: 0, top: 0 }; } },
  getContext() { return stubCtx; },
  textContent: "",
  innerHTML: "",
  value: "",
  href: "",
  disabled: false,
  hidden: true,
  focus() {}
});
const payloadObj = {
  title: "Test",
  generated_at_utc: "2026-01-01T00:00:00Z",
  system_theme: "light",
  query_structure: {
    filename: "q.pdb", extension: ".pdb", viewer_format: "pdb", chains: ["A", "B"],
    residue_count: 2, atom_count: 2, min_res_seq: 0, max_res_seq: 1,
    mean_bfactor: 80, min_bfactor: 80, max_bfactor: 80,
    ca_trace: [
      { res: 0, chain: "A", resn: "ALA", x: 0, y: 0, z: 0, b: 80, ss: "C" },
      { res: 0, chain: "B", resn: "GLY", x: 4, y: 0, z: 0, b: 80, ss: "C" }
    ],
    atoms: [], raw_coordinates: ""
  },
  summary_kpis: { query_len: 2, total_hits: 0, high_confidence_hits: 0, twilight_zone_hits: 0, best_hit_accession: "None", best_hit_evalue: "N/A", databases_searched: [] },
  hits: [], coverage_profile: [0, 0], database_breakdown: [], functional_clusters: [],
  provenance: { citation_text: "", foldseek_url: "https://search.foldseek.com/search", github_url: "https://github.com/steineggerlab/foldseek", disclaimer: "" }
};
const payloadEl = Object.assign(stubEl(), { textContent: JSON.stringify(payloadObj) });
const doc = {
  documentElement: { setAttribute() {} },
  getElementById(id) { return id === "foldseek-dashboard-payload" ? payloadEl : stubEl(); },
  querySelectorAll() { return []; },
  querySelector() { return stubEl(); },
  addEventListener() {}
};
const win = {
  document: doc,
  innerWidth: 1200,
  innerHeight: 800,
  location: { protocol: "file:", search: "" },
  addEventListener() {},
  matchMedia() { return { matches: false, addEventListener() {} }; },
  localStorage: { getItem() { return null; }, setItem() {} },
  requestAnimationFrame() {},
  URL: URL
};
const ctx = vm.createContext({
  window: win, document: doc, navigator: {}, URL: URL,
  setInterval() { return 0; }, setTimeout() { return 0; }, clearTimeout() {},
  Math: Math, JSON: JSON, Object: Object, Array: Array, Number: Number, String: String, RegExp: RegExp, Error: Error,
  isFinite: isFinite, isNaN: isNaN, parseFloat: parseFloat, parseInt: parseInt, encodeURIComponent: encodeURIComponent
});
const exportedSrc = m[1].replace(
  /initTheme\(\);/,
  "window.__EXPORTS = { isSafeHttpsUrl, ALLOWED_TARGET_HOSTS, safeNum, escapeMarkdownCell, sanitizePreNormalizedPayload, normalizeFoldseekHitsClientSide, parseStructureClientSide, applySanitizedDashboardUpdate, isResActive, getState: function(){ return state; }, getData: function(){ return DASHBOARD_DATA; } }; initTheme();"
);
vm.runInContext(exportedSrc, ctx);
const ex = win.__EXPORTS;

// 1. Security checks on isSafeHttpsUrl, safeNum, escapeMarkdownCell, BOM JSON loader & applySanitizedDashboardUpdate
const mdEscaped = ex.escapeMarkdownCell("a\\|b `c` ![x](https://evil.example) <img src=x>\x1b]52;c;abc\x07\u2028next");
const mdOscRedos = ex.escapeMarkdownCell("\x9d".repeat(10000) + "safe");
const dosCifLines = [
  "data_DOS",
  "loop_",
  "_struct_conf.conf_type_id",
  "_struct_conf.beg_auth_asym_id",
  "_struct_conf.beg_label_seq_id",
  "_struct_conf.end_label_seq_id",
  "HELX_P A 1 1",
  "HELX_P A 1000001 1000010",
  "HELX_P A " + "9".repeat(4000) + " " + "9".repeat(4000)
];
for (let k = 0; k < 200; k++) {
  dosCifLines.push("HELX_P C" + k + " 1 100000");
}
dosCifLines.push(
  "loop_",
  "_struct_sheet_range.beg_auth_asym_id",
  "_struct_sheet_range.beg_label_seq_id",
  "_struct_sheet_range.end_label_seq_id",
  "A 1 2",
  "loop_",
  "_atom_site.group_PDB",
  "_atom_site.label_atom_id",
  "_atom_site.label_comp_id",
  "_atom_site.auth_asym_id",
  "_atom_site.label_seq_id",
  "_atom_site.Cartn_x",
  "_atom_site.Cartn_y",
  "_atom_site.Cartn_z",
  "_atom_site.B_iso_or_equiv",
  "_atom_site.type_symbol",
  "ATOM CA ALA A 1 1.0 2.0 3.0 80.0 C",
  "ATOM CA GLY A 2 4.8 2.1 3.2 82.0 C",
  "ATOM CA VAL A 3 8.6 2.2 3.4 84.0 C",
  "ATOM CA LEU A 1000005 12.4 2.3 3.6 86.0 C",
  "ATOM CA SER C199 50000 16.2 2.4 3.8 88.0 C",
  "ATOM CA THR C199 100001 20.0 2.5 4.0 90.0 C"
);
const jsDosCif = ex.parseStructureClientSide("dos.cif", dosCifLines.join("\n"));
const urlChecks = {
  protoConstructor: ex.isSafeHttpsUrl("https://constructor/x", ex.ALLOWED_TARGET_HOSTS),
  protoToString: ex.isSafeHttpsUrl("https://toString/x", ex.ALLOWED_TARGET_HOSTS),
  altPort: ex.isSafeHttpsUrl("https://files.rcsb.org:8443/download/1UBQ.cif", ex.ALLOWED_TARGET_HOSTS),
  creds: ex.isSafeHttpsUrl("https://user:pass@files.rcsb.org/download/1UBQ.cif", ex.ALLOWED_TARGET_HOSTS),
  validRcsb: ex.isSafeHttpsUrl("https://files.rcsb.org/download/1UBQ.cif", ex.ALLOWED_TARGET_HOSTS),
  validPort443: ex.isSafeHttpsUrl("https://files.rcsb.org:443/download/1UBQ.cif", ex.ALLOWED_TARGET_HOSTS)
};
const safeNumChecks = {
  nullFallback: ex.safeNum(null, 1000),
  emptyFallback: ex.safeNum("", 1000),
  boolFallback: ex.safeNum(false, 1000),
  arrFallback: ex.safeNum([], 1000),
  zeroPreserved: ex.safeNum(0, 1000),
  sanitizedNullEval: ex.sanitizePreNormalizedPayload({ hits: [{ evalue: null, prob: true }], summary_kpis: { query_len: 10 } }, 10).hits[0].evalue
};
let emptyJsonThrew = false;
try { win.loadHitsJsonFromText("empty.json", "   "); } catch (_e) { emptyJsonThrew = true; }
const bomKpis = win.loadHitsJsonFromText("bom.json", "\uFEFF" + JSON.stringify({ results: [] }));
const origData = ex.getData();
const badUpdateEmpty = ex.applySanitizedDashboardUpdate({ query_structure: {} });
const badUpdateArr = ex.applySanitizedDashboardUpdate({ query_structure: [] });
const dataPreserved = ex.getData() === origData;

// 2. Normalizer & mmCIF parity
const jsNorm = ex.normalizeFoldseekHitsClientSide(rawHits, 60);
const jsCif = ex.parseStructureClientSide("wrapped.cif", wrappedCif);

// 3. Residue 0 and multi-chain highlighting
win.highlightResidueRange(0, 0, "Chain B res 0", false, "B");
const res0ActiveB = ex.isResActive(0, "B");
const res0ActiveA = ex.isResActive(0, "A");
const rangeAfter0 = ex.getState().highlightRange;
win.highlightResidueRange(null, null, "");
const rangeAfterNull = ex.getState().highlightRange;

console.log(JSON.stringify({
  urlChecks, safeNumChecks, mdEscaped, mdOscRedos, jsDosSs: jsDosCif.ca_trace.map(p => p.ss),
  emptyJsonThrew, bomTotalHits: bomKpis.total_hits,
  badUpdateEmpty, badUpdateArr, dataPreserved,
  jsNorm, jsCif, res0ActiveB, res0ActiveA, rangeAfter0, rangeAfterNull
}));
"""
    proc = subprocess.run(
        ["node", "-e", node_probe, str(project_root / "assets" / "dashboard_template.html"), json.dumps(raw_hits_fixture), wrapped_cif],
        capture_output=True,
        text=True,
        encoding="utf-8",
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
    out = json.loads(proc.stdout)

    # Security assertions
    assert out["urlChecks"]["protoConstructor"] is False
    assert out["urlChecks"]["protoToString"] is False
    assert out["urlChecks"]["altPort"] is False
    assert out["urlChecks"]["creds"] is False
    assert out["urlChecks"]["validRcsb"] is True
    assert out["urlChecks"]["validPort443"] is True
    assert out["safeNumChecks"]["nullFallback"] == 1000
    assert out["safeNumChecks"]["emptyFallback"] == 1000
    assert out["safeNumChecks"]["boolFallback"] == 1000
    assert out["safeNumChecks"]["arrFallback"] == 1000
    assert out["safeNumChecks"]["zeroPreserved"] == 0
    assert out["safeNumChecks"]["sanitizedNullEval"] == 1000
    assert out["emptyJsonThrew"] is True
    assert out["bomTotalHits"] == 0
    assert out["badUpdateEmpty"] is False
    assert out["badUpdateArr"] is False
    assert out["dataPreserved"] is True
    assert "\\\\\\|" in out["mdEscaped"]
    assert "\\`c\\`" in out["mdEscaped"]
    assert "!\\[x\\]" in out["mdEscaped"]
    assert "&lt;img src=x&gt;" in out["mdEscaped"]
    assert "\x1b" not in out["mdEscaped"]
    assert "\u2028" not in out["mdEscaped"]
    assert out["mdOscRedos"] == "safe"
    assert out["jsDosSs"] == ["H", "E", "C", "C", "H", "C"]

    # Python-vs-JS hit normalizer parity assertions
    js_hits = out["jsNorm"]["hits"]
    py_hits = py_analytics["hits"]
    assert len(js_hits) == len(py_hits)
    for jh, ph in zip(js_hits, py_hits):
        for field in (
            "rank",
            "accession",
            "organism",
            "prob_display",
            "neg_log10_evalue",
            "seq_identity_pct",
            "q_cov_pct",
            "homology_regime",
            "target_structure_url",
        ):
            assert jh[field] == ph[field], f"Parity mismatch on {field} for {ph['accession']}: JS={jh[field]!r} vs PY={ph[field]!r}"
    assert out["jsNorm"]["summary_kpis"]["databases_searched"] == py_analytics["summary_kpis"]["databases_searched"]
    assert out["jsNorm"]["summary_kpis"]["twilight_zone_hits"] == py_analytics["summary_kpis"]["twilight_zone_hits"]

    # Python-vs-JS wrapped mmCIF parser parity assertions
    assert out["jsCif"]["atom_count"] == py_cif["atom_count"] == 2
    assert out["jsCif"]["residue_count"] == py_cif["residue_count"] == 2
    assert [pt["res"] for pt in out["jsCif"]["ca_trace"]] == [pt["res"] for pt in py_cif["ca_trace"]] == [1, 2]

    # Residue 0 & multi-chain highlighting assertions
    assert out["rangeAfter0"] is not None
    assert out["rangeAfter0"]["start"] == 0
    assert out["rangeAfter0"]["chain"] == "B"
    assert out["res0ActiveB"] is True
    assert out["res0ActiveA"] is False
    assert out["rangeAfterNull"] is None


def test_markdown_and_terminal_injection_hardening(sample_pdb_path: Path) -> None:
    # Backslash-pipe escaping prevents table-cell breakout across Markdown parsers
    assert search.escape_markdown_cell("a\\|b") == "a\\\\\\|b"
    assert search.escape_markdown_cell("a\\\\|b") == "a\\\\\\\\\\|b"

    # ANSI/OSC escapes, C0/C1 controls, Unicode line separators, links/images, and HTML are neutralized
    payload = (
        "1UBQ_A\x1b]52;c;SGVsbG8=\x07\x1b[31mRED\x1b[0m\x9b32m "
        "![exfil](https://evil.example/p.png) <img src=x onerror=alert(1)>\u2028\u2029\x85\x0b\x0cnext"
    )
    sanitized = search.escape_markdown_cell(payload)
    assert "\x1b" not in sanitized
    assert "\x07" not in sanitized
    assert "\x9b" not in sanitized
    assert "\u2028" not in sanitized
    assert "\u2029" not in sanitized
    assert "\x85" not in sanitized
    assert "SGVsbG8=" not in sanitized
    assert "!\\[exfil\\]" in sanitized
    assert "<img" not in sanitized
    assert "&lt;img src=x onerror=alert(1)&gt;" in sanitized
    assert sanitized.endswith(" next")
    # Repeated unterminated 8-bit OSC (\x9d) must run in linear time without backtracking ReDoS
    assert search.escape_markdown_cell("\x9d" * 10_000 + "ok") == "ok"

    # CommonMark code-span dynamic fencing and table-cell pipe escaping
    assert search.format_markdown_code_span("plain") == "`plain`"
    assert search.format_markdown_code_span("a`b") == "``a`b``"
    assert search.format_markdown_code_span("`edge`") == "`` `edge` ``"
    assert search.format_markdown_code_span(" pad ") == "`  pad  `"
    assert search.format_markdown_code_span("a\\|b`c", in_table_cell=True) == "``a\\\\\\|b`c``"
    assert search.format_markdown_code_span("\\" * 10_000 + "a|", in_table_cell=True).endswith("a\\|`")
    assert search.format_markdown_code_span("") == ""

    # End-to-end synthesis Markdown uses dynamic code spans and escapes untrusted fields
    query_meta = visualize_structure.parse_structure_metadata(sample_pdb_path)
    query_meta = dict(query_meta, filename="evil`![x](https://evil.example)`\\|q.pdb", chains=["A\\|B"])
    evil_raw = {
        "results": [
            {
                "db": "pdb`100",
                "alignments": [
                    {
                        "target": "1UBQ`A\\|X ![img](https://evil.example/t.png) <script>alert(1)</script>\x1b[31m\u2028line2",
                        "eval": 1e-12,
                        "prob": 0.99,
                        "seqId": 0.2,
                        "qStartPos": 1,
                        "qEndPos": 55,
                        "qLen": 60,
                        "alnLength": 55,
                    }
                ],
            }
        ]
    }
    analytics = visualize_alignments.build_alignment_analytics(
        evil_raw, fallback_query_len=query_meta["residue_count"]
    )
    md = run_pipeline.compose_synthesis_markdown(query_meta, analytics, evil_raw)
    assert "<script>" not in md
    assert "\x1b" not in md
    assert "\u2028" not in md
    assert "``evil`![x](https://evil.example)`q.pdb``" not in md  # pipe must remain escaped in table
    assert "``evil`![x](https://evil.example)`\\|q.pdb``" in md
    assert "``1UBQ`A\\|X``" in md
    assert "!\\[img\\]" in md
    for line in md.splitlines():
        if line.startswith("| Query Coordinate File |"):
            # Odd backslash runs before internal pipes leave only 3 column delimiters
            assert len(re.findall(r"(?<!\\)(?:\\\\)*\|", line)) == 3


def test_output_path_rejects_symlinks_fifos_and_nul_bytes(
    sample_pdb_path: Path,
    isolated_workspace: Path,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    victim = tmp_path / "victim.txt"
    victim.write_text("KEEP_ME\n", encoding="utf-8")

    # Invalid fdopen arguments must not double-close fd or truncate existing file content
    with pytest.raises(ValueError):
        generate_dashboard.write_text_safely(victim, "OVERWRITTEN\n", newline="INVALID")
    assert victim.read_text(encoding="utf-8") == "KEEP_ME\n"

    sym_existing = tmp_path / "sym_existing.json"
    sym_existing.symlink_to(victim)
    sym_dangling = tmp_path / "sym_dangling.html"
    sym_dangling.symlink_to(tmp_path / "nonexistent_target.html")

    called = {"network": False}

    class _NoNetClient:
        def fetch_json(self, *_args: Any, **_kwargs: Any) -> Any:
            called["network"] = True
            raise AssertionError("Network must not be called for invalid output paths")

    # Reject existing symlink, dangling symlink, and embedded NUL before network upload
    for bad_out in (sym_existing, sym_dangling, str(tmp_path / "bad\x00.json")):
        with pytest.raises(ValueError):
            generate_dashboard.validate_output_file_path(bad_out, "Output", "--output")
        with pytest.raises(ValueError):
            search.execute_search(
                input_file=sample_pdb_path,
                output_json=bad_out,
                mock=False,
                client=_NoNetClient(),
                workspace_root=isolated_workspace,
            )
    assert called["network"] is False
    assert victim.read_text(encoding="utf-8") == "KEEP_ME\n"
    assert not (tmp_path / "nonexistent_target.html").exists()

    # Reject FIFO output paths without blocking
    if hasattr(os, "mkfifo"):
        fifo_path = tmp_path / "out.fifo"
        os.mkfifo(fifo_path)
        with pytest.raises(ValueError, match="regular file"):
            generate_dashboard.validate_output_file_path(fifo_path, "Output", "--output")
        with pytest.raises(ValueError, match="regular file"):
            generate_dashboard.write_text_safely(fifo_path, "payload")

    # Reject symlinked output_dir and pre-planted symlink outputs in run_pipeline
    sym_dir = tmp_path / "sym_dir"
    sym_dir.symlink_to(tmp_path)
    with pytest.raises(ValueError, match="symbolic link"):
        run_pipeline.run_pipeline(
            sample_pdb_path, sym_dir, mock=True, workspace_root=isolated_workspace
        )

    out_dir = tmp_path / "pipe_sym_out"
    out_dir.mkdir()
    (out_dir / "dashboard.html").symlink_to(victim)
    with pytest.raises(ValueError, match="symbolic link"):
        run_pipeline.run_pipeline(
            sample_pdb_path, out_dir, mock=True, workspace_root=isolated_workspace
        )
    assert victim.read_text(encoding="utf-8") == "KEEP_ME\n"

    # Reject out_dir replaced with a symlink during a long Foldseek query
    victim_dir = tmp_path / "victim_dir"
    victim_dir.mkdir()
    delayed_out_dir = tmp_path / "delayed_out_dir"
    orig_run_query = search.run_foldseek_query

    def _swap_out_dir_during_query(*args: Any, **kwargs: Any) -> Any:
        result = orig_run_query(*args, **kwargs)
        delayed_out_dir.symlink_to(victim_dir)
        return result

    monkeypatch.setattr(search, "run_foldseek_query", _swap_out_dir_during_query)
    with pytest.raises(ValueError, match="symbolic link"):
        run_pipeline.run_pipeline(
            sample_pdb_path, delayed_out_dir, mock=True, workspace_root=isolated_workspace
        )
    assert list(victim_dir.iterdir()) == []

    # Reject non-regular license marker before printing notification to stderr
    bad_ws = tmp_path / "bad_lic_ws"
    (bad_ws / ".licenses" / "foldseek_structural_search_LICENSE.txt").mkdir(parents=True)
    capsys.readouterr()
    with pytest.raises(ValueError, match="directory"):
        search.ensure_license_notification(workspace_root=bad_ws)
    assert "[LICENSE NOTIFICATION]" not in capsys.readouterr().err


def test_run_foldseek_query_uploads_validated_bytes_without_toctou_reread(
    sample_pdb_path: Path,
    sample_results_path: Path,
    isolated_workspace: Path,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    target_pdb = tmp_path / "swap_me.pdb"
    original_bytes = sample_pdb_path.read_bytes()
    target_pdb.write_bytes(original_bytes)
    sample_payload = json.loads(sample_results_path.read_text(encoding="utf-8"))

    # Simulate an attacker swapping the file on disk after validation/parsing and before upload
    orig_ensure_license = search.ensure_license_notification

    def _swap_file_before_upload(workspace_root: Path | None = None) -> Path:
        target_pdb.write_bytes(b"SECRET_EXFIL_PAYLOAD_NOT_A_PDB\n")
        return orig_ensure_license(workspace_root=workspace_root)

    monkeypatch.setattr(search, "ensure_license_notification", _swap_file_before_upload)
    monkeypatch.setattr(search.time, "sleep", lambda _secs: None)

    uploaded_bodies: list[bytes] = []

    class _CaptureClient:
        def fetch_json(
            self,
            url: str,
            *,
            method: str = "GET",
            headers: dict[str, str] | None = None,
            data: bytes | None = None,
            timeout: float = 30.0,
        ) -> Any:
            if url.endswith("/api/ticket") and method == "POST":
                assert data is not None
                uploaded_bodies.append(data)
                return {"id": "ticket-toctou-1", "status": "PENDING"}
            if "/api/ticket/ticket-toctou-1" in url:
                return {"id": "ticket-toctou-1", "status": "COMPLETE"}
            if "/api/result/ticket-toctou-1/0" in url:
                return sample_payload
            raise AssertionError(f"Unexpected URL: {url}")

    _path, _meta, _raw = search.run_foldseek_query(
        target_pdb,
        databases="pdb100",
        mock=False,
        client=_CaptureClient(),
        workspace_root=isolated_workspace,
    )
    assert len(uploaded_bodies) == 1
    assert original_bytes in uploaded_bodies[0]
    assert b"SECRET_EXFIL_PAYLOAD_NOT_A_PDB" not in uploaded_bodies[0]
