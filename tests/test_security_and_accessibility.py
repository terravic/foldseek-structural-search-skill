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
from pathlib import Path
import re
import socketserver
import threading
from typing import Any
import pytest

import generate_dashboard
import run_pipeline
import search
import visualize_alignments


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

    for malicious_id in ("../admin", "abc/def", "ticket?inject=1", "a b"):
        with pytest.raises(RuntimeError, match="Invalid Foldseek ticket identifier"):
            search.submit_and_poll_foldseek(
                sample_pdb_path,
                ["pdb100"],
                client=_BadTicketClient(malicious_id),
                poll_interval_secs=0.0,
                finalization_wait_secs=0.0,
            )

    body, _ctype = search.build_multipart_payload(
        fields={'mode"\r\nX-Injected: yes': "3diaa"},
        files={"q": sample_pdb_path},
    )
    assert b"X-Injected:" not in body.split(b"\r\n\r\n", 1)[0] or b'\r\nX-Injected:' not in body


def test_local_http_handler_emits_security_headers_and_blocks_directory_listing(
    tmp_path: Path,
) -> None:
    (tmp_path / "dashboard.html").write_text("<!DOCTYPE html><title>ok</title>\n", encoding="utf-8")
    handler = partial(run_pipeline._HardenedDashboardHandler, directory=str(tmp_path))

    class _SilentHandler(run_pipeline._HardenedDashboardHandler):
        def log_message(self, format: str, *args: Any) -> None:  # noqa: A002
            return

    silent_handler = partial(_SilentHandler, directory=str(tmp_path))
    with socketserver.TCPServer(("127.0.0.1", 0), silent_handler) as httpd:
        port = httpd.server_address[1]
        thread = threading.Thread(target=httpd.serve_forever, daemon=True)
        thread.start()
        try:
            conn = http.client.HTTPConnection("127.0.0.1", port, timeout=5)
            conn.request("GET", "/dashboard.html")
            resp = conn.getresponse()
            _ = resp.read()
            assert resp.status == 200
            assert "default-src 'none'" in (resp.getheader("Content-Security-Policy") or "")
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
            httpd.shutdown()

    assert handler is not None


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
