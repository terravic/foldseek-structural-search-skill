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

"""CLI smoke and negative validation tests for foldseek-structural-search."""

from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess
import sys
import pytest

import search

_AMBIENT_STRIP_VARS = (
    "HTTP_PROXY",
    "HTTPS_PROXY",
    "ALL_PROXY",
    "NO_PROXY",
    "http_proxy",
    "https_proxy",
    "all_proxy",
    "no_proxy",
    "FOLDSEEK_MAX_POLL_SECONDS",
    "GTK_THEME",
    "COLORFGBG",
)


def _run_cli(
    args: list[str],
    cwd: Path,
    ws_root: Path | None,
    *,
    extra_env: dict[str, str] | None = None,
) -> subprocess.CompletedProcess[str]:
    env = {k: v for k, v in os.environ.items() if k not in _AMBIENT_STRIP_VARS}
    if ws_root is not None:
        env["FOLDSEEK_WORKSPACE_ROOT"] = str(ws_root)
    if extra_env:
        env.update(extra_env)
    return subprocess.run(
        [sys.executable, *args],
        cwd=str(cwd),
        env=env,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        check=False,
    )


def test_backward_compatible_search_stdout_redirection(
    project_root: Path,
    sample_pdb_path: Path,
    isolated_workspace: Path,
    tmp_path: Path,
) -> None:
    out_json = tmp_path / "foldseek_compat.json"
    proc = _run_cli(
        [
            str(project_root / "scripts" / "search.py"),
            str(sample_pdb_path),
            "-o",
            str(out_json),
            "--databases",
            "pdb100,afdb50",
            "--mock",
        ],
        cwd=project_root,
        ws_root=isolated_workspace,
    )
    assert proc.returncode == 0, proc.stderr
    assert out_json.is_file()
    saved = json.loads(out_json.read_text(encoding="utf-8"))
    assert "results" in saved

    assert "### All Structural Matches" in proc.stdout
    assert "| Target ID | Q-Cov | Prob | E-value | Seq Identity | Aln Length |" in proc.stdout
    assert "van Kempen" in proc.stdout


def test_monorepo_symlink_cli_compatibility(
    project_root: Path,
    isolated_workspace: Path,
    tmp_path: Path,
) -> None:
    if not (project_root / "skills" / "foldseek_structural_search" / "scripts").is_dir():
        pytest.skip("Repository symlinks are not materialized as directories on this checkout.")
    symlink_script = project_root / "skills" / "foldseek_structural_search" / "scripts" / "search.py"
    symlink_sample = (
        project_root / "skills" / "foldseek_structural_search" / "sample_data" / "sample_query.pdb"
    )
    assert symlink_script.is_file()
    assert symlink_sample.is_file()

    out_json = tmp_path / "symlink_out.json"
    proc = _run_cli(
        [str(symlink_script), str(symlink_sample), "-o", str(out_json), "--mock"],
        cwd=project_root,
        ws_root=isolated_workspace,
    )
    assert proc.returncode == 0, proc.stderr
    assert "### All Structural Matches" in proc.stdout


def test_invalid_database_exits_with_code_1_and_lists_allowed(
    project_root: Path,
    sample_pdb_path: Path,
    isolated_workspace: Path,
    tmp_path: Path,
) -> None:
    proc = _run_cli(
        [
            str(project_root / "scripts" / "search.py"),
            str(sample_pdb_path),
            "-o",
            str(tmp_path / "unused.json"),
            "--databases",
            "invalid_db",
            "--mock",
        ],
        cwd=project_root,
        ws_root=isolated_workspace,
    )
    assert proc.returncode == 1
    for allowed_db in (
        "afdb50",
        "afdb-swissprot",
        "pdb100",
        "BFVD",
        "mgnify_esm30",
        "cath50",
        "gmgcl_id",
        "bfmd",
        "afdb-proteome",
    ):
        assert allowed_db in proc.stderr


def test_unsupported_fasta_and_missing_file_exit_code_1(
    project_root: Path,
    isolated_workspace: Path,
    tmp_path: Path,
) -> None:
    fasta_file = tmp_path / "sequence.fasta"
    fasta_file.write_text(">SYN1\nMQIFVKTLTGKTITLEVEPS\n", encoding="utf-8")

    proc_fasta = _run_cli(
        [str(project_root / "scripts" / "search.py"), str(fasta_file), "--mock"],
        cwd=project_root,
        ws_root=isolated_workspace,
    )
    assert proc_fasta.returncode == 1
    assert ".pdb" in proc_fasta.stderr

    proc_missing = _run_cli(
        [str(project_root / "scripts" / "search.py"), str(tmp_path / "missing.pdb"), "--mock"],
        cwd=project_root,
        ws_root=isolated_workspace,
    )
    assert proc_missing.returncode == 1

    proc_uniprot = _run_cli(
        [str(project_root / "scripts" / "run_pipeline.py"), "P69905", "-o", str(tmp_path / "out")],
        cwd=project_root,
        ws_root=isolated_workspace,
    )
    assert proc_uniprot.returncode == 1


def test_fail_closed_cli_and_env_flags(
    project_root: Path,
    sample_pdb_path: Path,
    sample_results_path: Path,
    isolated_workspace: Path,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # Empty FOLDSEEK_WORKSPACE_ROOT must fail closed instead of falling back
    proc_empty_ws = _run_cli(
        [str(project_root / "scripts" / "search.py"), str(sample_pdb_path), "-o", str(tmp_path / "out.json"), "--mock"],
        cwd=project_root,
        ws_root=None,
        extra_env={"FOLDSEEK_WORKSPACE_ROOT": ""},
    )
    assert proc_empty_ws.returncode == 1
    assert "FOLDSEEK_WORKSPACE_ROOT" in proc_empty_ws.stderr

    # Tilde in FOLDSEEK_WORKSPACE_ROOT expands against HOME instead of creating ./~
    fake_home = tmp_path / "fake_home"
    fake_home.mkdir()
    monkeypatch.setenv("HOME", str(fake_home))
    monkeypatch.setenv("USERPROFILE", str(fake_home))
    monkeypatch.setenv("FOLDSEEK_WORKSPACE_ROOT", "~/foldseek_ws")
    assert search.resolve_workspace_root() == (fake_home / "foldseek_ws").resolve()

    # Invalid FOLDSEEK_MAX_POLL_SECONDS values must fail closed naming the env var
    for bad_poll in ("nan", "inf", "-5", "0", "abc", ""):
        monkeypatch.setenv("FOLDSEEK_MAX_POLL_SECONDS", bad_poll)
        with pytest.raises(ValueError, match="FOLDSEEK_MAX_POLL_SECONDS"):
            search.submit_and_poll_foldseek(sample_pdb_path, ["pdb100"])
    monkeypatch.delenv("FOLDSEEK_MAX_POLL_SECONDS", raising=False)

    # Empty -o / --dashboard flags fail closed across all CLIs
    proc_search_empty_o = _run_cli(
        [str(project_root / "scripts" / "search.py"), str(sample_pdb_path), "-o", "", "--mock"],
        cwd=project_root,
        ws_root=isolated_workspace,
    )
    assert proc_search_empty_o.returncode == 1

    proc_search_empty_dash = _run_cli(
        [
            str(project_root / "scripts" / "search.py"),
            str(sample_pdb_path),
            "-o",
            str(tmp_path / "valid.json"),
            "--dashboard",
            "",
            "--mock",
        ],
        cwd=project_root,
        ws_root=isolated_workspace,
    )
    assert proc_search_empty_dash.returncode == 1

    # run_pipeline -o "" must fail closed without writing to CWD
    empty_cwd = tmp_path / "clean_cwd"
    empty_cwd.mkdir()
    proc_pipe_empty = _run_cli(
        [str(project_root / "scripts" / "run_pipeline.py"), str(sample_pdb_path), "-o", "", "--mock"],
        cwd=empty_cwd,
        ws_root=isolated_workspace,
    )
    assert proc_pipe_empty.returncode == 1
    assert list(empty_cwd.iterdir()) == []

    # run_pipeline --serve --port 0 must fail before running pipeline or creating outputs
    port_out = tmp_path / "port_zero_out"
    proc_port_zero = _run_cli(
        [
            str(project_root / "scripts" / "run_pipeline.py"),
            str(sample_pdb_path),
            "-o",
            str(port_out),
            "--mock",
            "--serve",
            "--port",
            "0",
        ],
        cwd=project_root,
        ws_root=isolated_workspace,
    )
    assert proc_port_zero.returncode == 1
    assert "Invalid HTTP port" in proc_port_zero.stderr
    assert not port_out.exists()

    # generate_dashboard -o "" and -o <existing_dir> fail cleanly without tracebacks
    for bad_out in ("", str(tmp_path)):
        proc_dash = _run_cli(
            [
                str(project_root / "scripts" / "generate_dashboard.py"),
                "--input_structure",
                str(sample_pdb_path),
                "--results_json",
                str(sample_results_path),
                "-o",
                bad_out,
            ],
            cwd=project_root,
            ws_root=isolated_workspace,
        )
        assert proc_dash.returncode == 1
        assert "Traceback" not in proc_dash.stderr


def test_search_cli_cp1252_unicode_stdout_safety(
    project_root: Path,
    sample_pdb_path: Path,
    isolated_workspace: Path,
    tmp_path: Path,
) -> None:
    # Run search.main() in a subprocess forced to cp1252 stdio with Unicode target text
    out_json = tmp_path / "cp1252_out.json"
    driver = (
        "import sys; sys.path.insert(0, sys.argv[1]); import search; "
        "search.load_mock_results = lambda dbs: {'results': [{'db': 'pdb100', 'alignments': [{"
        "'target': '1UBQ_A \\u03b1-helix \\u03b2-sheet S\\u00f6ding motif [Homo sapiens]', "
        "'eval': 1e-12, 'prob': 0.99, 'seqId': 0.45, 'qStartPos': 1, 'qEndPos': 55, 'qLen': 60, 'alnLength': 55}]}]}; "
        "raise SystemExit(search.main([sys.argv[2], '-o', sys.argv[3], '--mock']))"
    )
    proc = _run_cli(
        ["-c", driver, str(project_root / "scripts"), str(sample_pdb_path), str(out_json)],
        cwd=project_root,
        ws_root=isolated_workspace,
        extra_env={"PYTHONIOENCODING": "cp1252"},
    )
    assert proc.returncode == 0, proc.stderr
    assert "### All Structural Matches" in proc.stdout
    assert "UnicodeEncodeError" not in proc.stderr


def test_mock_databases_filter_honors_unpopulated_valid_db() -> None:
    filtered = search.load_mock_results(["BFVD"])
    groups = filtered["results"]
    assert [g["db"] for g in groups] == ["BFVD"]
    assert groups[0]["alignments"] == []

    mixed = search.load_mock_results(["pdb100", "BFVD"])
    assert [g["db"] for g in mixed["results"]] == ["pdb100", "BFVD"]
    assert len(mixed["results"][0]["alignments"]) > 0
    assert mixed["results"][1]["alignments"] == []


def test_execute_search_rejects_directory_outputs_before_network_and_dashboard_guards(
    sample_pdb_path: Path,
    isolated_workspace: Path,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import generate_dashboard

    called = {"network": False}

    class _FailIfCalledClient:
        def fetch_json(self, *_args, **_kwargs):
            called["network"] = True
            raise AssertionError("Network client must not be called for invalid output paths")

    existing_dir = tmp_path / "existing_dir"
    existing_dir.mkdir()

    with pytest.raises(ValueError, match="directory"):
        search.execute_search(
            input_file=sample_pdb_path,
            output_json=existing_dir,
            mock=False,
            client=_FailIfCalledClient(),
            workspace_root=isolated_workspace,
        )
    assert called["network"] is False

    with pytest.raises(ValueError, match="directory"):
        search.execute_search(
            input_file=sample_pdb_path,
            output_json=tmp_path / "ok.json",
            dashboard_path=existing_dir,
            mock=False,
            client=_FailIfCalledClient(),
            workspace_root=isolated_workspace,
        )
    assert called["network"] is False

    # Empty explicit template_path must fail closed instead of falling back to default template
    with pytest.raises(ValueError, match="template_path"):
        generate_dashboard.build_dashboard(
            input_structure=sample_pdb_path,
            output_html=tmp_path / "out.html",
            template_path="",  # type: ignore[arg-type]
        )

    # detect_host_system_theme must not crash when Path.home() raises RuntimeError
    def _no_home() -> Path:
        raise RuntimeError("Could not determine home directory")

    monkeypatch.setattr(Path, "home", staticmethod(_no_home))
    assert generate_dashboard.detect_host_system_theme() in ("light", "dark")
