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

"""Unit tests for scripts/visualize_structure.py."""

from __future__ import annotations

from pathlib import Path
import pytest

import visualize_structure


def test_parse_synthetic_pdb_metadata(sample_pdb_path: Path) -> None:
    meta = visualize_structure.parse_structure_metadata(sample_pdb_path)
    assert meta["filename"] == "sample_query.pdb"
    assert meta["extension"] == ".pdb"
    assert meta["viewer_format"] == "pdb"
    assert meta["chains"] == ["A"]
    assert meta["residue_count"] == 60
    assert meta["atom_count"] == 475
    assert meta["min_res_seq"] == 1
    assert meta["max_res_seq"] == 60
    assert 55.0 <= meta["mean_bfactor"] <= 98.0
    assert len(meta["ca_trace"]) == 60
    assert len(meta["atoms"]) == 475
    assert {pt["ss"] for pt in meta["ca_trace"]} == {"H", "E", "C"}
    assert "ATOM" in meta["raw_coordinates"]


def test_parse_synthetic_cif_metadata(sample_cif_path: Path) -> None:
    meta = visualize_structure.parse_structure_metadata(sample_cif_path)
    assert meta["filename"] == "sample_query.cif"
    assert meta["extension"] == ".cif"
    assert meta["viewer_format"] == "cif"
    assert meta["chains"] == ["A"]
    assert meta["residue_count"] == 60
    assert meta["atom_count"] == 475
    assert len(meta["ca_trace"]) == 60
    assert len(meta["atoms"]) == 475
    assert {pt["ss"] for pt in meta["ca_trace"]} == {"H", "E", "C"}


def test_parse_second_synthetic_dimer_pdb_and_cif(project_root: Path) -> None:
    pdb2 = project_root / "sample_data" / "sample_query_2.pdb"
    cif2 = project_root / "sample_data" / "sample_query_2.cif"
    meta_pdb = visualize_structure.parse_structure_metadata(pdb2)
    meta_cif = visualize_structure.parse_structure_metadata(cif2)

    for meta, expected_fmt in ((meta_pdb, "pdb"), (meta_cif, "cif")):
        assert meta["viewer_format"] == expected_fmt
        assert meta["chains"] == ["A", "B"]
        assert meta["residue_count"] == 96
        assert meta["atom_count"] == 748
        assert len(meta["ca_trace"]) == 96
        assert len(meta["atoms"]) == 748
        assert 18.0 <= meta["mean_bfactor"] <= 45.0
        assert {pt["ss"] for pt in meta["ca_trace"]} == {"H", "E", "C"}


def test_mmcif_extension_supported(sample_cif_path: Path, tmp_path: Path) -> None:
    mmcif_copy = tmp_path / "synthetic_model.mmcif"
    mmcif_copy.write_text(sample_cif_path.read_text(encoding="utf-8"), encoding="utf-8")
    meta = visualize_structure.parse_structure_metadata(mmcif_copy)
    assert meta["extension"] == ".mmcif"
    assert meta["viewer_format"] == "cif"
    assert meta["residue_count"] == 60


def test_nmr_multimodel_pdb_counts_first_model_only(tmp_path: Path) -> None:
    nmr_pdb = tmp_path / "ensemble.pdb"
    nmr_pdb.write_text(
        "\n".join(
            [
                "MODEL        1",
                "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 85.00           C",
                "ATOM      2  CA  GLY A   2       4.800   2.100   3.200  1.00 87.00           C",
                "ENDMDL",
                "MODEL        2",
                "ATOM      3  CA  ALA A   1       1.100   2.100   3.100  1.00 84.00           C",
                "ATOM      4  CA  GLY A   2       4.900   2.200   3.300  1.00 86.00           C",
                "ENDMDL",
                "END",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    meta = visualize_structure.parse_structure_metadata(nmr_pdb)
    assert meta["residue_count"] == 2
    assert meta["atom_count"] == 2
    assert len(meta["ca_trace"]) == 2


@pytest.mark.parametrize(
    "bad_input,match_substr",
    [
        ("P69905", "cannot search by protein name"),
        ("MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYN", "Raw amino acid sequence"),
        ("", "Empty input path"),
        ("nonexistent_sequence.fasta", "Unsupported file extension"),
    ],
)
def test_reject_non_coordinate_inputs(bad_input: str, match_substr: str) -> None:
    with pytest.raises(ValueError, match=match_substr):
        visualize_structure.validate_structure_file(bad_input)


def test_reject_missing_pdb_file(tmp_path: Path) -> None:
    missing = tmp_path / "missing_coords.pdb"
    with pytest.raises(FileNotFoundError, match="not found"):
        visualize_structure.validate_structure_file(missing)


def test_reject_empty_and_atomless_pdb(tmp_path: Path) -> None:
    empty_pdb = tmp_path / "empty.pdb"
    empty_pdb.write_text("", encoding="utf-8")
    with pytest.raises(ValueError, match="empty"):
        visualize_structure.parse_structure_metadata(empty_pdb)

    header_only = tmp_path / "header_only.pdb"
    header_only.write_text("HEADER    SYNTHETIC EMPTY STRUCTURE\nEND\n", encoding="utf-8")
    with pytest.raises(ValueError, match="No valid macromolecular ATOM"):
        visualize_structure.parse_structure_metadata(header_only)


def test_infer_target_structure_urls() -> None:
    pdb_url, pdb_fmt = visualize_structure.infer_target_structure_url("1UBQ_A", "pdb100")
    assert pdb_url == "https://files.rcsb.org/download/1UBQ.cif"
    assert pdb_fmt == "cif"

    af_url, af_fmt = visualize_structure.infer_target_structure_url("AF-P69905-F1", "afdb50")
    assert af_url == "https://alphafold.ebi.ac.uk/files/AF-P69905-F1-model_v4.cif"
    assert af_fmt == "cif"

    cath_url, cath_fmt = visualize_structure.infer_target_structure_url(
        "cath|4_3_0|1ubqA00/1-76",
        "cath50",
        "cath|4_3_0|1ubqA00/1-76 Ubiquitin-like superfamily",
    )
    assert cath_url == "https://files.rcsb.org/download/1UBQ.cif"
    assert cath_fmt == "cif"

    none_url, none_fmt = visualize_structure.infer_target_structure_url("MGYP001234567890", "mgnify_esm30")
    assert none_url is None
    assert none_fmt is None

    af_frag_url, af_frag_fmt = visualize_structure.infer_target_structure_url("AF-P12345-F2", "afdb50")
    assert af_frag_url == "https://alphafold.ebi.ac.uk/files/AF-P12345-F2-model_v4.cif"
    assert af_frag_fmt == "cif"

    af_bare_url, af_bare_fmt = visualize_structure.infer_target_structure_url("P69905", "afdb50")
    assert af_bare_url == "https://alphafold.ebi.ac.uk/files/AF-P69905-F1-model_v4.cif"
    assert af_bare_fmt == "cif"


def test_rejects_non_finite_coordinates_and_sanitizes_bfactors(tmp_path: Path) -> None:
    pdb_file = tmp_path / "nonfinite.pdb"
    pdb_file.write_text(
        "\n".join(
            [
                "ATOM      1  CA  ALA A   1         nan   2.000   3.000  1.00 85.00           C",
                "ATOM      2  CA  GLY A   2         inf   2.000   3.000  1.00 85.00           C",
                "ATOM      3  CA  VAL A   3       1.000   2.000   3.000  1.00   nan           C",
                "ATOM      4  CA  LEU A   4       4.800   2.100   3.200  1.00   inf           C",
                "END",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    meta = visualize_structure.parse_structure_metadata(pdb_file)
    assert meta["residue_count"] == 2
    assert meta["atom_count"] == 2
    assert meta["mean_bfactor"] == 0.0
    assert [pt["res"] for pt in meta["ca_trace"]] == [3, 4]

    cif_file = tmp_path / "nonfinite.cif"
    cif_file.write_text(
        "\n".join(
            [
                "data_TEST",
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
                "ATOM CA ALA A 1 nan 2.0 3.0 80.0 C",
                "ATOM CA GLY A 2 1.0 -inf 3.0 80.0 C",
                "ATOM CA VAL A 3 1.0 2.0 3.0 inf C",
                "ATOM CA LEU A 4 4.8 2.1 3.2 nan C",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    cif_meta = visualize_structure.parse_structure_metadata(cif_file)
    assert cif_meta["residue_count"] == 2
    assert cif_meta["mean_bfactor"] == 0.0


def test_pdb_utf8_bom_insertion_codes_and_leading_digit_hydrogens(tmp_path: Path) -> None:
    pdb_file = tmp_path / "bom_ins_h.pdb"
    pdb_text = "\n".join(
        [
            "ATOM      1  CA  ALA A  52       1.000   2.000   3.000  1.00 85.00           C",
            "ATOM      2 1HB  ALA A  52       1.500   2.500   3.500  1.00 85.00",
            "ATOM      3  CA  GLY A  52A      4.800   2.100   3.200  1.00 86.00           C",
            "ATOM      4  CA  SER A  52B      8.600   2.200   3.400  1.00 87.00           C",
            "END",
        ]
    ) + "\n"
    pdb_file.write_bytes(b"\xef\xbb\xbf" + pdb_text.encode("utf-8"))

    meta = visualize_structure.parse_structure_metadata(pdb_file)
    assert meta["atom_count"] == 3
    assert meta["residue_count"] == 3
    assert len(meta["ca_trace"]) == 3
    assert all(at["e"] != "1" and at["e"] != "H" for at in meta["atoms"])


def test_backbone_atoms_retained_past_embedded_atom_cap(tmp_path: Path) -> None:
    lines: list[str] = []
    serial = 1
    # 500 residues * 8 heavy atoms = 4000 atoms (> MAX_EMBEDDED_ATOMS=3500)
    atom_names = ["N", "CA", "C", "O", "CB", "CG", "CD", "CE"]
    for res_seq in range(1, 501):
        for offset, aname in enumerate(atom_names):
            x = res_seq * 1.5 + offset * 0.1
            lines.append(
                f"ATOM  {serial:5d}  {aname:<3s} LYS A{res_seq:4d}    {x:8.3f}   1.000   2.000  1.00 80.00           C"
            )
            serial += 1
    lines.append("END")
    big_pdb = tmp_path / "large_protein.pdb"
    big_pdb.write_text("\n".join(lines) + "\n", encoding="utf-8")

    meta = visualize_structure.parse_structure_metadata(big_pdb)
    assert meta["atom_count"] == 4000
    assert len(meta["atoms"]) == visualize_structure.MAX_EMBEDDED_ATOMS
    retained_ca_residues = {at["r"] for at in meta["atoms"] if at["n"] == "CA"}
    assert 500 in retained_ca_residues
    assert len(retained_ca_residues) == 500


def test_mmcif_comments_and_multiline_semicolon_fields(tmp_path: Path) -> None:
    cif_file = tmp_path / "multiline_comments.cif"
    cif_file.write_text(
        "\n".join(
            [
                "data_MULTILINE",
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
                "_atom_site.pdbx_formal_charge",
                "ATOM CA ALA A 1 1.0 2.0 3.0 80.0 C",
                ";0",
                ";",
                "# inline comment inside _atom_site loop",
                "ATOM CA GLY A 2 4.8 2.1 3.2 82.0 C 0",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    meta = visualize_structure.parse_structure_metadata(cif_file)
    assert meta["residue_count"] == 2
    assert meta["atom_count"] == 2
    assert [pt["res"] for pt in meta["ca_trace"]] == [1, 2]


def test_mmcif_unquoted_primes_ss_precedence_and_stripped_pdb(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    cif_file = tmp_path / "primes_and_ss.cif"
    cif_file.write_text(
        "\n".join(
            [
                "data_PRIMES",
                "loop_",
                "_struct_conf.conf_type_id",
                "_struct_conf.beg_auth_asym_id",
                "_struct_conf.beg_label_seq_id",
                "_struct_conf.end_label_seq_id",
                "HELX_P A 1 2",
                "HELX_P A 1 999999999",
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
                "_atom_site.auth_atom_id",
                "ATOM C5' DA A 1 1.0 2.0 3.0 42.5 C C5'",
                "ATOM P DA A 1 1.5 2.5 3.5 42.5 P P",
                "ATOM O3' DA A 2 4.8 2.1 3.2 44.0 O O3'",
                "ATOM P DA A 2 5.2 2.4 3.6 44.0 P P",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    meta = visualize_structure.parse_structure_metadata(cif_file)
    assert meta["atom_count"] == 4
    assert meta["residue_count"] == 2
    # HELIX must take precedence over SHEET even when _struct_sheet_range follows _struct_conf
    assert [pt["ss"] for pt in meta["ca_trace"]] == ["H", "H"]
    assert {at["n"] for at in meta["atoms"]} == {"C5'", "P", "O3'"}

    # PDB lines with stripped trailing whitespace still parse B-factor and 1-char element
    pdb_file = tmp_path / "stripped_ws.pdb"
    pdb_file.write_text(
        "\n".join(
            [
                "HELIX    1  H1 ALA A    1  GLY A   2",
                "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 88.5",
                "ATOM      2  CA  GLY A   2       4.800   2.100   3.200  1.00 91.50          C",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    pdb_meta = visualize_structure.parse_structure_metadata(pdb_file)
    assert pdb_meta["atom_count"] == 2
    assert pdb_meta["mean_bfactor"] == 90.0
    assert [pt["ss"] for pt in pdb_meta["ca_trace"]] == ["H", "H"]

    # CLI catches OSError cleanly without traceback
    def _raise_perm(_path: str | Path) -> dict:
        raise PermissionError("Access denied")

    monkeypatch.setattr(visualize_structure, "parse_structure_metadata", _raise_perm)
    assert visualize_structure.main([str(pdb_file)]) == 1


def test_secondary_structure_interval_index_resists_span_amplification_dos(tmp_path: Path) -> None:
    lines = [
        "data_SS_DOS",
        "loop_",
        "_struct_conf.conf_type_id",
        "_struct_conf.beg_auth_asym_id",
        "_struct_conf.beg_label_seq_id",
        "_struct_conf.end_label_seq_id",
        "HELX_P A 1 2",
        "HELX_P A 1000001 1000010",
        f"HELX_P A {'9' * 4000} {'9' * 4000}",
    ]
    # 1,000 accepted 100,000-residue spans across distinct chains would previously allocate >100M dict entries (OOM)
    for idx in range(1000):
        lines.append(f"HELX_P C{idx} 1 100000")
    lines.extend(
        [
            "loop_",
            "_struct_sheet_range.beg_auth_asym_id",
            "_struct_sheet_range.beg_label_seq_id",
            "_struct_sheet_range.end_label_seq_id",
            "A 1 3",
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
            "ATOM CA LEU A 4 12.4 2.3 3.6 86.0 C",
            "ATOM CA ILE A 1000005 16.2 2.4 3.8 88.0 C",
            "ATOM CA SER C999 50000 20.0 2.5 4.0 90.0 C",
            "ATOM CA THR C999 100001 23.8 2.6 4.2 92.0 C",
        ]
    )
    cif_file = tmp_path / "ss_dos.cif"
    cif_file.write_text("\n".join(lines) + "\n", encoding="utf-8")

    meta = visualize_structure.parse_structure_metadata(cif_file)
    assert [pt["ss"] for pt in meta["ca_trace"]] == ["H", "H", "E", "C", "C", "H", "C"]
    assert [at["ss"] for at in meta["atoms"]] == ["H", "H", "E", "C", "C", "H", "C"]
