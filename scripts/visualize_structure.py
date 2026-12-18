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

"""3D macromolecular coordinate parser and structural payload builder."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import re
import sys
from typing import Any

ALLOWED_EXTENSIONS: frozenset[str] = frozenset({".pdb", ".cif", ".mmcif"})
MAX_EMBEDDED_ATOMS: int = 3500
_MAX_SS_SPAN: int = 100_000
_BACKBONE_ATOMS: frozenset[str] = frozenset({"N", "CA", "C", "O", "CB"})
_CIF_TOKEN_RE = re.compile(r"""(?:^|\s)(?:'(.*?)'|"(.*?)")(?=\s|$)|(\S+)""")

_UNIPROT_ACCESSION_RE = re.compile(
    r"^(?:AF-)?([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-(F\d+))?",
    re.IGNORECASE,
)
_PDB_CHAIN_RE = re.compile(r"^([0-9][A-Za-z0-9]{3})(?:[_\-:.][A-Za-z0-9]+)?$")
_CATH_PDB_RE = re.compile(r"cath\|[^|]+\|([0-9][A-Za-z0-9]{3})", re.IGNORECASE)
_RAW_SEQUENCE_HINT_RE = re.compile(r"^[ACDEFGHIKLMNPQRSTVWY]{12,}$", re.IGNORECASE)


def validate_structure_file(file_path: str | Path) -> Path:
    """Validate that input points to an existing .pdb, .cif, or .mmcif coordinate file."""
    raw = str(file_path).strip()
    if not raw:
        raise ValueError(
            "Empty input path provided. Foldseek strictly requires a local .pdb, .cif, or .mmcif file."
        )

    candidate = Path(raw).expanduser()
    suffix = candidate.suffix.lower()

    if not candidate.exists():
        if not suffix and _RAW_SEQUENCE_HINT_RE.match(raw):
            raise ValueError(
                "Raw amino acid sequence detected instead of a file path. "
                "Foldseek strictly requires a physical 3D coordinate file (.pdb, .cif, or .mmcif)."
            )
        if not suffix:
            raise ValueError(
                f"Input '{raw}' is not an existing file and has no coordinate extension. "
                "Foldseek cannot search by protein name, gene symbol, or UniProt/PDB accession ID; "
                "provide a local .pdb, .cif, or .mmcif file."
            )
        if suffix not in ALLOWED_EXTENSIONS:
            allowed_str = ", ".join(sorted(ALLOWED_EXTENSIONS))
            raise ValueError(
                f"Unsupported file extension '{suffix}' for '{raw}'. "
                f"Allowed 3D coordinate extensions are: {allowed_str}."
            )
        raise FileNotFoundError(
            f"3D coordinate file not found at '{raw}'. Verify the file path in your workspace."
        )

    if not candidate.is_file():
        raise ValueError(
            f"Input path '{raw}' is a directory or special device, not a regular coordinate file."
        )

    if suffix not in ALLOWED_EXTENSIONS:
        allowed_str = ", ".join(sorted(ALLOWED_EXTENSIONS))
        raise ValueError(
            f"Unsupported file extension '{suffix}' for '{candidate.name}'. "
            f"Foldseek requires a physical 3D structure file ({allowed_str}); "
            "FASTA sequences and text annotations are not supported."
        )

    if candidate.stat().st_size == 0:
        raise ValueError(f"Coordinate file '{raw}' is empty (0 bytes).")

    return candidate


def _dist(a: dict[str, Any], b: dict[str, Any]) -> float:
    return math.dist((a["x"], a["y"], a["z"]), (b["x"], b["y"], b["z"]))


def _infer_ca_secondary_structure(ca_trace: list[dict[str, Any]]) -> dict[tuple[str, int], str]:
    """Infer H (helix) / E (sheet) / C (coil) from C-alpha inter-residue distances when headers are absent."""
    n = len(ca_trace)
    raw_labels = ["C"] * n
    for i in range(n - 3):
        if ca_trace[i]["chain"] != ca_trace[i + 3]["chain"]:
            continue
        d13 = _dist(ca_trace[i], ca_trace[i + 2])
        d14 = _dist(ca_trace[i], ca_trace[i + 3])
        if 4.7 <= d14 <= 6.2 and 5.0 <= d13 <= 6.0:
            for k in range(i, i + 4):
                raw_labels[k] = "H"
            continue
        if 6.1 <= d13 <= 7.4 and 9.0 <= d14 <= 11.4:
            for k in range(i, i + 3):
                if raw_labels[k] == "C":
                    raw_labels[k] = "E"

    # Smooth isolated single-residue assignments
    for i in range(1, n - 1):
        if raw_labels[i] != "C" and raw_labels[i - 1] == "C" and raw_labels[i + 1] == "C":
            raw_labels[i] = "C"

    return {(pt["chain"], pt["res"]): raw_labels[idx] for idx, pt in enumerate(ca_trace)}


def _select_embedded_atoms(
    atoms: list[dict[str, Any]],
    limit: int = MAX_EMBEDDED_ATOMS,
) -> list[dict[str, Any]]:
    """Retain up to `limit` atoms, prioritizing backbone atoms across large structures."""
    if len(atoms) <= limit:
        return atoms
    backbone_count = sum(1 for at in atoms if at["n"] in _BACKBONE_ATOMS)
    sidechain_budget = max(0, limit - backbone_count)
    selected: list[dict[str, Any]] = []
    sidechain_kept = 0
    for at in atoms:
        if len(selected) >= limit:
            break
        if at["n"] in _BACKBONE_ATOMS:
            selected.append(at)
        elif sidechain_kept < sidechain_budget:
            selected.append(at)
            sidechain_kept += 1
    return selected


class _CoordinateAccumulator:
    """Shared streaming accumulator for heavy-atom PDB and mmCIF parsers."""

    def __init__(self) -> None:
        self.chains: list[str] = []
        self.seen_chains: set[str] = set()
        self.residues: set[tuple[str, int, str]] = set()
        self.ca_by_res: dict[tuple[str, int, str], dict[str, Any]] = {}
        self.o_by_res: dict[tuple[str, int, str], tuple[float, float, float]] = {}
        self.fallback_by_res: dict[tuple[str, int, str], dict[str, Any]] = {}
        self.atoms_list: list[dict[str, Any]] = []
        self.atom_count = 0
        self._bb_kept = 0
        self._sc_kept = 0
        self._bfactor_sum = 0.0
        self._min_bfactor = math.inf
        self._max_bfactor = -math.inf
        self._min_res_seq = 0
        self._max_res_seq = 0

    def add_atom(
        self,
        *,
        chain: str,
        res_seq: int,
        ins_code: str,
        resn: str,
        atom_name: str,
        elem_upper: str,
        x: float,
        y: float,
        z: float,
        bfac: float,
    ) -> None:
        if self.atom_count == 0:
            self._min_res_seq = res_seq
            self._max_res_seq = res_seq
        else:
            if res_seq < self._min_res_seq:
                self._min_res_seq = res_seq
            if res_seq > self._max_res_seq:
                self._max_res_seq = res_seq

        self.atom_count += 1
        self._bfactor_sum += bfac
        if bfac < self._min_bfactor:
            self._min_bfactor = bfac
        if bfac > self._max_bfactor:
            self._max_bfactor = bfac

        if chain not in self.seen_chains:
            self.seen_chains.add(chain)
            self.chains.append(chain)

        key = (chain, res_seq, ins_code)
        self.residues.add(key)

        rx, ry, rz, rb = round(x, 3), round(y, 3), round(z, 3), round(bfac, 2)
        if atom_name == "O" and key not in self.o_by_res:
            self.o_by_res[key] = (rx, ry, rz)

        is_ca = atom_name in ("CA", "P")
        if (is_ca and key not in self.ca_by_res) or (not is_ca and key not in self.fallback_by_res):
            atom_entry = {
                "res": res_seq,
                "chain": chain,
                "resn": resn,
                "x": rx,
                "y": ry,
                "z": rz,
                "b": rb,
            }
            if is_ca:
                self.ca_by_res[key] = atom_entry
            else:
                self.fallback_by_res[key] = atom_entry

        # Online-bound atoms_list to <= 2 * MAX_EMBEDDED_ATOMS without changing _select_embedded_atoms output
        if atom_name in _BACKBONE_ATOMS:
            if self._bb_kept < MAX_EMBEDDED_ATOMS:
                self._bb_kept += 1
                self.atoms_list.append(
                    {
                        "n": atom_name,
                        "rn": resn,
                        "c": chain,
                        "r": res_seq,
                        "x": rx,
                        "y": ry,
                        "z": rz,
                        "b": rb,
                        "e": elem_upper,
                    }
                )
        elif self._sc_kept < MAX_EMBEDDED_ATOMS - self._bb_kept:
            self._sc_kept += 1
            self.atoms_list.append(
                {
                    "n": atom_name,
                    "rn": resn,
                    "c": chain,
                    "r": res_seq,
                    "x": rx,
                    "y": ry,
                    "z": rz,
                    "b": rb,
                    "e": elem_upper,
                }
            )

    def finalize(self, ss_map: dict[tuple[str, int], str]) -> dict[str, Any]:
        ordered_keys = sorted(self.ca_by_res.keys() | self.fallback_by_res.keys())
        ca_trace: list[dict[str, Any]] = []
        for key in ordered_keys:
            pt = dict(self.ca_by_res[key] if key in self.ca_by_res else self.fallback_by_res[key])
            if key in self.o_by_res:
                pt["ox"], pt["oy"], pt["oz"] = self.o_by_res[key]
            ca_trace.append(pt)

        if not ss_map and ca_trace:
            ss_map = _infer_ca_secondary_structure(ca_trace)

        for pt in ca_trace:
            pt["ss"] = ss_map.get((pt["chain"], pt["res"]), "C")

        embedded_atoms = _select_embedded_atoms(self.atoms_list)
        for at in embedded_atoms:
            at["ss"] = ss_map.get((at["c"], at["r"]), "C")

        if self.atom_count:
            mean_b = round(self._bfactor_sum / self.atom_count, 2)
            min_b = round(self._min_bfactor, 2)
            max_b = round(self._max_bfactor, 2)
            min_res = self._min_res_seq
            max_res = self._max_res_seq
        else:
            mean_b = min_b = max_b = 0.0
            min_res = 1
            max_res = 0

        return {
            "chains": self.chains,
            "residue_count": len(self.residues),
            "atom_count": self.atom_count,
            "min_res_seq": min_res,
            "max_res_seq": max_res,
            "mean_bfactor": mean_b,
            "min_bfactor": min_b,
            "max_bfactor": max_b,
            "ca_trace": ca_trace,
            "atoms": embedded_atoms,
        }


def _parse_pdb_coordinates(text: str) -> dict[str, Any]:
    """Extract structural summary, secondary structure, C-alpha trace, and heavy atoms from PDB text."""
    acc = _CoordinateAccumulator()
    ss_map: dict[tuple[str, int], str] = {}
    saw_atoms_in_model = False

    for line in text.splitlines():
        record = line[:6].strip().upper()
        if record == "HELIX" and len(line) > 33:
            h_chain = line[19:20].strip() or "A"
            try:
                s_res = int(line[21:25].strip())
                e_res = int(line[33:37].strip())
                if 0 <= e_res - s_res <= _MAX_SS_SPAN:
                    for r in range(s_res, e_res + 1):
                        ss_map[(h_chain, r)] = "H"
            except ValueError:
                pass
            continue
        if record == "SHEET" and len(line) > 33:
            s_chain = line[21:22].strip() or "A"
            try:
                s_res = int(line[22:26].strip())
                e_res = int(line[33:37].strip())
                if 0 <= e_res - s_res <= _MAX_SS_SPAN:
                    for r in range(s_res, e_res + 1):
                        ss_map.setdefault((s_chain, r), "E")
            except ValueError:
                pass
            continue
        if record == "ENDMDL":
            if saw_atoms_in_model:
                break
            continue
        if record != "ATOM" or len(line) <= 46:
            continue

        alt_loc = line[16:17].strip()
        if alt_loc not in ("", "A", "1"):
            continue

        try:
            x = float(line[30:38].strip())
            y = float(line[38:46].strip())
            z = float(line[46:54].strip())
        except ValueError:
            continue
        if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(z)):
            continue

        atom_name = line[12:16].strip()
        inferred_elem = atom_name.lstrip("0123456789")[:1]
        elem = (line[76:78].strip() if len(line) > 76 else "") or inferred_elem
        elem_upper = elem.upper()
        if elem_upper in ("H", "D"):
            continue

        resn = line[17:20].strip() or "UNK"
        chain = line[21:22].strip() or "A"
        try:
            res_seq = int(line[22:26].strip())
        except ValueError:
            continue
        ins_code = line[26:27].strip()
        bfac = 0.0
        if len(line) > 60:
            raw_bfac = line[60:66].strip()
            if raw_bfac:
                try:
                    bfac_val = float(raw_bfac)
                    bfac = bfac_val if math.isfinite(bfac_val) else 0.0
                except ValueError:
                    bfac = 0.0

        saw_atoms_in_model = True
        acc.add_atom(
            chain=chain,
            res_seq=res_seq,
            ins_code=ins_code,
            resn=resn,
            atom_name=atom_name,
            elem_upper=elem_upper,
            x=x,
            y=y,
            z=z,
            bfac=bfac,
        )

    return acc.finalize(ss_map)


def _tokenize_cif_row(line: str) -> list[str]:
    """Tokenize a single mmCIF data row using STAR whitespace-bounded quote rules."""
    if "'" not in line and '"' not in line:
        return line.split()
    tokens: list[str] = []
    for match in _CIF_TOKEN_RE.finditer(line):
        if match.group(1) is not None:
            tokens.append(match.group(1))
        elif match.group(2) is not None:
            tokens.append(match.group(2))
        else:
            tokens.append(match.group(3))
    return tokens


def _consume_cif_semicolon_field(lines: list[str], idx: int) -> tuple[str, int]:
    """Consume a column-0 semicolon-delimited mmCIF multiline text value."""
    chunks = [lines[idx][1:]]
    idx += 1
    while idx < len(lines) and not lines[idx].startswith(";"):
        chunks.append(lines[idx])
        idx += 1
    if idx < len(lines):
        idx += 1
    return ("\n".join(chunks).strip(), idx)


def _cif_token(tokens: list[str], col: int | None, default: str) -> str:
    """Return a non-missing mmCIF column token or `default` when absent/'.'/'?'."""
    if col is not None and tokens[col] not in (".", "?"):
        return tokens[col]
    return default


def _first_cif_col(col_map: dict[str, int], *keys: str) -> int | None:
    for key in keys:
        if key in col_map:
            return col_map[key]
    return None


def _read_cif_loop_headers(lines: list[str], idx: int) -> tuple[list[str], int]:
    """Collect `_category.column` headers following an mmCIF `loop_` keyword."""
    headers: list[str] = []
    n_lines = len(lines)
    while idx < n_lines:
        hline = lines[idx].strip()
        if not hline or hline.startswith("#"):
            idx += 1
            continue
        if hline.startswith("_"):
            headers.append(hline.split()[0])
            idx += 1
        else:
            break
    return (headers, idx)


def _read_cif_loop_rows(lines: list[str], idx: int, n_cols: int) -> tuple[list[list[str]], int]:
    """Read and chunk an mmCIF `loop_` data section into `n_cols`-wide token rows."""
    rows: list[list[str]] = []
    row_tokens: list[str] = []
    n_lines = len(lines)
    while idx < n_lines:
        if lines[idx].startswith(";"):
            val, idx = _consume_cif_semicolon_field(lines, idx)
            row_tokens.append(val)
        else:
            rline = lines[idx].strip()
            if not rline or rline.startswith("#"):
                idx += 1
                continue
            if rline == "loop_" or rline.startswith("_") or rline.startswith("data_"):
                break
            line_toks = _tokenize_cif_row(rline)
            idx += 1
            if not row_tokens and len(line_toks) == n_cols:
                rows.append(line_toks)
                continue
            row_tokens.extend(line_toks)

        tok_pos = 0
        tok_len = len(row_tokens)
        while tok_pos + n_cols <= tok_len:
            rows.append(row_tokens[tok_pos : tok_pos + n_cols])
            tok_pos += n_cols
        if tok_pos == tok_len:
            row_tokens.clear()
        elif tok_pos > 0:
            del row_tokens[:tok_pos]
    return (rows, idx)


def _parse_cif_ss_rows(
    rows: list[list[str]],
    col_map: dict[str, int],
    is_helix_loop: bool,
    ss_map: dict[tuple[str, int], str],
) -> None:
    type_col = col_map.get("_struct_conf.conf_type_id")
    c_col = _first_cif_col(
        col_map,
        "_struct_conf.beg_auth_asym_id",
        "_struct_conf.beg_label_asym_id",
        "_struct_sheet_range.beg_auth_asym_id",
        "_struct_sheet_range.beg_label_asym_id",
    )
    s_col = _first_cif_col(
        col_map,
        "_struct_conf.beg_label_seq_id",
        "_struct_conf.beg_auth_seq_id",
        "_struct_sheet_range.beg_label_seq_id",
        "_struct_sheet_range.beg_auth_seq_id",
    )
    e_col = _first_cif_col(
        col_map,
        "_struct_conf.end_label_seq_id",
        "_struct_conf.end_auth_seq_id",
        "_struct_sheet_range.end_label_seq_id",
        "_struct_sheet_range.end_auth_seq_id",
    )
    if s_col is None or e_col is None:
        return
    for toks in rows:
        if is_helix_loop and type_col is not None and not toks[type_col].upper().startswith("HELX"):
            continue
        ch = _cif_token(toks, c_col, "A")
        try:
            sr = int(toks[s_col])
            er = int(toks[e_col])
        except ValueError:
            continue
        if er < sr or (er - sr) > _MAX_SS_SPAN:
            continue
        if is_helix_loop:
            for r in range(sr, er + 1):
                ss_map[(ch, r)] = "H"
        else:
            for r in range(sr, er + 1):
                ss_map.setdefault((ch, r), "E")


def _parse_cif_atom_rows(
    rows: list[list[str]],
    col_map: dict[str, int],
    acc: _CoordinateAccumulator,
    first_model_num: str | None,
) -> str | None:
    group_col = col_map.get("_atom_site.group_PDB")
    elem_col = col_map.get("_atom_site.type_symbol")
    atom_col = _first_cif_col(col_map, "_atom_site.label_atom_id", "_atom_site.auth_atom_id")
    comp_col = _first_cif_col(col_map, "_atom_site.label_comp_id", "_atom_site.auth_comp_id")
    chain_col = _first_cif_col(col_map, "_atom_site.auth_asym_id", "_atom_site.label_asym_id")
    seq_col = _first_cif_col(col_map, "_atom_site.label_seq_id", "_atom_site.auth_seq_id")
    auth_seq_col = col_map.get("_atom_site.auth_seq_id")
    alt_col = col_map.get("_atom_site.label_alt_id")
    x_col = col_map.get("_atom_site.Cartn_x")
    y_col = col_map.get("_atom_site.Cartn_y")
    z_col = col_map.get("_atom_site.Cartn_z")
    b_col = col_map.get("_atom_site.B_iso_or_equiv")
    model_col = col_map.get("_atom_site.pdbx_PDB_model_num")

    if x_col is None or y_col is None or z_col is None:
        return first_model_num

    for tokens in rows:
        if group_col is not None and tokens[group_col].upper() != "ATOM":
            continue
        if model_col is not None:
            mval = tokens[model_col]
            if first_model_num is None:
                first_model_num = mval
            elif mval != first_model_num:
                continue
        if alt_col is not None and tokens[alt_col] not in (".", "?", "A", "1"):
            continue
        try:
            x = float(tokens[x_col])
            y = float(tokens[y_col])
            z = float(tokens[z_col])
        except ValueError:
            continue
        if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(z)):
            continue

        raw_seq = _cif_token(
            tokens,
            seq_col,
            tokens[auth_seq_col] if auth_seq_col is not None else "0",
        )
        try:
            res_seq = int(raw_seq)
        except ValueError:
            continue

        atom_name = _cif_token(tokens, atom_col, "CA")
        elem = _cif_token(tokens, elem_col, atom_name.lstrip("0123456789")[:1])
        elem_upper = elem.upper()
        if elem_upper in ("H", "D"):
            continue

        chain = _cif_token(tokens, chain_col, "A")
        resn = _cif_token(tokens, comp_col, "UNK")
        bfac = 0.0
        raw_b = _cif_token(tokens, b_col, "")
        if raw_b:
            try:
                bfac_val = float(raw_b)
                bfac = bfac_val if math.isfinite(bfac_val) else 0.0
            except ValueError:
                bfac = 0.0

        acc.add_atom(
            chain=chain,
            res_seq=res_seq,
            ins_code="",
            resn=resn,
            atom_name=atom_name,
            elem_upper=elem_upper,
            x=x,
            y=y,
            z=z,
            bfac=bfac,
        )
    return first_model_num


def _parse_cif_coordinates(text: str) -> dict[str, Any]:
    """Extract structural summary, secondary structure, C-alpha trace, and heavy atoms from mmCIF."""
    lines = text.splitlines()
    n_lines = len(lines)
    idx = 0

    acc = _CoordinateAccumulator()
    ss_map: dict[tuple[str, int], str] = {}
    first_model_num: str | None = None

    while idx < n_lines:
        if lines[idx].strip() != "loop_":
            idx += 1
            continue

        headers, idx = _read_cif_loop_headers(lines, idx + 1)
        if not headers:
            continue

        col_map = {h: pos for pos, h in enumerate(headers)}
        is_helix_loop = any(h.startswith("_struct_conf.") for h in headers)
        is_sheet_loop = any(h.startswith("_struct_sheet_range.") for h in headers)
        if is_helix_loop or is_sheet_loop:
            rows, idx = _read_cif_loop_rows(lines, idx, len(headers))
            _parse_cif_ss_rows(rows, col_map, is_helix_loop, ss_map)
        elif any(h.startswith("_atom_site.") for h in headers):
            rows, idx = _read_cif_loop_rows(lines, idx, len(headers))
            first_model_num = _parse_cif_atom_rows(rows, col_map, acc, first_model_num)

    return acc.finalize(ss_map)


def parse_structure_metadata(file_path: str | Path) -> dict[str, Any]:
    """Parse a .pdb, .cif, or .mmcif file into dashboard metadata, all-atom records, and raw text."""
    validated = validate_structure_file(file_path)
    raw_text = validated.read_text(encoding="utf-8-sig", errors="replace")
    suffix = validated.suffix.lower()
    viewer_format = "pdb" if suffix == ".pdb" else "cif"

    parsed = (
        _parse_pdb_coordinates(raw_text)
        if viewer_format == "pdb"
        else _parse_cif_coordinates(raw_text)
    )

    if parsed["atom_count"] == 0 or parsed["residue_count"] == 0:
        raise ValueError(
            f"No valid macromolecular ATOM coordinate records found in '{validated.name}'. "
            "Ensure the file contains standard 3D atomic coordinates."
        )

    return {
        "filename": validated.name,
        "extension": suffix,
        "viewer_format": viewer_format,
        "chains": parsed["chains"],
        "residue_count": parsed["residue_count"],
        "atom_count": parsed["atom_count"],
        "min_res_seq": parsed["min_res_seq"],
        "max_res_seq": parsed["max_res_seq"],
        "mean_bfactor": parsed["mean_bfactor"],
        "min_bfactor": parsed["min_bfactor"],
        "max_bfactor": parsed["max_bfactor"],
        "ca_trace": parsed["ca_trace"],
        "atoms": parsed["atoms"],
        "raw_coordinates": raw_text,
    }


def infer_target_structure_url(
    accession: str,
    database: str = "",
    target_id: str = "",
) -> tuple[str | None, str | None]:
    """Construct public RCSB PDB or AlphaFold DB coordinate fetch URL for a target hit."""
    clean_acc = (accession or "").strip()
    db_lower = (database or "").strip().lower()

    af_match = _UNIPROT_ACCESSION_RE.match(clean_acc)
    if af_match and (clean_acc.upper().startswith("AF-") or db_lower.startswith("afdb")):
        uniprot_id = af_match.group(1).upper()
        fragment = (af_match.group(2) or "F1").upper()
        return (
            f"https://alphafold.ebi.ac.uk/files/AF-{uniprot_id}-{fragment}-model_v4.cif",
            "cif",
        )

    cath_match = _CATH_PDB_RE.search(target_id or clean_acc)
    if cath_match:
        pdb_id = cath_match.group(1).upper()
        return (f"https://files.rcsb.org/download/{pdb_id}.cif", "cif")

    pdb_match = _PDB_CHAIN_RE.match(clean_acc)
    if pdb_match and db_lower in ("pdb100", "cath50", ""):
        pdb_id = pdb_match.group(1).upper()
        return (f"https://files.rcsb.org/download/{pdb_id}.cif", "cif")

    return (None, None)


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint for inspecting parsed 3D structure metadata."""
    parser = argparse.ArgumentParser(
        description="Validate and extract structural metadata from a .pdb, .cif, or .mmcif file."
    )
    parser.add_argument(
        "input_file",
        help="Path to input 3D coordinate file (.pdb, .cif, or .mmcif).",
    )
    parser.add_argument(
        "--include-coordinates",
        action="store_true",
        help="Include full raw coordinate text in JSON stdout output.",
    )
    args = parser.parse_args(argv)

    try:
        metadata = parse_structure_metadata(args.input_file)
    except (FileNotFoundError, ValueError, OSError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1

    if not args.include_coordinates:
        metadata = {k: v for k, v in metadata.items() if k != "raw_coordinates"}

    print(json.dumps(metadata, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
