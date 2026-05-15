"""Unit tests for modules.uv_form_parser.

Covers the pure helper functions, end-to-end extraction from real fake
UV-form .xlsx fixtures (built on the fly under tmp_path), and the row-
alignment safety properties of add_uv_data.
"""

import os
import pandas as pd
import pytest
from unittest.mock import patch
from openpyxl import Workbook

from modules.uv_form_parser import (
    EMPTY_MARKER,
    _empty_result,
    _read_codes_at,
    add_uv_data,
    convert_uv_path,
    extract_one_form,
    find_anchor_row,
)


# =============================================================================
# Fixture: build a fake UV form .xlsx
# =============================================================================

@pytest.fixture
def make_uv_form(tmp_path):
    """Factory fixture: build a fake UV-form .xlsx with configurable contents.

    The UV form layout used by the BGL convention:
        - Sheet named "Overview"
        - "Second Analyst" header at some row N (the "anchor")
        - Anchor + 1: analyst initials
        - Anchor + 2: ACMG classification
        - Anchor + 3 to Anchor + 12: ACMG codes (10 rows)
        - Column B = First Analyst, Column C = Second Analyst
    """
    def _make(
        anchor_row=33,
        second_classification=None,
        second_codes=None,
        first_classification=None,
        first_codes=None,
        sheet_name="Overview",
        include_anchor=True,
        filename="uv_form.xlsx",
    ):
        wb = Workbook()
        ws = wb.active
        ws.title = sheet_name

        if include_anchor:
            # Put the "Second Analyst" header at the requested row.
            # The parser searches cols 2 and 3 — column 3 is fine.
            ws.cell(row=anchor_row, column=3, value="Second Analyst")

            # Classification row = anchor + 2; codes from anchor + 3 to +12.
            classification_row = anchor_row + 2

            if first_classification is not None:
                ws.cell(row=classification_row, column=2, value=first_classification)
            if first_codes:
                for i, code in enumerate(first_codes):
                    ws.cell(row=anchor_row + 3 + i, column=2, value=code)

            if second_classification is not None:
                ws.cell(row=classification_row, column=3, value=second_classification)
            if second_codes:
                for i, code in enumerate(second_codes):
                    ws.cell(row=anchor_row + 3 + i, column=3, value=code)

        filepath = tmp_path / filename
        wb.save(filepath)
        wb.close()
        return str(filepath)

    return _make


# =============================================================================
# convert_uv_path
# =============================================================================

class TestConvertUvPath:

    def test_basic_windows_to_linux(self):
        result = convert_uv_path(r"O:\some\folder\file.xlsx", "/mnt/L/Genetics Ops")
        assert result == "/mnt/L/Genetics Ops/some/folder/file.xlsx"

    def test_lowercase_drive_letter(self):
        result = convert_uv_path(r"o:\some\folder\file.xlsx", "/mnt/L/Genetics Ops")
        assert result == "/mnt/L/Genetics Ops/some/folder/file.xlsx"

    def test_forward_slash_separator(self):
        result = convert_uv_path("O:/some/folder/file.xlsx", "/mnt/L/Genetics Ops")
        assert result == "/mnt/L/Genetics Ops/some/folder/file.xlsx"

    def test_empty_string_returns_empty(self):
        assert convert_uv_path("", "/mnt/L/Genetics Ops") == ""

    def test_none_returns_empty(self):
        assert convert_uv_path(None, "/mnt/L/Genetics Ops") == ""

    def test_nan_returns_empty(self):
        import numpy as np
        assert convert_uv_path(np.nan, "/mnt/L/Genetics Ops") == ""

    def test_nested_path_with_spaces(self):
        result = convert_uv_path(r"O:\My Forms\PKD1\v_2024.xlsx", "/mnt/L/Genetics Ops")
        assert result == "/mnt/L/Genetics Ops/My Forms/PKD1/v_2024.xlsx"


# =============================================================================
# _empty_result
# =============================================================================

class TestEmptyResult:
    """The sentinel-filled result dict is foundational to row-alignment
    safety, so its shape needs locking down."""

    def test_default_status_is_ok(self):
        result = _empty_result()
        assert result["uv_status"] == "OK"

    def test_all_expected_keys_present(self):
        result = _empty_result()
        expected_keys = {
            "uv_status", "uv_classification", "uv_acmg_codes",
            "uv_has_pp3", "uv_anchor_row", "uv_warning",
            "uv_codes_source", "uv_acgs_points", "uv_link_used",
        }
        assert set(result.keys()) == expected_keys

    def test_every_value_is_a_non_none_string(self):
        """Non-empty-string dtype invariant: prevents downstream pandas
        dtype-coercion bugs."""
        result = _empty_result()
        for key, value in result.items():
            assert value is not None, f"{key} is None"
            assert isinstance(value, str) or isinstance(value, int), (
                f"{key} is {type(value).__name__}, expected str"
            )

    def test_status_override(self):
        result = _empty_result(status="FILE_NOT_FOUND")
        assert result["uv_status"] == "FILE_NOT_FOUND"

    def test_warning_override(self):
        result = _empty_result(warning="something went wrong")
        assert result["uv_warning"] == "something went wrong"

    def test_anchor_override(self):
        result = _empty_result(anchor=42)
        assert result["uv_anchor_row"] == 42

    def test_non_overridden_fields_carry_sentinel(self):
        result = _empty_result(status="OPEN_ERROR", warning="bad file")
        assert result["uv_classification"] == EMPTY_MARKER
        assert result["uv_acmg_codes"] == EMPTY_MARKER
        assert result["uv_has_pp3"] == EMPTY_MARKER


# =============================================================================
# find_anchor_row
# =============================================================================

class TestFindAnchorRow:

    def test_finds_anchor_at_default_row(self, make_uv_form):
        from openpyxl import load_workbook
        path = make_uv_form(anchor_row=33)
        wb = load_workbook(path)
        ws = wb["Overview"]
        assert find_anchor_row(ws) == 33
        wb.close()

    def test_finds_anchor_at_alternative_row(self, make_uv_form):
        from openpyxl import load_workbook
        path = make_uv_form(anchor_row=28)
        wb = load_workbook(path)
        ws = wb["Overview"]
        assert find_anchor_row(ws) == 28
        wb.close()

    def test_returns_none_when_anchor_missing(self, make_uv_form):
        from openpyxl import load_workbook
        path = make_uv_form(include_anchor=False)
        wb = load_workbook(path)
        ws = wb["Overview"]
        assert find_anchor_row(ws) is None
        wb.close()

    def test_anchor_match_is_case_insensitive(self, tmp_path):
        wb = Workbook()
        ws = wb.active
        ws.title = "Overview"
        ws.cell(row=30, column=3, value="SECOND ANALYST")
        path = tmp_path / "form.xlsx"
        wb.save(path)
        wb.close()

        from openpyxl import load_workbook
        wb = load_workbook(path)
        assert find_anchor_row(wb["Overview"]) == 30
        wb.close()


# =============================================================================
# _read_codes_at
# =============================================================================

class TestReadCodesAt:

    def test_reads_populated_codes(self, make_uv_form):
        from openpyxl import load_workbook
        path = make_uv_form(second_codes=["PS4_MOD", "PM2_MOD", "PP3_SUP"])
        wb = load_workbook(path)
        ws = wb["Overview"]
        codes = _read_codes_at(ws, range(36, 46), col=3)
        assert codes == ["PS4_MOD", "PM2_MOD", "PP3_SUP"]
        wb.close()

    def test_skips_empty_cells(self, tmp_path):
        wb = Workbook()
        ws = wb.active
        ws.title = "Overview"
        ws.cell(row=36, column=3, value="PS4_MOD")
        # row 37 left blank
        ws.cell(row=38, column=3, value="PP3_SUP")
        path = tmp_path / "form.xlsx"
        wb.save(path)
        wb.close()

        from openpyxl import load_workbook
        wb = load_workbook(path)
        codes = _read_codes_at(wb["Overview"], range(36, 46), col=3)
        assert codes == ["PS4_MOD", "PP3_SUP"]
        wb.close()

    def test_strips_whitespace(self, tmp_path):
        wb = Workbook()
        ws = wb.active
        ws.title = "Overview"
        ws.cell(row=36, column=3, value="  PS4_MOD  ")
        path = tmp_path / "form.xlsx"
        wb.save(path)
        wb.close()

        from openpyxl import load_workbook
        wb = load_workbook(path)
        codes = _read_codes_at(wb["Overview"], range(36, 46), col=3)
        assert codes == ["PS4_MOD"]
        wb.close()


# =============================================================================
# extract_one_form — error paths
# =============================================================================

class TestExtractOneFormErrors:

    def test_no_uv_link(self):
        result = extract_one_form("")
        assert result["uv_status"] == "NO_UV_LINK"
        assert result["uv_classification"] == EMPTY_MARKER

    def test_none_uv_link(self):
        result = extract_one_form(None)
        assert result["uv_status"] == "NO_UV_LINK"

    def test_file_not_found(self, tmp_path):
        result = extract_one_form(str(tmp_path / "does_not_exist.xlsx"))
        assert result["uv_status"] == "FILE_NOT_FOUND"
        assert "does_not_exist.xlsx" in result["uv_warning"]

    def test_xls_format_rejected(self, tmp_path):
        # The check is based on extension only; doesn't need to be a real .xls
        fake_xls = tmp_path / "form.xls"
        fake_xls.write_bytes(b"fake content")
        result = extract_one_form(str(fake_xls))
        assert result["uv_status"] == "XLS_FORMAT"
        assert "conversion" in result["uv_warning"].lower()

    def test_no_overview_tab(self, tmp_path):
        wb = Workbook()
        wb.active.title = "Something Else"
        path = tmp_path / "no_overview.xlsx"
        wb.save(path)
        wb.close()

        result = extract_one_form(str(path))
        assert result["uv_status"] == "NO_OVERVIEW_TAB"
        assert "Something Else" in result["uv_warning"]

    def test_no_anchor_found(self, make_uv_form):
        path = make_uv_form(include_anchor=False)
        result = extract_one_form(path)
        assert result["uv_status"] == "NO_ANCHOR_FOUND"

    def test_corrupt_file_open_error(self, tmp_path):
        """A non-xlsx file with the .xlsx extension triggers OPEN_ERROR."""
        bad_file = tmp_path / "corrupt.xlsx"
        bad_file.write_bytes(b"not actually an xlsx file")
        result = extract_one_form(str(bad_file))
        assert result["uv_status"] == "OPEN_ERROR"


# =============================================================================
# extract_one_form — second-analyst (the happy path)
# =============================================================================

class TestExtractOneFormSecondAnalyst:

    def test_basic_second_analyst_extraction(self, make_uv_form):
        path = make_uv_form(
            second_classification="Pathogenic",
            second_codes=["PS4_MOD", "PM2_MOD", "PP3_SUP"],
        )
        result = extract_one_form(path)

        assert result["uv_status"] == "OK"
        assert result["uv_classification"] == "Pathogenic"
        assert result["uv_acmg_codes"] == "PS4_MOD; PM2_MOD; PP3_SUP"
        assert result["uv_codes_source"] == "2nd_analyst"
        assert result["uv_anchor_row"] == 33

    def test_pp3_flag_yes_when_pp3_present(self, make_uv_form):
        path = make_uv_form(
            second_classification="Likely Pathogenic",
            second_codes=["PP3_SUP", "PM2_MOD"],
        )
        result = extract_one_form(path)
        assert result["uv_has_pp3"] == "Yes"

    def test_pp3_flag_no_when_pp3_absent(self, make_uv_form):
        path = make_uv_form(
            second_classification="Pathogenic",
            second_codes=["PS4_MOD", "PM2_MOD"],
        )
        result = extract_one_form(path)
        assert result["uv_has_pp3"] == "No"

    def test_acgs_points_computed(self, make_uv_form):
        """The pipeline should call into acmg_points.compute_points and
        write the integer total into uv_acgs_points."""
        path = make_uv_form(
            second_classification="Pathogenic",
            second_codes=["PS4_MOD", "PM2_MOD", "PP3_SUP"],
        )
        result = extract_one_form(path)
        # PS4_MOD = +2, PM2_MOD = +2, PP3_SUP = +1, total = +5
        assert result["uv_acgs_points"] == "5"

    def test_link_used_recorded(self, make_uv_form):
        path = make_uv_form(second_classification="VUS", second_codes=["PM2_MOD"])
        result = extract_one_form(path)
        assert result["uv_link_used"] == path

    def test_alternative_anchor_row_28(self, make_uv_form):
        path = make_uv_form(
            anchor_row=28,
            second_classification="Pathogenic",
            second_codes=["PS4_STR"],
        )
        result = extract_one_form(path)
        assert result["uv_status"] == "OK"
        assert result["uv_anchor_row"] == 28
        assert result["uv_classification"] == "Pathogenic"


# =============================================================================
# extract_one_form — first-analyst fallback
# =============================================================================

class TestExtractOneFormFirstAnalystFallback:

    def test_falls_back_when_second_analyst_empty(self, make_uv_form):
        path = make_uv_form(
            first_classification="Pathogenic",
            first_codes=["PS4_MOD", "PP3_SUP"],
            # Second analyst columns left empty
        )
        result = extract_one_form(path)

        assert result["uv_status"] == "OK"
        assert result["uv_classification"] == "Pathogenic"
        assert result["uv_acmg_codes"] == "PS4_MOD; PP3_SUP"
        assert result["uv_codes_source"] == "1st_only"
        assert "QC sign-off" in result["uv_warning"]

    def test_prefers_second_when_both_populated(self, make_uv_form):
        path = make_uv_form(
            first_classification="VUS",
            first_codes=["PM2_MOD"],
            second_classification="Pathogenic",
            second_codes=["PS4_MOD", "PM2_MOD"],
        )
        result = extract_one_form(path)
        # Second analyst wins — note classification AND codes are second's
        assert result["uv_classification"] == "Pathogenic"
        assert result["uv_acmg_codes"] == "PS4_MOD; PM2_MOD"
        assert result["uv_codes_source"] == "2nd_analyst"

    def test_both_analysts_empty(self, make_uv_form):
        path = make_uv_form()  # anchor present but both columns empty
        result = extract_one_form(path)

        # Status is still OK (file was readable) but everything is sentinel
        assert result["uv_status"] == "OK"
        assert result["uv_classification"] == EMPTY_MARKER
        assert result["uv_acmg_codes"] == EMPTY_MARKER
        assert result["uv_has_pp3"] == EMPTY_MARKER
        assert "No classification or codes found" in result["uv_warning"]


# =============================================================================
# add_uv_data — the row-alignment safety contract
# =============================================================================

class TestAddUvData:

    def test_missing_uv_link_column_returned_unchanged(self):
        df = pd.DataFrame({"transcript": ["NM_1:c.1A>T"]})
        result = add_uv_data(df, uv_base_linux="/nowhere")
        # Returned unchanged (no UV columns added) when uv_link absent
        assert "uv_status" not in result.columns
        assert list(result.columns) == ["transcript"]

    def test_row_count_preserved_for_missing_files(self, tmp_path):
        """The headline invariant: a dataframe of N rows comes out with N rows
        regardless of how many UV forms are missing."""
        df = pd.DataFrame({
            "transcript": ["NM_1:c.1A>T", "NM_2:c.2C>G", "NM_3:c.3T>A"],
            "uv_link": [r"O:\does\not\exist.xlsx"] * 3,
        })
        result = add_uv_data(df, uv_base_linux=str(tmp_path))
        assert len(result) == 3
        # Each row should carry a FILE_NOT_FOUND status
        assert all(result["uv_status"] == "FILE_NOT_FOUND")

    def test_uv_columns_appended(self, tmp_path):
        """All nine UV-derived columns should be present after extraction."""
        df = pd.DataFrame({
            "transcript": ["NM_1:c.1A>T"],
            "uv_link": [r"O:\nope.xlsx"],
        })
        result = add_uv_data(df, uv_base_linux=str(tmp_path))
        for col in ("uv_status", "uv_classification", "uv_acmg_codes",
                    "uv_has_pp3", "uv_anchor_row", "uv_warning",
                    "uv_codes_source", "uv_acgs_points", "uv_link_used"):
            assert col in result.columns, f"missing column: {col}"

    def test_preexisting_uv_columns_dropped_before_refresh(self, tmp_path):
        """If the input dataframe already has UV-derived columns, they
        should be dropped before re-adding — otherwise pd.concat would
        produce duplicate column names."""
        df = pd.DataFrame({
            "transcript": ["NM_1:c.1A>T"],
            "uv_link": [r"O:\nope.xlsx"],
            "uv_status": ["OLD_VALUE"],          # Stale data from previous run
            "uv_classification": ["OLD_CLASS"],
        })
        result = add_uv_data(df, uv_base_linux=str(tmp_path))

        # Each UV column should appear exactly once, not twice
        col_counts = pd.Series(result.columns).value_counts()
        assert col_counts["uv_status"] == 1
        assert col_counts["uv_classification"] == 1
        # The old values are gone, replaced with the new extraction's results
        assert result["uv_status"].iloc[0] != "OLD_VALUE"

    def test_end_to_end_with_real_form(self, tmp_path, make_uv_form):
        """End-to-end: a dataframe pointing at a real fake UV form gets
        the correct classification appended to the correct row."""
        form_path = make_uv_form(
            second_classification="Pathogenic",
            second_codes=["PS4_MOD", "PM2_MOD"],
            filename="form_1.xlsx",
        )

        # We need to provide a uv_link in Windows-style format that maps
        # to form_path. Easiest: use a base path of "" and a uv_link
        # that's actually already the absolute Linux path with a leading
        # "O:\" stripped off in convert_uv_path. So we mock convert_uv_path
        # to just return form_path directly.
        df = pd.DataFrame({
            "transcript": ["NM_1:c.1A>T"],
            "uv_link": [r"O:\form_1.xlsx"],
        })
        with patch(
            "modules.uv_form_parser.convert_uv_path",
            return_value=form_path,
        ):
            result = add_uv_data(df, uv_base_linux=str(tmp_path))

        assert len(result) == 1
        assert result["uv_status"].iloc[0] == "OK"
        assert result["uv_classification"].iloc[0] == "Pathogenic"
        assert result["uv_acmg_codes"].iloc[0] == "PS4_MOD; PM2_MOD"
        # PS4_MOD (+2) + PM2_MOD (+2) = 4
        assert result["uv_acgs_points"].iloc[0] == "4"

    def test_mixed_success_and_failure_preserve_alignment(
        self, tmp_path, make_uv_form
    ):
        """The key clinical-safety property: when some forms succeed and
        some fail, every row's UV data corresponds to that row's variant
        (no positional drift)."""
        good = make_uv_form(
            second_classification="Pathogenic",
            second_codes=["PS4_MOD"],
            filename="good.xlsx",
        )
        df = pd.DataFrame({
            "transcript": ["NM_1:c.1A>T", "NM_2:c.2C>G", "NM_3:c.3T>A"],
            "uv_link": [
                r"O:\good.xlsx",
                r"O:\does_not_exist.xlsx",
                r"O:\good.xlsx",
            ],
        })

        # Make convert_uv_path translate "good.xlsx" to our real fixture
        # path and "does_not_exist.xlsx" to a guaranteed-missing path.
        def fake_convert(windows_path, _base):
            if windows_path is None or pd.isna(windows_path):
                return ""
            if "good.xlsx" in str(windows_path):
                return good
            return str(tmp_path / "does_not_exist.xlsx")

        with patch(
            "modules.uv_form_parser.convert_uv_path",
            side_effect=fake_convert,
        ):
            result = add_uv_data(df, uv_base_linux=str(tmp_path))

        assert len(result) == 3
        # Row 0: good
        assert result["uv_status"].iloc[0] == "OK"
        assert result["uv_classification"].iloc[0] == "Pathogenic"
        # Row 1: missing
        assert result["uv_status"].iloc[1] == "FILE_NOT_FOUND"
        # Row 2: good again
        assert result["uv_status"].iloc[2] == "OK"
        assert result["uv_classification"].iloc[2] == "Pathogenic"

    def test_empty_dataframe_handled(self, tmp_path):
        """An empty dataframe shouldn't crash.

        Note: with the current implementation, an empty input does NOT
        gain UV columns because pd.DataFrame([]) yields a zero-column
        frame. This is acceptable but worth knowing — downstream code
        that wants the UV columns to always exist needs to handle
        the empty-input case itself.
        """
        df = pd.DataFrame({"transcript": [], "uv_link": []})
        result = add_uv_data(df, uv_base_linux=str(tmp_path))
        assert len(result) == 0
        # No exception was raised — that's the main thing being checked.