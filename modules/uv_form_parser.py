"""UV form data extraction.

Reads ACMG classification and codes from per-variant UV form Excel
files, following the BGL convention:

- Tab: ``Overview``.
- Column C (Second Analyst column) — preferred source.
- Column B (First Analyst column) — fallback when Second Analyst is
  empty.
- The "Second Analyst" header row is located dynamically (typically
  row 33, but may be 32, 35 or 28 in different template variants).
- Anchor + 1: analyst initials/date.
- Anchor + 2: ACMG classification.
- Anchor + 3 to Anchor + 12: ACMG codes (10 rows).

ACMG points (``uv_acgs_points``) are computed via
:func:`modules.acmg_points.compute_points` using the ACGS 2024
Bayesian points system.

Row-alignment invariants
------------------------
Several properties must hold for the output of :func:`add_uv_data` to
align positionally with its input:

1. Every field of the per-form result dict is initialised to the
   string sentinel :data:`EMPTY_MARKER` (rather than ``""`` or
   ``None``), so the resulting :class:`pandas.DataFrame` has a uniform
   string dtype across rows.
2. The workbook handle is closed in a ``try``/``finally`` so no
   openpyxl state leaks between calls.
3. Any pre-existing UV-derived columns on the input dataframe are
   dropped before re-adding, so the concat does not produce duplicate
   columns.
4. The row count of the output equals the row count of the input;
   :func:`add_uv_data` raises :class:`RuntimeError` if this is ever
   violated.
"""

import os
import re
import logging
import openpyxl
import pandas as pd

from modules.acmg_points import compute_points


# Sentinel string used in place of empty/missing UV form fields. Using
# a non-empty string (rather than "" or None) keeps the resulting
# DataFrame's dtype uniform across rows, so empty rows are not coerced
# differently from populated ones.
EMPTY_MARKER = "empty"


def _empty_result(status="OK", warning=EMPTY_MARKER, anchor=EMPTY_MARKER):
    """Build a result dict with every field set to the EMPTY_MARKER sentinel.

    Args:
        status: Value for the ``uv_status`` field. Defaults to ``"OK"``;
            callers reporting a specific failure mode (e.g.
            ``"FILE_NOT_FOUND"``) should override.
        warning: Value for the ``uv_warning`` field.
        anchor: Value for the ``uv_anchor_row`` field.

    Returns:
        dict[str, str]: Result dict with all nine expected keys present.
    """
    return {
        "uv_status": status,
        "uv_classification": EMPTY_MARKER,
        "uv_acmg_codes": EMPTY_MARKER,
        "uv_has_pp3": EMPTY_MARKER,
        "uv_anchor_row": anchor,
        "uv_warning": warning,
        "uv_codes_source": EMPTY_MARKER,
        "uv_acgs_points": EMPTY_MARKER,
        "uv_link_used": EMPTY_MARKER,
    }


def convert_uv_path(windows_path, uv_base_linux):
    """Convert a Windows ``O:\\`` path to a Linux mount path.

    Strips the drive letter and reorients backslashes to forward
    slashes, then joins the result onto ``uv_base_linux``.

    Args:
        windows_path: The Windows-style path as recorded in the UV
            link column. ``None``, NaN or empty strings yield ``""``.
        uv_base_linux: The Linux mount point to prepend.

    Returns:
        str: The translated Linux path, or ``""`` if the input was
        empty/NaN.
    """
    if not windows_path or pd.isna(windows_path):
        return ""
    path = re.sub(r"^[Oo]:[\\\/]", "", str(windows_path))
    path = path.replace("\\", "/")
    return os.path.join(uv_base_linux, path)


def find_anchor_row(overview, search_window=(25, 45), search_cols=(2, 3)):
    """Locate the row containing "Second Analyst" in the Overview tab.

    Scans the cells inside ``search_window`` rows and ``search_cols``
    columns for any cell whose value contains "second analyst"
    (case-insensitive).

    Args:
        overview: The Overview worksheet (openpyxl Worksheet object).
        search_window: Inclusive ``(start, end)`` row range to search.
        search_cols: Iterable of column indices to scan within each row.

    Returns:
        int | None: The row number of the anchor cell, or ``None`` if
        not found.
    """
    for row in range(search_window[0], search_window[1] + 1):
        for col in search_cols:
            val = overview.cell(row=row, column=col).value
            if val and "second analyst" in str(val).lower():
                return row
    return None


def _read_codes_at(overview, code_rows, col):
    """Read non-empty code cells at a given column for the specified rows.

    Args:
        overview: Overview worksheet.
        code_rows: Iterable of row numbers to inspect.
        col: Column index to read from.

    Returns:
        list[str]: Stripped string values from cells with non-empty
        content, in row order.
    """
    codes = []
    for row_num in code_rows:
        val = overview.cell(row=row_num, column=col).value
        if val and str(val).strip():
            codes.append(str(val).strip())
    return codes


def extract_one_form(uv_filepath):
    """Extract ACMG data from a single UV form.

    The Second Analyst column (C) is preferred. If that column has no
    classification AND no codes, the function falls back to the First
    Analyst column (B) and tags ``uv_codes_source`` as ``"1st_only"``
    with a warning that QC sign-off may not be complete.

    Every field of the returned dict is a non-empty string; genuinely
    missing fields contain the sentinel :data:`EMPTY_MARKER` so
    downstream pandas operations do not coerce dtype unpredictably
    between rows. The workbook is closed in a ``try``/``finally``
    regardless of which code path returned.

    Args:
        uv_filepath: Filesystem path to the UV form (.xlsx). May be
            ``None`` or empty (returns a NO_UV_LINK result).

    Returns:
        dict[str, str]: Result dict with the keys produced by
        :func:`_empty_result`. The ``uv_status`` field is one of:

        - ``"OK"``                — form parsed successfully.
        - ``"NO_UV_LINK"``        — no path supplied.
        - ``"FILE_NOT_FOUND"``    — path did not resolve.
        - ``"XLS_FORMAT"``        — old .xls format; needs conversion.
        - ``"OPEN_ERROR"``        — openpyxl could not open the file.
        - ``"NO_OVERVIEW_TAB"``   — workbook had no Overview tab.
        - ``"NO_ANCHOR_FOUND"``   — Second Analyst header not located.
        - ``"PARSE_ERROR"``       — cell-read error after open.
    """
    if not uv_filepath:
        return _empty_result(status="NO_UV_LINK")

    if not os.path.exists(uv_filepath):
        return _empty_result(
            status="FILE_NOT_FOUND",
            warning=f"File not found: {uv_filepath}",
        )

    if uv_filepath.lower().endswith(".xls") and not uv_filepath.lower().endswith(".xlsx"):
        return _empty_result(
            status="XLS_FORMAT",
            warning="Old .xls format — needs conversion to .xlsx for automated extraction",
        )

    wb = None
    try:
        try:
            wb = openpyxl.load_workbook(uv_filepath, read_only=False, data_only=True)
        except Exception as e:
            return _empty_result(
                status="OPEN_ERROR",
                warning=f"Could not open file: {e}",
            )

        overview = next((wb[n] for n in wb.sheetnames if n.lower() == "overview"), None)
        if overview is None:
            return _empty_result(
                status="NO_OVERVIEW_TAB",
                warning=f"No Overview tab. Tabs found: {', '.join(wb.sheetnames)}",
            )

        anchor = find_anchor_row(overview)
        if anchor is None:
            return _empty_result(
                status="NO_ANCHOR_FOUND",
                warning="Could not locate 'Second Analyst' header in Overview tab (rows 25-45)",
            )

        result = _empty_result(anchor=anchor)
        result["uv_link_used"] = uv_filepath

        classification_row = anchor + 2
        code_rows = range(anchor + 3, anchor + 13)

        try:
            # Try Second Analyst column (C) first.
            second_classification = overview.cell(row=classification_row, column=3).value
            second_codes = _read_codes_at(overview, code_rows, col=3)

            second_class_str = str(second_classification).strip() if second_classification else ""
            has_second_data = bool(second_class_str) or bool(second_codes)

            if has_second_data:
                result["uv_classification"] = second_class_str if second_class_str else EMPTY_MARKER
                result["uv_acmg_codes"] = "; ".join(second_codes) if second_codes else EMPTY_MARKER
                result["uv_codes_source"] = "2nd_analyst"
            else:
                # Fall back to First Analyst column (B).
                first_classification = overview.cell(row=classification_row, column=2).value
                first_codes = _read_codes_at(overview, code_rows, col=2)

                first_class_str = str(first_classification).strip() if first_classification else ""
                has_first_data = bool(first_class_str) or bool(first_codes)

                if has_first_data:
                    result["uv_classification"] = first_class_str if first_class_str else EMPTY_MARKER
                    result["uv_acmg_codes"] = "; ".join(first_codes) if first_codes else EMPTY_MARKER
                    result["uv_codes_source"] = "1st_only"
                    result["uv_warning"] = (
                        "Second analyst classification/codes empty — using First Analyst data. "
                        "QC sign-off may not be complete."
                    )
                else:
                    # Both analyst columns are empty — leave sentinels in place.
                    result["uv_warning"] = (
                        f"No classification or codes found in either analyst column "
                        f"(rows {classification_row}+ for cols B and C)"
                    )

            # Derive the PP3 flag from whatever codes were captured.
            if result["uv_acmg_codes"] != EMPTY_MARKER:
                codes_list = [
                    c.strip() for c in result["uv_acmg_codes"].split(";") if c.strip()
                ]
                result["uv_has_pp3"] = (
                    "Yes" if any("PP3" in c.upper() for c in codes_list) else "No"
                )

        except Exception as e:
            result["uv_status"] = "PARSE_ERROR"
            result["uv_warning"] = f"Error reading cells: {e}"

        # Derived field: ACGS points.
        if result["uv_acmg_codes"] != EMPTY_MARKER:
            try:
                pts = compute_points(result["uv_acmg_codes"])
                result["uv_acgs_points"] = str(pts)
            except Exception as e:
                logging.debug(
                    f"ACMG points calculation failed for codes "
                    f"'{result['uv_acmg_codes']}': {e}"
                )

        return result

    finally:
        if wb is not None:
            try:
                wb.close()
            except Exception:
                pass


def add_uv_data(df, uv_base_linux="/mnt/L/Genetics Ops", uv_link_col="uv_link"):
    """Append UV form data to a dataframe with a UV link column.

    For each row of ``df``, the UV link is translated to a Linux path
    via :func:`convert_uv_path` and the corresponding UV form is read
    via :func:`extract_one_form`. The resulting per-form fields are
    concatenated horizontally onto ``df``.

    To ensure the row count of ``df`` is preserved by the concat, the
    function raises :class:`RuntimeError` if it changes. To ensure each
    output row's UV form data comes from the file referenced in the
    same input row, ``df`` is reset to a default integer index before
    iteration. Any pre-existing UV-derived columns on ``df`` are
    dropped first so the concat does not produce duplicate columns.

    Args:
        df: DataFrame with a UV link column.
        uv_base_linux: Linux mount point for the share containing UV
            forms. Used as the base path by :func:`convert_uv_path`.
            If this directory does not exist, all rows will report
            ``FILE_NOT_FOUND`` (logged as a warning).
        uv_link_col: Name of the column on ``df`` holding the UV link
            (typically a Windows-style path).

    Returns:
        pandas.DataFrame: The input dataframe with nine UV-derived
        columns appended (``uv_status``, ``uv_classification``,
        ``uv_acmg_codes``, ``uv_has_pp3``, ``uv_anchor_row``,
        ``uv_warning``, ``uv_codes_source``, ``uv_acgs_points``,
        ``uv_link_used``). Same row count as ``df``. If the UV link
        column is missing, the input is returned unchanged with a
        warning logged.

    Raises:
        RuntimeError: If the number of rows extracted from UV forms
            does not match the input row count, or if the concat
            produces a different row count.
    """
    if uv_link_col not in df.columns:
        logging.warning(f"No '{uv_link_col}' column in dataframe — skipping UV extraction")
        return df

    if not os.path.isdir(uv_base_linux):
        logging.warning(
            f"UV base path does not exist: {uv_base_linux} — all rows will show FILE_NOT_FOUND"
        )

    n_in = len(df)
    logging.info(
        f"Extracting UV form data for {n_in} variants from base path: {uv_base_linux}"
    )

    # Drop any UV-derived columns that already exist on df so the
    # concat below does not create duplicates. The UV link column
    # itself is preserved (it is the column we iterate over).
    uv_derived_cols = [
        "uv_status", "uv_classification", "uv_acmg_codes", "uv_has_pp3",
        "uv_anchor_row", "uv_warning", "uv_codes_source", "uv_acgs_points",
        "uv_link_used",
    ]
    cols_to_drop = [c for c in uv_derived_cols if c in df.columns]
    if cols_to_drop:
        logging.debug(f"Dropping pre-existing UV columns before refresh: {cols_to_drop}")
        df = df.drop(columns=cols_to_drop)

    # Reset index first so iteration order matches positional concat.
    df = df.reset_index(drop=True)

    extracted = []
    for idx, row in df.iterrows():
        uv_link = row[uv_link_col]
        linux_path = convert_uv_path(uv_link, uv_base_linux)
        data = extract_one_form(linux_path)
        extracted.append(data)
        logging.debug(
            f"  [{idx + 1}/{n_in}] {data['uv_status']}: {data['uv_classification']} "
            f"(anchor row {data.get('uv_anchor_row', '?')}, "
            f"source {data.get('uv_codes_source', '?')})"
        )

    # All dicts in `extracted` have identical keys (every field set to
    # either a real value or EMPTY_MARKER), so dtype is uniform string.
    uv_df = pd.DataFrame(extracted)

    if len(uv_df) != n_in:
        logging.error(
            f"add_uv_data: extracted {len(uv_df)} rows but expected {n_in}. "
            "Output will be misaligned!"
        )
        raise RuntimeError(
            f"add_uv_data row mismatch: {len(uv_df)} vs {n_in}"
        )

    uv_df = uv_df.reset_index(drop=True)
    result = pd.concat([df, uv_df], axis=1)

    if len(result) != n_in:
        logging.error(
            f"add_uv_data: concat produced {len(result)} rows from {n_in} inputs"
        )
        raise RuntimeError(
            f"add_uv_data concat mismatch: {len(result)} vs {n_in}"
        )

    return result