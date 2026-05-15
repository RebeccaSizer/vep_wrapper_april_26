"""
Output writer.

Writes the final pipeline output in three formats:
  1. Main CSV  — clean output with classification and per-code columns
  2. Diagnostics CSV — per-variant status flags for audit/troubleshooting
  3. Excel (.xlsx) — same content as main CSV, with red highlighting on
     'pathogenic' values in the three in-silico prediction columns

Column layout for the main output:
  [optional gene info]
  PKD1 transcript | c. nomenclature | p. nomenclature
  REVEL | REVEL_prediction | AlphaMissense | AlphaMissense_prediction | BayesDel | BayesDel_prediction
  uv_link | uv_classification
  code_1 | code_2 | ... | code_N
  uv_has_pp3 | uv_acgs_points

The diagnostics CSV captures fields not in the main output:
  uv_status | uv_warning | uv_anchor_row | uv_codes_source |
  transcript_used_by_vep | transcript_match_status
"""

import os
import logging
import pandas as pd

from modules.code_splitter import add_split_code_columns, ACMG_CODE_COLUMNS


# Columns moved out of the main output and into the diagnostics CSV.
# uv_codes_source moved here per stakeholder request; still tracked for audit.
DIAGNOSTIC_COLUMNS = [
    "uv_status",
    "uv_warning",
    "uv_anchor_row",
    "uv_codes_source",
    "transcript_used_by_vep",
    "transcript_match_status",
]

# Optional gene/coordinate columns, included only when --gene_info is set.
GENE_INFO_COLUMNS = [
    "gene_symbol",
    "genomic_location",
    "chrom", "pos", "ref", "alt",
]

# Identifier columns always at the front (after optional gene info).
IDENTIFIER_COLUMNS = [
    "transcript_input",
    "c_nomenclature",
    "p_nomenclature",
]

# In-silico tool columns in fixed order.
INSILICO_COLUMNS = [
    "REVEL", "REVEL_prediction",
    "AlphaMissense", "AlphaMissense_prediction",
    "BayesDel", "BayesDel_prediction",
]

# UV link & classification block. uv_codes_source removed from main output.
UV_BLOCK_COLUMNS = [
    "uv_link",
    "uv_classification",
]

# Trailing summary columns.
TAIL_COLUMNS = [
    "uv_has_pp3",
    "uv_acgs_points",
]

# Columns whose 'pathogenic' values should be red-highlighted in the xlsx.
HIGHLIGHTED_PREDICTION_COLUMNS = [
    "REVEL_prediction",
    "AlphaMissense_prediction",
    "BayesDel_prediction",
]


def _ensure_columns(df, required):
    """Make sure every required column exists, creating empty ones if missing."""
    for col in required:
        if col not in df.columns:
            df[col] = ""
    return df


def _build_main_dataframe(df, include_gene_info):
    """Construct the main output dataframe with the agreed column order."""
    df = df.copy()

    # Split codes into per-slot columns
    df = add_split_code_columns(df, source_col="uv_acmg_codes")

    # Build the column order
    cols = []
    if include_gene_info:
        cols += [c for c in GENE_INFO_COLUMNS if c in df.columns]
    cols += [c for c in IDENTIFIER_COLUMNS if c in df.columns]
    cols += [c for c in INSILICO_COLUMNS if c in df.columns]
    cols += [c for c in UV_BLOCK_COLUMNS if c in df.columns]
    cols += [c for c in ACMG_CODE_COLUMNS if c in df.columns]
    cols += [c for c in TAIL_COLUMNS if c in df.columns]

    return df[cols]


def _build_diagnostics_dataframe(df):
    """Construct the diagnostics dataframe."""
    df = df.copy()
    cols = ["transcript_input"] + [c for c in DIAGNOSTIC_COLUMNS if c in df.columns]
    df = _ensure_columns(df, cols)
    return df[cols]


def _write_xlsx_with_highlighting(df, xlsx_path):
    """
    Write dataframe to .xlsx with red fill on 'pathogenic' cells in
    the three prediction columns.
    """
    from openpyxl import Workbook
    from openpyxl.styles import PatternFill, Font
    from openpyxl.utils import get_column_letter

    wb = Workbook()
    ws = wb.active
    ws.title = "PKD1 annotated"

    red_fill = PatternFill(start_color="FFC7CE", end_color="FFC7CE", fill_type="solid")
    red_font = Font(color="9C0006")
    header_font = Font(bold=True)

    # Header row
    columns = list(df.columns)
    for col_idx, col_name in enumerate(columns, start=1):
        cell = ws.cell(row=1, column=col_idx, value=col_name)
        cell.font = header_font

    highlight_col_idxs = {
        col_idx for col_idx, col_name in enumerate(columns, start=1)
        if col_name in HIGHLIGHTED_PREDICTION_COLUMNS
    }

    # Data rows
    for row_idx, (_, row) in enumerate(df.iterrows(), start=2):
        for col_idx, col_name in enumerate(columns, start=1):
            value = row[col_name]
            if pd.isna(value):
                value = ""
            cell = ws.cell(row=row_idx, column=col_idx, value=value)

            if col_idx in highlight_col_idxs and isinstance(value, str):
                if value.strip().lower().startswith("pathogenic"):
                    cell.fill = red_fill
                    cell.font = red_font

    # Auto-width columns based on content (capped to keep it sane)
    for col_idx, col_name in enumerate(columns, start=1):
        max_len = len(str(col_name))
        for row_idx in range(2, ws.max_row + 1):
            val = ws.cell(row=row_idx, column=col_idx).value
            if val is not None:
                max_len = max(max_len, len(str(val)))
        ws.column_dimensions[get_column_letter(col_idx)].width = min(max_len + 2, 50)

    ws.freeze_panes = "A2"
    wb.save(xlsx_path)


def write_outputs(df, output_csv_path, include_gene_info=False, write_xlsx=True):
    """
    Write the main CSV, diagnostics CSV, and (optionally) Excel file.

    Parameters
    ----------
    df : pandas.DataFrame
        The fully-annotated dataframe (output of csv_annotation + add_uv_data).
    output_csv_path : str
        Path for the main CSV. The diagnostics file is written as
        <basename>_summary.csv in the same directory. The Excel file is
        written with the same basename and .xlsx extension.
    include_gene_info : bool
        If True, prepend gene_symbol / genomic_location / chrom / pos / ref / alt
        to the main output.
    write_xlsx : bool
        If True, also write a formatted .xlsx alongside the CSV.

    Returns
    -------
    dict
        Paths of written files.
    """
    main_df = _build_main_dataframe(df, include_gene_info=include_gene_info)
    diag_df = _build_diagnostics_dataframe(df)

    user_facing_rename = {
        "transcript_input": "PKD1 transcript",
        "c_nomenclature": "c. nomenclature",
        "p_nomenclature": "p. nomenclature",
    }
    main_df = main_df.rename(columns=user_facing_rename)

    main_df.to_csv(output_csv_path, index=False)
    logging.info(f"Main annotated CSV saved to: {output_csv_path}")

    base, _ext = os.path.splitext(output_csv_path)
    diag_path = f"{base}_summary.csv"
    diag_df.to_csv(diag_path, index=False)
    logging.info(f"Diagnostics CSV saved to: {diag_path}")

    written = {"main_csv": output_csv_path, "diagnostics_csv": diag_path, "xlsx": None}

    if write_xlsx:
        xlsx_path = f"{base}.xlsx"
        try:
            _write_xlsx_with_highlighting(main_df, xlsx_path)
            logging.info(f"Excel file with highlighting saved to: {xlsx_path}")
            written["xlsx"] = xlsx_path
        except Exception as e:
            logging.error(f"Failed to write xlsx file: {e}")

    return written