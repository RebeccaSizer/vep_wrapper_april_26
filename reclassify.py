#!/usr/bin/env python3
"""Refresh derived ACMG fields after manual code edits.

Use this when the ``uv_acmg_codes`` column in an annotated output CSV
has been edited manually — for example, to fill in codes from .xls
forms that could not be parsed automatically, or to add codes missed
by the anchor detection.

The script recomputes these derived fields from the (possibly updated)
codes and refreshes them in place:

- ``uv_has_pp3``     — "Yes"/"No" flag indicating whether any PP3 code
  is present.
- ``uv_acgs_points`` — Bayesian point total under the ACGS 2024 rules,
  via :func:`modules.acmg_points.compute_points`.

The analyst-written ``uv_classification`` column is **not** touched.
That value remains the authoritative verdict from the UV form.

Usage
-----
::

    python3 reclassify.py annotated.csv
    python3 reclassify.py annotated.csv --out reclassified.csv

Without ``--out`` the file is updated in place, with a ``.bak`` backup
written alongside it.
"""

import argparse
import shutil
import sys

import pandas as pd

from modules.acmg_points import compute_points


def reclassify_row(codes_str):
    """Recompute ``uv_has_pp3`` and ``uv_acgs_points`` from a code string.

    Args:
        codes_str: Semicolon-separated ACMG code string. Empty/NaN
            inputs yield empty values for both fields.

    Returns:
        dict[str, str | int]: A dict with ``uv_has_pp3`` set to
        ``"Yes"`` if any code contains ``PP3``, else ``"No"``, and
        ``uv_acgs_points`` set to the Bayesian point total from
        :func:`modules.acmg_points.compute_points`. Both values are
        empty strings when the input is empty or NaN.
    """
    if not codes_str or pd.isna(codes_str):
        return {"uv_has_pp3": "", "uv_acgs_points": ""}

    codes = [c.strip() for c in str(codes_str).split(";") if c.strip()]
    has_pp3 = "Yes" if any("PP3" in c.upper() for c in codes) else "No"
    points = compute_points(codes_str)

    return {"uv_has_pp3": has_pp3, "uv_acgs_points": points}


def main():
    """Parse command-line arguments and apply the reclassification.

    Reads the annotated CSV, recomputes ``uv_has_pp3`` and
    ``uv_acgs_points`` for every row from the current contents of the
    ``uv_acmg_codes`` column, and writes the result back to disk. When
    no ``--out`` is supplied, the input file is overwritten and a
    ``.bak`` copy is saved alongside.

    Exits with status 1 if the input CSV has no ``uv_acmg_codes``
    column.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "input_csv",
        help="Annotated CSV with (possibly updated) uv_acmg_codes column",
    )
    parser.add_argument(
        "--out",
        help="Output CSV path. If omitted, overwrites input (with .bak backup).",
    )
    args = parser.parse_args()

    df = pd.read_csv(args.input_csv)
    if "uv_acmg_codes" not in df.columns:
        print(f"ERROR: {args.input_csv} has no 'uv_acmg_codes' column", file=sys.stderr)
        sys.exit(1)

    print(f"Recomputing ACGS points for {len(df)} variants...")
    derived = df["uv_acmg_codes"].apply(reclassify_row).apply(pd.Series)

    for col in derived.columns:
        df[col] = derived[col]

    if args.out:
        df.to_csv(args.out, index=False)
        print(f"Reclassified CSV saved to: {args.out}")
    else:
        backup = args.input_csv + ".bak"
        shutil.copy(args.input_csv, backup)
        df.to_csv(args.input_csv, index=False)
        print(f"Backup saved to: {backup}")
        print(f"Reclassified CSV saved to: {args.input_csv}")

    pp3_coded = (df["uv_has_pp3"] == "Yes").sum()
    print(f"\nSummary: PP3 coded in {pp3_coded} variants")


if __name__ == "__main__":
    main()