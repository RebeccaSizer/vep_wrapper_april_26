"""ACMG code splitter — slot-based.

Converts the semicolon-separated ``uv_acmg_codes`` string into a fixed
set of numbered slot columns (``code_1``, ``code_2``, ... ``code_6``),
preserving the order the codes appeared in on the UV form.

Each slot holds the full code-with-strength string as the analyst
typed it (e.g. ``PS4_MOD``, ``PP3_SUP``, ``BA1``). Empty slots hold
``""``.

Six slots have proven sufficient for the vast majority of UV forms in
practice. Variants with more than six codes will have additional codes
silently dropped from the slot view, but the full code list remains
available in ``uv_acmg_codes`` (semicolon-separated).
"""

import pandas as pd


# Number of slot columns to produce.
N_SLOTS = 6
ACMG_CODE_COLUMNS = [f"code_{i}" for i in range(1, N_SLOTS + 1)]


def split_codes(codes_str):
    """Split a semicolon-separated code string into numbered slots.

    Codes are placed into slots in input order. If the input has more
    than :data:`N_SLOTS` codes, the extras are silently dropped from
    this slot view (the full code list remains available wherever the
    source column lives — typically ``uv_acmg_codes``).

    Args:
        codes_str: A semicolon-separated string of codes, e.g.
            ``"PS4_MOD; PM2_MOD; PP3_SUP"``. ``None``, NaN and empty
            strings are all treated as "no codes".

    Returns:
        dict[str, str]: A dict keyed by the slot names in
        :data:`ACMG_CODE_COLUMNS`. Every key is always present;
        unused slots hold ``""``.
    """
    result = {col: "" for col in ACMG_CODE_COLUMNS}

    if not codes_str or pd.isna(codes_str):
        return result

    codes = [c.strip() for c in str(codes_str).split(";") if c.strip()]
    for i, code in enumerate(codes[:N_SLOTS]):
        result[f"code_{i + 1}"] = code

    return result


def add_split_code_columns(df, source_col="uv_acmg_codes"):
    """Append ``code_1`` ... ``code_N`` slot columns to a dataframe.

    For each row, the value in ``source_col`` is split via
    :func:`split_codes` and the resulting per-slot values are
    concatenated horizontally onto the dataframe.

    Args:
        df: DataFrame to enrich with slot columns.
        source_col: Name of the column holding the semicolon-separated
            code string. If the column is missing, ``df`` is returned
            unchanged.

    Returns:
        pandas.DataFrame: A new dataframe with the original columns
        plus :data:`ACMG_CODE_COLUMNS`. Same row count as ``df``.
    """
    if source_col not in df.columns:
        return df

    split = df[source_col].apply(split_codes).apply(pd.Series)

    # Defensive: split_codes always returns every key, but if df is
    # empty pandas may produce an empty frame missing all slot columns.
    for col in ACMG_CODE_COLUMNS:
        if col not in split.columns:
            split[col] = ""
    split = split[ACMG_CODE_COLUMNS]

    return pd.concat([df.reset_index(drop=True), split], axis=1)