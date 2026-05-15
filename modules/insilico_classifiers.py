"""
In-silico tool classification helpers.

Classifies continuous scores from REVEL, AlphaMissense, and BayesDel into
discrete pathogenicity categories for downstream use in the annotation CSV.

Thresholds:
  REVEL (ACGS 2024 UK-recommended):
    >= 0.7          -> 'pathogenic'
    > 0.4 and < 0.7 -> 'uncertain'
    <= 0.4          -> 'benign'

  AlphaMissense (Cheng et al. 2023, tool-developer thresholds):
    0.564 - 1.0           -> 'pathogenic'
    > 0.34 and < 0.564    -> 'uncertain'
    0.0 - 0.34            -> 'benign'

  BayesDel no-AF (ClinGen-calibrated, Pejaver et al. 2022):
    >= 0.5                 -> 'pathogenic (strong)'     [PP3_STR]
    0.27 to < 0.5          -> 'pathogenic (moderate)'   [PP3_MOD]
    0.13 to < 0.27         -> 'pathogenic (supporting)' [PP3_SUP]
    -0.18 to < 0.13        -> 'uncertain'               [no evidence]
    > -0.36 to <= -0.18    -> 'benign (supporting)'     [BP4_SUP]
    <= -0.36               -> 'benign (moderate)'       [BP4_MOD]

  Note: These BayesDel thresholds are specific to the BayesDel_noAF build.

All three functions return '' for empty / non-numeric input so missing
annotations propagate cleanly as blank cells in the output CSV.
"""

import pandas as pd


def _to_float(score):
    """Parse a score to float; return None if empty or unparseable."""
    if score is None or score == "" or pd.isna(score):
        return None
    try:
        return float(score)
    except (ValueError, TypeError):
        return None


def revel_classification(revel_score):
    """
    Classify a REVEL score using the ACGS 2024 UK-recommended thresholds.

    >= 0.7          -> 'pathogenic'
    > 0.4 and < 0.7 -> 'uncertain'
    <= 0.4          -> 'benign'
    empty / NA      -> ''
    """
    score = _to_float(revel_score)
    if score is None:
        return ""
    if score >= 0.7:
        return "pathogenic"
    if score > 0.4:
        return "uncertain"
    return "benign"


def am_classification(am_score):
    """
    Classify an AlphaMissense pathogenicity score using developer thresholds.

    0.564 - 1.0           -> 'pathogenic'
    > 0.34 and < 0.564    -> 'uncertain'
    0.0 - 0.34            -> 'benign'
    empty / NA            -> ''
    """
    score = _to_float(am_score)
    if score is None:
        return ""
    if score >= 0.564:
        return "pathogenic"
    if score > 0.34:
        return "uncertain"
    return "benign"


def bayesdel_classification(bayesdel_score):
    """
    Classify a BayesDel (no-AF) score using ClinGen-calibrated PP3/BP4
    thresholds from Pejaver et al. 2022 (AJHG).

    >= 0.5                 -> 'pathogenic (strong)'     [PP3_STR]
    0.27 to < 0.5          -> 'pathogenic (moderate)'   [PP3_MOD]
    0.13 to < 0.27         -> 'pathogenic (supporting)' [PP3_SUP]
    -0.18 to < 0.13        -> 'uncertain'
    > -0.36 to <= -0.18    -> 'benign (supporting)'     [BP4_SUP]
    <= -0.36               -> 'benign (moderate)'       [BP4_MOD]
    empty / NA             -> ''
    """
    score = _to_float(bayesdel_score)
    if score is None:
        return ""
    if score >= 0.5:
        return "pathogenic (strong)"
    if score >= 0.27:
        return "pathogenic (moderate)"
    if score >= 0.13:
        return "pathogenic (supporting)"
    if score > -0.18:
        return "uncertain"
    if score > -0.36:
        return "benign (supporting)"
    return "benign (moderate)"