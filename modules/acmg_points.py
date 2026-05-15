"""ACMG/AMP evidence scoring — ACGS 2024 UK implementation.

Computes the Bayesian point total from a list of ACMG evidence codes,
following the ACGS Best Practice Guidelines for Variant Classification
in Rare Disease 2024 v1.2 (Durkie et al.), ratified 20 February 2024.
This version supersedes the ACGS 2020 guidelines and the 2023 draft.
Based on Tavtigian et al. 2018/2020.

This module produces the **point total only**. The variant's final
classification on the report comes from the analyst-written
``uv_classification`` field on the UV form, not from this code. The
point total is used as a numerical cross-check alongside the analyst's
verdict.

Evidence-code convention
------------------------
Evidence codes follow the BGL convention of ``CODE_STRENGTH``, e.g.:

- ``PS4_MOD``  — Strong code PS4 applied at Moderate strength.
- ``PM2_MOD``  — Moderate code PM2 applied at Moderate strength (default).
- ``PVS1_STR`` — Very Strong code PVS1 applied at Strong strength.
- ``PP3_SUP``  — Supporting code PP3 applied at Supporting strength.

Bayesian points system (ACGS 2024, section 5)
---------------------------------------------
Pathogenic evidence:
    Very Strong = +8, Strong = +4, Moderate = +2, Supporting = +1
Benign evidence:
    Strong = -4, Moderate = -2, Supporting = -1
Stand-alone benign (BA1):
    Contributes 0 points (its standalone-Benign effect is a
    classification rule, not a points rule, and is not modelled here).

Public functions
----------------
parse_codes
    Parse codes and return ``(point_total, parsed_list, has_ba1,
    code_count)``.

compute_points
    Return the integer Bayesian point total for a list (or
    semicolon-separated string) of ACMG codes.
"""

import re
import logging


# Strength suffix aliases → canonical strength.
STRENGTH_ALIASES = {
    "VSTR": "VS", "VS": "VS",
    "STR": "S",   "S":  "S",
    "MOD": "M",   "M":  "M",
    "SUP": "P",   "P":  "P",   # 'P' here means supporting strength.
    "STA": "STA",                # BA1 stand-alone only.
}

# Default strength for each base code (used if the suffix is absent or
# unrecognised). PP5 and BP6 are retained here for backwards
# compatibility with older UV forms that may still reference them, even
# though ACGS 2024 removed them.
DEFAULT_STRENGTHS = {
    # Pathogenic codes
    "PVS1": "VS",
    "PS1": "S", "PS2": "S", "PS3": "S", "PS4": "S",
    "PM1": "M", "PM2": "M", "PM3": "M", "PM4": "M", "PM5": "M", "PM6": "M",
    "PP1": "P", "PP2": "P", "PP3": "P", "PP4": "P", "PP5": "P",
    # Benign codes
    "BA1": "STA",
    "BS1": "S", "BS2": "S", "BS3": "S", "BS4": "S",
    "BP1": "P", "BP2": "P", "BP3": "P", "BP4": "P", "BP5": "P", "BP6": "P", "BP7": "P",
}

# Points table — ACGS 2024 section 5 / Tavtigian 2020.
POINTS_PATHOGENIC = {"VS": 8, "S": 4, "M": 2, "P": 1}
POINTS_BENIGN = {"S": -4, "M": -2, "P": -1}

CODE_RE = re.compile(r"^\s*([A-Z]+\d+)(?:_([A-Z]+))?\s*$")


def parse_codes(codes):
    """Parse a list (or semicolon-separated string) of ACMG codes.

    Each code is matched against ``CODE_RE`` to extract the base code
    (e.g. ``PS4``) and an optional strength suffix (e.g. ``_MOD``).
    The strength is resolved via :data:`STRENGTH_ALIASES`, falling back
    to :data:`DEFAULT_STRENGTHS` when no suffix is given. Points are
    looked up in :data:`POINTS_PATHOGENIC` or :data:`POINTS_BENIGN`
    according to whether the code starts with ``P`` or ``B``. BA1
    contributes 0 points.

    Unparseable codes and codes with unknown base names are skipped
    (with a DEBUG-level log entry) rather than raising.

    Args:
        codes: Either a list of code strings, a semicolon-separated
            string, or ``None``.

    Returns:
        tuple: ``(point_total, parsed_list, has_ba1, code_count)`` where

        - ``point_total`` (int): Sum of Bayesian points across parsed
          codes (BA1 contributes 0).
        - ``parsed_list`` (list[tuple]): One ``(base_code, strength,
          points)`` tuple per successfully parsed code.
        - ``has_ba1`` (bool): True if any BA1 code was seen.
        - ``code_count`` (int): Number of successfully parsed codes,
          including BA1.
    """
    if isinstance(codes, str):
        code_list = [c.strip() for c in codes.split(";") if c.strip()]
    elif codes is None:
        code_list = []
    else:
        code_list = list(codes)

    total = 0
    parsed = []
    has_ba1 = False

    for raw in code_list:
        m = CODE_RE.match(str(raw))
        if not m:
            logging.debug(f"Could not parse ACMG code '{raw}' — skipping")
            continue
        base, suffix = m.group(1), m.group(2)

        # Resolve strength from suffix or default.
        if suffix and suffix.upper() in STRENGTH_ALIASES:
            strength = STRENGTH_ALIASES[suffix.upper()]
        else:
            strength = DEFAULT_STRENGTHS.get(base)
            if strength is None:
                logging.debug(f"Unknown ACMG code base '{base}' — skipping")
                continue

        # BA1 contributes 0 points: its standalone-Benign effect is a
        # classification rule, handled by the analyst on the UV form.
        if base == "BA1":
            has_ba1 = True
            parsed.append((base, "STA", 0))
            continue

        if base.startswith("P"):
            points = POINTS_PATHOGENIC.get(strength, 0)
        elif base.startswith("B"):
            points = POINTS_BENIGN.get(strength, 0)
        else:
            logging.debug(f"Code '{base}' doesn't start with P or B — skipping")
            continue

        total += points
        parsed.append((base, strength, points))

    return total, parsed, has_ba1, len(parsed)


def compute_points(codes):
    """Return the ACGS 2024 Bayesian point total for a set of ACMG codes.

    Each code contributes points by strength, according to the
    pathogenic and benign points tables in ACGS 2024 section 5. BA1
    contributes 0 points (its standalone-Benign effect is a
    classification rule applied by the analyst, not a points rule).

    Args:
        codes: Either a list of code strings, a semicolon-separated
            string, or ``None``. Passed through :func:`parse_codes`.

    Returns:
        int: The Bayesian point total. Returns 0 if no parseable codes
        are provided.
    """
    points, _parsed, _has_ba1, _code_count = parse_codes(codes)
    return points