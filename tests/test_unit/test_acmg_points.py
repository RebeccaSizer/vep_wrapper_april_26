"""Unit tests for modules.acmg_points.

Covers compute_points and parse_codes end-to-end, including the
strength-suffix matrix, BA1 special handling, and skip-on-bad-input
behaviour.
"""

import pytest

from modules.acmg_points import compute_points, parse_codes


# =============================================================================
# compute_points — empty / falsy inputs
# =============================================================================

class TestComputePointsEmptyInputs:
    """All forms of 'no codes' should yield 0 points."""

    def test_none_input(self):
        assert compute_points(None) == 0

    def test_empty_string(self):
        assert compute_points("") == 0

    def test_empty_list(self):
        assert compute_points([]) == 0

    def test_whitespace_only_string(self):
        assert compute_points("   ") == 0

    def test_semicolon_only_string(self):
        assert compute_points(";;;") == 0


# =============================================================================
# compute_points — single codes at every pathogenic strength
# =============================================================================

class TestPathogenicStrengths:
    """ACGS 2024 table: VS=+8, S=+4, M=+2, P=+1."""

    @pytest.mark.parametrize("code,expected", [
        ("PVS1_VSTR", 8),
        ("PVS1", 8),         # PVS1's default strength is VS
        ("PS4_STR", 4),
        ("PS4", 4),          # PS4's default strength is S
        ("PM2_MOD", 2),
        ("PM2", 2),          # PM2's default is M
        ("PP3_SUP", 1),
        ("PP3", 1),          # PP3's default is P
    ])
    def test_default_strength_resolution(self, code, expected):
        assert compute_points(code) == expected

    @pytest.mark.parametrize("code,expected", [
        # Code applied at lower strength than its default
        ("PVS1_STR", 4),     # very-strong code applied as Strong
        ("PVS1_MOD", 2),
        ("PVS1_SUP", 1),
        ("PS4_MOD", 2),
        ("PS4_SUP", 1),
        ("PM2_SUP", 1),
        # Code applied at higher strength than its default
        ("PP3_MOD", 2),
        ("PP3_STR", 4),
        ("PM2_STR", 4),
    ])
    def test_explicit_strength_override(self, code, expected):
        """The CODE_STRENGTH suffix overrides the base code's default strength."""
        assert compute_points(code) == expected


# =============================================================================
# compute_points — single codes at every benign strength
# =============================================================================

class TestBenignStrengths:
    """ACGS 2024 table: S=-4, M=-2, P=-1."""

    @pytest.mark.parametrize("code,expected", [
        ("BS1_STR", -4),
        ("BS1", -4),         # BS1's default is S
        ("BS2", -4),
        ("BS3", -4),
        ("BP4_SUP", -1),
        ("BP4", -1),         # BP4's default is P
        ("BP7", -1),
    ])
    def test_default_strength_resolution(self, code, expected):
        assert compute_points(code) == expected

    @pytest.mark.parametrize("code,expected", [
        ("BS1_MOD", -2),
        ("BS1_SUP", -1),
        ("BP4_MOD", -2),
        ("BP4_STR", -4),
    ])
    def test_explicit_strength_override(self, code, expected):
        assert compute_points(code) == expected


# =============================================================================
# compute_points — BA1 stand-alone behaviour
# =============================================================================

class TestBA1:
    """BA1 contributes 0 points; its standalone-Benign effect is a
    classification rule applied by the analyst, not by this module."""

    def test_ba1_alone_contributes_zero(self):
        assert compute_points("BA1") == 0

    def test_ba1_does_not_affect_other_codes(self):
        # PP3_SUP = +1, BA1 = 0, total = +1
        assert compute_points("BA1; PP3_SUP") == 1

    def test_ba1_with_benign_codes(self):
        # BA1 = 0, BS1 = -4, total = -4
        assert compute_points("BA1; BS1") == -4


# =============================================================================
# compute_points — multi-code combinations
# =============================================================================

class TestMultiCode:

    def test_classic_pathogenic_combo(self):
        """PVS1 (+8) + PM2 (+2) + PP3 (+1) = +11 → Pathogenic territory."""
        assert compute_points("PVS1_VSTR; PM2_MOD; PP3_SUP") == 11

    def test_classic_likely_pathogenic_combo(self):
        """PS4 (+4) + PM2 (+2) + PP3 (+1) = +7 → Likely Pathogenic territory."""
        assert compute_points("PS4_STR; PM2_MOD; PP3_SUP") == 7

    def test_classic_benign_combo(self):
        """BS1 (-4) + BS2 (-4) = -8 → Benign territory."""
        assert compute_points("BS1; BS2") == -8

    def test_conflicting_evidence(self):
        """Pathogenic and benign codes cancel out."""
        # PM2 (+2) + BS1 (-4) = -2
        assert compute_points("PM2_MOD; BS1_STR") == -2

    def test_list_form_equivalent_to_string(self):
        """Both input forms produce the same result."""
        list_form = compute_points(["PVS1_VSTR", "PM2_MOD", "PP3_SUP"])
        string_form = compute_points("PVS1_VSTR; PM2_MOD; PP3_SUP")
        assert list_form == string_form == 11


# =============================================================================
# compute_points — robust handling of bad input
# =============================================================================

class TestRobustness:
    """Unparseable / unknown codes are silently skipped — they should not
    raise. This matters because UV forms occasionally contain stray text."""

    def test_unparseable_garbage_skipped(self):
        assert compute_points("NONSENSE") == 0

    def test_garbage_does_not_block_real_codes(self):
        """Real codes still contribute even when garbage is mixed in."""
        assert compute_points("NONSENSE; PP3_SUP; ALSO_BAD") == 1

    def test_unknown_base_code_skipped(self):
        """PX99 has the right format but isn't a known ACMG code."""
        assert compute_points("PX99") == 0

    def test_code_not_starting_with_p_or_b_skipped(self):
        """Codes have to start with P (path) or B (benign)."""
        # Z123 matches CODE_RE format but doesn't start with P or B
        assert compute_points("Z123_MOD") == 0

    def test_whitespace_around_codes_stripped(self):
        assert compute_points("  PVS1_VSTR  ;  PM2_MOD  ") == 10

    def test_empty_components_ignored(self):
        """Trailing/leading/double semicolons don't break things."""
        assert compute_points("; PP3_SUP ;; PM2_MOD ;") == 3

    def test_unknown_suffix_falls_back_to_default(self):
        """If the suffix isn't a recognised strength alias, fall back to
        the base code's default strength rather than failing."""
        # PP3_NONSENSE → suffix unrecognised → use PP3's default (P = +1)
        # NOTE: this tests the documented fallback; current code behaviour.
        assert compute_points("PP3_NONSENSE") == 1


# =============================================================================
# parse_codes — return-tuple shape
# =============================================================================

class TestParseCodes:
    """parse_codes returns (total, parsed_list, has_ba1, code_count).
    compute_points only uses total; parse_codes' other return values
    matter to nothing internally now but are part of the public API."""

    def test_returns_four_tuple(self):
        result = parse_codes("PVS1_VSTR")
        assert len(result) == 4
        total, parsed, has_ba1, count = result
        assert total == 8
        assert isinstance(parsed, list)
        assert isinstance(has_ba1, bool)
        assert isinstance(count, int)

    def test_has_ba1_flag_set(self):
        _, _, has_ba1, _ = parse_codes("BA1")
        assert has_ba1 is True

    def test_has_ba1_flag_unset_for_other_codes(self):
        _, _, has_ba1, _ = parse_codes("BS1; BP4_SUP")
        assert has_ba1 is False

    def test_has_ba1_flag_set_alongside_other_codes(self):
        _, _, has_ba1, _ = parse_codes("PP3_SUP; BA1; PM2_MOD")
        assert has_ba1 is True

    def test_code_count_includes_ba1(self):
        _, _, _, count = parse_codes("PP3_SUP; BA1; PM2_MOD")
        assert count == 3

    def test_code_count_excludes_unparseable(self):
        _, _, _, count = parse_codes("PP3_SUP; GARBAGE; PM2_MOD")
        assert count == 2

    def test_parsed_list_entries_are_tuples(self):
        _, parsed, _, _ = parse_codes("PVS1_VSTR")
        assert len(parsed) == 1
        base, strength, points = parsed[0]
        assert base == "PVS1"
        assert strength == "VS"
        assert points == 8

    def test_parsed_list_for_ba1(self):
        """BA1 appears in parsed list with strength STA and 0 points."""
        _, parsed, _, _ = parse_codes("BA1")
        assert parsed == [("BA1", "STA", 0)]