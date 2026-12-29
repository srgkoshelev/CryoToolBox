"""Text patterns for pipe and tube sizes and element creation."""

import unittest

import CryoToolBox as ctb
from tests.common import Q_, setUpModule, u


class TestTubePattern(unittest.TestCase):
    @staticmethod
    def _matches(text: str) -> bool:
        """
        Return ``True`` if *text* matches ``TUBE_PATTERN`` exactly.
        Stripping whitespace makes the tests a little more forgiving.
        """
        return bool(ctb.piping.TUBE_PATTERN.fullmatch(text.strip()))

    # ---- Positive cases -------------------------------------------------
    def test_inches_with_quotes(self):
        self.assertTrue(self._matches('0.5"x0.25"'))
        self.assertTrue(self._matches('0.5" x 0.25"'))  # spaces around x

    def test_inches_spelled_out(self):
        self.assertTrue(self._matches("0.5 in x 0.35 in"))
        self.assertTrue(self._matches("0.5 inch x 0.35 inch"))

    def test_millimeters(self):
        self.assertTrue(self._matches("10mmx20mm"))
        self.assertTrue(self._matches("10 mm x 20 mm"))

    def test_centimeters(self):
        self.assertTrue(self._matches("5cm x 7cm"))
        self.assertTrue(self._matches("5 cm x 7 cm"))

    def test_micrometers(self):
        # both µm (Unicode mu) and plain "um"
        self.assertTrue(self._matches("100 um x 200 um"))

    def test_mixed_units(self):
        self.assertTrue(self._matches("0.5in x 12mm"))
        self.assertTrue(self._matches('2 cm x 0.75"'))

    # ---- Negative cases ------------------------------------------------
    def test_missing_second_dimension(self):
        self.assertFalse(self._matches('0.5"x'))  # incomplete second part
        self.assertFalse(self._matches("0.5in x"))  # incomplete second part
        self.assertFalse(self._matches('0.5"x0.25'))  # missing quote on second side

    def test_wrong_separator(self):
        self.assertFalse(self._matches("0.5in * 0.35in"))  # asterisk instead of x

    def test_extra_characters(self):
        self.assertFalse(self._matches('size: 0.5"x0.25"'))  # leading text
        self.assertFalse(self._matches('0.5"x0.25" end'))  # trailing text

    def test_invalid_units(self):
        self.assertFalse(self._matches("5ft x 7ft"))  # unsupported unit
        self.assertFalse(self._matches("10px x 20px"))  # unsupported unit


class TestNpsPattern(unittest.TestCase):
    """Unit tests for the NPS_PATTERN regular expression."""

    @staticmethod
    def _matches(text: str) -> bool:
        """Return True if text fully matches NPS_PATTERN."""
        return bool(ctb.piping.NPS_PATTERN.fullmatch(text.strip()))

    def test_basic_integer_forms(self):
        """Test basic integer NPS values with various spacing."""
        cases = [
            "nps 1 in sch10",
            "nps 1 in sch 10",
            "nps 1 inch sch 10",
            "nps 1in sch10",
            "nps 1in sch 10",
            "nps 1 sch10",
            "nps 1 sch 10",
            "1 in nps sch10",
            "1 in nps sch 10",
            "1in nps sch10",
            "1in nps sch 10",
            "1 nps sch10",
            "1 nps sch 10",
            "1 in sch 10",
        ]
        for s in cases:
            with self.subTest(string=s):
                self.assertTrue(self._matches(s))

    def test_decimal_forms(self):
        """Test decimal NPS values with various spacing."""
        cases = [
            "nps 0.5 in sch10",
            "nps 1.5 in sch10",
            "nps 1.5 in sch 10",
            "nps 1.5in sch10",
            "nps 1.5in sch 10",
            "nps 1.5 sch10",
            "nps 1.5 sch 10",
            "1.5 in nps sch10",
            "1.5 in nps sch 10",
            "1.5in nps sch10",
            "1.5in nps sch 10",
            "1.5 nps sch10",
            "1.5 nps sch 10",
        ]
        for s in cases:
            with self.subTest(string=s):
                self.assertTrue(self._matches(s))

    def test_rejects_zero_values(self):
        """Test that zero values are properly rejected."""
        cases = [
            "nps 0 in sch10",
            "nps 0 in sch 10",
            "nps 0in sch10",
            "nps 0in sch 10",
            "nps 0 sch10",
            "nps 0 sch 10",
            "0 in nps sch10",
            "0 in nps sch 10",
            "0in nps sch10",
            "0in nps sch 10",
            "0 nps sch10",
            "0 nps sch 10",
            "nps 0.0 sch 10",
            "nps 00.00 sch 10",
        ]
        for s in cases:
            with self.subTest(string=s):
                self.assertFalse(self._matches(s))

    def test_rejects_malformed_input(self):
        """Test that malformed or incomplete input is rejected."""
        cases = [
            "1 nps",  # Missing 'sch'
            "nps sch10",  # Missing size number
            "nps only",  # No valid numbers
            "random text",  # No match
            "sch NPS 1",  # Wrong order
            "1 in only",  # Missing 'nps' and 'sch'
            "",  # Empty string
            "sch 10",  # Missing NPS size
        ]
        for s in cases:
            with self.subTest(string=s):
                self.assertFalse(self._matches(s))


class TestLineContext(unittest.TestCase):
    def test_nps_parsing_basic(self):
        ctx = ctb.piping.LineContext.from_string("NPS 1 SCH10", length_unit="m")
        self.assertEqual(ctx.system, "NPS")
        self.assertAlmostEqual(ctx.D_nom, 1.0)
        self.assertEqual(ctx.SCH, 10)
        self.assertEqual(ctx.length_unit, u.m)

    def test_nps_parsing_fractional(self):
        ctx = ctb.piping.LineContext.from_string('NPS 1/2" SCH10', length_unit="m")
        self.assertEqual(ctx.system, "NPS")
        self.assertAlmostEqual(ctx.D_nom, 0.5)
        self.assertEqual(ctx.SCH, 10)
        self.assertEqual(ctx.length_unit, u.m)

    def test_nps_parsing_with_spaces_and_case(self):
        ctx = ctb.piping.LineContext.from_string("  nps 2.5 sch 40  ", length_unit="m")
        self.assertEqual(ctx.system, "NPS")
        self.assertAlmostEqual(ctx.D_nom, 2.5)
        self.assertEqual(ctx.SCH, 40)

    def test_tube_parsing_basic(self):
        ctx = ctb.piping.LineContext.from_string('0.5"x0.035"', length_unit="m")
        self.assertEqual(ctx.system, "tube")
        self.assertAlmostEqual(ctx.OD, 0.5 * u.inch)
        self.assertAlmostEqual(ctx.wall, 0.035 * u.inch)
        self.assertEqual(ctx.length_unit, u.m)

    def test_tube_parsing_with_spaces(self):
        ctx = ctb.piping.LineContext.from_string('  1.25" x 0.065"  ', length_unit="m")
        self.assertEqual(ctx.system, "tube")
        self.assertAlmostEqual(ctx.OD, 1.25 * u.inch)
        self.assertAlmostEqual(ctx.wall, 0.065 * u.inch)

    def test_custom_length_unit(self):
        ctx = ctb.piping.LineContext.from_string("NPS 1 SCH40", length_unit="ft")
        self.assertEqual(ctx.length_unit, u.ft)

    def test_invalid_context_raises(self):
        with self.assertRaises(ValueError):
            ctb.piping.LineContext.from_string(
                "DN25", length_unit="m"
            )  # not matching either pattern

    def test_invalid_tube_format_raises(self):
        with self.assertRaises(ValueError):
            ctb.piping.LineContext.from_string(
                "0.5x0.035", length_unit="m"
            )  # missing quote or x format

    def test_invalid_nps_format_raises(self):
        with self.assertRaises(ValueError):
            ctb.piping.LineContext.from_string(
                "NPS1SCH", length_unit="m"
            )  # malformed pattern

    def test_str_nps_complete(self):
        ctx = ctb.piping.LineContext(
            system="NPS", dimensions={"D_nom": 1.0, "SCH": 40}, length_unit=u.m
        )
        s = str(ctx)
        self.assertIn("NPS 1 SCH 40", s)
        self.assertIn("[m]", s)

    def test_str_nps_incomplete(self):
        ctx = ctb.piping.LineContext(
            system="NPS",
            dimensions={"D_nom": 2.0},  # missing SCH
            length_unit=u.ft,
        )
        s = str(ctx)
        self.assertIn("incomplete", s)
        self.assertIn("[ft]", s)

    def test_str_tube_complete(self):
        ctx = ctb.piping.LineContext(
            system="tube",
            dimensions={"OD": Q_("0.5 inch"), "wall": Q_("0.035 inch")},
            length_unit=u.m,
        )
        s = str(ctx)
        self.assertIn("0.5 in", s)
        self.assertIn("0.035 in", s)
        self.assertIn("tube", s)
        self.assertIn("[m]", s)

    def test_str_tube_incomplete(self):
        ctx = ctb.piping.LineContext(
            system="tube",
            dimensions={"OD": Q_("0.5 in")},  # missing wall
            length_unit=u.m,
        )
        s = str(ctx)
        self.assertIn("incomplete", s)
        self.assertIn("[m]", s)

    def test_str_custom_system(self):
        ctx = ctb.piping.LineContext(
            system="custom", dimensions={"D": 0.01}, length_unit=u.cm
        )
        s = str(ctx)
        self.assertIn("custom line", s)
        self.assertIn("D=0.01", s)
        self.assertIn("[cm]", s)

    def test_str_handles_non_pint_length_unit(self):
        ctx = ctb.piping.LineContext(
            system="NPS",
            dimensions={"D_nom": 1.0, "SCH": 10},
            length_unit="m",  # string instead of Pint unit
        )
        s = str(ctx)
        self.assertIn("[m]", s)
        self.assertIn("NPS 1 SCH 10", s)


class TestCreateElement(unittest.TestCase):
    def setUp(self):
        self.ctx_tube = ctb.piping.LineContext.from_string(
            '0.5"x0.035"', length_unit="m"
        )
        self.ctx_pipe = ctb.piping.LineContext.from_string(
            "NPS 1 SCH10", length_unit="m"
        )

    def test_numeric_description_creates_tube_or_pipe(self):
        el1 = ctb.piping.create_element(2.0, self.ctx_tube)
        self.assertIsInstance(el1, ctb.piping.Tube)
        self.assertEqual(el1.OD, 0.5 * u.inch)
        self.assertEqual(el1.wall, 0.035 * u.inch)
        self.assertEqual(el1.L, 2.0 * u.m)

        el2 = ctb.piping.create_element(3.0, self.ctx_pipe)
        self.assertIsInstance(el2, ctb.piping.Pipe)
        self.assertEqual(el2.D, 1.0)
        self.assertEqual(el2.SCH, 10)
        self.assertEqual(el2.L, 3.0 * u.m)

    def test_elbow_creation(self):
        el1 = ctb.piping.create_element("elbow", self.ctx_tube)
        self.assertIsInstance(el1, ctb.piping.Elbow)
        self.assertEqual(el1.OD, 0.5 * u.inch)
        self.assertEqual(el1.wall, 0.035 * u.inch)

        el2 = ctb.piping.create_element("elbow", self.ctx_pipe)
        self.assertIsInstance(el2, ctb.piping.PipeElbow)
        self.assertEqual(el2.D, 1.0)
        self.assertEqual(el2.SCH, 10)

    def test_tee_creation_run_and_branch(self):
        el_run = ctb.piping.create_element("teer", self.ctx_tube)
        self.assertIsInstance(el_run, ctb.piping.Tee)
        self.assertEqual(el_run.direction, "run")

        el_branch = ctb.piping.create_element("teeb", self.ctx_tube)
        self.assertEqual(el_branch.direction, "branch")

        el_run = ctb.piping.create_element("teer", self.ctx_pipe)
        self.assertIsInstance(el_run, ctb.piping.PipeTee)
        self.assertEqual(el_run.direction, "run")

        el_branch = ctb.piping.create_element("teeb", self.ctx_pipe)
        self.assertEqual(el_branch.direction, "branch")

    def test_valve_creation(self):
        el = ctb.piping.create_element("cv=2.5", self.ctx_tube)
        self.assertIsInstance(el, ctb.piping.Valve)
        self.assertEqual(el.Cv, 2.5)
        self.assertEqual(el.D, 0.5 * u.inch)

    def test_invalid_tee_suffix_raises(self):
        with self.assertRaises(ValueError):
            ctb.piping.create_element("teex", self.ctx_tube)

    def test_unrecognized_description_raises(self):
        with self.assertRaises(ValueError):
            ctb.piping.create_element("foobar", self.ctx_tube)
