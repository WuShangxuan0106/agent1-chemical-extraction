import csv
import math
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from agent1 import (  # noqa: E402
    COVERAGE_FIELDS,
    MOLECULE_FIELDNAMES,
    RELEVANCE_FIELDNAMES,
    Candidate,
    G0_MICROSIEMENS,
    convert_to_g0,
    find_candidates,
    guess_molecule_label,
    judge_relevance,
    looks_like_molecule_label,
    sanitize_for_excel,
    summarize_molecules,
    write_coverage,
    write_molecules,
    write_relevance,
    write_xlsx,
)


class ConversionTests(unittest.TestCase):
    def test_convert_common_units(self):
        self.assertAlmostEqual(convert_to_g0(1.0, "G0"), 1.0)
        self.assertAlmostEqual(convert_to_g0(G0_MICROSIEMENS, "µS"), 1.0)
        self.assertAlmostEqual(convert_to_g0(0.1, "nS"), (0.1 / 1000.0) / G0_MICROSIEMENS)
        self.assertAlmostEqual(convert_to_g0(20.0, "pS"), (20.0 / 1e6) / G0_MICROSIEMENS)
        self.assertAlmostEqual(convert_to_g0(1.0, "mS"), 1000.0 / G0_MICROSIEMENS)


class CandidateTests(unittest.TestCase):
    METADATA = {
        "paper_id": "demo",
        "file_name": "demo.pdf",
        "doi": "",
        "title": "Demo",
        "journal": "Angew. Chem. Int. Ed.",
        "year": "2024",
    }

    def test_extract_common_conductance_forms(self):
        pages = [
            "ABSTRACT\n"
            "The conductance of compound 1 is 1.5 x 10^-4 G0 in a single-molecule junction. "
            "For compound 2, log(G/G0) = -4.2. The conductance peak at 2.3 nS was measured "
            "in an STM-BJ experiment with gold electrodes."
        ]
        candidates = find_candidates(pages, self.METADATA)
        values = [float(item.conductance_G0) for item in candidates if item.conductance_G0]
        self.assertTrue(any(math.isclose(v, 0.00015, rel_tol=1e-6) for v in values))
        self.assertTrue(any(math.isclose(v, 10 ** -4.2, rel_tol=1e-5) for v in values))
        self.assertTrue(any(item.reported_unit in {"nS", "µS", "μS", "uS", "mS", "S"} for item in candidates))

    def test_unicode_minus_and_dash_exponents(self):
        pages = [
            "The molecule shows a conductance of 10\u22124.2 G0 under bias. "
            "A second junction gives 2 \u00d7 10\u20134 G0 and a third 3 \u00d7 10\u20135 G0."
        ]
        candidates = find_candidates(pages, self.METADATA)
        values = [float(item.conductance_G0) for item in candidates if item.conductance_G0]
        self.assertTrue(any(math.isclose(v, 10 ** -4.2, rel_tol=1e-5) for v in values))
        self.assertTrue(any(math.isclose(v, 2 * 10 ** -4, rel_tol=1e-6) for v in values))
        self.assertTrue(any(math.isclose(v, 3 * 10 ** -5, rel_tol=1e-5) for v in values))

    def test_error_bar_is_not_extracted_as_separate_value(self):
        pages = [
            "The single-molecule conductance is 10\u22124.02\u00b10.11 G0 for compound 7."
        ]
        candidates = find_candidates(pages, self.METADATA)
        values = [float(item.conductance_G0) for item in candidates if item.conductance_G0]
        self.assertTrue(any(math.isclose(v, 10 ** -4.02, rel_tol=1e-5) for v in values))
        self.assertFalse(any(math.isclose(v, 0.11, rel_tol=1e-9) for v in values))

    def test_unicode_signed_log_value(self):
        pages = [
            "For compound 3, log(G/G0) = \u22124.6 while compound 4 gives log10(G/G0) \u2248 +3.1."
        ]
        candidates = find_candidates(pages, self.METADATA)
        values = [float(item.conductance_G0) for item in candidates if item.conductance_G0]
        self.assertTrue(any(math.isclose(v, 10 ** -4.6, rel_tol=1e-5) for v in values))
        self.assertTrue(any(math.isclose(v, 10 ** 3.1, rel_tol=1e-5) for v in values))

    def test_value_above_one_g0_is_flagged_for_review(self):
        pages = [
            "The apparent value 438 S in compound 12 is a unit error, "
            "while the real conductance of compound 12 is 10\u22123 G0."
        ]
        candidates = find_candidates(pages, self.METADATA)
        for item in candidates:
            if item.conductance_G0 and float(item.conductance_G0) > 1.0:
                self.assertEqual(item.needs_review, 1)


    def test_superscript_minus_exponent(self):
        # Some PDFs emit U+207B (superscript minus) inside exponents such as 10⁻⁴.
        pages = [
            "The single-molecule plateau sits at ~10\u207b4.02 G0 and shifts to ~10\u207b5.8 G0."
        ]
        candidates = find_candidates(pages, self.METADATA)
        values = [float(item.conductance_G0) for item in candidates if item.conductance_G0]
        self.assertTrue(any(math.isclose(v, 10 ** -4.02, rel_tol=1e-5) for v in values))
        self.assertTrue(any(math.isclose(v, 10 ** -5.8, rel_tol=1e-5) for v in values))
        # The exponent must never leak out as a standalone positive value (4.02, 5.8).
        self.assertFalse(any(math.isclose(v, 4.02, rel_tol=1e-9) for v in values))
        self.assertFalse(any(math.isclose(v, 5.8, rel_tol=1e-9) for v in values))

    def test_spaced_exponent_recovers_lost_minus(self):
        # Wiley PDFs drop the exponent's minus from the text layer, leaving a gap
        # such as "8.17×10 4 G0" for what is really 8.17×10⁻⁴ G0.
        pages = [
            "The simplest staffane 1 (8.17\u00d710 4 G0, Figure 1d) is five-times lower "
            "than the trendline would predict (4.42\u00d710 3 G0, Figure 1f)."
        ]
        candidates = find_candidates(pages, self.METADATA)
        values = [float(item.conductance_G0) for item in candidates if item.conductance_G0]
        self.assertTrue(any(math.isclose(v, 8.17e-4, rel_tol=1e-6) for v in values))
        self.assertTrue(any(math.isclose(v, 4.42e-3, rel_tol=1e-6) for v in values))
        # No impossible >1 G0 value should survive.
        self.assertFalse(any(v > 1.0 for v in values))

    def test_picosiemens_unit(self):
        pages = [
            "Molecular junctions displayed two configurations with conductance "
            "values of 4.9 nS and 20 pS, respectively."
        ]
        candidates = find_candidates(pages, self.METADATA)
        values = [float(item.conductance_G0) for item in candidates if item.conductance_G0]
        self.assertTrue(
            any(math.isclose(v, (20 / 1e6) / G0_MICROSIEMENS, rel_tol=1e-5) for v in values)
        )

    def test_conductance_quantum_constant_is_not_a_candidate(self):
        pages = ["G0 is the quantum conductance, which equals 77.5 \u00b5S."]
        candidates = find_candidates(pages, self.METADATA)
        self.assertEqual(candidates, [])

    def test_figure_axis_log_label_is_not_a_candidate(self):
        pages = [
            "Figure 3. Experimental 1D logarithmic conductance histogram "
            "(counts vs log(G/G0) = 7.0)."
        ]
        candidates = find_candidates(pages, self.METADATA)
        self.assertEqual(candidates, [])


class ExcelSanitizeTests(unittest.TestCase):
    def test_strips_control_characters(self):
        self.assertEqual(sanitize_for_excel("a\x00b\x0cc"), "a b c")
        self.assertEqual(sanitize_for_excel("normal text"), "normal text")
        self.assertEqual(sanitize_for_excel(None), None)
        self.assertAlmostEqual(sanitize_for_excel(1.5), 1.5)


class MoleculeLabelTests(unittest.TestCase):
    def test_requires_digit_in_label(self):
        self.assertEqual(guess_molecule_label("thiophene derivatives with sulfur"), "")
        self.assertEqual(guess_molecule_label("Angewandte ARTICLE junctions are enhanced"), "")

    def test_keeps_numbered_labels(self):
        self.assertEqual(guess_molecule_label("the conductance of compound 12 is low"), "12")
        self.assertEqual(guess_molecule_label("compound 1a shows a peak"), "1a")
        self.assertEqual(guess_molecule_label("AC1 junction conductance"), "AC1")

    def test_label_filter_accepts_chemical_names(self):
        for value in ("BIPY", "TPD", "1a", "C60", "S-T1", "3", "bipyridine-Au"):
            self.assertTrue(looks_like_molecule_label(value), value)
        for value in ("During", "Finally", "article", "123", "", "a"):
            self.assertFalse(looks_like_molecule_label(value), value)


class RelevanceTests(unittest.TestCase):
    METADATA = {"paper_id": "p", "file_name": "p.pdf", "title": "T", "journal": "JACS", "year": "2021"}

    def test_single_molecule_paper_is_related(self):
        pages = [
            "Here we study a single-molecule junction using the break-junction technique. "
            "The conductance histogram peaks near 1 G0 for molecule 1."
        ]
        result = judge_relevance(pages, self.METADATA)
        self.assertEqual(result.relevance, "related")
        self.assertGreaterEqual(result.relevance_score, 5.0)
        self.assertIn("single-molecule junction", result.matched_signals)
        self.assertEqual(result.evidence_page, 1)

    def test_ionic_and_thermal_paper_is_unrelated(self):
        pages = [
            "The ionic conductivity of the solid electrolyte is high, while the "
            "thermal conductivity of the film stays low."
        ]
        result = judge_relevance(pages, self.METADATA)
        self.assertEqual(result.relevance, "unrelated")
        self.assertTrue(result.negative_signals)

    def test_weak_signal_stays_unrelated(self):
        result = judge_relevance(["We mention quantum interference once."], self.METADATA)
        self.assertEqual(result.relevance, "unrelated")


class MoleculeSummaryTests(unittest.TestCase):
    def _candidate(self, label, value, confidence, page, needs_review=1):
        return Candidate(
            paper_id="p",
            file_name="p.pdf",
            title="T",
            molecule_label=label,
            conductance_G0=value,
            confidence=confidence,
            page=page,
            needs_review=needs_review,
        )

    def test_aggregates_and_flags_conflicting_values(self):
        rows = summarize_molecules(
            [
                self._candidate("1", "0.0001", 0.5, 3),
                self._candidate("1", "0.0002", 0.8, 5),
                self._candidate("2", "0.0005", 0.9, 7, needs_review=0),
            ]
        )
        self.assertEqual(len(rows), 2)
        first = rows[0]
        self.assertEqual(first.molecule_label, "1")
        self.assertEqual(first.n_measurements, 2)
        self.assertEqual(first.n_distinct_values, 2)
        self.assertEqual(first.conductance_G0, "0.0002")
        self.assertEqual(first.needs_review, 1)
        self.assertIn("2 个不同数值", first.review_notes)
        second = rows[1]
        self.assertEqual(second.molecule_label, "2")
        self.assertEqual(second.needs_review, 0)

    def test_assigns_stable_row_ids(self):
        rows = summarize_molecules(
            [
                self._candidate("", "0.0001", 0.4, 3),
                self._candidate("1", "0.0002", 0.8, 5),
            ]
        )
        self.assertEqual([row.row_id for row in rows], ["p#0", "p#1"])
        # 未标注的行也会拿到 row_id，便于后续手动命名。
        self.assertEqual(rows[0].molecule_label, "")
        self.assertNotEqual(rows[0].row_id, rows[1].row_id)

    def test_skips_rows_without_conductance(self):
        rows = summarize_molecules([self._candidate("1", "", 0.2, 1)])
        self.assertEqual(rows, [])

    def test_write_roundtrip(self):
        rows = summarize_molecules([self._candidate("1", "0.0001", 0.5, 3)])
        with tempfile.TemporaryDirectory() as tmp:
            mol_path = Path(tmp) / "molecules.csv"
            rel_path = Path(tmp) / "relevance.csv"
            write_molecules(rows, mol_path)
            write_relevance([], rel_path)
            with mol_path.open("r", encoding="utf-8-sig", newline="") as handle:
                self.assertEqual(csv.DictReader(handle).fieldnames, MOLECULE_FIELDNAMES)
            with rel_path.open("r", encoding="utf-8-sig", newline="") as handle:
                self.assertEqual(csv.DictReader(handle).fieldnames, RELEVANCE_FIELDNAMES)


class CoverageTests(unittest.TestCase):
    def test_write_coverage_roundtrip(self):
        rows = [
            {
                "paper_id": "ok_paper",
                "file_name": "ok.pdf",
                "pages": "12",
                "candidate_rows": "3",
                "status": "ok",
                "notes": "candidate rows extracted from text",
            },
            {
                "paper_id": "scan_paper",
                "file_name": "scan.pdf",
                "pages": "0",
                "candidate_rows": "0",
                "status": "no_text_layer",
                "notes": "OCR required before rule-based extraction",
            },
        ]
        with tempfile.TemporaryDirectory() as tmp:
            out_path = Path(tmp) / "coverage.csv"
            write_coverage(rows, out_path)
            with out_path.open("r", encoding="utf-8-sig", newline="") as handle:
                reader = csv.DictReader(handle)
                self.assertEqual(reader.fieldnames, COVERAGE_FIELDS)
                read_rows = list(reader)
        self.assertEqual(len(read_rows), 2)
        self.assertEqual(read_rows[0]["status"], "ok")
        self.assertEqual(read_rows[1]["status"], "no_text_layer")


class ExcelWorkbookTests(unittest.TestCase):
    def test_multi_sheet_workbook(self):
        try:
            from openpyxl import load_workbook
        except Exception:  # pragma: no cover - openpyxl optional
            self.skipTest("openpyxl not installed")
        candidates = [
            Candidate(
                paper_id="p",
                file_name="p.pdf",
                molecule_label="1",
                conductance_G0="0.0001",
                confidence=0.5,
                page=2,
            )
        ]
        molecules = summarize_molecules(candidates)
        relevance = judge_relevance(["a single-molecule junction at 1 G0"], {"paper_id": "p"})
        coverage = [
            {"paper_id": "p", "file_name": "p.pdf", "pages": "1", "candidate_rows": "1",
             "status": "ok", "notes": "n"}
        ]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "out.xlsx"
            write_xlsx(candidates, path, relevance=[relevance], molecules=molecules, coverage=coverage)
            book = load_workbook(path)
        self.assertEqual(
            book.sheetnames,
            ["分子电导汇总", "提取结果", "论文相关性", "覆盖情况", "字段说明"],
        )


if __name__ == "__main__":
    unittest.main()
