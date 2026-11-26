"""Regression tests for genotype-aware dashboard rendering."""
import importlib.util
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("hbv_dashboard", ROOT / "report" / "make_dashboard.py")
dashboard = importlib.util.module_from_spec(spec)
spec.loader.exec_module(dashboard)


class DashboardTests(unittest.TestCase):
    def setUp(self):
        self.analysis = {"alignment": {"version": "v7.525"}, "created_at": "2026-11-26T17:44:28Z",
                         "counts": {"input_sequences": 100, "analyzed_sequences": 80,
                                    "mutation_rows": 120, "skipped_sequences": 20,
                                    "skipped_by_reason": {}, "eligible_sequences": 90}}
        self.stats = {"denominator": 80, "denominator_basis": "metadata sequences",
                      "n_distinct_mutations": 1, "n_uncertain_calls_excluded": 2,
                      "genotype_comparison": True}
        self.types = [{"type": "substitution", "n_mutations": "120"}]
        self.top = [{"mutation": "530:T>C", "type": "substitution",
                     "n_sequences": "40", "frequency": "0.5"}]
        self.cleaning = {"counts": {"excluded_non_hbv_records": 0,
                                    "retained_records": 100,
                                    "extra_records_in_identical_sequence_groups": 0,
                                    "identical_sequence_groups": 0},
                         "retained_completeness_counts": {"PARTIAL": 90}}
        self.manifest = {"records": 120}

    def test_genotype_results_are_rendered(self):
        rows = [{"mutation": "530:T>C", "genotype": "A", "n_sequences": "20",
                 "genotype_size": "30", "frequency": "0.6667"}]
        html = dashboard.render(self.analysis, self.stats, self.types, self.top,
                                self.cleaning, self.manifest, rows, "aGVsbG8=")
        self.assertIn("Genotype-stratified mutation frequencies", html)
        self.assertIn("Genotype heatmap", html)
        self.assertIn("530:T&gt;C", html)
        self.assertIn("66.7%", html)
        self.assertIn("30", html)

    def test_missing_genotype_results_are_reported_without_stale_visuals(self):
        self.stats["genotype_comparison"] = False
        html = dashboard.render(self.analysis, self.stats, self.types, self.top,
                                self.cleaning, self.manifest, [], None)
        self.assertIn("Not available for this run", html)
        self.assertIn("Taxonomy alone is not used to infer genotype", html)
        self.assertNotIn("data:image/png;base64,aGVsbG8=", html)


if __name__ == "__main__":
    unittest.main()
