"""Tests for Task 4 (statistics.py) using tiny artificial data."""
import importlib.util
import tempfile
import unittest
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
# Loaded under another name so it never clashes with the stdlib 'statistics'.
spec = importlib.util.spec_from_file_location("task4_statistics", ROOT / "statistics.py")
stats = importlib.util.module_from_spec(spec)
spec.loader.exec_module(stats)

MUTATIONS = pd.DataFrame(
    {
        "sequence_accession": ["S1", "S2", "S3", "S1", "S2"],
        "reference_accession": ["NC_003977.2"] * 5,
        "position": [100, 100, 100, 200, 300],
        "reference_nucleotide": ["A", "A", "A", "C", "G"],
        "sample_nucleotide": ["G", "G", "G", "T", "R"],  # R = ambiguous
        "mutation_type": ["substitution"] * 5,
    }
)


class TestStatistics(unittest.TestCase):
    def test_ambiguous_calls_are_separated(self):
        confirmed, uncertain = stats.split_uncertain(stats.standardize(MUTATIONS))
        self.assertEqual(len(confirmed), 4)
        self.assertEqual(len(uncertain), 1)

    def test_frequency_uses_given_denominator(self):
        confirmed, _ = stats.split_uncertain(stats.standardize(MUTATIONS))
        freq = stats.compute_frequencies(confirmed, denominator=10)
        top = freq.iloc[0]
        self.assertEqual(top["mutation"], "100:A>G")
        self.assertEqual(top["n_sequences"], 3)
        self.assertAlmostEqual(top["frequency"], 0.3)

    def test_missing_column_raises_clear_error(self):
        with self.assertRaises(ValueError):
            stats.standardize(MUTATIONS.drop(columns=["position"]))

    def test_metadata_denominator_excludes_skipped_and_reference(self):
        metadata = pd.DataFrame({"accession": ["S1", "S2", "NC_003977.2"]})
        skipped = pd.DataFrame({"sample_id": ["S2"]})
        denominator, basis = stats.pick_denominator(
            {"S1"}, metadata, skipped, None, exclude={"NC_003977.2"}
        )
        self.assertEqual(denominator, 1)
        self.assertEqual(
            basis, "metadata sequences minus skipped sequences and reference"
        )

    def test_genotype_table_computes_stratified_frequencies(self):
        confirmed, _ = stats.split_uncertain(stats.standardize(MUTATIONS))
        metadata = pd.DataFrame({
            "accession": ["S1", "S2", "S3"],
            "genotype": ["A", "A", "B"],
        })
        geno = stats.genotype_table(confirmed, metadata, skipped=None, top_n=5)
        self.assertIsNotNone(geno)
        self.assertFalse(geno.empty)
        # S1 (A) has 100:A>G; S2 (A) has 100:A>G -> in genotype A (size 2), frequency is 2/2 = 1.0
        row_100_a = geno[(geno["mutation"] == "100:A>G") & (geno["genotype"] == "A")].iloc[0]
        self.assertEqual(row_100_a["n_sequences"], 2)
        self.assertEqual(row_100_a["genotype_size"], 2)
        self.assertAlmostEqual(row_100_a["frequency"], 1.0)
        # S3 (B) has 100:A>G -> in genotype B (size 1), frequency is 1/1 = 1.0
        row_100_b = geno[(geno["mutation"] == "100:A>G") & (geno["genotype"] == "B")].iloc[0]
        self.assertEqual(row_100_b["n_sequences"], 1)
        self.assertEqual(row_100_b["genotype_size"], 1)
        self.assertAlmostEqual(row_100_b["frequency"], 1.0)

    def test_extracts_explicit_genotype_from_organism_and_lineage(self):
        metadata = pd.DataFrame({
            "accession": ["S1", "S2", "S3"],
            "organism_name": ["Hepatitis B virus genotype D", "HBV genotype C", "Hepatitis B virus"],
            "lineage": ["", "", "Viruses; Hepatitis B virus"],
        })
        result = stats._metadata_with_genotypes(metadata)
        self.assertEqual(dict(zip(result.accession, result.genotype)), {"S1": "D", "S2": "C"})

    def test_extracts_subgenotype_as_parent_genotype(self):
        metadata = pd.DataFrame({
            "accession": ["S1", "S2"],
            "isolate": ["H427/NIB SubgenotypeD1", "HBV-A"],
        })
        result = stats._metadata_with_genotypes(metadata)
        self.assertEqual(dict(zip(result.accession, result.genotype)), {"S1": "D", "S2": "A"})

    def test_conflicting_explicit_genotypes_are_excluded(self):
        metadata = pd.DataFrame({
            "accession": ["S1", "S2"],
            "organism_name": ["HBV genotype A", "HBV genotype B"],
            "isolate": ["genotype E", "genotype B"],
        })
        result = stats._metadata_with_genotypes(metadata)
        self.assertEqual(dict(zip(result.accession, result.genotype)), {"S2": "B"})

    def test_does_not_infer_genotype_from_taxonomy_only(self):
        metadata = pd.DataFrame({
            "accession": ["S1"],
            "lineage": ["Viruses; Hepadnaviridae; Hepatitis B virus"],
        })
        self.assertIsNone(stats._metadata_with_genotypes(metadata))

    def test_plain_curated_genotype_column_still_supported(self):
        metadata = pd.DataFrame({"accession": ["S1"], "genotype": ["d"]})
        result = stats._metadata_with_genotypes(metadata)
        self.assertEqual(result.iloc[0]["genotype"], "D")

    def test_streamed_genotype_table_uses_descriptive_metadata_fields(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            mutations = MUTATIONS.copy()
            mutations.to_csv(tmp / "mutations.csv", index=False)
            metadata = pd.DataFrame({
                "accession": ["S1", "S2", "S3"],
                "organism_name": ["HBV genotype A", "HBV genotype A", "HBV genotype B"],
            })
            result = stats.genotype_table_streamed(
                tmp / "mutations.csv", metadata, ["100:A>G"], None, 2
            )
            self.assertIsNotNone(result)
            self.assertEqual(set(result["genotype"]), {"A", "B"})
            row = result[(result.mutation == "100:A>G") & (result.genotype == "A")].iloc[0]
            self.assertEqual(row.genotype_size, 2)
            self.assertAlmostEqual(row.frequency, 1.0)

    def test_genotype_table_returns_none_when_column_missing(self):
        confirmed, _ = stats.split_uncertain(stats.standardize(MUTATIONS))
        metadata = pd.DataFrame({"accession": ["S1", "S2", "S3"]})
        geno = stats.genotype_table(confirmed, metadata, skipped=None, top_n=5)
        self.assertIsNone(geno)

    def test_end_to_end_removes_stale_genotype_outputs_when_labels_are_unavailable(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            MUTATIONS.to_csv(tmp / "mutations.csv", index=False)
            metadata = pd.DataFrame({"accession": ["S1", "S2", "S3"]})
            metadata.to_csv(tmp / "metadata.csv", index=False)
            out = tmp / "out"
            figures = out / "figures"
            figures.mkdir(parents=True)
            (out / "genotype_comparison.csv").write_text("stale")
            (figures / "genotype_heatmap.png").write_bytes(b"stale")
            code = stats.main([
                "--mutations", str(tmp / "mutations.csv"),
                "--metadata", str(tmp / "metadata.csv"),
                "--outdir", str(out), "--total-sequences", "10",
            ])
            self.assertEqual(code, 0)
            summary = __import__("json").loads((out / "statistics_summary.json").read_text())
            self.assertFalse(summary["genotype_comparison"])
            self.assertFalse((out / "genotype_comparison.csv").exists())
            self.assertFalse((figures / "genotype_heatmap.png").exists())

    def test_end_to_end_writes_outputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            MUTATIONS.to_csv(tmp / "mutations.csv", index=False)
            code = stats.main(
                ["--mutations", str(tmp / "mutations.csv"),
                 "--metadata", str(tmp / "none.csv"),
                 "--outdir", str(tmp / "out"), "--total-sequences", "10"]
            )
            self.assertEqual(code, 0)
            self.assertTrue((tmp / "out" / "summary.csv").is_file())
            self.assertTrue((tmp / "out" / "statistics_summary.json").is_file())
            self.assertTrue((tmp / "out" / "figures" / "top_mutations.png").is_file())


if __name__ == "__main__":
    unittest.main()
