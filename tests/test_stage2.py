import json
from pathlib import Path
import tempfile
import unittest

from fishbarcode.benchmark import prepare_benchmark, read_query_metadata
from fishbarcode.data import read_fasta, save_json
from fishbarcode.experiment import fit_policies, macro_species_rate, metrics, paired_species_bootstrap
from fishbarcode.policy import Thresholds, apply_saved_policy, decide, length_bin


def prediction(identifier="q", species="Alpha one", identity=99, coverage=1.0, score=100, runner=90, length=100):
    candidates = [{"species": species, "genus": species.split()[0], "identity_percent": identity,
                   "query_coverage_fraction": coverage, "bit_score": score}]
    if runner is not None:
        candidates.append({"species": "Beta two", "genus": "Beta", "identity_percent": 95,
                           "query_coverage_fraction": coverage, "bit_score": runner})
    return {"query_id": identifier, "query_length": length, "candidates": candidates}


class PolicyTests(unittest.TestCase):
    def test_zero_gap_and_missing_runner_are_not_strong_margin_evidence(self):
        gate = Thresholds(98, 0.9, 0.01)
        self.assertIsNone(decide(prediction(runner=100), gate)["assigned_species"])
        result = decide(prediction(runner=None), gate)
        self.assertIsNone(result["assigned_species"])
        self.assertIn("runner_up_not_observed", result["reasons"])

    def test_identity_coverage_and_margin_are_separate_gates(self):
        gate = Thresholds(98, 0.9, 0.05)
        self.assertEqual(decide(prediction(), gate)["assigned_species"], "Alpha one")
        self.assertIsNone(decide(prediction(identity=97), gate)["assigned_species"])
        self.assertIsNone(decide(prediction(coverage=0.8), gate)["assigned_species"])
        self.assertIsNone(decide(prediction(runner=99), gate)["assigned_species"])

    def test_no_hit_requires_review_not_a_new_species_label(self):
        result = decide({"query_id": "q", "query_length": 100, "candidates": []}, Thresholds(98, 0.9))
        self.assertEqual(result["status"], "review_required")
        self.assertIsNone(result["assigned_species"])
        self.assertIn("no_hit_under_search_settings", result["reasons"])

    def test_duplicate_species_candidate_rejected(self):
        p = prediction()
        p["candidates"][1]["species"] = "Alpha one"
        with self.assertRaises(ValueError):
            decide(p, Thresholds(98, 0.9))

    def test_length_bin_boundaries(self):
        self.assertEqual(length_bin(149, [150, 300]), "lt_150")
        self.assertEqual(length_bin(150, [150, 300]), "lt_300")
        self.assertEqual(length_bin(300, [150, 300]), "ge_300")

    def test_undefined_precision_and_macro_species_weighting(self):
        rows = [{"species": "A", "value": True}] * 9 + [{"species": "B", "value": False}]
        self.assertEqual(macro_species_rate(rows, lambda row: row["value"]), 0.5)
        rejected = [{"species": "A", "known_status": "known", "assigned_species": None,
                     "parent_id": "p", "unknown_stratum": "known"}]
        self.assertIsNone(metrics(rejected)["known_assigned_accuracy_micro"])
        self.assertIsNone(metrics(rejected)["balanced_utility"])

    def test_calibration_rejects_validation_rows(self):
        protocol = json.loads(Path("configs/stage2_protocol.json").read_text())
        with self.assertRaises(ValueError):
            fit_policies([{"fold": "validation"}], protocol)

    def test_species_bootstrap_pairs_identical_methods_at_zero(self):
        rows = [{"query_id": identifier, "species": species, "known_status": status,
                 "assigned_species": assigned}
                for identifier, species, status, assigned in [("a", "A", "known", "A"),
                                                              ("b", "B", "unknown", None)]]
        result = paired_species_bootstrap(rows, rows, seed=42, replicates=50)
        self.assertEqual(result["balanced_utility_difference"], 0)
        self.assertEqual(result["descriptive_percentile_interval_95"], [0, 0])

    def test_saved_policy_binds_reference_and_guards_unevaluated_lengths(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            package = {"reference_sha256": "ref", "reference_metadata_sha256": "meta",
                       "evaluated_query_length_bp": [100, 700],
                       "policies": {"fixed": {"kind": "fixed", "thresholds": {"identity_percent": 98, "coverage_fraction": 0.9}}}}
            save_json(root / "policy.json", package)
            save_json(root / "run.json", {"reference_sha256": "ref", "reference_metadata_sha256": "meta", "query_count": 1})
            save_json(root / "predictions.json", [prediction(length=50)])
            result = apply_saved_policy(root, root / "policy.json", "fixed", root / "out.json")
            self.assertIsNone(result["decisions"][0]["assigned_species"])
            self.assertIn("query_length_outside_development_evaluated_range", result["decisions"][0]["reasons"])
            package["reference_sha256"] = "different_reference"
            save_json(root / "policy.json", package)
            with self.assertRaises(ValueError):
                apply_saved_policy(root, root / "policy.json", "fixed", root / "out.json")


class BenchmarkTests(unittest.TestCase):
    def test_frozen_queries_descendants_and_simulated_error_counts(self):
        if not Path("data/splits/dev_known/metadata.tsv").exists():
            self.skipTest("Public source data unavailable")
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "benchmark"
            first = prepare_benchmark(Path("data/splits"), Path("configs/stage2_protocol.json"), output)
            self.assertEqual(first, prepare_benchmark(Path("data/splits"), Path("configs/stage2_protocol.json"), output))
            rows = read_query_metadata(output / "queries.tsv")
            sequences = {row.id: str(row.seq) for row in read_fasta(output / "queries.fasta")}
            by_parent = {}
            for row in rows:
                by_parent.setdefault(row["parent_id"], set()).add(row["fold"])
                if row["length_label"] != "full":
                    clean_id = f"{row['parent_id']}__{row['length_label']}_sub00"
                    distance = sum(a != b for a, b in zip(sequences[row["query_id"]], sequences[clean_id]))
                    self.assertEqual(distance, int(row["substitutions_added"]))
            self.assertTrue(all(len(folds) == 1 for folds in by_parent.values()))
            self.assertEqual(first["total_queries"], 1320)
            self.assertEqual(first["fold_counts"]["validation"]["unknown_species"], 4)
            (output / "queries.tsv").write_text("changed", encoding="utf-8")
            with self.assertRaises(ValueError):
                prepare_benchmark(Path("data/splits"), Path("configs/stage2_protocol.json"), output)


if __name__ == "__main__":
    unittest.main()
