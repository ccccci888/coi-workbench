from copy import deepcopy
import json
from pathlib import Path
import tempfile
import unittest

from fishbarcode.data import Barcode, save_json, sequence_group, write_barcodes
from fishbarcode.hardcases import enriched_score, fit_hard_policy, mask_species_prediction, read_complete_pools
from fishbarcode.policy import Thresholds, apply_saved_policy, guarded_decision


def hit(species, score=100, identity=99, coverage=1):
    return {"species": species, "genus": species.split()[0], "reference_id": species.replace(" ", "_"),
            "bit_score": score, "identity_percent": identity, "query_coverage_fraction": coverage}


def query(candidates, **extra):
    return {"query_id": "q", "query_length": 100, "candidates": candidates, **extra}


class TieGuardTests(unittest.TestCase):
    def test_equal_species_scores_require_review_even_at_zero_margin(self):
        prediction = query([hit("Squalus albifrons"), hit("Squalus edmundsi")])
        result = guarded_decision(prediction, Thresholds(95, 0.8, 0))
        self.assertIsNone(result["assigned_species"])
        self.assertIsNone(result["candidate_species"])
        self.assertIn("cross_species_top_score_tie", result["reasons"])
        self.assertEqual(result["candidate_species_options"], ["Squalus albifrons", "Squalus edmundsi"])
        self.assertEqual(result["shared_candidate_genus"], "Squalus")
        self.assertTrue(result["genus_evidence_only"])
        self.assertNotIn("assigned_genus", result)

    def test_multi_genus_ties_do_not_suggest_a_single_genus(self):
        result = guarded_decision(query([hit("Alpha one"), hit("Beta two")]), Thresholds(95, 0.8))
        self.assertIsNone(result["shared_candidate_genus"])
        self.assertIsNone(result["candidate_genus"])

    def test_complete_tie_metadata_can_extend_display_candidates(self):
        p = query([hit("Alpha one"), hit("Alpha two")],
                  top_score_tied_species=["Alpha one", "Alpha two", "Beta three"])
        result = guarded_decision(p, Thresholds(95, 0.8))
        self.assertEqual(len(result["candidate_species_options"]), 3)
        self.assertIsNone(result["shared_candidate_genus"])

    def test_contradictory_tie_metadata_fails(self):
        p = query([hit("Alpha one"), hit("Beta two", 90)], top_score_tied_species=["Alpha one", "Beta two"])
        with self.assertRaises(ValueError):
            guarded_decision(p, Thresholds(95, 0.8))

    def test_unique_sufficient_match_is_unchanged(self):
        result = guarded_decision(query([hit("Alpha one"), hit("Beta two", 80)]), Thresholds(95, 0.8))
        self.assertEqual(result["assigned_species"], "Alpha one")

    def test_saved_runtime_default_uses_tie_guard_and_records_policy_hash(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            save_json(root / "policy.json", {"default_method": "tie_guard", "reference_sha256": "r", "reference_metadata_sha256": "m",
                                            "evaluated_query_length_bp": [100, 700],
                                            "policies": {"tie_guard": {"kind": "tie_guard", "thresholds": {"identity_percent": 95, "coverage_fraction": 0.8}}}})
            save_json(root / "run.json", {"reference_sha256": "r", "reference_metadata_sha256": "m", "query_count": 1})
            save_json(root / "predictions.json", [query([hit("Alpha one"), hit("Alpha two")])])
            result = apply_saved_policy(root, root / "policy.json", None, root / "result.json")
            self.assertEqual(result["policy_method"], "tie_guard")
            self.assertIsNone(result["decisions"][0]["assigned_species"])
            self.assertEqual(len(result["policy_sha256"]), 64)


class HardCaseTests(unittest.TestCase):
    @staticmethod
    def simple_calibration():
        rows = []
        for identifier, kind, species, status, candidates in [
            ("k", "known", "Alpha one", "known", [hit("Alpha one")]),
            ("u", "real_unknown", "Beta two", "unknown", []),
            ("m", "masked_unknown", "Gamma three", "unknown", []),
        ]:
            rows.append({"query_id": identifier, "parent_id": identifier, "species": species,
                         "known_status": status, "unknown_stratum": kind, "calibration_kind": kind,
                         "fold": "calibration", "scenario": "100_sub00", "query_length": 100,
                         "prediction": query(candidates, query_id=identifier)})
        return rows

    def test_mask_requires_complete_pool_and_removes_whole_species(self):
        p = query([hit("Alpha one"), hit("Alpha two", 95)], candidate_pool_complete=True)
        result = mask_species_prediction(p, "Alpha one")
        self.assertEqual([row["species"] for row in result["candidates"]], ["Alpha two"])
        self.assertEqual(result["top_score_tied_species"], ["Alpha two"])
        with self.assertRaises(ValueError):
            mask_species_prediction({**p, "candidate_pool_complete": False}, "Alpha one")

    def test_complete_pool_reader_keeps_candidate_beyond_display_top_ten(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            refs = [Barcode(f"r{i}", f"s{i}", f"Alpha species{chr(97+i)}", "Alpha", "ATGC", sequence_group("ATGC"), 4, 0, 0)
                    for i in range(12)]
            write_barcodes(root / "ref", refs)
            lines = [f"q\tr{i}\t99\t100\t1\t0\t1\t100\t1\t100\t1e-20\t{120-i}\t100\t100\tATGC\tATGC\n" for i in range(12)]
            (root / "hits.tsv").write_text("".join(lines), encoding="ascii")
            result = read_complete_pools(root / "hits.tsv", {"q": {"query_length": 100}}, root / "ref")
            self.assertEqual(len(result["q"]["candidates"]), 12)
            self.assertTrue(result["q"]["candidate_pool_complete"])

    def test_hard_calibration_never_accepts_validation_rows(self):
        protocol = json.loads(Path("configs/stage3_protocol.json").read_text())
        with self.assertRaises(ValueError):
            fit_hard_policy([{"fold": "validation"}], protocol, use_margin=False)

    def test_known_correct_floor_fails_instead_of_silently_rejecting_everything(self):
        protocol = json.loads(Path("configs/stage3_protocol.json").read_text())
        protocol["identity_grid_percent"] = [100.0]
        with self.assertRaisesRegex(ValueError, "No policy satisfies"):
            fit_hard_policy(self.simple_calibration(), protocol, use_margin=False)

    def test_mask_removes_all_records_of_the_species(self):
        p = query([hit("Alpha one"), hit("Alpha one", 99), hit("Alpha two", 95)], candidate_pool_complete=True)
        self.assertEqual([r["species"] for r in mask_species_prediction(p, "Alpha one")["candidates"]], ["Alpha two"])

    def test_source_derived_masks_use_calibration_parents_only(self):
        path = Path("artifacts/stage3/cases/calibration.json")
        if not path.exists():
            self.skipTest("Stage-three cases not yet prepared")
        rows = json.loads(path.read_text(encoding="utf-8"))
        original = {row["parent_id"] for row in rows if row["calibration_kind"] == "known"}
        masked = [row for row in rows if row["calibration_kind"] == "masked_unknown"]
        self.assertEqual(len(masked), 100)
        self.assertTrue(all(row["fold"] == "calibration" and row["parent_id"] in original for row in masked))
        self.assertTrue(all(all(hit["species"] != row["species"] for hit in row["prediction"]["candidates"]) for row in masked))

    def test_duplicating_one_unknown_species_does_not_change_macro_objective(self):
        base = self.simple_calibration()
        config = {"kind": "tie_guard", "thresholds": {"identity_percent": 95, "coverage_fraction": 0.8}}
        first, _ = enriched_score(base, config)
        duplicate = deepcopy(base[-1])
        duplicate["query_id"] = duplicate["prediction"]["query_id"] = "m2"
        second, _ = enriched_score(base + [duplicate], config)
        self.assertEqual(first, second)


if __name__ == "__main__":
    unittest.main()
