"""Reconstruct biological inputs and verify frozen models without fitting or tuning."""
from collections import Counter
from pathlib import Path
import json

from Bio import SeqIO
from Bio.Seq import Seq
import joblib
import numpy as np
from sklearn.pipeline import Pipeline

import reference_evidence as research
import learned_pilot as pilot
from fishbarcode.baseline import digest
from fishbarcode.data import load_barcodes, save_json, sequence_group
from fishbarcode.experiment import metrics

root = research.ROOT
read = research.read
research.self_check()
panel = research.prepare()
research.features()
training = read(root / "training_manifest.json")
summary = read(root / "summary.json")
cal = read(root / "calibration.json")
val = read(root / "validation.json")
protocol = read(research.PROTOCOL)
ref = load_barcodes(root / "reference")
parents = {row.process_id: row for row in load_barcodes(root / "parents")}
checks = {"reference_projection_and_site_feature_examples": True}
checks["runner_snapshot_matches_executed_code"] = digest(root / "runner_snapshot.py") == training["runner_sha256"] == digest(Path("experiments/reference_evidence.py"))
checks["summary_bound_to_training_freeze"] = summary["training_manifest_sha256"] == digest(root / "training_manifest.json")
checks["training_gate_precedes_validation_scoring"] = training["validation_scored"] is False and not summary["original_final_test_evaluated"]
checks["expected_counts"] = len(cal) == 1200 and len(val) == 1000 and len(ref) == 200 and len(parents) == 220
checks["all_70_validation_species_from_40_unused_genera"] = len({row["species"] for row in val}) == 70 and len({row["genus"] for row in val}) == 40 and not ({row["genus"] for row in val} & set(panel["excluded_genera"]))
checks["all_arms_use_same_original_calibration_cases"] = all(row["calibration_kind"] != "masked_unknown" for row in cal) and all(item["training_cases"] == 1200 for item in training["models"].values())
checks["validation_has_no_supervised_targets"] = all("target" not in row for row in val)
for key in ["genus", "species", "parent_id", "sample_id", "parent_sequence_group", "derived_group"]:
    checks[f"outer_disjoint_{key}"] = not ({row[key] for row in cal} & {row[key] for row in val})
for key in ["process_id", "sample_id", "sequence_group"]:
    checks[f"reference_query_disjoint_{key}"] = not ({getattr(row, key) for row in ref} & {getattr(row, key) for row in parents.values()})
checks["two_independent_references_per_known_species"] = set(Counter(row.species for row in ref).values()) == {2}
checks["no_unknown_species_in_reference"] = not ({row.species for row in ref} & {row["species"] for row in cal + val if row["known_status"] == "unknown"})
folds = read(root / "genus_folds.json")
audits = read(root / "cross_validation_audit.json")
checks["all_18_inner_fits_genus_disjoint"] = len(audits) == 18 and all(not set(item["training_genera"]) & set(item["held_genera"]) for item in audits)
checks["inner_fits_never_use_validation_genera"] = not ({g for item in audits for g in item["training_genera"] + item["held_genera"]} & {row["genus"] for row in val})
checks["all_operating_points_meet_calibration_floor"] = all(item["oof"]["known_correct"] >= training["known_correct_floor"] for item in training["models"].values())
checks["frozen_protocol_and_input_binding"] = training["protocol_sha256"] == digest(research.PROTOCOL) and training["feature_manifest_sha256"] == digest(root / "feature_manifest.json")
sequences = {row.id: str(row.seq) for row in SeqIO.parse(root / "queries.fasta", "fasta")}
for row in cal + val:
    source = parents[row["parent_id"]]
    fragment = source.sequence[int(row["source_start"]):int(row["source_end"])]
    if row["orientation"] == "-":
        fragment = str(Seq(fragment).reverse_complement())
    query = sequences[row["query_id"]]
    assert len(query) == len(fragment) == row["query_length"]
    assert sum(a != b for a, b in zip(query, fragment, strict=True)) == int(row["substitutions_added"])
    assert sequence_group(query) == row["derived_group"]
checks["all_2200_queries_reconstructed_with_exact_noise_counts"] = len(sequences) == 2200
old_sequences = {row.id: str(row.seq) for row in SeqIO.parse(research.OLD / "queries.fasta", "fasta") if row.id in {r["query_id"] for r in cal}}
checks["existing_calibration_queries_copied_without_changes"] = all(sequences[identifier] == seq for identifier, seq in old_sequences.items()) and len(old_sequences) == 1200

# Reference ordering and missing/ambiguous evidence must not create distinguishing sites.
mapping = lambda sequence: dict(enumerate(sequence, start=1))
top, runner = [mapping("ACGTAC"), mapping("ACGTTC")], [mapping("TCGTAC"), mapping("TCGTAC")]
a = research.reference_features("ACGTGC", top, runner, protocol)
b = research.reference_features("ACGTGC", list(reversed(top)), list(reversed(runner)), protocol)
checks["reference_order_invariance"] = a == b
same = research.reference_features("ACGTAC", top, top, protocol)
checks["identical_reference_species_have_no_diagnostic_sites"] = same["observed_diagnostic_site_count"] == 0
ambiguous = research.reference_features("NNNNNN", top, runner, protocol)
checks["all_ambiguous_query_has_no_reference_evidence"] = all(value == 0 for value in ambiguous.values())

decisions = research.tsv(root / "validation_decisions.tsv")
for row in decisions:
    row["assigned_species"] = row["assigned_species"] or None
    row["query_length"] = int(row["query_length"])
by_method = {name: [row for row in decisions if row["method"] == name] for name in summary["validation"]}
for name, rows in by_method.items():
    assert len(rows) == len({row["query_id"] for row in rows}) == 1000
    actual = metrics(rows)
    for key, value in actual.items():
        if isinstance(value, float):
            assert abs(value - summary["validation"][name][key]) < 1e-12
        else:
            assert value == summary["validation"][name][key]
checks["all_eight_method_metrics_reconcile"] = True

models = {}
for name, definition in training["models"].items():
    path = root / "models" / f"{name}.joblib"
    assert digest(path) == definition["model_sha256"]
    bundle = joblib.load(path)
    model = bundle["model"]
    xv = np.array([[row["features"][key] for key in bundle["features"]] for row in val])
    xc = np.array([[row["features"][key] for key in bundle["features"]] for row in cal])
    scores = pilot.score_model(model, xv)
    assert np.isfinite(xc).all() and np.isfinite(xv).all() and np.isfinite(scores).all()
    details = {"hash_verified": True, "finite_features_and_scores": True}
    if isinstance(model, Pipeline):
        scale = model.named_steps["scale"]
        np.testing.assert_allclose(scale.mean_, xc.mean(axis=0), atol=1e-12, rtol=1e-12)
        assert np.isfinite(scale.scale_).all() and (scale.var_ >= 0).all()
        assert model.named_steps["classifier"].n_iter_.max() < 2000
        assert np.any(model.named_steps["classifier"].coef_ != 0)
        details.update({"training_only_scaling": True, "iterations": model.named_steps["classifier"].n_iter_.tolist()})
    else:
        assert len(model.estimators_) == 200 and all(tree.tree_.node_count > 1 for tree in model.estimators_)
        details["fitted_trees"] = 200
    restored = pilot.decision_rows(val, scores, bundle["threshold"])
    saved = {row["query_id"]: row for row in by_method[name]}
    assert all(row["assigned_species"] == saved[row["query_id"]]["assigned_species"] and
               abs(row["acceptance_score"] - float(saved[row["query_id"]]["acceptance_score"])) < 1e-12 for row in restored)
    details["frozen_validation_scores_and_decisions_reproduced"] = True
    models[name] = details
checks["all_six_fitted_models_verified_without_retraining"] = len(models) == 6
same = research.bootstrap(by_method["lr_evidence"], by_method["lr_evidence"], protocol)
checks["identical_paired_bootstrap_is_zero"] = same["balanced_utility_difference"] == 0 and same["percentile_interval_95"] == [0, 0]
for key, comparator in [("primary_evidence_vs_base", "lr_base"), ("ablation_diagnostic_increment", "lr_within"), ("secondary_vs_rule", "rule_tuned")]:
    assert research.bootstrap(by_method["lr_evidence"], by_method[comparator], protocol) == summary["comparisons"][key]
checks["all_three_prespecified_intervals_reproduce"] = True
checks["validation_output_hashes_unchanged"] = all(digest(root / name) == checksum for name, checksum in summary["output_sha256"].items())
old_result = read(research.OLD / "summary.json")
old_training = read(research.OLD / "training_manifest.json")
old_feature = read(research.OLD / "feature_manifest.json")
checks["previous_fresh_results_and_models_unchanged"] = all(digest(research.OLD / name) == checksum for name, checksum in old_result["output_sha256"].items()) and all(digest(research.OLD / "models" / f"{name}.joblib") == item["model_sha256"] for name, item in old_training["models"].items())
checks["previous_fresh_feature_and_training_binding_unchanged"] = digest(research.OLD / "training_manifest.json") == old_result["training_manifest_sha256"] and all(digest(research.OLD / name) == checksum for name, checksum in old_feature["file_sha256"].items())
failed = [key for key, passed in checks.items() if not passed]
save_json(root / "audit.json", {"checks": checks, "models": models, "passed": len(checks) - len(failed), "failed": failed,
                               "final_test": "Original final query files not loaded or evaluated by this research or audit script."})
if failed:
    raise SystemExit(f"Audit failed: {failed}")
print(json.dumps({"checks_passed": len(checks), "models_verified": len(models), "failed": failed}, indent=2))
