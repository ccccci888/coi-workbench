"""Independent checks on frozen development artifacts; never fits or retunes models."""
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
import joblib
import numpy as np
from sklearn.pipeline import Pipeline

import fresh_development as fresh
import learned_pilot as pilot
from fishbarcode.baseline import digest
from fishbarcode.data import load_barcodes, save_json, sequence_group
from fishbarcode.experiment import metrics


root = fresh.ROOT
read = fresh.read
panel = fresh.prepare()
fresh.features()
summary = read(root / "summary.json")
training = read(root / "training_manifest.json")
calibration = read(root / "calibration.json")
validation = read(root / "validation.json")
reference = load_barcodes(root / "reference")
parents = {row.process_id: row for row in load_barcodes(root / "parents")}
audits = read(root / "cross_validation_audit.json")
checks = {}
checks["frozen_runner_matches_execution"] = digest(root / "runner_snapshot.py") == training["runner_sha256"] == digest(Path("experiments/fresh_development.py"))
checks["summary_bound_to_frozen_training"] = summary["training_manifest_sha256"] == digest(root / "training_manifest.json")
checks["training_saved_before_validation_scoring"] = training["validation_scored"] is False and not summary["original_final_test_evaluated"]
checks["no_validation_targets_in_feature_file"] = all("target" not in row for row in validation)
checks["expected_panel_size"] = panel["selected_species"] == 180 and panel["selected_genera"] == 90 and len(reference) == 240 and len(parents) == 240
for key in ["genus", "species", "parent_id", "sample_id", "parent_sequence_group", "derived_group"]:
    checks[f"outer_disjoint_{key}"] = not ({row[key] for row in calibration} & {row[key] for row in validation})
old = read("data/splits/split_manifest.json")
old_genera = {name.split()[0] for names in old["species_assignment"].values() for name in names}
checks["all_90_genera_previously_unused"] = not set(panel["genus_fold"]) & old_genera
for key in ["process_id", "sample_id", "sequence_group"]:
    checks[f"reference_parent_disjoint_{key}"] = not ({getattr(row, key) for row in reference} & {getattr(row, key) for row in parents.values()})
checks["inner_genus_disjoint_all_15_fits"] = len(audits) == 15 and all(not set(item["training_genera"]) & set(item["held_genera"]) for item in audits)
checks["inner_folds_never_use_outer_validation_genera"] = not ({g for item in audits for g in item["training_genera"] + item["held_genera"]} & {row["genus"] for row in validation})
checks["nonhard_fitting_excludes_masks"] = all(item["training_kind_counts"].get("masked_unknown", 0) == 0 for item in audits if item["model"] in {"lr_base", "lr_local"})
checks["all_thresholds_meet_calibration_floor"] = all(item["oof_operating_point"]["known_correct"] >= training["known_correct_floor"] for item in training["models"].values())
checks["expected_masked_training_views"] = Counter(row["calibration_kind"] for row in calibration) == {"known": 600, "real_unknown": 600, "masked_unknown": 600}
checks["mask_own_species_absent_from_saved_candidates"] = all(all(hit["species"] != row["species"] for hit in row["prediction"]["candidates"]) for row in calibration if row["calibration_kind"] == "masked_unknown")

sequences = {record.id: str(record.seq) for record in SeqIO.parse(root / "queries.fasta", "fasta")}
originals = [row for row in calibration if row["calibration_kind"] != "masked_unknown"] + validation
for row in originals:
    parent = parents[row["parent_id"]]
    fragment = parent.sequence[int(row["source_start"]):int(row["source_end"])]
    if row["orientation"] == "-":
        fragment = str(Seq(fragment).reverse_complement())
    actual = sequences[row["query_id"]]
    assert len(actual) == len(fragment) == row["query_length"]
    assert sum(a != b for a, b in zip(actual, fragment, strict=True)) == int(row["substitutions_added"])
    assert sequence_group(actual) == row["derived_group"]
checks["all_2400_sequences_match_recorded_fragment_and_noise"] = len(sequences) == len(originals) == 2400
checks["reference_contains_no_real_unknown_species"] = not ({row.species for row in reference} & {row["species"] for row in originals if row["known_status"] == "unknown"})

with (root / "validation_decisions.tsv").open(encoding="utf-8", newline="") as handle:
    decisions = list(csv.DictReader(handle, delimiter="\t"))
for row in decisions:
    row["assigned_species"] = row["assigned_species"] or None
    row["query_length"] = int(row["query_length"])
by_method = {name: [row for row in decisions if row["method"] == name] for name in summary["validation"]}
for name, rows in by_method.items():
    assert len(rows) == 1200 and len({row["query_id"] for row in rows}) == 1200
    recomputed = metrics(rows)
    for key, value in recomputed.items():
        if isinstance(value, float):
            assert abs(value - summary["validation"][name][key]) < 1e-12
        else:
            assert value == summary["validation"][name][key]
checks["all_seven_metrics_reconcile_with_saved_decisions"] = True

models = {}
for name, specification in training["models"].items():
    path = root / "models" / f"{name}.joblib"
    assert digest(path) == specification["model_sha256"]
    bundle = joblib.load(path)
    x = np.array([[row["features"][key] for key in bundle["features"]] for row in validation])
    scores = pilot.score_model(bundle["model"], x)
    assert np.isfinite(scores).all()
    selected = [row for row in calibration if specification["specification"]["hard_cases"] or row["calibration_kind"] != "masked_unknown"]
    x_fit = np.array([[row["features"][key] for key in bundle["features"]] for row in selected])
    model = bundle["model"]
    details = {"model_hash_verified": True, "finite_scores": True, "training_rows": len(selected)}
    if isinstance(model, Pipeline):
        scaler = model.named_steps["scale"]
        np.testing.assert_allclose(scaler.mean_, x_fit.mean(axis=0), atol=1e-12, rtol=1e-12)
        assert np.isfinite(scaler.scale_).all() and (scaler.var_ >= 0).all()
        assert model.named_steps["classifier"].n_iter_.max() < 2000
        assert np.any(model.named_steps["classifier"].coef_ != 0)
        details.update({"scaler_fits_only_unweighted_training_rows": True, "finite_nonnegative_variance": True,
                        "iterations": model.named_steps["classifier"].n_iter_.tolist()})
    else:
        assert len(model.estimators_) == 200 and all(tree.tree_.node_count > 1 for tree in model.estimators_)
        details["trained_trees"] = 200
    reloaded_rows = pilot.decision_rows(validation, scores, bundle["threshold"])
    saved = {row["query_id"]: row for row in by_method[name]}
    assert all(row["assigned_species"] == saved[row["query_id"]]["assigned_species"]
               and abs(row["acceptance_score"] - float(saved[row["query_id"]]["acceptance_score"])) < 1e-12 for row in reloaded_rows)
    details["saved_decisions_reproduced_without_fitting"] = True
    models[name] = details
checks["all_five_fitted_models_finite_and_reproduce_saved_decisions"] = len(models) == 5

same = fresh.genus_bootstrap(by_method["rf_local_hard"], by_method["rf_local_hard"], read(fresh.PROTOCOL))
checks["genus_bootstrap_identical_pair_zero"] = same["balanced_utility_difference"] == 0 and same["percentile_interval_95"] == [0, 0]
for key, comparator in [("primary_local_feature_increment", "rf_base_hard"), ("secondary_vs_tuned_rule", "rule_tuned")]:
    repeated = fresh.genus_bootstrap(by_method["rf_local_hard"], by_method[comparator], read(fresh.PROTOCOL))
    assert repeated == summary["comparisons"][key]
checks["prespecified_paired_genus_intervals_reproduce"] = True
checks["frozen_output_hashes_unchanged"] = all(digest(root / name) == checksum for name, checksum in summary["output_sha256"].items())

# Check the previous experiment inputs against its original saved fingerprints.
old_feature = read("artifacts/learned_pilot/feature_manifest.json")
old_paths = {"stage3_manifest": "artifacts/stage3/cases/manifest.json", "calibration": "artifacts/stage3/cases/calibration.json",
             "replay": "artifacts/stage3/cases/exploratory_replay.json", "stage2_search_manifest": "artifacts/stage2/search/search_manifest.json",
             "stage2_metadata": "artifacts/stage2/benchmark/queries.tsv", "rule_package": "reports/stage3_policies.json",
             "reference_fasta": "data/splits/reference/sequences.fasta", "reference_metadata": "data/splits/reference/metadata.tsv",
             "protocol": "experiments/learned_pilot_protocol.json"}
checks["previous_experiment_sources_unchanged"] = all(digest(Path(path)) == old_feature["inputs"][key] for key, path in old_paths.items())
checks["previous_pilot_features_and_models_unchanged"] = (digest(Path("artifacts/learned_pilot/features.json")) == old_feature["features_sha256"]
    and all(digest(Path("artifacts/learned_pilot/models") / f"{name}.joblib") == item["model_sha256"]
            for name, item in read("artifacts/learned_pilot/summary.json")["models"].items()))
failed = [key for key, value in checks.items() if not value]
save_json(root / "audit.json", {"checks": checks, "models": models, "passed": len(checks) - len(failed), "failed": failed,
                               "original_final_test": "No original final query file loaded or predicted by these experiment/audit scripts."})
if failed:
    raise SystemExit(f"Audit failed: {failed}")
print(json.dumps({"checks_passed": len(checks), "models_verified": len(models), "failed": failed}, indent=2))
