"""Audit paired coverage inputs, fitted models, and comparisons without retraining."""
from collections import Counter
from pathlib import Path
import json

from Bio import SeqIO
from Bio.Seq import Seq
import joblib
import numpy as np
from sklearn.pipeline import Pipeline

import reference_coverage as study
import reference_evidence as evidence
import learned_pilot as pilot
from fishbarcode.baseline import digest
from fishbarcode.data import load_barcodes, save_json, sequence_group
from fishbarcode.experiment import metrics
from fishbarcode.split import connected_groups

root = study.ROOT
read = study.read
study.self_check()
panel = study.prepare()
study.features()
training = read(root / "training_manifest.json")
summary = read(root / "summary.json")
feature = read(root / "feature_manifest.json")
cfg = study.config()
cases = {size: {fold: read(root / f"ref{size}/{fold}.json") for fold in ["calibration", "validation"]} for size in [2, 4]}
refs = {size: load_barcodes(root / f"ref{size}/reference") for size in [2, 4]}
parents = {row.process_id: row for row in load_barcodes(root / "parents")}
checks = {"feature_examples_n2_equivalence_n4_variation_and_missing_hsp": True}
checks["runner_snapshot_matches_execution"] = digest(root / "runner_snapshot.py") == training["runner_sha256"] == digest(Path("experiments/reference_coverage.py"))
checks["summary_bound_to_training_freeze"] = summary["training_manifest_sha256"] == digest(root / "training_manifest.json")
checks["training_gate_before_validation_scoring"] = training["validation_scored"] is False and not summary["original_final_test_evaluated"]
checks["all_sources_match_frozen_feature_manifest"] = all(digest(Path(name)) == checksum for name, checksum in feature["inputs"].items())
checks["protocol_and_feature_binding"] = training["protocol_sha256"] == digest(study.PROTOCOL) and training["feature_manifest_sha256"] == digest(root / "feature_manifest.json")
checks["expected_counts"] = len(parents) == 186 and len(refs[2]) == 132 and len(refs[4]) == 264 and all(len(v["calibration"]) == 960 and len(v["validation"]) == 900 for v in cases.values())
checks["two_reference_library_nested_in_four"] = {row.process_id for row in refs[2]} < {row.process_id for row in refs[4]}
checks["identical_reference_species_across_sizes"] = {row.species for row in refs[2]} == {row.species for row in refs[4]}
checks["exactly_two_or_four_independent_records_per_species"] = all(set(Counter(row.species for row in rows).values()) == {size} for size, rows in refs.items())
for fold in ["calibration", "validation"]:
    a, b = cases[2][fold], cases[4][fold]
    keys = ["query_id", "species", "known_status", "parent_id", "derived_group", "query_length", "unknown_stratum"]
    checks[f"identical_{fold}_truth_and_query_membership"] = [{key: row[key] for key in keys} for row in a] == [{key: row[key] for key in keys} for row in b]
cal, val = cases[2]["calibration"], cases[2]["validation"]
checks["new_validation_40_genera_exclude_all_prior_panels"] = len({row["genus"] for row in val}) == 40 and not {row["genus"] for row in val} & set(panel["excluded_genera"])
checks["validation_no_supervised_targets"] = all("target" not in row for values in cases.values() for row in values["validation"])
for key in ["genus", "species", "parent_id", "sample_id", "parent_sequence_group", "derived_group"]:
    checks[f"outer_disjoint_{key}"] = not {row[key] for row in cal} & {row[key] for row in val}
for key in ["process_id", "sample_id", "sequence_group"]:
    checks[f"reference_query_disjoint_{key}"] = not {getattr(row, key) for row in refs[4]} & {getattr(row, key) for row in parents.values()}
connected_by_id, species_groups = {}, Counter()
for block in connected_groups(load_barcodes(Path("data/processed"))):
    assert len({row.species for row in block}) == 1
    component = min(row.process_id for row in block)
    species_groups[block[0].species] += 1
    connected_by_id.update({row.process_id: component for row in block})
checks["reference_query_full_connected_components_disjoint"] = not {connected_by_id[row.process_id] for row in refs[4]} & {connected_by_id[identifier] for identifier in parents}
checks["four_independent_connected_components_per_species"] = all(len({connected_by_id[row.process_id] for row in refs[4] if row.species == species}) == 4 for species in {row.species for row in refs[4]})
checks["all_known_taxa_have_at_least_five_components"] = all(species_groups[species] >= 5 for species in {row.species for row in refs[4]})
checks["all_real_unknown_species_absent_from_reference"] = not {row.species for row in refs[4]} & {row["species"] for row in cal + val if row["known_status"] == "unknown"}
sequences = {row.id: str(row.seq) for row in SeqIO.parse(root / "queries.fasta", "fasta")}
for row in cal + val:
    parent = parents[row["parent_id"]]
    fragment = parent.sequence[int(row["source_start"]):int(row["source_end"])]
    if row["orientation"] == "-":
        fragment = str(Seq(fragment).reverse_complement())
    seq = sequences[row["query_id"]]
    assert len(seq) == len(fragment) == row["query_length"]
    assert sum(a != b for a, b in zip(seq, fragment, strict=True)) == int(row["substitutions_added"])
    assert sequence_group(seq) == row["derived_group"]
checks["all_1860_query_sequences_and_noise_reconstructed"] = len(sequences) == 1860
old_ids = {row["query_id"] for row in cal}
old_seqs = {row.id: str(row.seq) for row in SeqIO.parse(evidence.ROOT / "queries.fasta", "fasta") if row.id in old_ids}
checks["calibration_queries_preserved_from_previous_experiment"] = len(old_seqs) == 960 and all(sequences[identifier] == seq for identifier, seq in old_seqs.items())
old_pair = {row.process_id for row in load_barcodes(evidence.ROOT / "reference") if row.species in {r["species"] for r in cal if r["known_status"] == "known"}}
checks["old_calibration_pair_preserved_exactly"] = old_pair <= {row.process_id for row in refs[2]} and len(old_pair) == 72
checks["n2_formula_equivalence_on_all_cases_recorded"] = feature["n2_feature_equality_checked_on_all_1860_cases"] is True
audits = read(root / "cross_validation_audit.json")
checks["all_24_inner_fits_genus_disjoint"] = len(audits) == 24 and all(not set(item["training_genera"]) & set(item["held_genera"]) for item in audits)
checks["inner_fits_exclude_validation_genera"] = not {g for item in audits for g in item["training_genera"] + item["held_genera"]} & {row["genus"] for row in val}
checks["all_arms_meet_one_common_calibration_floor"] = all(item["oof"]["known_correct"] >= training["common_known_correct_floor"] for item in training["models"].values())
checks["common_floor_is_minimum_ceiling_retention"] = abs(training["common_known_correct_floor"] - .95 * min(training["calibration_ceilings"].values())) < 1e-12
checks["separate_actual_blast_databases_used"] = all(str(len(refs[size])) in read(root / f"ref{size}/search/run.json")["command"] for size in [2, 4])

decisions = evidence.tsv(root / "validation_decisions.tsv")
for row in decisions:
    row["assigned_species"] = row["assigned_species"] or None
    row["query_length"] = int(row["query_length"])
by_method = {name: [row for row in decisions if row["method"] == name] for name in summary["validation"]}
for name, rows in by_method.items():
    assert len(rows) == len({row["query_id"] for row in rows}) == 900
    actual = metrics(rows)
    for key, value in actual.items():
        if isinstance(value, float):
            assert abs(value - summary["validation"][name][key]) < 1e-12
        else:
            assert value == summary["validation"][name][key]
checks["all_twelve_method_metrics_reconcile"] = True
models = {}
for name, definition in training["models"].items():
    size = definition["reference_size"]
    path = root / "models" / f"{name}.joblib"
    assert digest(path) == definition["model_sha256"]
    bundle = joblib.load(path)
    xc = np.array([[row["features"][key] for key in bundle["features"]] for row in cases[size]["calibration"]])
    xv = np.array([[row["features"][key] for key in bundle["features"]] for row in cases[size]["validation"]])
    model = bundle["model"]
    scores = pilot.score_model(model, xv)
    assert np.isfinite(xc).all() and np.isfinite(xv).all() and np.isfinite(scores).all()
    details = {"hash_and_finite_outputs_verified": True}
    if isinstance(model, Pipeline):
        scaler = model.named_steps["scale"]
        np.testing.assert_allclose(scaler.mean_, xc.mean(axis=0), atol=1e-12, rtol=1e-12)
        assert np.isfinite(scaler.scale_).all() and (scaler.var_ >= 0).all()
        assert np.any(model.named_steps["classifier"].coef_ != 0) and model.named_steps["classifier"].n_iter_.max() < 2000
        details.update({"training_only_scaling": True, "iterations": model.named_steps["classifier"].n_iter_.tolist()})
    else:
        assert len(model.estimators_) == 200 and all(tree.tree_.node_count > 1 for tree in model.estimators_)
        details["fitted_trees"] = 200
    reproduced = pilot.decision_rows(cases[size]["validation"], scores, bundle["threshold"])
    saved = {row["query_id"]: row for row in by_method[name]}
    assert all(row["assigned_species"] == saved[row["query_id"]]["assigned_species"] and abs(row["acceptance_score"] - float(saved[row["query_id"]]["acceptance_score"])) < 1e-12 for row in reproduced)
    details["all_validation_scores_and_decisions_reproduced"] = True
    models[name] = details
checks["eight_models_reproduce_saved_validation_without_retraining"] = len(models) == 8
same = study.bootstrap([(1, by_method["ref2_lr_base"]), (-1, by_method["ref2_lr_base"])], cfg)
checks["identical_paired_bootstrap_zero"] = same["balanced_utility_difference"] == 0 and same["percentile_interval_95"] == [0, 0]
comparison_terms = {"primary_reference_count_rf_base": [(1, "ref4_rf_base"), (-1, "ref2_rf_base")],
                    "secondary_reference_count_lr_evidence": [(1, "ref4_lr_evidence"), (-1, "ref2_lr_evidence")],
                    "ablation_feature_by_coverage_interaction": [(1, "ref4_lr_evidence"), (-1, "ref4_lr_base"), (-1, "ref2_lr_evidence"), (1, "ref2_lr_base")]}
for key, terms in comparison_terms.items():
    assert study.bootstrap([(coefficient, by_method[name]) for coefficient, name in terms], cfg) == summary["comparisons"][key]
checks["all_three_paired_genus_comparisons_reproduce"] = True
checks["frozen_validation_output_hashes_unchanged"] = all(digest(root / name) == checksum for name, checksum in summary["output_sha256"].items())
old_result = read(evidence.ROOT / "summary.json")
old_training = read(evidence.ROOT / "training_manifest.json")
checks["previous_reference_evidence_outputs_and_models_unchanged"] = (all(digest(evidence.ROOT / name) == checksum for name, checksum in old_result["output_sha256"].items())
    and digest(evidence.ROOT / "training_manifest.json") == old_result["training_manifest_sha256"]
    and all(digest(evidence.ROOT / "models" / f"{name}.joblib") == item["model_sha256"] for name, item in old_training["models"].items()))
failed = [name for name, value in checks.items() if not value]
save_json(root / "audit.json", {"checks": checks, "models": models, "passed": len(checks) - len(failed), "failed": failed,
                               "final_test": "Original final split query files were not opened or predicted by this study or audit."})
if failed:
    raise SystemExit(f"Audit failed: {failed}")
print(json.dumps({"checks_passed": len(checks), "models_verified": len(models), "failed": failed}, indent=2))
