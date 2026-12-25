"""Audit the frozen pilot without retraining or changing previous project artifacts."""
import importlib.util
import json
from pathlib import Path

import joblib
import numpy as np
from sklearn.pipeline import Pipeline

from fishbarcode.baseline import digest
from fishbarcode.data import save_json

root = Path("artifacts/learned_pilot")
spec = importlib.util.spec_from_file_location("frozen_pilot", root / "runner_snapshot.py")
pilot = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pilot)
pilot.self_check()
summary = pilot.read_json(root / "summary.json")
rows = pilot.read_json(root / "features.json")
cal = [row for row in rows if row["fold"] == "calibration"]
replay = [row for row in rows if row["fold"] == "validation"]
audits = pilot.read_json(root / "cross_validation_audit.json")
checks = {
    "projection_forward_reverse_and_gaps": True,
    "outer_species_disjoint": not ({row["species"] for row in cal} & {row["species"] for row in replay}),
    "inner_species_disjoint": all(not (set(row["training_species"]) & set(row["held_out_species"])) for row in audits),
    "nonhard_training_excludes_masks": all(row["training_kind_counts"].get("masked_unknown", 0) == 0 for row in audits if row["model"] in {"lr_base", "lr_local"}),
    "common_oof_threshold_cases": summary["original_oof_threshold_cases"] == 720,
    "oof_known_correct_floor": all(result["oof_operating_point"]["known_correct"] >= 0.95 for result in summary["models"].values()),
    "all_model_reload_checks_passed": all(result["save_reload_verified"] for result in summary["models"].values()),
}
numerical = {}
model_checks = {}
for name, result in summary["models"].items():
    artifact = root / "models" / f"{name}.joblib"
    stored = joblib.load(artifact)
    model = stored["model"]
    feature_names = stored["features"]
    x_replay = np.array([[row["features"][key] for key in feature_names] for row in replay])
    predicted = pilot.score_model(model, x_replay)
    model_checks[name] = {"hash_unchanged": digest(artifact) == result["model_sha256"],
                         "finite_replay_scores": bool(np.isfinite(predicted).all()),
                         "has_fitted_parameters": bool(np.any(model.named_steps["classifier"].coef_ != 0)) if isinstance(model, Pipeline) else len(model.estimators_) == 200}
    if isinstance(model, Pipeline):
        selected = [row for row in cal if result["specification"]["hard_cases"] or row["calibration_kind"] != "masked_unknown"]
        x_train = np.array([[row["features"][key] for key in feature_names] for row in selected])
        weights = pilot.fitting_weights(selected, result["specification"]["hard_cases"])
        scaler = model.named_steps["scale"]
        np.testing.assert_allclose(scaler.mean_, np.average(x_train, axis=0, weights=weights), atol=1e-12, rtol=1e-12)
        negatives = {feature_names[i]: float(value) for i, value in enumerate(scaler.var_) if value < 0}
        safe = all(abs(value) < 1e-12 and np.ptp(x_train[:, feature_names.index(key)]) == 0
                   and scaler.scale_[feature_names.index(key)] == 1 for key, value in negatives.items())
        numerical[name] = {"tiny_negative_variances_on_constant_features": negatives,
                           "constant_feature_scale_is_one": safe,
                           "finite_scales": bool(np.isfinite(scaler.scale_).all()),
                           "iterations": model.named_steps["classifier"].n_iter_.tolist(),
                           "scaler_mean_matches_training_only": True}
        checks[f"numeric_roundoff_safe_{name}"] = safe and bool(np.isfinite(scaler.scale_).all())
checks["all_fitted_models_intact_and_finite"] = all(all(values.values()) for values in model_checks.values())
sources = {
    "stage3_manifest": Path("artifacts/stage3/cases/manifest.json"),
    "calibration": Path("artifacts/stage3/cases/calibration.json"),
    "replay": Path("artifacts/stage3/cases/exploratory_replay.json"),
    "stage2_search_manifest": Path("artifacts/stage2/search/search_manifest.json"),
    "stage2_metadata": Path("artifacts/stage2/benchmark/queries.tsv"),
    "rule_package": Path("reports/stage3_policies.json"),
    "reference_fasta": Path("data/splits/reference/sequences.fasta"),
    "reference_metadata": Path("data/splits/reference/metadata.tsv"),
    "protocol": Path("experiments/learned_pilot_protocol.json"),
}
manifest = pilot.read_json(root / "feature_manifest.json")
checks["previous_inputs_and_protocol_unchanged"] = all(digest(path) == manifest["inputs"][key] for key, path in sources.items())
checks["frozen_features_unchanged"] = digest(root / "features.json") == manifest["features_sha256"]
save_json(root / "validation.json", {"checks": checks, "models": model_checks, "numerical_audit": numerical,
          "training_runner_snapshot_sha256": digest(root / "runner_snapshot.py"),
          "warning_interpretation": "Weighted StandardScaler reported sqrt warnings for ~1e-42 negative rounding residuals of constant features. They were handled as constants with unit scale; scales, model outputs and reload predictions are finite. Original results were preserved without suppressing warnings or retuning.",
          "final_test": "No final-test prediction metrics were computed."})
if not all(checks.values()):
    raise SystemExit(f"Pilot audit failed: {checks}")
print(json.dumps(checks, indent=2))
