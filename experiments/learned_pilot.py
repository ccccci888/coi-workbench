"""Isolated research pilot. Run from the repository root; existing project artifacts stay read-only."""
from __future__ import annotations

from collections import Counter, defaultdict
from copy import deepcopy
from importlib.metadata import version
import hashlib
import json
import math
from pathlib import Path
import time

import joblib
import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from fishbarcode.baseline import OUT_FIELDS, digest
from fishbarcode.benchmark import read_query_metadata
from fishbarcode.data import save_json, write_tsv
from fishbarcode.experiment import macro_species_rate, metrics
from fishbarcode.hardcases import compact_prediction, mask_species_prediction, read_complete_pools
from fishbarcode.policy import Thresholds, guarded_decision

ROOT = Path("artifacts/learned_pilot")
PROTOCOL_PATH = Path("experiments/learned_pilot_protocol.json")
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def project_reference(hsp: dict) -> dict[int, str]:
    """Project subject bases onto the original, forward query coordinate system."""
    qstart, qend = int(hsp["qstart"]), int(hsp["qend"])
    step = 1 if qend >= qstart else -1
    position = qstart
    reference = {}
    for query_base, subject_base in zip(hsp["qseq"].upper(), hsp["sseq"].upper(), strict=True):
        if query_base == "-":
            continue
        if subject_base in "ACGT":
            reference[position] = subject_base if step > 0 else subject_base.translate(COMPLEMENT)
        position += step
    if position != qend + step:
        raise ValueError("HSP query coordinates disagree with its alignment")
    return reference


def reference_disagreement(first: dict | None, second: dict | None, query_length: int) -> tuple[float, float, float]:
    if first is None or second is None:
        return 0.0, 0.0, 0.0
    a, b = project_reference(first), project_reference(second)
    common = a.keys() & b.keys()
    if not common:
        return 0.0, 0.0, 0.0
    return sum(a[i] != b[i] for i in common) / len(common), len(common) / query_length, 1.0


def extract_features(prediction: dict, first_hsp: dict | None, second_hsp: dict | None, protocol: dict) -> dict:
    """This function deliberately accepts no true species label or sample status."""
    candidates = prediction["candidates"]
    length = prediction["query_length"]
    if not candidates:
        return {key: float(length) if key == "length_bp" else 0.0
                for key in protocol["base_features"] + protocol["local_features"]}
    top = candidates[0]
    runner = candidates[1] if len(candidates) > 1 else None
    gap = (top["bit_score"] - runner["bit_score"]) / top["bit_score"] if runner else 0.0
    divergence, overlap, observed = reference_disagreement(first_hsp, second_hsp, length)
    top5 = candidates[:5]
    weights = [math.exp((row["bit_score"] / top["bit_score"] - 1) / protocol["local_entropy_temperature"]) for row in top5]
    probabilities = [value / sum(weights) for value in weights]
    entropy = -sum(p * math.log(p) for p in probabilities if p > 0) / math.log(len(top5)) if len(top5) > 1 else 0.0
    return {
        "length_bp": float(length), "top_identity": top["identity_percent"] / 100,
        "top_coverage": top["query_coverage_fraction"], "top_bits_per_base": top["bit_score"] / length,
        "species_margin": gap, "runner_observed": float(runner is not None),
        "reference_pair_divergence": divergence, "reference_pair_overlap": overlap,
        "reference_pair_observed": observed,
        "close_species_fraction": sum((top["bit_score"] - row["bit_score"]) / top["bit_score"] <= protocol["local_score_neighborhood_fraction"]
                                      for row in candidates) / len(candidates),
        "top5_score_entropy": entropy,
        "top5_same_genus_fraction": sum(row["genus"] == top["genus"] for row in top5) / len(top5),
    }


def prepare_features(protocol: dict) -> dict:
    ROOT.mkdir(parents=True, exist_ok=True)
    source_paths = {
        "stage3_manifest": Path("artifacts/stage3/cases/manifest.json"),
        "calibration": Path("artifacts/stage3/cases/calibration.json"),
        "replay": Path("artifacts/stage3/cases/exploratory_replay.json"),
        "stage2_search_manifest": Path("artifacts/stage2/search/search_manifest.json"),
        "stage2_metadata": Path("artifacts/stage2/benchmark/queries.tsv"),
        "rule_package": Path("reports/stage3_policies.json"),
        "reference_fasta": Path("data/splits/reference/sequences.fasta"),
        "reference_metadata": Path("data/splits/reference/metadata.tsv"),
    }
    inputs = {key: digest(path) for key, path in source_paths.items()}
    inputs["protocol"] = digest(PROTOCOL_PATH)
    manifest_path = ROOT / "feature_manifest.json"
    if manifest_path.exists():
        previous = read_json(manifest_path)
        if previous["inputs"] != inputs:
            raise ValueError("Pilot inputs changed: use a new experiment directory")
        if digest(ROOT / "features.json") != previous["features_sha256"]:
            raise ValueError("Frozen feature file changed")
        return previous
    source_manifest = read_json(source_paths["stage3_manifest"])
    for name, checksum in source_manifest["output_sha256"].items():
        if digest(source_paths["stage3_manifest"].parent / name) != checksum:
            raise ValueError("Frozen calibration/replay input changed")
    search_manifest = read_json(source_paths["stage2_search_manifest"])
    for name, checksum in search_manifest["output_sha256"].items():
        if digest(source_paths["stage2_search_manifest"].parent / name) != checksum:
            raise ValueError("Original BLAST search changed")
    if inputs["reference_fasta"] != search_manifest["inputs"]["reference_sha256"] or inputs["reference_metadata"] != search_manifest["inputs"]["reference_metadata_sha256"]:
        raise ValueError("Feature reference differs from recorded search")
    save_json(ROOT / "protocol_snapshot.json", protocol)
    metadata = {row["query_id"]: row for row in read_query_metadata(source_paths["stage2_metadata"])}
    print("Preparing complete candidate pools and local reference comparisons...", flush=True)
    pools = read_complete_pools(Path("artifacts/stage2/search/hits.tsv"), metadata, Path("data/splits/reference"))
    cases = read_json(source_paths["calibration"]) + read_json(source_paths["replay"])
    needed = defaultdict(set)
    predictions = {}
    for row in cases:
        original_id = row["query_id"].removesuffix("__masked_species")
        prediction = pools[original_id]
        if row["calibration_kind"] == "masked_unknown":
            prediction = mask_species_prediction(prediction, row["species"])
        predictions[row["query_id"]] = prediction
        needed[original_id].update(hit["reference_id"] for hit in prediction["candidates"][:2])
    alignments = {}
    with Path("artifacts/stage2/search/hits.tsv").open(encoding="utf-8") as handle:
        for line in handle:
            early = line.split("\t", 2)
            identifier, subject_id = early[0], early[1].removeprefix("lcl|")
            if subject_id not in needed.get(identifier, set()):
                continue
            row = dict(zip(OUT_FIELDS, line.rstrip("\n").split("\t"), strict=True))
            alignments[(identifier, subject_id)] = {key: row[key] for key in ["qstart", "qend", "qseq", "sseq"]}
    prepared = []
    for row in cases:
        identifier = row["query_id"].removesuffix("__masked_species")
        prediction = predictions[row["query_id"]]
        top2 = prediction["candidates"][:2]
        hsps = [alignments.get((identifier, candidate["reference_id"])) for candidate in top2]
        hsps += [None] * (2 - len(hsps))
        features = extract_features(prediction, hsps[0], hsps[1], protocol)
        safe = guarded_decision(prediction, Thresholds(0, 0))
        eligible = safe["assigned_species"] is not None
        target = int(eligible and row["known_status"] == "known" and safe["assigned_species"] == row["species"])
        prepared.append({**{key: row[key] for key in ["query_id", "parent_id", "species", "known_status", "unknown_stratum", "fold", "scenario", "query_length", "calibration_kind"]},
                         "features": features, "target": target, "eligible": eligible,
                         "top_species": prediction["candidates"][0]["species"] if top2 else None,
                         "prediction": compact_prediction(prediction) | {"candidates": compact_prediction(prediction)["candidates"][:10]}})
    if len({row["query_id"] for row in prepared}) != len(prepared):
        raise ValueError("Duplicate case identifiers")
    cal_species = {row["species"] for row in prepared if row["fold"] == "calibration"}
    replay_species = {row["species"] for row in prepared if row["fold"] == "validation"}
    if cal_species & replay_species:
        raise ValueError("Calibration and replay species overlap")
    save_json(ROOT / "features.json", prepared)
    manifest = {"inputs": inputs, "features_sha256": digest(ROOT / "features.json"),
                "rows": len(prepared), "fold_counts": dict(Counter(row["fold"] for row in prepared)),
                "features": protocol["base_features"] + protocol["local_features"],
                "notes": ["Feature functions receive candidate reference evidence, never query truth labels.",
                          "Only existing development artifacts were loaded. Final-test directories were not loaded.",
                          "Reference-pair divergence is conditional on query-projected HSP overlap and is not an independent phylogenetic distance."]}
    save_json(manifest_path, manifest)
    return manifest


def self_check():
    forward = {"qstart": "1", "qend": "4", "qseq": "ACGA", "sseq": "ACGA"}
    reverse = {"qstart": "4", "qend": "1", "qseq": "TCGT", "sseq": "TCGT"}
    assert project_reference(forward) == project_reference(reverse)
    changed = {**forward, "sseq": "ATGA"}
    assert reference_disagreement(forward, changed, 4) == (0.25, 1.0, 1.0)
    gapped = {"qstart": "1", "qend": "4", "qseq": "AC-GT", "sseq": "A-CGT"}
    assert project_reference(gapped) == {1: "A", 3: "G", 4: "T"}


def species_folds(calibration: list[dict], seed: int) -> dict[str, int]:
    if any(row["fold"] != "calibration" for row in calibration):
        raise ValueError("Only calibration rows can define cross-validation folds")
    groups = {}
    for kind in ["known", "real_unknown"]:
        names = {row["species"] for row in calibration if row["calibration_kind"] == kind}
        ordered = sorted(names, key=lambda name: hashlib.sha256(f"{seed}:{kind}:{name}".encode()).hexdigest())
        if len(ordered) < 3:
            raise ValueError("Each original calibration stratum needs at least three species")
        for i, name in enumerate(ordered):
            groups[name] = i % 3
    if any(row["species"] not in groups for row in calibration):
        raise ValueError("Masked view has no original species group")
    return groups


def fitting_weights(rows: list[dict], hard: bool) -> np.ndarray:
    budgets = {"known": 0.5, "real_unknown": 0.25 if hard else 0.5}
    if hard:
        budgets["masked_unknown"] = 0.25
    counts = Counter((row["calibration_kind"], row["species"]) for row in rows)
    species_counts = {kind: len({row["species"] for row in rows if row["calibration_kind"] == kind}) for kind in budgets}
    if any(count == 0 for count in species_counts.values()):
        raise ValueError("A training fold is missing a required source stratum")
    total_weight = sum(row["calibration_kind"] != "masked_unknown" for row in rows)
    return np.array([total_weight * budgets[row["calibration_kind"]] /
                     (species_counts[row["calibration_kind"]] * counts[(row["calibration_kind"], row["species"])]) for row in rows])


def make_model(specification: dict, protocol: dict):
    if specification["estimator"] == "logistic":
        return Pipeline([("scale", StandardScaler()), ("classifier", LogisticRegression(**protocol["logistic"], random_state=protocol["seed"]))])
    return RandomForestClassifier(**protocol["forest"], random_state=protocol["seed"])


def fit_model(model, x, y, weights):
    if len(set(y)) != 2:
        raise ValueError("A training fold needs positive and negative examples")
    if isinstance(model, Pipeline):
        model.fit(x, y, scale__sample_weight=weights, classifier__sample_weight=weights)
    else:
        model.fit(x, y, sample_weight=weights)


def score_model(model, x):
    return model.predict_proba(x)[:, list(model.classes_).index(1)]


def decision_rows(rows: list[dict], scores: np.ndarray, threshold: float) -> list[dict]:
    result = []
    for row, score in zip(rows, scores, strict=True):
        accepted = row["eligible"] and float(score) + 1e-12 >= threshold
        result.append({**{key: row[key] for key in ["query_id", "parent_id", "species", "known_status", "unknown_stratum", "fold", "scenario", "query_length"]},
                       "assigned_species": row["top_species"] if accepted else None,
                       "acceptance_score": float(score), "score_threshold": threshold,
                       "status": "species_assigned" if accepted else "review_required"})
    return result


def select_score_threshold(rows: list[dict], oof: np.ndarray, protocol: dict) -> tuple[float, dict, list[dict]]:
    if any(row["fold"] != "calibration" or row["calibration_kind"] == "masked_unknown" for row in rows):
        raise ValueError("Operating thresholds use the common original calibration cases only")
    if not np.isfinite(oof).all():
        raise ValueError("OOF scores are missing or nonfinite")
    table = []
    for threshold in np.linspace(0, 1, 101):
        score = metrics(decision_rows(rows, oof, float(threshold)))
        table.append({"threshold": float(threshold),
                      "known_correct": score["known_correct_assignment_rate_macro_species"],
                      "unknown_false": score["unknown_false_assignment_rate_macro_species"],
                      "balanced_utility": score["balanced_utility"]})
    feasible = [row for row in table if row["known_correct"] + 1e-12 >= protocol["known_correct_floor"]]
    if not feasible:
        raise ValueError("No OOF operating point satisfies the prespecified known-correct floor")
    selected = max(feasible, key=lambda row: (round(row["balanced_utility"], 12), row["known_correct"],
                                             -abs(row["threshold"] - 0.5), -row["threshold"]))
    return selected["threshold"], selected, table


def run_training(protocol: dict, manifest: dict) -> dict:
    result_path = ROOT / "summary.json"
    if result_path.exists():
        raise FileExistsError("A completed pilot already exists. Preserve it; use a new directory for a revised experiment.")
    cases = read_json(ROOT / "features.json")
    calibration = [row for row in cases if row["fold"] == "calibration"]
    replay = [row for row in cases if row["fold"] == "validation"]
    folds = species_folds(calibration, protocol["seed"])
    save_json(ROOT / "species_folds.json", folds)
    original_indices = np.array([i for i, row in enumerate(calibration) if row["calibration_kind"] != "masked_unknown"])
    originals = [calibration[i] for i in original_indices]
    model_directory = ROOT / "models"
    model_directory.mkdir(exist_ok=True)
    summaries, all_decisions, audits = {}, [], []
    for specification in protocol["models"]:
        name, hard = specification["name"], specification["hard_cases"]
        feature_names = protocol["base_features"] + (protocol["local_features"] if specification["features"] == "local" else [])
        x = np.array([[row["features"][feature] for feature in feature_names] for row in calibration], dtype=float)
        xr = np.array([[row["features"][feature] for feature in feature_names] for row in replay], dtype=float)
        y = np.array([row["target"] for row in calibration])
        if not np.isfinite(x).all() or not np.isfinite(xr).all():
            raise ValueError("Nonfinite features")
        oof = np.full(len(calibration), np.nan)
        started = time.perf_counter()
        for fold in range(3):
            train = [i for i, row in enumerate(calibration) if folds[row["species"]] != fold and (hard or row["calibration_kind"] != "masked_unknown")]
            held = [i for i, row in enumerate(calibration) if folds[row["species"]] == fold]
            training_rows = [calibration[i] for i in train]
            train_species = {calibration[i]["species"] for i in train}
            held_species = {calibration[i]["species"] for i in held}
            if train_species & held_species:
                raise AssertionError("Species leakage inside model cross-validation")
            model = make_model(specification, protocol)
            weights = fitting_weights(training_rows, hard)
            fit_model(model, x[train], y[train], weights)
            oof[held] = score_model(model, x[held])
            audits.append({"model": name, "held_out_fold": fold, "training_cases": len(train),
                           "held_out_cases": len(held), "training_species": sorted(train_species),
                           "held_out_species": sorted(held_species),
                           "fitting_weight_sum": float(weights.sum()),
                           "training_kind_counts": dict(Counter(row["calibration_kind"] for row in training_rows))})
        threshold, operating_point, threshold_grid = select_score_threshold(originals, oof[original_indices], protocol)
        selected = [i for i, row in enumerate(calibration) if hard or row["calibration_kind"] != "masked_unknown"]
        final = make_model(specification, protocol)
        fit_model(final, x[selected], y[selected], fitting_weights([calibration[i] for i in selected], hard))
        training_seconds = time.perf_counter() - started
        artifact = model_directory / f"{name}.joblib"
        # Local experiment models only: never load an arbitrary downloaded pickle/joblib file.
        joblib.dump({"model": final, "features": feature_names, "score_threshold": threshold,
                     "feature_manifest_sha256": digest(ROOT / "feature_manifest.json"),
                     "scope": "Exploratory development verifier; not a calibrated probability."}, artifact)
        replay_scores = score_model(final, xr)
        restored = joblib.load(artifact)
        np.testing.assert_allclose(score_model(restored["model"], xr), replay_scores, atol=1e-12, rtol=1e-12)
        scored_replay = decision_rows(replay, replay_scores, threshold)
        replay_metrics = metrics(scored_replay)
        learned_parameters = ({"coefficients": dict(zip(feature_names, final.named_steps["classifier"].coef_[0].tolist())),
                               "intercept": final.named_steps["classifier"].intercept_.tolist(),
                               "scaler_mean": final.named_steps["scale"].mean_.tolist(),
                               "scaler_scale": final.named_steps["scale"].scale_.tolist()}
                              if isinstance(final, Pipeline) else
                              {"trained_trees": len(final.estimators_), "feature_importance": dict(zip(feature_names, final.feature_importances_.tolist()))})
        summaries[name] = {"specification": specification, "features": feature_names,
                           "training_cases": len(selected), "positive_training_cases": int(y[selected].sum()),
                           "score_threshold": threshold, "oof_operating_point": operating_point,
                           "replay": replay_metrics, "training_seconds": round(training_seconds, 4),
                           "model_sha256": digest(artifact), "learned_parameters": learned_parameters,
                           "save_reload_verified": True}
        write_tsv(ROOT / f"{name}_threshold_grid.tsv", threshold_grid)
        write_tsv(ROOT / f"{name}_oof.tsv", [{"query_id": row["query_id"], "species": row["species"], "fold": folds[row["species"]],
                                               "kind": row["calibration_kind"], "target": row["target"], "oof_score": float(oof[i])}
                                              for i, row in enumerate(calibration)])
        all_decisions.extend({"model": name, **row} for row in scored_replay)
        print(f"Trained {name}: {len(selected)} cases, {len(feature_names)} features, 3 species-grouped folds; frozen score threshold={threshold:.2f}", flush=True)
    rule = read_json("reports/stage3_policies.json")["policies"]["tie_guard"]
    from fishbarcode.experiment import evaluate
    rule_metrics, _ = evaluate(replay, rule)
    summary = {"scope": "Exploratory supervised pilot on previously inspected development replay; final test unused",
               "protocol": protocol, "feature_manifest_sha256": digest(ROOT / "feature_manifest.json"),
               "versions": {name: version(name) for name in ["scikit-learn", "numpy", "scipy", "joblib"]},
               "calibration_cases": len(calibration), "original_oof_threshold_cases": len(originals),
               "replay_cases": len(replay), "rule_baseline": rule_metrics, "models": summaries,
               "limitations": ["Binary verification of retrieved candidates, not an end-to-end DNA neural network.",
                               "Existing development replay has already been inspected; no independent performance claim.",
                               "Only four real unknown replay species; descendants are not independent specimens.",
                               "All methods share the no-hit and cross-species tie review guard.",
                               "The 95% known-correct floor is selected on OOF scores, not guaranteed on replay.",
                               "Local features and hard-case learning are hypotheses, not established novel methods."]}
    save_json(ROOT / "cross_validation_audit.json", audits)
    write_tsv(ROOT / "replay_decisions.tsv", all_decisions)
    save_json(result_path, summary)
    return summary


if __name__ == "__main__":
    self_check()
    config = read_json(PROTOCOL_PATH)
    prepared_manifest = prepare_features(config)
    print(json.dumps({"prepared": prepared_manifest["rows"], "fold_counts": prepared_manifest["fold_counts"]}), flush=True)
    trained = run_training(config, prepared_manifest)
    print(json.dumps({"rule": trained["rule_baseline"], "models": {name: row["replay"] for name, row in trained["models"].items()}}, indent=2), flush=True)
