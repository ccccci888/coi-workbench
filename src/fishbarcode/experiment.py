"""Tune on calibration species, compare frozen policies on inner validation species."""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import asdict
from itertools import product
import json
from pathlib import Path
import random
from statistics import mean

from .baseline import digest
from .benchmark import read_query_metadata
from .data import save_json, write_tsv
from .policy import Thresholds, apply_policy, length_bin


def macro_species_rate(rows: list[dict], value) -> float | None:
    by_species = defaultdict(list)
    for row in rows:
        by_species[row["species"]].append(float(value(row)))
    return mean(mean(values) for values in by_species.values()) if by_species else None


def metrics(rows: list[dict]) -> dict:
    known = [row for row in rows if row["known_status"] == "known"]
    unknown = [row for row in rows if row["known_status"] == "unknown"]
    assigned_known = [row for row in known if row["assigned_species"] is not None]
    correct = lambda row: row["assigned_species"] == row["species"]
    assigned = lambda row: row["assigned_species"] is not None
    known_rate = macro_species_rate(known, correct)
    unknown_rate = macro_species_rate(unknown, assigned)
    return {
        "queries": len(rows), "parents": len({row["parent_id"] for row in rows}),
        "known_queries": len(known), "unknown_queries": len(unknown),
        "known_species": len({row["species"] for row in known}),
        "unknown_species": len({row["species"] for row in unknown}),
        "known_correct_assignments": sum(correct(row) for row in known),
        "known_wrong_assignments": sum(assigned(row) and not correct(row) for row in known),
        "known_assigned_queries": len(assigned_known),
        "unknown_false_assignments": sum(assigned(row) for row in unknown),
        "known_correct_assignment_rate_micro": sum(correct(row) for row in known) / len(known) if known else None,
        "known_correct_assignment_rate_macro_species": known_rate,
        "known_assignment_coverage_macro_species": macro_species_rate(known, assigned),
        "known_assigned_accuracy_micro": sum(correct(row) for row in assigned_known) / len(assigned_known) if assigned_known else None,
        "unknown_false_assignment_rate_micro": sum(assigned(row) for row in unknown) / len(unknown) if unknown else None,
        "unknown_false_assignment_rate_macro_species": unknown_rate,
        "balanced_utility": 0.5 * (known_rate + 1 - unknown_rate) if known_rate is not None and unknown_rate is not None else None,
        "unknown_false_assignment_by_stratum_macro_species": {
            stratum: macro_species_rate([row for row in unknown if row["unknown_stratum"] == stratum], assigned)
            for stratum in ["congeneric_unknown", "novel_genus_unknown"]},
    }


def evaluate(samples: list[dict], config: dict) -> tuple[dict, list[dict]]:
    rows = [{**{key: row[key] for key in ["query_id", "parent_id", "species", "known_status", "unknown_stratum", "fold", "scenario", "query_length"]},
             **apply_policy(row["prediction"], config)} for row in samples]
    return metrics(rows), rows


def select_thresholds(samples: list[dict], protocol: dict, *, use_margin: bool) -> tuple[dict, dict, list[dict]]:
    if not samples or any(row["fold"] != "calibration" for row in samples):
        raise ValueError("Threshold selection accepts calibration samples only")
    margins = protocol["species_margin_grid_fraction"] if use_margin else [0.0]
    grid = []
    for identity, coverage, margin in product(protocol["identity_grid_percent"], protocol["coverage_grid_fraction"], margins):
        thresholds = Thresholds(identity, coverage, margin)
        config = {"kind": "fixed", "thresholds": asdict(thresholds)}
        score, _ = evaluate(samples, config)
        if score["balanced_utility"] is None:
            raise ValueError("Calibration needs known and unknown species")
        grid.append({**asdict(thresholds), **score})
    # This deterministic tie-break is fixed in the protocol before examining results.
    selected = max(grid, key=lambda row: (round(row["balanced_utility"], 12),
                                         row["known_correct_assignment_rate_macro_species"],
                                         -row["species_margin_fraction"], -row["identity_percent"], -row["coverage_fraction"]))
    config = {"kind": "fixed", "thresholds": {key: selected[key] for key in Thresholds.__dataclass_fields__}}
    return config, selected, grid


def fit_policies(samples: list[dict], protocol: dict) -> tuple[dict, list[dict], dict]:
    if any(row["fold"] != "calibration" for row in samples):
        raise ValueError("fit_policies must never receive validation samples")
    fixed, fixed_score, fixed_grid = select_thresholds(samples, protocol, use_margin=False)
    evidence, evidence_score, evidence_grid = select_thresholds(samples, protocol, use_margin=True)
    traces = [{"policy_family": "fixed", "length_bin": "all", **row} for row in fixed_grid]
    traces += [{"policy_family": "evidence", "length_bin": "all", **row} for row in evidence_grid]
    bounds = protocol["length_bin_upper_bounds_bp"]
    bins = sorted({length_bin(row["query_length"], bounds) for row in samples})
    adaptive = {"kind": "length_aware", "upper_bounds_bp": bounds, "bins": {}}
    changes = {}
    for label in bins:
        subset = [row for row in samples if length_bin(row["query_length"], bounds) == label]
        candidate, candidate_score, grid = select_thresholds(subset, protocol, use_margin=True)
        original_score, _ = evaluate(subset, evidence)
        gain = candidate_score["balanced_utility"] - original_score["balanced_utility"]
        adapt = gain + 1e-12 >= protocol["adaptive_min_calibration_gain"]
        adaptive["bins"][label] = candidate["thresholds"] if adapt else evidence["thresholds"]
        changes[label] = {"calibration_gain_over_global_evidence": gain, "adapted": adapt,
                          "candidate_thresholds": candidate["thresholds"],
                          "selected_thresholds": adaptive["bins"][label]}
        traces += [{"policy_family": "length_aware", "length_bin": label, **row} for row in grid]
    return {"top1": {"kind": "top1"}, "fixed": fixed, "evidence": evidence, "length_aware": adaptive}, traces, changes


def percentile(values: list[float], q: float) -> float:
    values = sorted(values)
    position = (len(values) - 1) * q
    lower = int(position)
    upper = min(lower + 1, len(values) - 1)
    return values[lower] * (upper - position) + values[upper] * (position - lower) if upper != lower else values[lower]


def paired_species_bootstrap(rows_a: list[dict], rows_b: list[dict], *, seed: int, replicates: int) -> dict:
    """Resample biological species, not the multiple simulated descendants."""
    ids_a = {row["query_id"] for row in rows_a}
    if ids_a != {row["query_id"] for row in rows_b}:
        raise ValueError("Paired comparison requires identical query IDs")
    by_a, by_b = defaultdict(list), defaultdict(list)
    for row in rows_a:
        by_a[(row["known_status"], row["species"])].append(row)
    for row in rows_b:
        by_b[(row["known_status"], row["species"])].append(row)
    differences = {"known": [], "unknown": []}
    for (status, species), group in sorted(by_a.items()):
        other = by_b[(status, species)]
        if status == "known":
            delta = mean(row["assigned_species"] == row["species"] for row in group) - mean(row["assigned_species"] == row["species"] for row in other)
        else:
            delta = mean(row["assigned_species"] is None for row in group) - mean(row["assigned_species"] is None for row in other)
        differences[status].append(delta)
    if not all(differences.values()) or replicates < 1:
        raise ValueError("Bootstrap needs known and unknown species and positive replicates")
    rng = random.Random(seed)
    draws = [0.5 * sum(mean(rng.choices(values, k=len(values))) for values in differences.values())
             for _ in range(replicates)]
    return {"balanced_utility_difference": 0.5 * sum(mean(values) for values in differences.values()),
            "descriptive_percentile_interval_95": [percentile(draws, 0.025), percentile(draws, 0.975)],
            "known_species_units": len(differences["known"]), "unknown_species_units": len(differences["unknown"]),
            "replicates": replicates,
            "caution": "Exploratory paired species bootstrap on a tiny convenience validation subset; not an external-generalization guarantee."}


def analyze_experiment(benchmark: Path, search: Path, output: Path) -> dict:
    manifest = json.loads((benchmark / "manifest.json").read_text(encoding="utf-8"))
    cached = json.loads((search / "search_manifest.json").read_text(encoding="utf-8"))
    for filename, checksum in manifest["output_sha256"].items():
        if digest(benchmark / filename) != checksum:
            raise ValueError(f"Benchmark changed: {filename}")
    for filename, checksum in cached["output_sha256"].items():
        if digest(search / filename) != checksum:
            raise ValueError(f"Search output changed: {filename}")
    if cached["inputs"]["query_sha256"] != manifest["output_sha256"]["queries.fasta"]:
        raise ValueError("Search and benchmark query hashes do not match")
    if cached["inputs"]["reference_sha256"] != manifest["source_sha256"]["reference/sequences.fasta"]:
        raise ValueError("Search and benchmark reference hashes do not match")
    metadata = read_query_metadata(benchmark / "queries.tsv")
    predictions = json.loads((search / "predictions.json").read_text(encoding="utf-8"))
    index = {row["query_id"]: row for row in predictions}
    if len(index) != len(predictions) or set(index) != {row["query_id"] for row in metadata}:
        raise ValueError("Prediction/query identifiers must match exactly")
    samples = [{**row, "prediction": index[row["query_id"]]} for row in metadata]
    folds = {fold: [row for row in samples if row["fold"] == fold] for fold in ["calibration", "validation"]}
    for key in ["parent_id", "species", "parent_sequence_group"]:
        if {row[key] for row in folds["calibration"]} & {row[key] for row in folds["validation"]}:
            raise ValueError(f"Development-fold leakage: {key}")
    protocol = manifest["protocol"]
    policies, traces, adaptations = fit_policies(folds["calibration"], protocol)
    output.mkdir(parents=True, exist_ok=True)
    # Policies are frozen and written before any internal validation labels are scored.
    package = {"protocol_version": protocol["protocol_version"], "reference_sha256": cached["inputs"]["reference_sha256"],
               "reference_metadata_sha256": cached["inputs"]["reference_metadata_sha256"],
               "benchmark_manifest_sha256": digest(benchmark / "manifest.json"), "policies": policies,
               "evaluated_query_length_bp": [min(row["query_length"] for row in samples), max(row["query_length"] for row in samples)],
               "calibration_adaptations": adaptations,
               "notes": ["Fitted using calibration fold only. Rejection means review required, not proof of a new species.",
                         "Species-score margin is (best bit score - best different-species runner-up score)/best bit score.",
                         "The observed runner-up is conditional on the recorded BLAST search settings.",
                         "No probability calibration or validated genus-level assignment is provided."]}
    save_json(output / "policies.json", package)
    write_tsv(output / "calibration_grid.tsv", [{key: json.dumps(value) if isinstance(value, dict) else value for key, value in row.items()} for row in traces])
    results, decisions, validation_rows, scenario_table = {}, [], {}, []
    scenarios = sorted(manifest["scenario_counts"])
    for method, config in policies.items():
        results[method] = {}
        for fold, subset in folds.items():
            score, rows = evaluate(subset, config)
            results[method][fold] = score
            if fold == "validation":
                validation_rows[method] = rows
                for scenario in scenarios:
                    scenario_score = metrics([row for row in rows if row["scenario"] == scenario])
                    scenario_table.append({"method": method, "scenario": scenario,
                                           **{key: value for key, value in scenario_score.items() if not isinstance(value, dict)}})
            for row in rows:
                decisions.append({"method": method, **{key: value for key, value in row.items() if key != "thresholds"},
                                  "reasons": ";".join(row["reasons"])})
    comparisons = {method: paired_species_bootstrap(rows, validation_rows["fixed"], seed=protocol["seed"],
                                                   replicates=protocol["bootstrap_replicates"])
                   for method, rows in validation_rows.items() if method != "fixed"}
    summary = {"scope": "Development internal validation only; final test partitions remain unevaluated",
               "protocol": protocol, "fold_counts": manifest["fold_counts"],
               "total_simulated_and_original_queries": manifest["total_queries"],
               "shared_derived_sequence_groups_across_folds": manifest["shared_derived_sequence_groups_across_folds"],
               "search_elapsed_seconds": cached["run"]["elapsed_search_seconds"],
               "results": results, "comparisons_to_fixed": comparisons, "calibration_adaptations": adaptations,
               "reference_sha256": cached["inputs"]["reference_sha256"],
               "benchmark_manifest_sha256": digest(benchmark / "manifest.json"),
               "search_manifest_sha256": digest(search / "search_manifest.json"),
               "metric_definition": "Macro-average queries within each species, then species within known/unknown; balanced utility = 0.5*(known correct assignment + unknown rejection).",
               "limitations": ["Only four unknown validation species, two congeneric and two novel-genus; simulated descendants do not increase this biological sample size.",
                               "One window per length and substitutions only; no indels or empirical sequencing-error model.",
                               "Final test, external dataset, genus-level decision accuracy and posterior probabilities have not been evaluated.",
                               "Convenience reference contains only 80 species and excludes cross-species exact-sequence conflicts."]}
    save_json(output / "summary.json", summary)
    write_tsv(output / "decisions.tsv", decisions)
    write_tsv(output / "validation_by_scenario.tsv", scenario_table)
    return summary
