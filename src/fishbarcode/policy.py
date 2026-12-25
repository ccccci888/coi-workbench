"""Transparent species-assignment gates; rejected queries require further review."""
from __future__ import annotations

from dataclasses import asdict, dataclass
import json
from pathlib import Path


@dataclass(frozen=True)
class Thresholds:
    identity_percent: float
    coverage_fraction: float
    species_margin_fraction: float = 0.0

    def __post_init__(self):
        if not (0 <= self.identity_percent <= 100 and 0 <= self.coverage_fraction <= 1
                and 0 <= self.species_margin_fraction <= 1):
            raise ValueError("Thresholds outside valid ranges")


def evidence(prediction: dict) -> dict:
    candidates = prediction["candidates"]
    best = candidates[0] if candidates else None
    if len({row["species"] for row in candidates}) != len(candidates):
        raise ValueError("Candidates must contain distinct species")
    margin = None
    if len(candidates) >= 2 and candidates[0]["bit_score"] > 0:
        margin = (candidates[0]["bit_score"] - candidates[1]["bit_score"]) / candidates[0]["bit_score"]
        if margin < 0:
            raise ValueError("Candidates are not sorted by descending score")
    return {"best": best, "species_margin_fraction": margin, "query_length": prediction["query_length"]}


def decide(prediction: dict, thresholds: Thresholds | None) -> dict:
    facts = evidence(prediction)
    best = facts["best"]
    reasons = []
    if best is None:
        reasons.append("no_hit_under_search_settings")
    elif thresholds is not None:
        if best["identity_percent"] + 1e-9 < thresholds.identity_percent:
            reasons.append("identity_below_threshold")
        if best["query_coverage_fraction"] + 1e-9 < thresholds.coverage_fraction:
            reasons.append("query_coverage_below_threshold")
        if thresholds.species_margin_fraction > 0:
            if facts["species_margin_fraction"] is None:
                reasons.append("runner_up_not_observed")
            elif facts["species_margin_fraction"] + 1e-9 < thresholds.species_margin_fraction:
                reasons.append("species_score_margin_below_threshold")
    accepted = best is not None and not reasons
    return {"query_id": prediction["query_id"], "status": "species_assigned" if accepted else "review_required",
            "assigned_species": best["species"] if accepted else None,
            "candidate_species": best["species"] if best else None,
            "candidate_genus": best["genus"] if best else None,
            "identity_percent": best["identity_percent"] if best else None,
            "query_coverage_fraction": best["query_coverage_fraction"] if best else None,
            "species_margin_fraction": facts["species_margin_fraction"], "reasons": reasons,
            "thresholds": asdict(thresholds) if thresholds else None}


def length_bin(length: int, upper_bounds: list[int]) -> str:
    if length < 1 or upper_bounds != sorted(set(upper_bounds)):
        raise ValueError("Invalid query length or length bins")
    for bound in upper_bounds:
        if length < bound:
            return f"lt_{bound}"
    return f"ge_{upper_bounds[-1]}" if upper_bounds else "all"


def apply_policy(prediction: dict, config: dict) -> dict:
    if config["kind"] == "top1":
        return decide(prediction, None)
    if config["kind"] == "tie_guard":
        return guarded_decision(prediction, Thresholds(**config["thresholds"]))
    if config["kind"] == "fixed":
        thresholds = config["thresholds"]
    elif config["kind"] == "length_aware":
        thresholds = config["bins"][length_bin(prediction["query_length"], config["upper_bounds_bp"])]
    else:
        raise ValueError(f"Unknown policy kind: {config['kind']}")
    return decide(prediction, Thresholds(**thresholds))


def guarded_decision(prediction: dict, thresholds: Thresholds) -> dict:
    """A zero numeric margin must never turn cross-species equal scores into a unique ID."""
    decision = decide(prediction, thresholds)
    candidates = prediction["candidates"]
    if not candidates:
        return {**decision, "candidate_species_options": [], "shared_candidate_genus": None,
                "genus_evidence_only": True}
    top_score = candidates[0]["bit_score"]
    observed = {row["species"] for row in candidates if abs(row["bit_score"] - top_score) <= 1e-9}
    reported = set(prediction.get("top_score_tied_species", []))
    displayed_species = {row["species"] for row in candidates}
    if reported and (not observed.issubset(reported) or reported & displayed_species != observed):
        raise ValueError("Reported top-score ties contradict the candidate list")
    options = sorted(reported or observed)
    if len(options) > 1:
        decision["assigned_species"] = None
        decision["status"] = "review_required"
        decision["candidate_species"] = None
        decision["reasons"].append("cross_species_top_score_tie")
    genera = {name.split()[0] for name in options}
    shared = next(iter(genera)) if len(genera) == 1 else None
    decision["candidate_genus"] = shared
    return {**decision, "candidate_species_options": options,
            "shared_candidate_genus": shared, "genus_evidence_only": True}


def apply_saved_policy(search_directory: Path, policy_path: Path, method: str | None, output: Path) -> dict:
    """Apply frozen development rules only to the exact reference library they were fitted for."""
    from .data import save_json
    from .baseline import digest

    package = json.loads(policy_path.read_text(encoding="utf-8"))
    run = json.loads((search_directory / "run.json").read_text(encoding="utf-8"))
    method = method or package.get("default_method", "fixed")
    for key in ["reference_sha256", "reference_metadata_sha256"]:
        if package[key] != run[key]:
            raise ValueError("Policy and search reference library do not match")
    if method not in package["policies"]:
        raise ValueError(f"Unknown saved policy: {method}")
    predictions = json.loads((search_directory / "predictions.json").read_text(encoding="utf-8"))
    if len(predictions) != run["query_count"] or len({row["query_id"] for row in predictions}) != len(predictions):
        raise ValueError("Prediction count/identifiers inconsistent with run manifest")
    decisions = []
    lower, upper = package["evaluated_query_length_bp"]
    for prediction in predictions:
        decision = apply_policy(prediction, package["policies"][method])
        if not lower <= prediction["query_length"] <= upper:
            decision["assigned_species"] = None
            decision["status"] = "review_required"
            decision["reasons"].append("query_length_outside_development_evaluated_range")
        decisions.append(decision)
    result = {"policy_method": method, "policy_sha256": digest(policy_path),
              "reference_sha256": run["reference_sha256"],
              "decisions": decisions,
              "notes": ["Experimental development rule, not a calibrated probability or externally validated identification.",
                        "Review required does not establish that a query is a novel species.",
                        "Input must already be a compatible COI barcode; this rule does not verify marker identity."]}
    save_json(output, result)
    return result
