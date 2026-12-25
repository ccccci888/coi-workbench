"""Exploratory calibration with species-masked reference views and explicit tie rejection."""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import asdict
from itertools import product
import json
from pathlib import Path

from .baseline import OUT_FIELDS, digest, rank_species
from .benchmark import read_query_metadata
from .data import load_barcodes, save_json, write_tsv
from .experiment import evaluate, macro_species_rate
from .policy import Thresholds


def compact_prediction(prediction: dict) -> dict:
    fields = ["species", "genus", "reference_id", "bit_score", "identity_percent", "query_coverage_fraction"]
    return {**{key: value for key, value in prediction.items() if key != "candidates"},
            "candidates": [{key: row[key] for key in fields if key in row} for row in prediction["candidates"]]}


def mask_species_prediction(prediction: dict, species: str) -> dict:
    """Use a complete species pool; never remove only a single matching specimen."""
    if prediction.get("candidate_pool_complete") is not True:
        raise ValueError("Species masking requires a complete recorded candidate pool")
    candidates = [row for row in prediction["candidates"] if row["species"] != species]
    best = candidates[0] if candidates else None
    return {**prediction, "query_id": prediction["query_id"] + "__masked_species", "candidates": candidates,
            "candidate_species_count": len(candidates),
            "top_score_tied_species": [row["species"] for row in candidates if best and row["bit_score"] == best["bit_score"]],
            "masked_species": species}


def read_complete_pools(hits_path: Path, selected: dict[str, dict], reference: Path) -> dict[str, dict]:
    """Stream the 200+ MB alignment file, retaining only compact calibration-species hits."""
    taxonomy = {row.process_id: row for row in load_barcodes(reference)}
    pools = defaultdict(list)
    with hits_path.open(encoding="utf-8") as handle:
        for line in handle:
            identifier = line.partition("\t")[0]
            if identifier not in selected:
                continue
            values = line.rstrip("\n").split("\t")
            if len(values) != len(OUT_FIELDS):
                raise ValueError("Unexpected BLAST column count")
            row = dict(zip(OUT_FIELDS, values))
            reference_id = row["sseqid"].removeprefix("lcl|")
            if reference_id not in taxonomy:
                raise ValueError("Unrecognized reference sequence in recorded search")
            subject = taxonomy[reference_id]
            pools[identifier].append({"reference_id": reference_id, "species": subject.species, "genus": subject.genus,
                                      "bit_score": float(row["bitscore"]), "identity_percent": float(row["pident"]),
                                      "query_coverage_fraction": (abs(int(row["qend"]) - int(row["qstart"])) + 1) / int(row["qlen"])})
    result = {}
    for identifier, metadata in selected.items():
        ranked = rank_species(pools.get(identifier, []))
        best = ranked[0] if ranked else None
        result[identifier] = {"query_id": identifier, "query_length": metadata["query_length"],
                              "candidate_pool_complete": True, "candidate_species_count": len(ranked),
                              "top_score_tied_species": [row["species"] for row in ranked if best and row["bit_score"] == best["bit_score"]],
                              "candidates": ranked}
    return result


def prepare_hardcases(benchmark: Path, search: Path, reference: Path, protocol_path: Path, output: Path) -> dict:
    protocol = json.loads(protocol_path.read_text(encoding="utf-8"))
    original_manifest = json.loads((benchmark / "manifest.json").read_text(encoding="utf-8"))
    cache = json.loads((search / "search_manifest.json").read_text(encoding="utf-8"))
    for name, checksum in original_manifest["output_sha256"].items():
        if digest(benchmark / name) != checksum:
            raise ValueError("Original benchmark snapshot changed")
    for name, checksum in cache["output_sha256"].items():
        if digest(search / name) != checksum:
            raise ValueError("Original recorded search changed")
    sources = {"protocol_sha256": digest(protocol_path), "benchmark_manifest_sha256": digest(benchmark / "manifest.json"),
               "search_manifest_sha256": digest(search / "search_manifest.json"),
               "reference_sha256": digest(reference / "sequences.fasta"),
               "reference_metadata_sha256": digest(reference / "metadata.tsv")}
    for key in ["reference_sha256", "reference_metadata_sha256"]:
        if sources[key] != cache["inputs"][key]:
            raise ValueError("Hard-case reference differs from recorded search")
    manifest_path = output / "manifest.json"
    if manifest_path.exists():
        previous = json.loads(manifest_path.read_text(encoding="utf-8"))
        if previous["sources"] != sources:
            raise ValueError("Stage-three inputs changed; use a new output directory")
        for name, checksum in previous["output_sha256"].items():
            if digest(output / name) != checksum:
                raise ValueError(f"Stage-three input snapshot changed: {name}")
        return previous
    metadata = read_query_metadata(benchmark / "queries.tsv")
    predictions = json.loads((search / "predictions.json").read_text(encoding="utf-8"))
    index = {row["query_id"]: compact_prediction(row) for row in predictions}
    if set(index) != {row["query_id"] for row in metadata} or len(index) != len(predictions):
        raise ValueError("Original prediction identifiers do not match metadata")
    reference_rows = load_barcodes(reference)
    species_by_genus = defaultdict(set)
    for row in reference_rows:
        species_by_genus[row.genus].add(row.species)
    calibration_known = [row for row in metadata if row["fold"] == "calibration" and row["known_status"] == "known"]
    eligible = {row["query_id"]: row for row in calibration_known if len(species_by_genus[row["genus"]]) > 1}
    if not eligible:
        raise ValueError("No calibration species with congeneric reference alternatives")
    full_pools = read_complete_pools(search / "hits.tsv", eligible, reference)
    calibration, replay = [], []
    for row in metadata:
        case = {**row, "prediction": index[row["query_id"]],
                "calibration_kind": "known" if row["known_status"] == "known" else "real_unknown"}
        if row["fold"] == "calibration":
            calibration.append(case)
        else:
            replay.append(case)
    for identifier, row in sorted(eligible.items()):
        masked = mask_species_prediction(full_pools[identifier], row["species"])
        if any(hit["species"] == row["species"] for hit in masked["candidates"]):
            raise AssertionError("Own-species reference survived masking")
        calibration.append({**row, "query_id": masked["query_id"], "known_status": "unknown",
                            "unknown_stratum": "masked_congeneric_unknown", "calibration_kind": "masked_unknown",
                            "prediction": masked})
    if {row["parent_id"] for row in calibration} & {row["parent_id"] for row in replay}:
        raise AssertionError("Calibration and replay parents overlap")
    output.mkdir(parents=True, exist_ok=True)
    save_json(output / "calibration.json", calibration)
    save_json(output / "exploratory_replay.json", replay)
    manifest = {"protocol": protocol, "sources": sources,
                "calibration_cases": len(calibration), "replay_cases": len(replay),
                "calibration_cases_by_kind": dict(Counter(row["calibration_kind"] for row in calibration)),
                "masked_species": sorted({row["species"] for row in calibration if row["calibration_kind"] == "masked_unknown"}),
                "masked_parents": len({row["parent_id"] for row in calibration if row["calibration_kind"] == "masked_unknown"}),
                "masked_references_full_pool_species_min": min(len(value["candidates"]) for value in full_pools.values()),
                "masked_references_full_pool_species_max": max(len(value["candidates"]) for value in full_pools.values()),
                "output_sha256": {name: digest(output / name) for name in ["calibration.json", "exploratory_replay.json"]},
                "notes": ["No final-test queries or labels are loaded.",
                          "Masked cases reuse calibration parents; they do not add independent biological specimens.",
                          "Complete recorded hit pools are used, not the top-ten display list.",
                          "Original database E-value filtering is retained; this is post-search masking, not fresh smaller-database BLAST.",
                          "Replay has been inspected in stage two and is exploratory only."]}
    save_json(manifest_path, manifest)
    return manifest


def enriched_score(samples: list[dict], config: dict) -> tuple[dict, list[dict]]:
    if any(row["fold"] != "calibration" for row in samples):
        raise ValueError("Hard-case tuning accepts calibration cases only")
    _, decisions = evaluate(samples, config)
    by_id = {row["query_id"]: row for row in decisions}
    rates = {}
    for kind in ["known", "real_unknown", "masked_unknown"]:
        selected = [{**row, **by_id[row["query_id"]]} for row in samples if row["calibration_kind"] == kind]
        value = (lambda row: row["assigned_species"] == row["species"]) if kind == "known" else (lambda row: row["assigned_species"] is None)
        rates[kind] = macro_species_rate(selected, value)
        if rates[kind] is None:
            raise ValueError("Hard-case tuning requires known, real unknown and masked unknown cases")
    return {"known_correct_rate": rates["known"], "real_unknown_rejection_rate": rates["real_unknown"],
            "masked_unknown_rejection_rate": rates["masked_unknown"],
            "weighted_utility": 0.5 * rates["known"] + 0.25 * rates["real_unknown"] + 0.25 * rates["masked_unknown"]}, decisions


def fit_hard_policy(samples: list[dict], protocol: dict, *, use_margin: bool) -> tuple[dict, dict, list[dict]]:
    grid = []
    margins = protocol["species_margin_grid_fraction"] if use_margin else [0.0]
    for identity, coverage, margin in product(protocol["identity_grid_percent"], protocol["coverage_grid_fraction"], margins):
        config = {"kind": "tie_guard", "thresholds": asdict(Thresholds(identity, coverage, margin))}
        result, _ = enriched_score(samples, config)
        grid.append({**config["thresholds"], **result,
                     "feasible": result["known_correct_rate"] + 1e-12 >= protocol["minimum_known_calibration_correct_rate"]})
    feasible = [row for row in grid if row["feasible"]]
    if not feasible:
        raise ValueError("No policy satisfies the prespecified known-correct calibration floor")
    selected = max(feasible, key=lambda row: (round(row["weighted_utility"], 12), row["known_correct_rate"],
                                             -row["species_margin_fraction"], -row["identity_percent"], -row["coverage_fraction"]))
    return {"kind": "tie_guard", "thresholds": {key: selected[key] for key in Thresholds.__dataclass_fields__}}, selected, grid


def analyze_hardcases(cases: Path, stage2_policy_path: Path, output: Path) -> dict:
    manifest = json.loads((cases / "manifest.json").read_text(encoding="utf-8"))
    for name, checksum in manifest["output_sha256"].items():
        if digest(cases / name) != checksum:
            raise ValueError("Frozen hard-case input changed")
    calibration = json.loads((cases / "calibration.json").read_text(encoding="utf-8"))
    old = json.loads(stage2_policy_path.read_text(encoding="utf-8"))
    for key in ["reference_sha256", "reference_metadata_sha256"]:
        if old[key] != manifest["sources"][key]:
            raise ValueError("Stage-two policy reference does not match hard cases")
    fixed, fixed_fit, fixed_grid = fit_hard_policy(calibration, manifest["protocol"], use_margin=False)
    evidence, evidence_fit, evidence_grid = fit_hard_policy(calibration, manifest["protocol"], use_margin=True)
    policies = {"stage2_fixed": old["policies"]["fixed"],
                "tie_guard": {"kind": "tie_guard", "thresholds": old["policies"]["fixed"]["thresholds"]},
                "hard_fixed": fixed, "hard_evidence": evidence}
    output.mkdir(parents=True, exist_ok=True)
    package = {"stage": 3, "reference_sha256": old["reference_sha256"], "reference_metadata_sha256": old["reference_metadata_sha256"],
               "evaluated_query_length_bp": old["evaluated_query_length_bp"], "policies": policies,
               "hardcase_manifest_sha256": digest(cases / "manifest.json"), "stage2_policy_sha256": digest(stage2_policy_path),
               "scope": "Exploratory follow-up; final-test and external performance not established",
               "genus_evidence_only": True, "default_method": "tie_guard"}
    # Freeze calibration-selected policies before loading replay labels for scoring.
    save_json(output / "policies.json", package)
    replay = json.loads((cases / "exploratory_replay.json").read_text(encoding="utf-8"))
    if any(row["fold"] != "validation" for row in replay):
        raise ValueError("Replay file contains non-validation cases")
    scores, rows, calibrations = {}, [], {}
    for method, config in policies.items():
        calibrations[method], _ = enriched_score(calibration, config)
        scores[method], decisions = evaluate(replay, config)
        scores[method]["cross_species_tie_reviews"] = sum("cross_species_top_score_tie" in row["reasons"] for row in decisions)
        for row in decisions:
            rows.append({"method": method, **{key: json.dumps(value, ensure_ascii=False) if isinstance(value, (dict, list)) else value
                                             for key, value in row.items() if key != "thresholds"}})
    summary = {"scope": "Post-hoc exploratory replay of stage-two validation; not independent validation",
               "protocol": manifest["protocol"], "case_manifest": manifest,
               "calibration": calibrations, "replay": scores,
               "selected_fits": {"hard_fixed": fixed_fit, "hard_evidence": evidence_fit},
               "original_stage2_policy_sha256": digest(stage2_policy_path),
               "notes": ["Final test remains unused.",
                         "Any apparent gain needs evaluation on untouched final data after freezing the method.",
                         "Same-genus hints among tied candidates are not validated genus-level assignments.",
                         "The known-correct floor is enforced on calibration only, not guaranteed on replay or future data."]}
    save_json(output / "summary.json", summary)
    fields = list(dict.fromkeys(key for row in rows for key in row))
    write_tsv(output / "replay_decisions.tsv", rows, fields)
    write_tsv(output / "calibration_grid.tsv", [{"method": method, **row} for method, grid in [("hard_fixed", fixed_grid), ("hard_evidence", evidence_grid)] for row in grid])
    return summary
