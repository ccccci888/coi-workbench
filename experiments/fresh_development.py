"""Staged, frozen development experiment on unused genera. No product code changes."""
from __future__ import annotations

from collections import Counter, defaultdict
from copy import deepcopy
import argparse
import csv
from importlib.metadata import version
import json
import math
from pathlib import Path
import shutil
import tempfile
import time

from Bio.Seq import Seq
import joblib
import numpy as np
from sklearn.pipeline import Pipeline

import learned_pilot as pilot
from fishbarcode.baseline import OUT_FIELDS, build_database, digest, executable, invoke
from fishbarcode.benchmark import mutate_fragment, seeded_random
from fishbarcode.data import load_barcodes, save_json, sequence_group, write_barcodes, write_tsv
from fishbarcode.experiment import macro_species_rate, metrics
from fishbarcode.hardcases import compact_prediction, mask_species_prediction, read_complete_pools
from fishbarcode.policy import Thresholds, guarded_decision
from fishbarcode.split import connected_groups, order_key

ROOT = Path("artifacts/fresh_development")
PROTOCOL = Path("experiments/fresh_development_protocol.json")


def read(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def prepare():
    protocol = read(PROTOCOL)
    inputs = {"protocol": digest(PROTOCOL), "processed_fasta": digest(Path("data/processed/sequences.fasta")),
              "processed_metadata": digest(Path("data/processed/metadata.tsv")),
              "old_split_manifest": digest(Path("data/splits/split_manifest.json")),
              "pilot_runner": digest(Path("experiments/learned_pilot.py"))}
    destination = ROOT / "panel_manifest.json"
    if destination.exists():
        previous = read(destination)
        if previous["inputs"] != inputs:
            raise ValueError("Frozen fresh-development inputs changed")
        for name, checksum in previous["file_sha256"].items():
            if digest(ROOT / name) != checksum:
                raise ValueError(f"Frozen panel changed: {name}")
        return previous
    original = read("data/splits/split_manifest.json")
    used_species = set().union(*(set(names) for names in original["species_assignment"].values()))
    used_genera = {name.split()[0] for name in used_species}
    records = [row for row in load_barcodes(Path("data/processed")) if row.genus not in used_genera]
    species_groups = defaultdict(list)
    for group in connected_groups(records):
        if len({row.species for row in group}) != 1:
            raise ValueError("Unresolved specimen/sequence-group labels")
        species_groups[group[0].species].append(min(group, key=lambda row: row.process_id))
    eligible = {name: groups for name, groups in species_groups.items() if len(groups) >= 3}
    genera = defaultdict(list)
    for name in eligible:
        genera[name.split()[0]].append(name)
    seed = protocol["seed"]
    rank = lambda label, names: sorted(names, key=lambda name: order_key(seed, label + ":" + name))
    triple = rank("triple", [genus for genus, names in genera.items() if len(names) >= 3])[:protocol["panel"]["triple_genera"]]
    pair = rank("pair", [genus for genus, names in genera.items() if len(names) >= 2 and genus not in triple])[:protocol["panel"]["pair_genera"]]
    novel = rank("novel", set(genera) - set(triple) - set(pair))[:protocol["panel"]["novel_unknown_genera"]]
    if any(len(names) != protocol["panel"][key] for key, names in [("triple_genera", triple), ("pair_genera", pair), ("novel_unknown_genera", novel)]):
        raise ValueError("Insufficient eligible genera for frozen design")
    assignment, fold_map, genus_category = {}, {}, {}
    for category, names in [("triple", triple), ("pair", pair), ("novel", novel)]:
        for i, genus in enumerate(names):
            genus_category[genus] = category
            fold_map[genus] = "calibration" if i < len(names) // 2 else "validation"
            selected = rank("species:" + genus, genera[genus])[:3 if category == "triple" else 2 if category == "pair" else 1]
            for j, species in enumerate(selected):
                assignment[species] = "known" if category != "novel" and j < 2 else "unknown"
    reference, parents, membership = [], [], []
    for species, status in sorted(assignment.items()):
        groups = sorted(eligible[species], key=lambda row: order_key(seed, "group:" + row.sequence_group))
        chosen = groups[:3 if status == "known" else 2]
        for i, row in enumerate(chosen):
            role = "reference" if status == "known" and i < 2 else "query"
            (reference if role == "reference" else parents).append(row)
            membership.append({"process_id": row.process_id, "sample_id": row.sample_id, "sequence_group": row.sequence_group,
                               "species": species, "genus": row.genus, "role": role, "known_status": status,
                               "fold": fold_map[row.genus], "genus_category": genus_category[row.genus]})
    for field in ["process_id", "sample_id", "sequence_group"]:
        if {getattr(row, field) for row in reference} & {getattr(row, field) for row in parents}:
            raise ValueError(f"Reference/query leakage: {field}")
    write_barcodes(ROOT / "reference", reference)
    write_barcodes(ROOT / "parents", parents)
    write_tsv(ROOT / "membership.tsv", membership)
    metadata, sequences = [], []
    for parent in sorted(parents, key=lambda row: row.process_id):
        status = assignment[parent.species]
        common = {"parent_id": parent.process_id, "sample_id": parent.sample_id, "species": parent.species,
                  "genus": parent.genus, "known_status": status, "fold": fold_map[parent.genus],
                  "genus_category": genus_category[parent.genus],
                  "unknown_stratum": "known" if status == "known" else "congeneric_unknown" if parent.genus in triple else "novel_genus_unknown",
                  "calibration_kind": "known" if status == "known" else "real_unknown",
                  "parent_sequence_group": parent.sequence_group}
        def add(sequence, length, start, end, orientation, rate, count):
            identifier = f"{parent.process_id}__{length}_sub{round(100 * rate):02d}"
            metadata.append({"query_id": identifier, **common, "scenario": f"{length}_sub{round(100*rate):02d}",
                             "query_length": len(sequence), "source_start": start, "source_end": end,
                             "orientation": orientation, "substitutions_added": count,
                             "derived_group": sequence_group(sequence)})
            sequences.append((identifier, sequence))
        add(parent.sequence, "full", 0, len(parent.sequence), "+", 0, 0)
        for length in protocol["fragment_lengths_bp"]:
            rng = seeded_random(seed, f"window:{parent.process_id}:{length}")
            start = rng.randrange(len(parent.sequence) - length + 1)
            fragment = parent.sequence[start:start + length]
            orientation = "-" if rng.randrange(2) else "+"
            if orientation == "-":
                fragment = str(Seq(fragment).reverse_complement())
            positions = [i for i, base in enumerate(fragment) if base in "ACGT"]
            rng.shuffle(positions)
            changes = {i: rng.choice([base for base in "ACGT" if base != fragment[i]]) for i in positions}
            for rate in protocol["substitution_rates"]:
                count = round(length * rate)
                add(mutate_fragment(fragment, positions, changes, count), length, start, start + length, orientation, rate, count)
    ROOT.mkdir(parents=True, exist_ok=True)
    with (ROOT / "queries.fasta").open("w", encoding="ascii", newline="\n") as handle:
        for identifier, sequence in sequences:
            handle.write(f">{identifier}\n{sequence}\n")
    write_tsv(ROOT / "queries.tsv", metadata)
    selected_genera = set(fold_map)
    if selected_genera & used_genera:
        raise AssertionError("Previously used genus entered fresh development")
    for key in ["genus", "species", "parent_id", "sample_id", "parent_sequence_group"]:
        a = {row[key] for row in metadata if row["fold"] == "calibration"}
        b = {row[key] for row in metadata if row["fold"] == "validation"}
        if a & b:
            raise ValueError(f"Outer-fold overlap: {key}")
    statistics = {}
    for fold in ["calibration", "validation"]:
        rows = [row for row in metadata if row["fold"] == fold]
        statistics[fold] = {"queries": len(rows), "parents": len({row["parent_id"] for row in rows}),
                            "known_species": len({row["species"] for row in rows if row["known_status"] == "known"}),
                            "unknown_species": len({row["species"] for row in rows if row["known_status"] == "unknown"}),
                            "genera": len({row["genus"] for row in rows})}
    derived = defaultdict(set)
    for row in metadata:
        derived[row["derived_group"]].add(row["fold"])
    files = ["reference/sequences.fasta", "reference/metadata.tsv", "parents/sequences.fasta", "parents/metadata.tsv", "membership.tsv", "queries.fasta", "queries.tsv"]
    manifest = {"protocol": protocol, "inputs": inputs, "excluded_old_species": len(used_species), "excluded_old_genera": len(used_genera),
                "selected_species": len(assignment), "selected_genera": len(fold_map), "reference_sequences": len(reference),
                "reference_species": sum(status == "known" for status in assignment.values()),
                "folds": statistics, "genus_fold": fold_map, "genus_category": genus_category,
                "species_status": assignment, "shared_derived_groups_between_folds": sum(len(folds)>1 for folds in derived.values()),
                "file_sha256": {name: digest(ROOT / name) for name in files},
                "notes": ["No original final query file opened.", "Shared fixed reference includes annotated taxa for retrieval; query genera, not all reference information, are disjoint across fitting/evaluation."]}
    save_json(ROOT / "panel_manifest.json", manifest)
    save_json(ROOT / "protocol_snapshot.json", protocol)
    return manifest


def search():
    manifest = prepare()
    record = ROOT / "search/run.json"
    if record.exists():
        previous = read(record)
        if (previous["query_sha256"] != digest(ROOT / "queries.fasta") or previous["hits_sha256"] != digest(ROOT / "search/hits.tsv")
                or previous["panel_sha256"] != digest(ROOT / "panel_manifest.json")):
            raise ValueError("Search snapshot changed")
        return previous
    database = ROOT / "blastdb/reference"
    build = build_database(ROOT / "reference", database)
    output = ROOT / "search"
    output.mkdir(exist_ok=True)
    program = executable("blastn")
    command = [program, "-task", "blastn", "-query", "queries.fasta", "-db", "reference", "-out", "hits.tsv",
               "-outfmt", "6 " + " ".join(OUT_FIELDS), "-word_size", "7", "-dust", "no", "-soft_masking", "false",
               "-strand", "both", "-evalue", "1e-5", "-max_hsps", "1", "-max_target_seqs", str(manifest["reference_sequences"]), "-num_threads", "2"]
    with tempfile.TemporaryDirectory(prefix="fish-fresh-") as temporary:
        stage = Path(temporary)
        shutil.copyfile(ROOT / "queries.fasta", stage / "queries.fasta")
        for item in build["database_files"]:
            shutil.copyfile(database.parent / item["filename"], stage / item["filename"])
        started = time.perf_counter()
        invoke(command, timeout=600, cwd=stage)
        elapsed = time.perf_counter() - started
        shutil.copyfile(stage / "hits.tsv", output / "hits.tsv")
    result = {"command": [Path(program).name, *command[1:]], "tool_version": invoke([program,"-version"]).strip(),
              "elapsed_seconds": elapsed, "query_sha256": digest(ROOT / "queries.fasta"),
              "hits_sha256": digest(output / "hits.tsv"), "panel_sha256": digest(ROOT / "panel_manifest.json")}
    save_json(record, result)
    return result


def features():
    panel = prepare()
    recorded = read(ROOT / "search/run.json")
    if recorded["hits_sha256"] != digest(ROOT / "search/hits.tsv") or recorded["panel_sha256"] != digest(ROOT / "panel_manifest.json"):
        raise ValueError("Search or panel snapshot changed")
    destination = ROOT / "feature_manifest.json"
    inputs = {"panel": digest(ROOT / "panel_manifest.json"), "search": digest(ROOT / "search/run.json"),
              "protocol": digest(PROTOCOL), "feature_implementation": digest(Path("experiments/learned_pilot.py"))}
    if destination.exists():
        previous = read(destination)
        if previous["inputs"] != inputs:
            raise ValueError("Frozen feature inputs changed")
        for name, checksum in previous["file_sha256"].items():
            if digest(ROOT / name) != checksum:
                raise ValueError("Frozen feature output changed")
        return previous
    with (ROOT / "queries.tsv").open(encoding="utf-8", newline="") as handle:
        metadata = list(csv.DictReader(handle, delimiter="\t"))
    for row in metadata:
        row["query_length"] = int(row["query_length"])
    print("Streaming complete candidate pools and projected local alignments...", flush=True)
    pools = read_complete_pools(ROOT / "search/hits.tsv", {row["query_id"]: row for row in metadata}, ROOT / "reference")
    cases, needed = [], defaultdict(set)
    for row in metadata:
        prediction = pools[row["query_id"]]
        cases.append((row, prediction))
        if row["fold"] == "calibration" and row["known_status"] == "known":
            masked = mask_species_prediction(prediction, row["species"])
            assert all(hit["species"] != row["species"] for hit in masked["candidates"])
            cases.append(({**row, "query_id": masked["query_id"], "known_status": "unknown",
                           "unknown_stratum": "masked_congeneric_unknown", "calibration_kind": "masked_unknown"}, masked))
    for row, prediction in cases:
        identifier = row["query_id"].removesuffix("__masked_species")
        needed[identifier].update(hit["reference_id"] for hit in prediction["candidates"][:2])
    alignments = {}
    with (ROOT / "search/hits.tsv").open(encoding="utf-8") as handle:
        for line in handle:
            early = line.split("\t", 2)
            identifier, subject = early[0], early[1].removeprefix("lcl|")
            if subject not in needed.get(identifier, ()):
                continue
            hsp = dict(zip(OUT_FIELDS, line.rstrip("\n").split("\t"), strict=True))
            alignments[(identifier, subject)] = {key: hsp[key] for key in ["qstart", "qend", "qseq", "sseq"]}
    prepared = defaultdict(list)
    for row, prediction in cases:
        identifier = row["query_id"].removesuffix("__masked_species")
        top2 = prediction["candidates"][:2]
        hsps = [alignments[(identifier, hit["reference_id"])] for hit in top2] + [None] * (2 - len(top2))
        values = pilot.extract_features(prediction, *hsps, panel["protocol"])
        assert np.isfinite(list(values.values())).all()
        safe = guarded_decision(prediction, Thresholds(0, 0))
        eligible = safe["assigned_species"] is not None
        reduced = compact_prediction(prediction)
        reduced["candidates"] = reduced["candidates"][:10]
        # No validation truth comparisons here. The verifier training loader opens calibration.json only.
        case = {**row, "features": values, "eligible": eligible,
                "top_species": prediction["candidates"][0]["species"] if top2 else None, "prediction": reduced}
        if row["fold"] == "calibration":
            case["target"] = int(eligible and row["known_status"] == "known" and safe["assigned_species"] == row["species"])
        prepared[row["fold"]].append(case)
    assert len(prepared["calibration"]) == 1800 and len(prepared["validation"]) == 1200
    assert len({row["query_id"] for rows in prepared.values() for row in rows}) == 3000
    for fold, rows in prepared.items():
        save_json(ROOT / f"{fold}.json", rows)
    result = {"inputs": inputs, "rows": {fold: len(rows) for fold, rows in prepared.items()},
              "file_sha256": {f"{fold}.json": digest(ROOT / f"{fold}.json") for fold in prepared},
              "validation_target_computed": False}
    save_json(destination, result)
    return result


def genus_folds(calibration, protocol):
    assert all(row["fold"] == "calibration" for row in calibration)
    result = {}
    for category in ["triple", "pair", "novel"]:
        genera = {row["genus"] for row in calibration if row["genus_category"] == category}
        assert len(genera) == 15
        ordered = sorted(genera, key=lambda genus: order_key(protocol["seed"], "inner:" + genus))
        result.update({genus: i % 3 for i, genus in enumerate(ordered)})
    return result


def fit(model, x, y, weights):
    assert set(y) == {0, 1} and np.isfinite(x).all() and np.isfinite(weights).all()
    if isinstance(model, Pipeline):
        model.fit(x, y, classifier__sample_weight=weights)
    else:
        model.fit(x, y, sample_weight=weights)


def rule_rows(rows, identity, coverage):
    output = []
    for row in rows:
        decision = guarded_decision(row["prediction"], Thresholds(identity, coverage))
        output.append({**{key: row[key] for key in ["query_id", "parent_id", "species", "genus", "genus_category", "known_status", "unknown_stratum", "fold", "scenario", "query_length"]},
                       **decision})
    return output


def brief(score):
    return {"known_correct": score["known_correct_assignment_rate_macro_species"],
            "unknown_false": score["unknown_false_assignment_rate_macro_species"], "balanced_utility": score["balanced_utility"]}


def select_operating_point(grid, floor, *, learned):
    feasible = [row for row in grid if row["known_correct"] + 1e-12 >= floor]
    if not feasible:
        raise ValueError("No prespecified operating point meets calibration retention floor")
    if learned:
        tie = lambda row: (-abs(row["threshold"] - 0.5), -row["threshold"])
    else:
        tie = lambda row: (-row["identity"], -row["coverage"])
    return max(feasible, key=lambda row: (round(row["balanced_utility"], 12), row["known_correct"], *tie(row)))


def train():
    features()
    if (ROOT / "training_manifest.json").exists():
        raise FileExistsError("Frozen training already exists; preserve it and run evaluate")
    protocol = read(PROTOCOL)
    calibration = read(ROOT / "calibration.json")
    assert all(row["fold"] == "calibration" for row in calibration)
    originals = [row for row in calibration if row["calibration_kind"] != "masked_unknown"]
    original_indices = [i for i, row in enumerate(calibration) if row["calibration_kind"] != "masked_unknown"]
    ceiling = macro_species_rate([row for row in originals if row["known_status"] == "known"], lambda row: row["target"])
    floor = protocol["known_retention_of_retrievable"] * ceiling
    folds = genus_folds(calibration, protocol)
    save_json(ROOT / "genus_folds.json", folds)
    grid = [{"identity": identity, "coverage": coverage, **brief(metrics(rule_rows(originals, identity, coverage)))}
            for identity in protocol["rule_identity_grid"] for coverage in protocol["rule_coverage_grid"]]
    tuned = select_operating_point(grid, floor, learned=False)
    rules = {"rule_transferred": {"identity": 95.0, "coverage": 0.8}, "rule_tuned": tuned}
    write_tsv(ROOT / "rule_threshold_grid.tsv", grid)
    save_json(ROOT / "rules.json", rules)
    models, audits = {}, []
    (ROOT / "models").mkdir(exist_ok=True)
    for specification in protocol["models"]:
        name, hard = specification["name"], specification["hard_cases"]
        names = protocol["base_features"] + (protocol["local_features"] if specification["features"] == "local" else [])
        x = np.array([[row["features"][key] for key in names] for row in calibration], dtype=float)
        y = np.array([row["target"] for row in calibration])
        oof = np.full(len(calibration), np.nan)
        start = time.perf_counter()
        for fold in range(3):
            training = [i for i, row in enumerate(calibration) if folds[row["genus"]] != fold and (hard or row["calibration_kind"] != "masked_unknown")]
            held = [i for i, row in enumerate(calibration) if folds[row["genus"]] == fold]
            a, b = {calibration[i]["genus"] for i in training}, {calibration[i]["genus"] for i in held}
            assert not a & b
            model = pilot.make_model(specification, protocol)
            weights = pilot.fitting_weights([calibration[i] for i in training], hard)
            fit(model, x[training], y[training], weights)
            oof[held] = pilot.score_model(model, x[held])
            audits.append({"model": name, "fold": fold, "training_genera": sorted(a), "held_genera": sorted(b),
                           "training_cases": len(training), "held_cases": len(held), "weight_sum": float(weights.sum()),
                           "training_kind_counts": dict(Counter(calibration[i]["calibration_kind"] for i in training))})
        assert np.isfinite(oof).all()
        score_grid = [{"threshold": float(t), **brief(metrics(pilot.decision_rows(originals, oof[original_indices], float(t))))}
                      for t in np.linspace(0, 1, 101)]
        selected = select_operating_point(score_grid, floor, learned=True)
        indices = [i for i, row in enumerate(calibration) if hard or row["calibration_kind"] != "masked_unknown"]
        final = pilot.make_model(specification, protocol)
        fit(final, x[indices], y[indices], pilot.fitting_weights([calibration[i] for i in indices], hard))
        path = ROOT / "models" / f"{name}.joblib"
        joblib.dump({"model": final, "features": names, "threshold": selected["threshold"],
                     "feature_manifest_sha256": digest(ROOT / "feature_manifest.json"),
                     "reference_sha256": digest(ROOT / "reference/sequences.fasta"),
                     "scope": "Research candidate verifier; scores are not calibrated probabilities."}, path)
        restored = joblib.load(path)
        np.testing.assert_allclose(pilot.score_model(final, x), pilot.score_model(restored["model"], x), atol=1e-12, rtol=1e-12)
        parameters = ({"coefficients": dict(zip(names, final.named_steps["classifier"].coef_[0].tolist())),
                       "scale": final.named_steps["scale"].scale_.tolist(), "mean": final.named_steps["scale"].mean_.tolist()}
                      if isinstance(final, Pipeline) else {"trees": len(final.estimators_), "importance": dict(zip(names, final.feature_importances_.tolist()))})
        models[name] = {"specification": specification, "features": names, "threshold": selected["threshold"],
                        "oof_operating_point": selected, "training_cases": len(indices), "training_positives": int(y[indices].sum()),
                        "seconds": time.perf_counter() - start, "model_sha256": digest(path), "parameters": parameters,
                        "reload_verified": True}
        write_tsv(ROOT / f"{name}_threshold_grid.tsv", score_grid)
        write_tsv(ROOT / f"{name}_oof.tsv", [{"query_id": row["query_id"], "genus": row["genus"], "inner_fold": folds[row["genus"]],
                                             "kind": row["calibration_kind"], "target": row["target"], "score": float(oof[i])}
                                            for i, row in enumerate(calibration)])
        print(f"Frozen {name}: {len(indices)} fitting cases, {len(names)} features, threshold {selected['threshold']:.2f}", flush=True)
    save_json(ROOT / "cross_validation_audit.json", audits)
    shutil.copyfile(__file__, ROOT / "runner_snapshot.py")
    result = {"protocol_sha256": digest(PROTOCOL), "feature_manifest_sha256": digest(ROOT / "feature_manifest.json"),
              "runner_sha256": digest(ROOT / "runner_snapshot.py"), "pilot_runner_sha256": digest(Path("experiments/learned_pilot.py")),
              "known_retrieval_ceiling_calibration": ceiling, "known_correct_floor": floor,
              "calibration_cases": len(calibration), "common_operating_point_cases": len(originals),
              "models": models, "rules": rules,
              "versions": {name: version(name) for name in ["scikit-learn", "numpy", "scipy", "joblib"]},
              "validation_scored": False,
              "file_sha256": {name: digest(ROOT / name) for name in ["rules.json", "genus_folds.json", "cross_validation_audit.json"]}}
    save_json(ROOT / "training_manifest.json", result)
    return {"models_frozen": len(models), "validation_scored": False, "known_retrieval_ceiling": ceiling, "floor": floor}


def genus_bootstrap(a, b, protocol):
    assert {row["query_id"] for row in a} == {row["query_id"] for row in b}
    a = sorted(a, key=lambda row: row["query_id"])
    b = sorted(b, key=lambda row: row["query_id"])
    grouped = defaultdict(list)
    for left, right in zip(a, b, strict=True):
        assert left["species"] == right["species"] and left["known_status"] == right["known_status"]
        if left["known_status"] == "known":
            difference = int(left["assigned_species"] == left["species"]) - int(right["assigned_species"] == right["species"])
        else:
            difference = int(left["assigned_species"] is None) - int(right["assigned_species"] is None)
        grouped[(left["genus_category"], left["genus"], left["known_status"], left["species"])].append(difference)
    per_genus = defaultdict(lambda: defaultdict(list))
    for (category, genus, status, species), values in grouped.items():
        per_genus[(category, genus)][status].append(float(np.mean(values)))
    categories = {}
    for category in ["triple", "pair", "novel"]:
        names = sorted(genus for c, genus in per_genus if c == category)
        assert len(names) == 15
        categories[category] = np.array([[np.mean(per_genus[(category, genus)][status]) if per_genus[(category, genus)][status] else 0
                                          for status in ["known", "unknown"]] for genus in names])
    rng = np.random.default_rng(protocol["seed"])
    draws = []
    for _ in range(protocol["bootstrap_replicates"]):
        means = {category: matrix[rng.integers(0, len(matrix), len(matrix))].mean(axis=0) for category, matrix in categories.items()}
        # Each triple/pair genus has two known species; each triple/novel genus has one unknown.
        known = (means["triple"][0] + means["pair"][0]) / 2
        rejected = (means["triple"][1] + means["novel"][1]) / 2
        draws.append(0.5 * (known + rejected))
    actual = metrics(a)["balanced_utility"] - metrics(b)["balanced_utility"]
    from_clusters = 0.25 * (categories["triple"][:, 0].mean() + categories["pair"][:, 0].mean()
                            + categories["triple"][:, 1].mean() + categories["novel"][:, 1].mean())
    assert abs(actual - from_clusters) < 1e-12
    return {"balanced_utility_difference": actual, "percentile_interval_95": np.quantile(draws, [0.025, 0.975]).tolist(),
            "replicates": len(draws), "genus_clusters": 45, "resampling": "Paired genera, stratified triple/pair/novel; all descendants together",
            "caution": "Prespecified within-collection development comparison, not external generalization or a multiple-comparison-adjusted claim."}


def evaluate():
    features()
    if (ROOT / "summary.json").exists():
        raise FileExistsError("Validation already evaluated; preserve recorded results")
    frozen = read(ROOT / "training_manifest.json")
    assert frozen["validation_scored"] is False
    assert frozen["protocol_sha256"] == digest(PROTOCOL)
    assert frozen["feature_manifest_sha256"] == digest(ROOT / "feature_manifest.json")
    assert frozen["runner_sha256"] == digest(Path(__file__))
    assert frozen["pilot_runner_sha256"] == digest(Path("experiments/learned_pilot.py"))
    for name, checksum in frozen["file_sha256"].items():
        assert digest(ROOT / name) == checksum
    rows = read(ROOT / "validation.json")
    assert all(row["fold"] == "validation" and "target" not in row for row in rows)
    protocol = read(PROTOCOL)
    decisions, scores, model_scores = {}, {}, {}
    for name, definition in frozen["models"].items():
        path = ROOT / "models" / f"{name}.joblib"
        assert digest(path) == definition["model_sha256"]
        bundle = joblib.load(path)
        assert bundle["threshold"] == definition["threshold"]
        assert bundle["reference_sha256"] == digest(ROOT / "reference/sequences.fasta")
        x = np.array([[row["features"][key] for key in bundle["features"]] for row in rows], dtype=float)
        values = pilot.score_model(bundle["model"], x)
        assert np.isfinite(values).all()
        decided = pilot.decision_rows(rows, values, bundle["threshold"])
        for row, source in zip(decided, rows, strict=True):
            row.update({key: source[key] for key in ["genus", "genus_category"]})
        decisions[name] = decided
    for name, rule in frozen["rules"].items():
        decisions[name] = rule_rows(rows, rule["identity"], rule["coverage"])
    for name, decided in decisions.items():
        scores[name] = metrics(decided)
        model_scores[name] = {scenario: metrics([row for row in decided if row["scenario"] == scenario])
                              for scenario in sorted({row["scenario"] for row in decided})}
    comparisons = {"primary_local_feature_increment": genus_bootstrap(decisions["rf_local_hard"], decisions["rf_base_hard"], protocol),
                   "secondary_vs_tuned_rule": genus_bootstrap(decisions["rf_local_hard"], decisions["rule_tuned"], protocol)}
    write_tsv(ROOT / "validation_decisions.tsv", [{"method": name, **{key: row.get(key, "") for key in [
        "query_id", "parent_id", "species", "genus", "genus_category", "known_status", "unknown_stratum", "scenario", "query_length",
        "assigned_species", "status", "acceptance_score", "score_threshold"]}} for name, decided in decisions.items() for row in decided])
    species_results = []
    for name, decided in decisions.items():
        for species in sorted({row["species"] for row in decided}):
            group = [row for row in decided if row["species"] == species]
            species_results.append({"method": name, "species": species, "genus": group[0]["genus"],
                                    "status": group[0]["known_status"], "stratum": group[0]["unknown_stratum"],
                                    "queries": len(group), "assigned": sum(row["assigned_species"] is not None for row in group),
                                    "correct": sum(row["assigned_species"] == species for row in group)})
    write_tsv(ROOT / "per_species.tsv", species_results)
    save_json(ROOT / "per_scenario.json", model_scores)
    ceiling = macro_species_rate([row for row in rows if row["known_status"] == "known"],
                                 lambda row: row["eligible"] and row["top_species"] == row["species"])
    result = {"scope": protocol["scope"], "training_manifest_sha256": digest(ROOT / "training_manifest.json"),
              "panel_manifest_sha256": digest(ROOT / "panel_manifest.json"), "known_retrieval_ceiling_validation": ceiling,
              "validation": scores, "comparisons": comparisons, "original_final_test_evaluated": False,
              "output_sha256": {name: digest(ROOT / name) for name in ["validation_decisions.tsv", "per_species.tsv", "per_scenario.json"]},
              "limitations": ["Single collection and convenience taxon selection; no external validation.",
                              "Only one window per length and substitution noise; 120 parents, not 1200 independent specimens.",
                              "Known-correct operating floor is a calibration constraint, not a validation guarantee.",
                              "Reference labels are available to retrieval; outer disjointness applies to query genera.",
                              "Curated exact cross-species sequence conflicts were excluded upstream.",
                              "Binary candidate verifier; proposed features are not established scientific novelty."]}
    save_json(ROOT / "summary.json", result)
    return {"validation": {name: brief(score) for name, score in scores.items()}, "comparisons": comparisons}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("phase", choices=["prepare", "search", "features", "train", "evaluate"])
    args = parser.parse_args()
    pilot.self_check()
    result = {"prepare": prepare, "search": search, "features": features, "train": train, "evaluate": evaluate}[args.phase]()
    if args.phase in ["prepare", "search"]:
        result = {key: result[key] for key in result if key in ["selected_species", "selected_genera", "reference_sequences", "folds", "shared_derived_groups_between_folds", "elapsed_seconds"]}
    print(json.dumps(result, indent=2), flush=True)
