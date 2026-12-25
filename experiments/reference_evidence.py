"""Isolated hypothesis test of query-conditioned reference variation and distinguishing sites."""
from collections import Counter, defaultdict
import argparse
import csv
from importlib.metadata import version
import json
from pathlib import Path
import shutil
import tempfile
import time

from Bio import SeqIO
from Bio.Seq import Seq
import joblib
import numpy as np
from sklearn.pipeline import Pipeline

import fresh_development as previous
import learned_pilot as pilot
from fishbarcode.baseline import OUT_FIELDS, build_database, digest, executable, invoke
from fishbarcode.benchmark import mutate_fragment, seeded_random
from fishbarcode.data import load_barcodes, save_json, sequence_group, write_barcodes, write_tsv
from fishbarcode.experiment import macro_species_rate, metrics
from fishbarcode.hardcases import compact_prediction, read_complete_pools
from fishbarcode.policy import Thresholds, guarded_decision
from fishbarcode.split import connected_groups, order_key

ROOT = Path("artifacts/reference_evidence")
PROTOCOL = Path("experiments/reference_evidence_protocol.json")
OLD = Path("artifacts/fresh_development")
read = previous.read


def tsv(path):
    with Path(path).open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def prepare():
    protocol = read(PROTOCOL)
    input_paths = [PROTOCOL, Path("data/processed/sequences.fasta"), Path("data/processed/metadata.tsv"),
                   Path("data/splits/split_manifest.json"), OLD / "panel_manifest.json", OLD / "queries.fasta", OLD / "queries.tsv",
                   OLD / "reference/sequences.fasta", OLD / "reference/metadata.tsv", OLD / "parents/sequences.fasta", OLD / "parents/metadata.tsv"]
    inputs = {path.as_posix(): digest(path) for path in input_paths}
    destination = ROOT / "panel_manifest.json"
    if destination.exists():
        existing = read(destination)
        assert existing["inputs"] == inputs, "Frozen input changed"
        for name, checksum in existing["file_sha256"].items():
            assert digest(ROOT / name) == checksum, f"Frozen panel changed: {name}"
        return existing
    old = read("data/splits/split_manifest.json")
    old_panel = read(OLD / "panel_manifest.json")
    excluded = {species.split()[0] for names in old["species_assignment"].values() for species in names} | set(old_panel["genus_fold"])
    groups = defaultdict(list)
    for group in connected_groups([row for row in load_barcodes(Path("data/processed")) if row.genus not in excluded]):
        assert len({row.species for row in group}) == 1
        groups[group[0].species].append(min(group, key=lambda row: row.process_id))
    eligible = {species: rows for species, rows in groups.items() if len(rows) >= 3}
    genera = defaultdict(list)
    for species in eligible:
        genera[species.split()[0]].append(species)
    rank = lambda label, names: sorted(names, key=lambda name: order_key(protocol["seed"], label + ":" + name))
    congeneric = rank("congeneric", [g for g, names in genera.items() if len(names) >= 2])[:20]
    known_pair = rank("known_pair", [g for g, names in genera.items() if len(names) >= 2 and g not in congeneric])[:10]
    novel = rank("novel", [g for g, names in genera.items() if len(names) == 1])[:10]
    assert (len(congeneric), len(known_pair), len(novel)) == (20, 10, 10)
    assignment, categories = {}, {}
    for category, names in [("congeneric", congeneric), ("known_pair", known_pair), ("novel", novel)]:
        for genus in names:
            categories[genus] = category
            selected = rank("species:" + genus, genera[genus])[:1 if category == "novel" else 2]
            for i, species in enumerate(selected):
                assignment[species] = "known" if category == "known_pair" or category == "congeneric" and i == 0 else "unknown"
    old_metadata = [row for row in tsv(OLD / "queries.tsv") if row["fold"] == "calibration"]
    old_genera = {row["genus"] for row in old_metadata}
    references = [row for row in load_barcodes(OLD / "reference") if row.genus in old_genera]
    old_parent_ids = {row["parent_id"] for row in old_metadata}
    parents = [row for row in load_barcodes(OLD / "parents") if row.process_id in old_parent_ids]
    metadata, sequences, membership = [], [], []
    for row in old_metadata:
        row["query_length"] = int(row["query_length"])
        metadata.append(row)
    old_ids = {row["query_id"] for row in old_metadata}
    for record in SeqIO.parse(OLD / "queries.fasta", "fasta"):
        if record.id in old_ids:
            sequences.append((record.id, str(record.seq)))
    for species, status in sorted(assignment.items()):
        selected = sorted(eligible[species], key=lambda row: order_key(protocol["seed"], "group:" + row.sequence_group))[:3 if status == "known" else 2]
        for i, parent in enumerate(selected):
            is_reference = status == "known" and i < 2
            (references if is_reference else parents).append(parent)
            membership.append({"process_id": parent.process_id, "sample_id": parent.sample_id, "sequence_group": parent.sequence_group,
                               "species": species, "genus": parent.genus, "role": "reference" if is_reference else "query",
                               "known_status": status, "category": categories[parent.genus]})
            if is_reference:
                continue
            common = {"parent_id": parent.process_id, "sample_id": parent.sample_id, "species": species, "genus": parent.genus,
                      "known_status": status, "fold": "validation", "genus_category": categories[parent.genus],
                      "unknown_stratum": "known" if status == "known" else "congeneric_unknown" if categories[parent.genus] == "congeneric" else "novel_genus_unknown",
                      "calibration_kind": "known" if status == "known" else "real_unknown", "parent_sequence_group": parent.sequence_group}
            def add(sequence, length, start, orientation, rate, count):
                identifier = f"{parent.process_id}__{length}_sub{round(100*rate):02d}"
                metadata.append({"query_id": identifier, **common, "scenario": f"{length}_sub{round(100*rate):02d}",
                                 "query_length": len(sequence), "source_start": start, "source_end": start + len(sequence),
                                 "orientation": orientation, "substitutions_added": count, "derived_group": sequence_group(sequence)})
                sequences.append((identifier, sequence))
            add(parent.sequence, "full", 0, "+", 0, 0)
            for length in protocol["fragment_lengths_bp"]:
                rng = seeded_random(protocol["seed"], f"window:{parent.process_id}:{length}")
                start = rng.randrange(len(parent.sequence) - length + 1)
                fragment = parent.sequence[start:start + length]
                orientation = "-" if rng.randrange(2) else "+"
                if orientation == "-":
                    fragment = str(Seq(fragment).reverse_complement())
                positions = [j for j, base in enumerate(fragment) if base in "ACGT"]
                rng.shuffle(positions)
                changes = {j: rng.choice([base for base in "ACGT" if base != fragment[j]]) for j in positions}
                for rate in protocol["substitution_rates"]:
                    count = round(length * rate)
                    add(mutate_fragment(fragment, positions, changes, count), length, start, orientation, rate, count)
    assert len(references) == 200 and len(parents) == 220 and len(sequences) == 2200
    assert len({identifier for identifier, seq in sequences}) == len(sequences)
    for field in ["process_id", "sample_id", "sequence_group"]:
        assert not {getattr(row, field) for row in references} & {getattr(row, field) for row in parents}
    for field in ["genus", "species", "parent_id", "sample_id", "parent_sequence_group", "derived_group"]:
        assert not {row[field] for row in metadata if row["fold"] == "calibration"} & {row[field] for row in metadata if row["fold"] == "validation"}
    assert not set(categories) & excluded
    write_barcodes(ROOT / "reference", references)
    write_barcodes(ROOT / "parents", parents)
    write_tsv(ROOT / "membership.tsv", membership)
    write_tsv(ROOT / "queries.tsv", metadata)
    with (ROOT / "queries.fasta").open("w", encoding="ascii", newline="\n") as handle:
        for identifier, seq in sequences:
            handle.write(f">{identifier}\n{seq}\n")
    files = ["reference/sequences.fasta", "reference/metadata.tsv", "parents/sequences.fasta", "parents/metadata.tsv", "membership.tsv", "queries.fasta", "queries.tsv"]
    result = {"inputs": inputs, "protocol": protocol, "new_validation_species": len(assignment), "new_validation_genera": len(categories),
              "new_genus_categories": categories, "new_species_status": assignment, "excluded_genera": sorted(excluded),
              "reference_sequences": len(references), "reference_species": len({row.species for row in references}),
              "calibration_queries": len(old_metadata), "new_validation_queries": sum(row["fold"] == "validation" for row in metadata),
              "file_sha256": {name: digest(ROOT / name) for name in files}}
    save_json(destination, result)
    save_json(ROOT / "protocol_snapshot.json", protocol)
    return result


def search():
    panel = prepare()
    destination = ROOT / "search/run.json"
    if destination.exists():
        previous_run = read(destination)
        assert previous_run["panel_sha256"] == digest(ROOT / "panel_manifest.json")
        assert previous_run["hits_sha256"] == digest(ROOT / "search/hits.tsv")
        return previous_run
    database = ROOT / "blastdb/reference"
    build = build_database(ROOT / "reference", database)
    program = executable("blastn")
    command = [program, "-task", "blastn", "-query", "queries.fasta", "-db", "reference", "-out", "hits.tsv",
               "-outfmt", "6 " + " ".join(OUT_FIELDS), "-word_size", "7", "-dust", "no", "-soft_masking", "false",
               "-strand", "both", "-evalue", "1e-5", "-max_hsps", "1", "-max_target_seqs", str(panel["reference_sequences"]), "-num_threads", "2"]
    (ROOT / "search").mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="fish-evidence-") as temporary:
        staging = Path(temporary)
        shutil.copyfile(ROOT / "queries.fasta", staging / "queries.fasta")
        for item in build["database_files"]:
            shutil.copyfile(database.parent / item["filename"], staging / item["filename"])
        started = time.perf_counter()
        invoke(command, timeout=600, cwd=staging)
        elapsed = time.perf_counter() - started
        shutil.copyfile(staging / "hits.tsv", ROOT / "search/hits.tsv")
    result = {"command": [Path(program).name, *command[1:]], "version": invoke([program,"-version"]).strip(),
              "elapsed_seconds": elapsed, "panel_sha256": digest(ROOT / "panel_manifest.json"),
              "query_sha256": digest(ROOT / "queries.fasta"), "hits_sha256": digest(ROOT / "search/hits.tsv")}
    save_json(destination, result)
    return result


def reference_features(sequence, top_maps, runner_maps, protocol):
    """Only sequence/reference evidence enters here, never query labels or simulation rates."""
    result = {name: 0.0 for name in protocol["within_features"] + protocol["diagnostic_features"]}
    query = {i + 1: base for i, base in enumerate(sequence.upper()) if base in "ACGT"}
    if len(top_maps) != 2 or any(mapping is None for mapping in top_maps):
        return result
    a, b = top_maps
    common = a.keys() & b.keys() & query.keys()
    if not common:
        return result
    variable = sum(a[i] != b[i] for i in common)
    outside = sum(query[i] not in {a[i], b[i]} for i in common)
    fixed = [i for i in common if a[i] == b[i]]
    result.update({"within_reference_overlap": len(common) / len(sequence),
                   "within_reference_variation": variable / len(common),
                   "query_outside_reference_alleles": outside / len(common),
                   "query_fixed_reference_mismatch": sum(query[i] != a[i] for i in fixed) / len(fixed) if fixed else 0.0,
                   "outside_to_variation_ratio": min(100.0, outside / (variable + 1))})
    if len(runner_maps) != 2 or any(mapping is None for mapping in runner_maps):
        return result
    c, d = runner_maps
    joint = common & c.keys() & d.keys()
    diagnostic = [i for i in joint if a[i] == b[i] and c[i] == d[i] and a[i] != c[i]]
    result.update({"observed_diagnostic_site_count": float(len(diagnostic)),
                   "fixed_reference_separation": len(diagnostic) / len(joint) if joint else 0.0,
                   "diagnostic_top_support": sum(query[i] == a[i] for i in diagnostic) / len(diagnostic) if diagnostic else 0.0,
                   "diagnostic_runner_support": sum(query[i] == c[i] for i in diagnostic) / len(diagnostic) if diagnostic else 0.0,
                   "diagnostic_comparable_coverage": len(joint) / len(sequence)})
    return result


def self_check():
    pilot.self_check()
    protocol = read(PROTOCOL)
    mapping = lambda seq: dict(enumerate(seq, start=1))
    top = [mapping("ACGTAC"), mapping("ACGTTC")]
    runner = [mapping("TCGTAC"), mapping("TCGTAC")]
    values = reference_features("ACGTGC", top, runner, protocol)
    assert values["within_reference_variation"] == 1/6
    assert values["query_outside_reference_alleles"] == 1/6
    assert values["query_fixed_reference_mismatch"] == 0
    assert values["observed_diagnostic_site_count"] == 1
    assert values["diagnostic_top_support"] == 1 and values["diagnostic_runner_support"] == 0
    changed = reference_features("TCGTGC", top, runner, protocol)
    assert changed["query_outside_reference_alleles"] == 2/6
    assert changed["query_fixed_reference_mismatch"] == 1/5
    assert changed["diagnostic_top_support"] == 0 and changed["diagnostic_runner_support"] == 1
    missing = reference_features("ACGTGC", top[:1], runner, protocol)
    assert all(value == 0 for value in missing.values())
    ambiguous = reference_features("NCGTGC", top, runner, protocol)
    assert ambiguous["observed_diagnostic_site_count"] == 0 and ambiguous["within_reference_overlap"] == 5/6


def features():
    prepare()
    search_run = read(ROOT / "search/run.json")
    assert search_run["hits_sha256"] == digest(ROOT / "search/hits.tsv")
    assert search_run["panel_sha256"] == digest(ROOT / "panel_manifest.json")
    inputs = {"panel": digest(ROOT / "panel_manifest.json"), "search": digest(ROOT / "search/run.json"),
              "protocol": digest(PROTOCOL), "feature_runner": digest(Path(__file__)), "pilot_runner": digest(Path("experiments/learned_pilot.py")),
              "previous_runner": digest(Path("experiments/fresh_development.py"))}
    destination = ROOT / "feature_manifest.json"
    if destination.exists():
        stored = read(destination)
        assert stored["inputs"] == inputs, "Frozen feature code/input changed"
        for name, checksum in stored["file_sha256"].items():
            assert digest(ROOT / name) == checksum, f"Frozen features changed: {name}"
        return stored
    protocol = read(PROTOCOL)
    metadata = tsv(ROOT / "queries.tsv")
    for row in metadata:
        row["query_length"] = int(row["query_length"])
    sequences = {row.id: str(row.seq) for row in SeqIO.parse(ROOT / "queries.fasta", "fasta")}
    pools = read_complete_pools(ROOT / "search/hits.tsv", {row["query_id"]: row for row in metadata}, ROOT / "reference")
    references = defaultdict(list)
    for row in load_barcodes(ROOT / "reference"):
        references[row.species].append(row.process_id)
    assert all(len(ids) == 2 for ids in references.values())
    needed = {identifier: {ref for candidate in pool["candidates"][:2] for ref in references[candidate["species"]]}
              for identifier, pool in pools.items()}
    alignments, projections = {}, {}
    with (ROOT / "search/hits.tsv").open(encoding="utf-8") as handle:
        for line in handle:
            early = line.split("\t", 2)
            identifier, subject = early[0], early[1].removeprefix("lcl|")
            if subject not in needed[identifier]:
                continue
            row = dict(zip(OUT_FIELDS, line.rstrip("\n").split("\t"), strict=True))
            hsp = {key: row[key] for key in ["qstart", "qend", "qseq", "sseq"]}
            alignments[(identifier, subject)] = hsp
            projections[(identifier, subject)] = pilot.project_reference(hsp)
    prepared = defaultdict(list)
    for row in metadata:
        identifier = row["query_id"]
        prediction = pools[identifier]
        top2 = prediction["candidates"][:2]
        hsps = [alignments.get((identifier, hit["reference_id"])) for hit in top2] + [None] * (2 - len(top2))
        old_features = pilot.extract_features(prediction, *hsps, protocol)
        maps = [[projections.get((identifier, ref)) for ref in references[candidate["species"]]] for candidate in top2]
        maps += [[]] * (2 - len(maps))
        values = {**old_features, **reference_features(sequences[identifier], maps[0], maps[1], protocol)}
        assert np.isfinite(list(values.values())).all()
        eligible = guarded_decision(prediction, Thresholds(0, 0))["assigned_species"] is not None
        compact = compact_prediction(prediction)
        compact["candidates"] = compact["candidates"][:10]
        case = {**row, "features": values, "eligible": eligible,
                "top_species": top2[0]["species"] if top2 else None, "prediction": compact}
        if row["fold"] == "calibration":
            case["target"] = int(eligible and row["known_status"] == "known" and case["top_species"] == row["species"])
        prepared[row["fold"]].append(case)
    assert len(prepared["calibration"]) == 1200 and len(prepared["validation"]) == 1000
    for fold, rows in prepared.items():
        save_json(ROOT / f"{fold}.json", rows)
    result = {"inputs": inputs, "cases": {fold: len(rows) for fold, rows in prepared.items()},
              "file_sha256": {f"{fold}.json": digest(ROOT / f"{fold}.json") for fold in prepared},
              "validation_target_computed": False}
    save_json(destination, result)
    return result


def feature_names(specification, protocol):
    groups = {"base": [], "old_local": protocol["local_features"], "within": protocol["within_features"],
              "evidence": protocol["within_features"] + protocol["diagnostic_features"]}
    return protocol["base_features"] + groups[specification["features"]]


def train():
    features()
    assert not (ROOT / "training_manifest.json").exists(), "Training frozen already; preserve results"
    protocol = read(PROTOCOL)
    rows = read(ROOT / "calibration.json")
    assert all(row["fold"] == "calibration" and row["calibration_kind"] != "masked_unknown" for row in rows)
    folds = previous.genus_folds(rows, protocol)
    save_json(ROOT / "genus_folds.json", folds)
    ceiling = macro_species_rate([row for row in rows if row["known_status"] == "known"], lambda row: row["target"])
    floor = protocol["known_retention_of_retrievable"] * ceiling
    rule_grid = [{"identity": identity, "coverage": coverage, **previous.brief(metrics(previous.rule_rows(rows, identity, coverage)))}
                 for identity in protocol["rule_identity_grid"] for coverage in protocol["rule_coverage_grid"]]
    tuned = previous.select_operating_point(rule_grid, floor, learned=False)
    rules = {"rule_transferred": {"identity": 95.0, "coverage": 0.8}, "rule_tuned": tuned}
    save_json(ROOT / "rules.json", rules)
    write_tsv(ROOT / "rule_grid.tsv", rule_grid)
    (ROOT / "models").mkdir(exist_ok=True)
    models, audits = {}, []
    y = np.array([row["target"] for row in rows])
    for specification in protocol["models"]:
        name = specification["name"]
        names = feature_names(specification, protocol)
        x = np.array([[row["features"][key] for key in names] for row in rows])
        oof = np.full(len(rows), np.nan)
        started = time.perf_counter()
        for fold in range(3):
            fitting = [i for i, row in enumerate(rows) if folds[row["genus"]] != fold]
            held = [i for i, row in enumerate(rows) if folds[row["genus"]] == fold]
            a, b = {rows[i]["genus"] for i in fitting}, {rows[i]["genus"] for i in held}
            assert not a & b
            model = pilot.make_model(specification, protocol)
            weights = pilot.fitting_weights([rows[i] for i in fitting], False)
            previous.fit(model, x[fitting], y[fitting], weights)
            oof[held] = pilot.score_model(model, x[held])
            audits.append({"model": name, "fold": fold, "training_genera": sorted(a), "held_genera": sorted(b),
                           "training_rows": len(fitting), "held_rows": len(held), "fitting_weight_sum": float(weights.sum())})
        assert np.isfinite(oof).all()
        grid = [{"threshold": float(t), **previous.brief(metrics(pilot.decision_rows(rows, oof, float(t))))} for t in np.linspace(0, 1, 101)]
        selected = previous.select_operating_point(grid, floor, learned=True)
        model = pilot.make_model(specification, protocol)
        previous.fit(model, x, y, pilot.fitting_weights(rows, False))
        path = ROOT / "models" / f"{name}.joblib"
        joblib.dump({"model": model, "features": names, "threshold": selected["threshold"],
                     "feature_manifest_sha256": digest(ROOT / "feature_manifest.json"),
                     "reference_sha256": digest(ROOT / "reference/sequences.fasta")}, path)
        restored = joblib.load(path)
        np.testing.assert_allclose(pilot.score_model(model, x), pilot.score_model(restored["model"], x), atol=1e-12, rtol=1e-12)
        parameters = ({"coefficients": dict(zip(names, model.named_steps["classifier"].coef_[0].tolist())),
                       "mean": model.named_steps["scale"].mean_.tolist(), "scale": model.named_steps["scale"].scale_.tolist(),
                       "iterations": model.named_steps["classifier"].n_iter_.tolist()}
                      if isinstance(model, Pipeline) else {"trees": len(model.estimators_), "importance": dict(zip(names, model.feature_importances_.tolist()))})
        models[name] = {"specification": specification, "features": names, "threshold": selected["threshold"],
                        "oof": selected, "training_cases": len(rows), "positive_cases": int(y.sum()),
                        "seconds": time.perf_counter() - started, "model_sha256": digest(path), "parameters": parameters, "reload_verified": True}
        write_tsv(ROOT / f"{name}_oof.tsv", [{"query_id": row["query_id"], "genus": row["genus"], "inner_fold": folds[row["genus"]],
                                             "target": row["target"], "score": float(oof[i])} for i, row in enumerate(rows)])
        write_tsv(ROOT / f"{name}_threshold_grid.tsv", grid)
        print(f"Frozen {name}: 1200 fitting rows, {len(names)} features, threshold {selected['threshold']:.2f}", flush=True)
    save_json(ROOT / "cross_validation_audit.json", audits)
    shutil.copyfile(__file__, ROOT / "runner_snapshot.py")
    result = {"models": models, "rules": rules, "calibration_ceiling": ceiling, "known_correct_floor": floor,
              "protocol_sha256": digest(PROTOCOL), "runner_sha256": digest(Path(__file__)),
              "feature_manifest_sha256": digest(ROOT / "feature_manifest.json"), "validation_scored": False,
              "file_sha256": {name: digest(ROOT / name) for name in ["rules.json", "genus_folds.json", "cross_validation_audit.json"]},
              "versions": {name: version(name) for name in ["scikit-learn", "numpy", "scipy", "joblib"]}}
    save_json(ROOT / "training_manifest.json", result)
    return {"models_frozen": len(models), "calibration_ceiling": ceiling, "known_floor": floor, "validation_scored": False}


def bootstrap(a, b, protocol):
    by_b = {row["query_id"]: row for row in b}
    assert set(by_b) == {row["query_id"] for row in a}
    species_deltas = defaultdict(list)
    for left in a:
        right = by_b[left["query_id"]]
        assert left["species"] == right["species"] and left["known_status"] == right["known_status"]
        known = left["known_status"] == "known"
        delta = (int(left["assigned_species"] == left["species"]) - int(right["assigned_species"] == right["species"])) if known else (
            int(left["assigned_species"] is None) - int(right["assigned_species"] is None))
        species_deltas[(left["genus_category"], left["genus"], left["known_status"], left["species"])].append(delta)
    clusters = defaultdict(lambda: defaultdict(list))
    for (category, genus, status, species), values in species_deltas.items():
        clusters[(category, genus)][status].append(float(np.mean(values)))
    matrices, counts = {}, {}
    for category, expected in [("congeneric", 20), ("known_pair", 10), ("novel", 10)]:
        genera = sorted(genus for c, genus in clusters if c == category)
        assert len(genera) == expected
        matrices[category] = np.array([[np.mean(clusters[(category, genus)][status]) if clusters[(category, genus)][status] else 0
                                        for status in ["known", "unknown"]] for genus in genera])
        counts[category] = np.array([sum(len(clusters[(category, genus)][status]) for genus in genera) for status in ["known", "unknown"]])
    total = sum(counts.values())
    assert total.tolist() == [40, 30]
    weights = {category: count / total for category, count in counts.items()}
    point = float(0.5 * sum((matrices[category].mean(axis=0) * weights[category]).sum() for category in matrices))
    difference = metrics(a)["balanced_utility"] - metrics(b)["balanced_utility"]
    assert abs(point - difference) < 1e-12
    rng = np.random.default_rng(protocol["seed"])
    draws = []
    for _ in range(protocol["bootstrap_replicates"]):
        draws.append(float(0.5 * sum((matrix[rng.integers(0, len(matrix), len(matrix))].mean(axis=0) * weights[category]).sum()
                                    for category, matrix in matrices.items())))
    return {"balanced_utility_difference": difference, "percentile_interval_95": np.quantile(draws, [0.025, 0.975]).tolist(),
            "replicates": len(draws), "paired_genus_clusters": 40, "known_species": 40, "unknown_species": 30,
            "resampling": "Paired genera stratified by design category with original species weights; descendants stay together"}


def evaluate():
    features()
    assert not (ROOT / "summary.json").exists(), "Validation completed already; preserve result"
    training = read(ROOT / "training_manifest.json")
    assert training["validation_scored"] is False and training["runner_sha256"] == digest(Path(__file__))
    assert training["protocol_sha256"] == digest(PROTOCOL)
    assert training["feature_manifest_sha256"] == digest(ROOT / "feature_manifest.json")
    for name, checksum in training["file_sha256"].items():
        assert digest(ROOT / name) == checksum
    rows = read(ROOT / "validation.json")
    assert all(row["fold"] == "validation" and "target" not in row for row in rows)
    protocol = read(PROTOCOL)
    decisions = {}
    for name, definition in training["models"].items():
        path = ROOT / "models" / f"{name}.joblib"
        assert digest(path) == definition["model_sha256"]
        bundle = joblib.load(path)
        assert bundle["reference_sha256"] == digest(ROOT / "reference/sequences.fasta")
        assert bundle["threshold"] == definition["threshold"] and bundle["features"] == definition["features"]
        x = np.array([[row["features"][key] for key in bundle["features"]] for row in rows])
        scores = pilot.score_model(bundle["model"], x)
        assert np.isfinite(scores).all()
        output = pilot.decision_rows(rows, scores, bundle["threshold"])
        for row, source in zip(output, rows, strict=True):
            row.update({key: source[key] for key in ["genus", "genus_category"]})
        decisions[name] = output
    for name, rule in training["rules"].items():
        decisions[name] = previous.rule_rows(rows, rule["identity"], rule["coverage"])
    scores = {name: metrics(output) for name, output in decisions.items()}
    comparisons = {"primary_evidence_vs_base": bootstrap(decisions["lr_evidence"], decisions["lr_base"], protocol),
                   "ablation_diagnostic_increment": bootstrap(decisions["lr_evidence"], decisions["lr_within"], protocol),
                   "secondary_vs_rule": bootstrap(decisions["lr_evidence"], decisions["rule_tuned"], protocol)}
    columns = ["query_id", "parent_id", "species", "genus", "genus_category", "known_status", "unknown_stratum", "scenario", "query_length", "assigned_species", "status", "acceptance_score", "score_threshold"]
    write_tsv(ROOT / "validation_decisions.tsv", [{"method": name, **{key: row.get(key, "") for key in columns}}
                                                 for name, output in decisions.items() for row in output])
    species_rows = []
    for name, output in decisions.items():
        for species in sorted({row["species"] for row in output}):
            group = [row for row in output if row["species"] == species]
            species_rows.append({"method": name, "species": species, "genus": group[0]["genus"], "known_status": group[0]["known_status"],
                                 "queries": len(group), "assigned": sum(row["assigned_species"] is not None for row in group),
                                 "correct": sum(row["assigned_species"] == species for row in group)})
    write_tsv(ROOT / "per_species.tsv", species_rows)
    save_json(ROOT / "per_scenario.json", {name: {scenario: metrics([row for row in output if row["scenario"] == scenario])
                                                for scenario in sorted({row["scenario"] for row in output})} for name, output in decisions.items()})
    ceiling = macro_species_rate([row for row in rows if row["known_status"] == "known"], lambda row: row["eligible"] and row["top_species"] == row["species"])
    result = {"validation": scores, "comparisons": comparisons, "validation_retrieval_ceiling": ceiling,
              "training_manifest_sha256": digest(ROOT / "training_manifest.json"), "panel_manifest_sha256": digest(ROOT / "panel_manifest.json"),
              "original_final_test_evaluated": False, "scope": "New query genera within the same collection; not external validation",
              "output_sha256": {name: digest(ROOT / name) for name in ["validation_decisions.tsv", "per_species.tsv", "per_scenario.json"]}}
    save_json(ROOT / "summary.json", result)
    return {"validation": {name: previous.brief(score) for name, score in scores.items()}, "comparisons": comparisons}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("phase", choices=["prepare", "search", "features", "train", "evaluate"])
    phase = parser.parse_args().phase
    self_check()
    result = {"prepare": prepare, "search": search, "features": features, "train": train, "evaluate": evaluate}[phase]()
    if phase in ["prepare", "search"]:
        result = {key: result[key] for key in ["new_validation_species", "new_validation_genera", "reference_sequences", "calibration_queries", "new_validation_queries", "elapsed_seconds"] if key in result}
    print(json.dumps(result, indent=2), flush=True)
