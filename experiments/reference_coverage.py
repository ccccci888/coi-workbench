"""Paired reference-coverage study; preserve all prior experiment files."""
from collections import Counter, defaultdict
import argparse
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

import reference_evidence as evidence
import fresh_development as previous
import learned_pilot as pilot
from fishbarcode.baseline import OUT_FIELDS, build_database, digest, executable, invoke
from fishbarcode.benchmark import seeded_random, mutate_fragment
from fishbarcode.data import load_barcodes, save_json, sequence_group, write_barcodes, write_tsv
from fishbarcode.experiment import macro_species_rate, metrics
from fishbarcode.hardcases import read_complete_pools, compact_prediction
from fishbarcode.policy import Thresholds, guarded_decision
from fishbarcode.split import connected_groups, order_key

ROOT = Path("artifacts/reference_coverage")
PROTOCOL = Path("experiments/reference_coverage_protocol.json")
read = evidence.read


def prepare():
    protocol = read(PROTOCOL)
    paths = [PROTOCOL, Path("data/processed/sequences.fasta"), Path("data/processed/metadata.tsv"),
             Path("data/splits/split_manifest.json"), Path("artifacts/fresh_development/panel_manifest.json"),
             evidence.ROOT / "panel_manifest.json", evidence.ROOT / "calibration.json",
             evidence.ROOT / "queries.fasta", evidence.ROOT / "reference/sequences.fasta", evidence.ROOT / "reference/metadata.tsv",
             evidence.ROOT / "parents/sequences.fasta", evidence.ROOT / "parents/metadata.tsv"]
    inputs = {path.as_posix(): digest(path) for path in paths}
    destination = ROOT / "panel_manifest.json"
    if destination.exists():
        saved = read(destination)
        assert saved["inputs"] == inputs, "Frozen panel input changed"
        for name, checksum in saved["file_sha256"].items():
            assert digest(ROOT / name) == checksum, f"Frozen output changed: {name}"
        return saved
    groups, component_by_id = defaultdict(list), {}
    for block in connected_groups(load_barcodes(Path("data/processed"))):
        assert len({row.species for row in block}) == 1
        representative = min(block, key=lambda row: row.process_id)
        groups[representative.species].append(representative)
        component_by_id.update({row.process_id: representative.process_id for row in block})
    old = read("data/splits/split_manifest.json")
    excluded = ({s.split()[0] for names in old["species_assignment"].values() for s in names}
                | set(read("artifacts/fresh_development/panel_manifest.json")["genus_fold"])
                | set(read(evidence.ROOT / "panel_manifest.json")["new_genus_categories"]))
    old_cal = read(evidence.ROOT / "calibration.json")
    old_known = {row["species"] for row in old_cal if row["known_status"] == "known"}
    retained = {species for species in old_known if len(groups[species]) >= 5}
    calibration = [{key: value for key, value in row.items() if key not in {"features", "prediction", "eligible", "target", "top_species"}}
                   for row in old_cal if row["known_status"] == "unknown" or row["species"] in retained]
    eligible = {s: rows for s, rows in groups.items() if s.split()[0] not in excluded and len(rows) >= 3}
    genera = defaultdict(list)
    for species in eligible:
        genera[species.split()[0]].append(species)
    rank = lambda label, names: sorted(names, key=lambda name: order_key(protocol["seed"], label + ":" + name))
    congeneric = rank("congeneric", [g for g, names in genera.items() if len(names) >= 2 and any(len(groups[s]) >= 5 for s in names)])[:20]
    known_only = rank("known_only", [g for g, names in genera.items() if g not in congeneric and any(len(groups[s]) >= 5 for s in names)])[:10]
    novel = rank("novel", [g for g, names in genera.items() if g not in congeneric + known_only and len(names) == 1])[:10]
    assert (len(congeneric), len(known_only), len(novel)) == (20, 10, 10)
    assignment, categories = {}, {}
    for category, names in [("congeneric", congeneric), ("known_only", known_only), ("novel", novel)]:
        for genus in names:
            categories[genus] = category
            if category == "novel":
                assignment[genera[genus][0]] = "unknown"
            else:
                species = rank("known:" + genus, [s for s in genera[genus] if len(groups[s]) >= 5])[0]
                assignment[species] = "known"
                if category == "congeneric":
                    assignment[rank("unknown:" + genus, [s for s in genera[genus] if s != species])[0]] = "unknown"
    parent_ids = {row["parent_id"] for row in calibration}
    parents = [row for row in load_barcodes(evidence.ROOT / "parents") if row.process_id in parent_ids]
    old_references = defaultdict(list)
    for row in load_barcodes(evidence.ROOT / "reference"):
        if row.species in retained:
            old_references[row.species].append(row)
    references = {2: [], 4: []}
    memberships = []
    for species in sorted(retained):
        pair = old_references[species]
        assert len(pair) == 2
        query_components = {component_by_id[row["parent_id"]] for row in calibration if row["species"] == species}
        pair_components = {component_by_id[row.process_id] for row in pair}
        assert not query_components & pair_components
        extra = sorted([row for row in groups[species] if row.process_id not in query_components | pair_components],
                       key=lambda row: order_key(protocol["seed"], "added:" + row.process_id))[:2]
        assert len(extra) == 2
        references[2].extend(pair)
        references[4].extend(pair + extra)
    metadata = list(calibration)
    old_ids = {row["query_id"] for row in calibration}
    sequences = [(row.id, str(row.seq)) for row in SeqIO.parse(evidence.ROOT / "queries.fasta", "fasta") if row.id in old_ids]
    for species, status in sorted(assignment.items()):
        selected = sorted(eligible[species], key=lambda row: order_key(protocol["seed"], "group:" + row.process_id))[:5 if status == "known" else 2]
        if status == "known":
            references[2].extend(selected[:2])
            references[4].extend(selected[:4])
            selected = selected[4:]
        for parent in selected:
            parents.append(parent)
            common = {"parent_id": parent.process_id, "sample_id": parent.sample_id, "species": species, "genus": parent.genus,
                      "known_status": status, "fold": "validation", "genus_category": categories[parent.genus],
                      "unknown_stratum": "known" if status == "known" else "congeneric_unknown" if categories[parent.genus] == "congeneric" else "novel_genus_unknown",
                      "calibration_kind": "known" if status == "known" else "real_unknown", "parent_sequence_group": parent.sequence_group}
            def add(seq, length, start, orientation, rate, count):
                identifier = f"{parent.process_id}__{length}_sub{round(100*rate):02d}"
                metadata.append({"query_id": identifier, **common, "scenario": f"{length}_sub{round(100*rate):02d}", "query_length": len(seq),
                                 "source_start": start, "source_end": start + len(seq), "orientation": orientation,
                                 "substitutions_added": count, "derived_group": sequence_group(seq)})
                sequences.append((identifier, seq))
            add(parent.sequence, "full", 0, "+", 0, 0)
            for length in protocol["fragment_lengths_bp"]:
                rng = seeded_random(protocol["seed"], f"window:{parent.process_id}:{length}")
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
                    add(mutate_fragment(fragment, positions, changes, count), length, start, orientation, rate, count)
    known_genera = {row.genus for row in references[4]}
    for row in metadata:
        row["query_length"] = int(row["query_length"])
        if row["known_status"] == "unknown":
            row["unknown_stratum"] = "congeneric_unknown" if row["genus"] in known_genera else "novel_genus_unknown"
    assert len(retained) == 36 and len(old_ids) == 960
    assert sum(row["fold"] == "validation" for row in metadata) == 900
    assert len(sequences) == len({identifier for identifier, seq in sequences}) == 1860
    assert set(categories).isdisjoint(excluded)
    for field in ["genus", "species", "parent_id", "sample_id", "parent_sequence_group", "derived_group"]:
        assert {row[field] for row in metadata if row["fold"] == "calibration"}.isdisjoint({row[field] for row in metadata if row["fold"] == "validation"})
    for field in ["process_id", "sample_id", "sequence_group"]:
        assert {getattr(row, field) for row in references[4]}.isdisjoint({getattr(row, field) for row in parents})
    assert {component_by_id[row.process_id] for row in references[4]}.isdisjoint({component_by_id[row.process_id] for row in parents})
    write_barcodes(ROOT / "parents", parents)
    files = ["parents/sequences.fasta", "parents/metadata.tsv", "queries.fasta", "queries.tsv", "reference_membership.tsv"]
    for size, rows in references.items():
        write_barcodes(ROOT / f"ref{size}/reference", rows)
        files += [f"ref{size}/reference/sequences.fasta", f"ref{size}/reference/metadata.tsv"]
        memberships.extend({"reference_size": size, "process_id": row.process_id, "species": row.species, "genus": row.genus,
                            "sample_id": row.sample_id, "sequence_group": row.sequence_group, "connected_group": component_by_id[row.process_id]} for row in rows)
    write_tsv(ROOT / "reference_membership.tsv", memberships)
    write_tsv(ROOT / "queries.tsv", metadata)
    with (ROOT / "queries.fasta").open("w", encoding="ascii", newline="\n") as handle:
        for identifier, seq in sequences:
            handle.write(f">{identifier}\n{seq}\n")
    result = {"inputs": inputs, "protocol": protocol, "calibration_known_species": len(retained), "calibration_unknown_species": 30,
              "calibration_queries": len(calibration), "validation_queries": 900, "validation_known_species": 30, "validation_unknown_species": 30,
              "new_validation_genera": len(categories), "validation_genus_categories": categories, "validation_species_status": assignment,
              "excluded_genera": sorted(excluded), "reference_counts": {str(size): len(rows) for size, rows in references.items()},
              "file_sha256": {name: digest(ROOT / name) for name in files}}
    save_json(destination, result)
    save_json(ROOT / "protocol_snapshot.json", protocol)
    return result


def search():
    panel = prepare()
    output = {}
    for size in [2, 4]:
        directory = ROOT / f"ref{size}"
        destination = directory / "search/run.json"
        if destination.exists():
            saved = read(destination)
            assert saved["panel_sha256"] == digest(ROOT / "panel_manifest.json") and saved["hits_sha256"] == digest(directory / "search/hits.tsv")
            output[str(size)] = saved["elapsed_seconds"]
            continue
        database = directory / "blastdb/reference"
        built = build_database(directory / "reference", database)
        program = executable("blastn")
        command = [program, "-task", "blastn", "-query", "queries.fasta", "-db", "reference", "-out", "hits.tsv",
                   "-outfmt", "6 " + " ".join(OUT_FIELDS), "-word_size", "7", "-dust", "no", "-soft_masking", "false",
                   "-strand", "both", "-evalue", "1e-5", "-max_hsps", "1", "-max_target_seqs", str(panel["reference_counts"][str(size)]), "-num_threads", "2"]
        destination.parent.mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="fish-coverage-") as temporary:
            staging = Path(temporary)
            shutil.copyfile(ROOT / "queries.fasta", staging / "queries.fasta")
            for item in built["database_files"]:
                shutil.copyfile(database.parent / item["filename"], staging / item["filename"])
            started = time.perf_counter()
            invoke(command, timeout=600, cwd=staging)
            elapsed = time.perf_counter() - started
            shutil.copyfile(staging / "hits.tsv", directory / "search/hits.tsv")
        save_json(destination, {"command": [Path(program).name, *command[1:]], "version": invoke([program, "-version"]).strip(),
                                "panel_sha256": digest(ROOT / "panel_manifest.json"), "hits_sha256": digest(directory / "search/hits.tsv"),
                                "query_sha256": digest(ROOT / "queries.fasta"), "elapsed_seconds": elapsed})
        output[str(size)] = elapsed
        print(f"Search complete: {size} references per species", flush=True)
    return output


def config():
    return {**read(evidence.PROTOCOL), **read(PROTOCOL)}


def reference_features(sequence, top_maps, runner_maps, n, cfg):
    """Require all n independent references at every comparable position; no truth labels."""
    result = {name: 0.0 for name in cfg["within_features"] + cfg["diagnostic_features"]}
    query = {i + 1: base for i, base in enumerate(sequence.upper()) if base in "ACGT"}
    if len(top_maps) != n or any(mapping is None for mapping in top_maps):
        return result
    common = set(query).intersection(*(mapping.keys() for mapping in top_maps))
    if not common:
        return result
    states = {i: {mapping[i] for mapping in top_maps} for i in common}
    variable = sum(len(bases) > 1 for bases in states.values())
    outside = sum(query[i] not in states[i] for i in common)
    fixed = [i for i in common if len(states[i]) == 1]
    result.update({"within_reference_overlap": len(common) / len(sequence), "within_reference_variation": variable / len(common),
                   "query_outside_reference_alleles": outside / len(common),
                   "query_fixed_reference_mismatch": sum(query[i] not in states[i] for i in fixed) / len(fixed) if fixed else 0.0,
                   "outside_to_variation_ratio": min(100.0, outside / (variable + 1))})
    if len(runner_maps) != n or any(mapping is None for mapping in runner_maps):
        return result
    joint = common.intersection(*(mapping.keys() for mapping in runner_maps))
    other = {i: {mapping[i] for mapping in runner_maps} for i in joint}
    diagnostic = [i for i in joint if len(states[i]) == len(other[i]) == 1 and states[i] != other[i]]
    result.update({"observed_diagnostic_site_count": float(len(diagnostic)), "fixed_reference_separation": len(diagnostic) / len(joint) if joint else 0.0,
                   "diagnostic_top_support": sum(query[i] in states[i] for i in diagnostic) / len(diagnostic) if diagnostic else 0.0,
                   "diagnostic_runner_support": sum(query[i] in other[i] for i in diagnostic) / len(diagnostic) if diagnostic else 0.0,
                   "diagnostic_comparable_coverage": len(joint) / len(sequence)})
    return result


def self_check():
    evidence.self_check()
    cfg = config()
    mapping = lambda seq: dict(enumerate(seq, start=1))
    top, runner = [mapping("ACGTAC"), mapping("ACGTTC")], [mapping("TCGTAC"), mapping("TCGTAC")]
    for query in ["ACGTGC", "TCGTGC", "NCGTGC", "NNNNNN"]:
        assert reference_features(query, top, runner, 2, cfg) == evidence.reference_features(query, top, runner, cfg)
    a = reference_features("TCGTGC", top, runner, 2, cfg)
    b = reference_features("TCGTGC", top + [mapping("TCGTAC"), mapping("TCGTTC")], runner * 2, 4, cfg)
    assert b["observed_diagnostic_site_count"] == 0 and a["observed_diagnostic_site_count"] == 1
    assert b["within_reference_variation"] == 2/6 and b["query_outside_reference_alleles"] == 1/6
    assert reference_features("ACGTGC", top + [None, None], runner * 2, 4, cfg)["within_reference_overlap"] == 0


def features():
    prepare()
    cfg = config()
    source_paths = [PROTOCOL, Path(__file__), evidence.PROTOCOL, Path("experiments/reference_evidence.py"),
                    Path("experiments/fresh_development.py"), Path("experiments/learned_pilot.py"), ROOT / "panel_manifest.json"]
    source_paths += [ROOT / f"ref{size}/search/run.json" for size in [2, 4]]
    inputs = {path.as_posix(): digest(path) for path in source_paths}
    for size in [2, 4]:
        record = read(ROOT / f"ref{size}/search/run.json")
        assert record["hits_sha256"] == digest(ROOT / f"ref{size}/search/hits.tsv") and record["panel_sha256"] == digest(ROOT / "panel_manifest.json")
    destination = ROOT / "feature_manifest.json"
    if destination.exists():
        saved = read(destination)
        assert saved["inputs"] == inputs, "Frozen feature code/input changed"
        for name, checksum in saved["file_sha256"].items():
            assert digest(ROOT / name) == checksum
        return saved
    metadata = evidence.tsv(ROOT / "queries.tsv")
    for row in metadata:
        row["query_length"] = int(row["query_length"])
    sequences = {row.id: str(row.seq) for row in SeqIO.parse(ROOT / "queries.fasta", "fasta")}
    files = []
    for size in [2, 4]:
        directory = ROOT / f"ref{size}"
        pools = read_complete_pools(directory / "search/hits.tsv", {row["query_id"]: row for row in metadata}, directory / "reference")
        references = defaultdict(list)
        for row in load_barcodes(directory / "reference"):
            references[row.species].append(row.process_id)
        assert all(len(ids) == size for ids in references.values())
        needed = {identifier: {ref for candidate in prediction["candidates"][:2] for ref in references[candidate["species"]]}
                  for identifier, prediction in pools.items()}
        hsps, projected = {}, {}
        with (directory / "search/hits.tsv").open(encoding="utf-8") as handle:
            for line in handle:
                early = line.split("\t", 2)
                identifier, subject = early[0], early[1].removeprefix("lcl|")
                if subject not in needed[identifier]:
                    continue
                row = dict(zip(OUT_FIELDS, line.rstrip("\n").split("\t"), strict=True))
                hsp = {key: row[key] for key in ["qstart", "qend", "qseq", "sseq"]}
                hsps[(identifier, subject)] = hsp
                projected[(identifier, subject)] = pilot.project_reference(hsp)
        prepared = defaultdict(list)
        for row in metadata:
            identifier = row["query_id"]
            prediction = pools[identifier]
            top2 = prediction["candidates"][:2]
            best_hsps = [hsps.get((identifier, hit["reference_id"])) for hit in top2] + [None] * (2 - len(top2))
            maps = [[projected.get((identifier, ref)) for ref in references[hit["species"]]] for hit in top2]
            maps += [[]] * (2 - len(maps))
            values = {**pilot.extract_features(prediction, *best_hsps, cfg), **reference_features(sequences[identifier], maps[0], maps[1], size, cfg)}
            assert np.isfinite(list(values.values())).all()
            if size == 2:
                assert reference_features(sequences[identifier], maps[0], maps[1], size, cfg) == evidence.reference_features(sequences[identifier], maps[0], maps[1], cfg)
            eligible = guarded_decision(prediction, Thresholds(0, 0))["assigned_species"] is not None
            compact = compact_prediction(prediction)
            compact["candidates"] = compact["candidates"][:10]
            case = {**row, "features": values, "eligible": eligible, "top_species": top2[0]["species"] if top2 else None, "prediction": compact}
            if row["fold"] == "calibration":
                case["target"] = int(eligible and row["known_status"] == "known" and case["top_species"] == row["species"])
            prepared[row["fold"]].append(case)
        assert len(prepared["calibration"]) == 960 and len(prepared["validation"]) == 900
        for fold, rows in prepared.items():
            save_json(directory / f"{fold}.json", rows)
            files.append(f"ref{size}/{fold}.json")
        print(f"Frozen features: {size} references, 960 calibration / 900 validation", flush=True)
    result = {"inputs": inputs, "file_sha256": {name: digest(ROOT / name) for name in files},
              "validation_targets_computed": False, "n2_feature_equality_checked_on_all_1860_cases": True}
    save_json(destination, result)
    return result


def genus_folds(rows, cfg):
    assert all(row["fold"] == "calibration" for row in rows)
    kinds = defaultdict(set)
    for row in rows:
        kinds[row["genus"]].add(row["known_status"])
    strata = defaultdict(list)
    for genus, statuses in kinds.items():
        strata[tuple(sorted(statuses))].append(genus)
    result = {}
    for statuses, genera in sorted(strata.items()):
        genera.sort(key=lambda genus: order_key(cfg["seed"], "inner:" + genus))
        result.update({genus: i % 3 for i, genus in enumerate(genera)})
    return result


def train():
    features()
    assert not (ROOT / "training_manifest.json").exists(), "Completed training must be preserved"
    cfg = config()
    cases = {size: read(ROOT / f"ref{size}/calibration.json") for size in [2, 4]}
    assert [row["query_id"] for row in cases[2]] == [row["query_id"] for row in cases[4]]
    ceilings = {str(size): macro_species_rate([row for row in rows if row["known_status"] == "known"], lambda row: row["target"]) for size, rows in cases.items()}
    floor = min(ceilings.values()) * cfg["known_retention_of_retrievable"]
    folds = genus_folds(cases[2], cfg)
    save_json(ROOT / "genus_folds.json", folds)
    models, rules, audits = {}, {}, []
    (ROOT / "models").mkdir(exist_ok=True)
    for size, rows in cases.items():
        assert all(row["fold"] == "calibration" and row["calibration_kind"] != "masked_unknown" for row in rows)
        grid = [{"identity": identity, "coverage": coverage, **previous.brief(metrics(previous.rule_rows(rows, identity, coverage)))}
                for identity in cfg["rule_identity_grid"] for coverage in cfg["rule_coverage_grid"]]
        rules[f"ref{size}_rule_tuned"] = previous.select_operating_point(grid, floor, learned=False)
        rules[f"ref{size}_rule_transferred"] = {"identity": 95.0, "coverage": .8}
        write_tsv(ROOT / f"ref{size}_rule_grid.tsv", grid)
        y = np.array([row["target"] for row in rows])
        for specification in cfg["models"]:
            name = f"ref{size}_{specification['name']}"
            names = evidence.feature_names(specification, cfg)
            x = np.array([[row["features"][key] for key in names] for row in rows])
            oof = np.full(len(rows), np.nan)
            started = time.perf_counter()
            for fold in range(3):
                fitting = [i for i, row in enumerate(rows) if folds[row["genus"]] != fold]
                held = [i for i, row in enumerate(rows) if folds[row["genus"]] == fold]
                a, b = {rows[i]["genus"] for i in fitting}, {rows[i]["genus"] for i in held}
                assert not a & b
                model = pilot.make_model(specification, cfg)
                weights = pilot.fitting_weights([rows[i] for i in fitting], False)
                previous.fit(model, x[fitting], y[fitting], weights)
                oof[held] = pilot.score_model(model, x[held])
                audits.append({"model": name, "fold": fold, "training_genera": sorted(a), "held_genera": sorted(b),
                               "fitting_cases": len(fitting), "held_cases": len(held), "weight_sum": float(weights.sum())})
            assert np.isfinite(oof).all()
            score_grid = [{"threshold": float(t), **previous.brief(metrics(pilot.decision_rows(rows, oof, float(t))))} for t in np.linspace(0, 1, 101)]
            selected = previous.select_operating_point(score_grid, floor, learned=True)
            model = pilot.make_model(specification, cfg)
            previous.fit(model, x, y, pilot.fitting_weights(rows, False))
            path = ROOT / "models" / f"{name}.joblib"
            joblib.dump({"model": model, "features": names, "threshold": selected["threshold"], "reference_size": size,
                         "feature_manifest_sha256": digest(ROOT / "feature_manifest.json"),
                         "reference_sha256": digest(ROOT / f"ref{size}/reference/sequences.fasta")}, path)
            np.testing.assert_allclose(pilot.score_model(model, x), pilot.score_model(joblib.load(path)["model"], x), atol=1e-12, rtol=1e-12)
            parameters = ({"coefficients": dict(zip(names, model.named_steps["classifier"].coef_[0].tolist())),
                           "mean": model.named_steps["scale"].mean_.tolist(), "scale": model.named_steps["scale"].scale_.tolist(),
                           "iterations": model.named_steps["classifier"].n_iter_.tolist()}
                          if isinstance(model, Pipeline) else {"trees": len(model.estimators_), "importance": dict(zip(names, model.feature_importances_.tolist()))})
            models[name] = {"reference_size": size, "specification": specification, "features": names, "threshold": selected["threshold"],
                            "oof": selected, "fitting_cases": len(rows), "fitting_positives": int(y.sum()), "model_sha256": digest(path),
                            "parameters": parameters, "seconds": time.perf_counter() - started, "reload_verified": True}
            write_tsv(ROOT / f"{name}_oof.tsv", [{"query_id": row["query_id"], "genus": row["genus"], "inner_fold": folds[row["genus"]], "target": row["target"], "score": float(oof[i])} for i, row in enumerate(rows)])
            write_tsv(ROOT / f"{name}_threshold_grid.tsv", score_grid)
            print(f"Frozen {name}: 960 cases, {len(names)} features, threshold {selected['threshold']:.2f}", flush=True)
    save_json(ROOT / "rules.json", rules)
    save_json(ROOT / "cross_validation_audit.json", audits)
    shutil.copyfile(__file__, ROOT / "runner_snapshot.py")
    result = {"models": models, "rules": rules, "calibration_ceilings": ceilings, "common_known_correct_floor": floor,
              "feature_manifest_sha256": digest(ROOT / "feature_manifest.json"), "protocol_sha256": digest(PROTOCOL),
              "runner_sha256": digest(Path(__file__)), "validation_scored": False,
              "file_sha256": {name: digest(ROOT / name) for name in ["rules.json", "genus_folds.json", "cross_validation_audit.json"]},
              "versions": {name: version(name) for name in ["scikit-learn", "numpy", "scipy", "joblib"]}}
    save_json(ROOT / "training_manifest.json", result)
    return {"models_frozen": len(models), "calibration_ceilings": ceilings, "common_floor": floor, "validation_scored": False}


def bootstrap(terms, cfg):
    indexed = [(coefficient, {row["query_id"]: row for row in rows}) for coefficient, rows in terms]
    ids = set(indexed[0][1])
    assert all(set(rows) == ids for coefficient, rows in indexed)
    groups = defaultdict(list)
    for identifier in sorted(ids):
        first = indexed[0][1][identifier]
        known = first["known_status"] == "known"
        delta = 0
        for coefficient, rows in indexed:
            row = rows[identifier]
            assert row["species"] == first["species"] and row["known_status"] == first["known_status"]
            delta += coefficient * (int(row["assigned_species"] == row["species"]) if known else int(row["assigned_species"] is None))
        groups[(first["genus_category"], first["genus"], first["known_status"], first["species"])].append(delta)
    clusters = defaultdict(lambda: defaultdict(list))
    for (category, genus, status, species), values in groups.items():
        clusters[(category, genus)][status].append(float(np.mean(values)))
    matrices, counts = {}, {}
    for category, expected in [("congeneric", 20), ("known_only", 10), ("novel", 10)]:
        genera = sorted(genus for c, genus in clusters if c == category)
        assert len(genera) == expected
        matrices[category] = np.array([[np.mean(clusters[(category, genus)][status]) if clusters[(category, genus)][status] else 0 for status in ["known", "unknown"]] for genus in genera])
        counts[category] = np.array([sum(len(clusters[(category, genus)][status]) for genus in genera) for status in ["known", "unknown"]])
    totals = sum(counts.values())
    assert totals.tolist() == [30, 30]
    weights = {category: count / totals for category, count in counts.items()}
    point_components = sum(matrices[c].mean(axis=0) * weights[c] for c in matrices)
    actual = sum(coefficient * metrics(rows)["balanced_utility"] for coefficient, rows in terms)
    assert abs(actual - .5 * point_components.sum()) < 1e-12
    rng = np.random.default_rng(cfg["seed"])
    draws = [sum(matrix[rng.integers(0, len(matrix), len(matrix))].mean(axis=0) * weights[category] for category, matrix in matrices.items()) for _ in range(cfg["bootstrap_replicates"])]
    values = np.array(draws)
    return {"balanced_utility_difference": actual, "percentile_interval_95": np.quantile(.5 * values.sum(axis=1), [.025, .975]).tolist(),
            "known_correct_difference": float(point_components[0]), "unknown_rejection_difference": float(point_components[1]),
            "known_correct_interval_95": np.quantile(values[:, 0], [.025, .975]).tolist(),
            "unknown_rejection_interval_95": np.quantile(values[:, 1], [.025, .975]).tolist(),
            "replicates": len(draws), "genus_clusters": 40, "resampling": "Paired genus clusters stratified by design, species weights, all descendants together"}


def evaluate():
    features()
    assert not (ROOT / "summary.json").exists(), "Completed validation must be preserved"
    frozen = read(ROOT / "training_manifest.json")
    assert frozen["validation_scored"] is False and frozen["runner_sha256"] == digest(Path(__file__))
    assert frozen["protocol_sha256"] == digest(PROTOCOL) and frozen["feature_manifest_sha256"] == digest(ROOT / "feature_manifest.json")
    for name, checksum in frozen["file_sha256"].items():
        assert digest(ROOT / name) == checksum
    cases = {size: read(ROOT / f"ref{size}/validation.json") for size in [2, 4]}
    assert all(row["fold"] == "validation" and "target" not in row for rows in cases.values() for row in rows)
    assert [row["query_id"] for row in cases[2]] == [row["query_id"] for row in cases[4]]
    decisions = {}
    for name, definition in frozen["models"].items():
        size = definition["reference_size"]
        path = ROOT / "models" / f"{name}.joblib"
        assert digest(path) == definition["model_sha256"]
        bundle = joblib.load(path)
        assert bundle["reference_sha256"] == digest(ROOT / f"ref{size}/reference/sequences.fasta") and bundle["threshold"] == definition["threshold"]
        x = np.array([[row["features"][key] for key in bundle["features"]] for row in cases[size]])
        scores = pilot.score_model(bundle["model"], x)
        assert np.isfinite(scores).all()
        output = pilot.decision_rows(cases[size], scores, bundle["threshold"])
        for row, source in zip(output, cases[size], strict=True):
            row.update({key: source[key] for key in ["genus", "genus_category"]})
        decisions[name] = output
    for name, definition in frozen["rules"].items():
        size = int(name[3])
        decisions[name] = previous.rule_rows(cases[size], definition["identity"], definition["coverage"])
    cfg = config()
    comparisons = {"primary_reference_count_rf_base": bootstrap([(1, decisions["ref4_rf_base"]), (-1, decisions["ref2_rf_base"])], cfg),
                   "secondary_reference_count_lr_evidence": bootstrap([(1, decisions["ref4_lr_evidence"]), (-1, decisions["ref2_lr_evidence"])], cfg),
                   "ablation_feature_by_coverage_interaction": bootstrap([(1, decisions["ref4_lr_evidence"]), (-1, decisions["ref4_lr_base"]), (-1, decisions["ref2_lr_evidence"]), (1, decisions["ref2_lr_base"])], cfg)}
    fields = ["query_id", "parent_id", "species", "genus", "genus_category", "known_status", "unknown_stratum", "scenario", "query_length", "assigned_species", "status", "acceptance_score", "score_threshold"]
    write_tsv(ROOT / "validation_decisions.tsv", [{"method": name, **{key: row.get(key, "") for key in fields}} for name, rows in decisions.items() for row in rows])
    per_species = []
    for name, rows in decisions.items():
        for species in sorted({row["species"] for row in rows}):
            subset = [row for row in rows if row["species"] == species]
            per_species.append({"method": name, "species": species, "genus": subset[0]["genus"], "known_status": subset[0]["known_status"], "queries": len(subset),
                                "assigned": sum(row["assigned_species"] is not None for row in subset), "correct": sum(row["assigned_species"] == species for row in subset)})
    write_tsv(ROOT / "per_species.tsv", per_species)
    save_json(ROOT / "per_scenario.json", {name: {scenario: metrics([row for row in rows if row["scenario"] == scenario]) for scenario in sorted({row["scenario"] for row in rows})} for name, rows in decisions.items()})
    result = {"validation": {name: metrics(rows) for name, rows in decisions.items()}, "comparisons": comparisons,
              "retrieval_ceilings_validation": {str(size): macro_species_rate([row for row in rows if row["known_status"] == "known"], lambda row: row["eligible"] and row["top_species"] == row["species"]) for size, rows in cases.items()},
              "training_manifest_sha256": digest(ROOT / "training_manifest.json"), "panel_manifest_sha256": digest(ROOT / "panel_manifest.json"),
              "original_final_test_evaluated": False, "scope": cfg["scope"],
              "output_sha256": {name: digest(ROOT / name) for name in ["validation_decisions.tsv", "per_species.tsv", "per_scenario.json"]}}
    save_json(ROOT / "summary.json", result)
    return {"validation": {name: previous.brief(score) for name, score in result["validation"].items()}, "comparisons": comparisons}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("phase", choices=["prepare", "search", "features", "train", "evaluate"])
    phase = parser.parse_args().phase
    self_check()
    result = {"prepare": prepare, "search": search, "features": features, "train": train, "evaluate": evaluate}[phase]()
    if phase == "prepare":
        result = {key: result[key] for key in ["calibration_known_species", "calibration_queries", "validation_queries", "validation_known_species", "validation_unknown_species", "new_validation_genera", "reference_counts"]}
    print(json.dumps(result, indent=2), flush=True)
