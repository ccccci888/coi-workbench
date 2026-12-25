"""Established classifier benchmark, with isolated artifacts and reference-only phylogenetics."""
from collections import Counter, defaultdict
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import time

from Bio import SeqIO

import reference_coverage as coverage
import external_validation as external
from fishbarcode.baseline import digest
from fishbarcode.data import load_barcodes, save_json, write_tsv
from fishbarcode.experiment import metrics

ROOT = Path("artifacts/mature_methods")
PROTOCOL = Path("experiments/mature_methods_protocol.json")
IMAGE_META = Path("tools/mature/image.json")
read = coverage.read


def prepare():
    paths = [PROTOCOL, coverage.ROOT / "training_manifest.json", coverage.ROOT / "ref4/reference/sequences.fasta", coverage.ROOT / "ref4/reference/metadata.tsv",
             coverage.ROOT / "ref4/calibration.json", coverage.ROOT / "ref4/validation.json", coverage.ROOT / "queries.fasta",
             external.ROOT / "panel_manifest.json", external.ROOT / "native_queries.fasta", external.ROOT / "native_queries.tsv",
             Path("tools/mature/source_metadata/genus_lineages.json")]
    inputs = {path.as_posix(): digest(path) for path in paths}
    destination = ROOT / "panel_manifest.json"
    if destination.exists():
        saved = read(destination)
        assert saved["inputs"] == inputs
        for name, checksum in saved["file_sha256"].items():
            assert digest(ROOT / name) == checksum
        return saved
    references = load_barcodes(coverage.ROOT / "ref4/reference")
    lineages = read("tools/mature/source_metadata/genus_lineages.json")
    rows = {"calibration": read(coverage.ROOT / "ref4/calibration.json"), "development": read(coverage.ROOT / "ref4/validation.json"),
            "external": external.coverage.evidence.tsv(external.ROOT / "native_queries.tsv")}
    sequences = {record.id: str(record.seq) for record in SeqIO.parse(coverage.ROOT / "queries.fasta", "fasta")}
    sequences.update({record.id: str(record.seq) for record in SeqIO.parse(external.ROOT / "native_queries.fasta", "fasta")})
    ROOT.mkdir(parents=True, exist_ok=True)
    ref_aliases, taxonomy, outgroup = [], [], []
    with (ROOT / "reference.fasta").open("w", encoding="ascii", newline="\n") as fasta, (ROOT / "sintax_reference.fasta").open("w", encoding="ascii", newline="\n") as sintax:
        for i, row in enumerate(sorted(references, key=lambda record: record.process_id)):
            alias = f"R{i:05d}"
            coarse = lineages[row.genus]["coarse_clade"]
            species = row.species.replace(" ", "_")
            path = f"Animalia;{coarse};{row.genus};{species}"
            taxonomy.append(f"{alias}\t{path}\n")
            fasta.write(f">{alias}\n{row.sequence}\n")
            sintax.write(f">{alias};tax=k:Animalia,c:{coarse},g:{row.genus},s:{species};\n{row.sequence}\n")
            ref_aliases.append({"alias": alias, "process_id": row.process_id, "species": row.species, "genus": row.genus, "coarse_clade": coarse})
            if coarse == "Chondrichthyes":
                outgroup.append(alias)
    assert len(references) == 264 and outgroup and len(outgroup) < len(references)
    (ROOT / "taxonomy.tsv").write_text("".join(taxonomy), encoding="ascii")
    (ROOT / "outgroup.txt").write_text("\n".join(outgroup) + "\n", encoding="ascii")
    write_tsv(ROOT / "reference_aliases.tsv", ref_aliases)
    aliases, metadata = [], []
    for panel, cases in rows.items():
        with (ROOT / f"{panel}.fasta").open("w", encoding="ascii", newline="\n") as handle:
            for i, row in enumerate(cases):
                alias = f"Q{list(rows).index(panel)}_{i:05d}"
                identifier = row["query_id"]
                handle.write(f">{alias}\n{sequences[identifier]}\n")
                keep = {key: row[key] for key in ["query_id", "parent_id", "species", "genus", "known_status", "unknown_stratum", "scenario", "query_length"]}
                if panel != "external":
                    keep["genus_category"] = row["genus_category"]
                else:
                    keep["study_key"] = row["study_key"]
                metadata.append({"alias": alias, "panel": panel, **keep})
    assert [len(rows[name]) for name in rows] == [960, 900, 73]
    save_json(ROOT / "metadata.json", metadata)
    files = ["reference.fasta", "sintax_reference.fasta", "taxonomy.tsv", "outgroup.txt", "reference_aliases.tsv", "metadata.json", "calibration.fasta", "development.fasta", "external.fasta"]
    result = {"inputs": inputs, "panels": {name: len(cases) for name, cases in rows.items()}, "reference_sequences": 264, "outgroup_sequences": len(outgroup),
              "file_sha256": {name: digest(ROOT / name) for name in files}, "scope": "Already-inspected development/external replay; no final-test access"}
    save_json(destination, result)
    return result


def container(argv, label, timeout=1200):
    """Mount only experiment artifacts. Tool image gets no project-wide files or credentials."""
    image = read(IMAGE_META)["id"]
    command = ["docker", "run", "--rm", "--network", "none", "--cpus", "4", "--memory", "6g", "-v", str(ROOT.resolve()) + ":/work", "-w", "/work", image, *argv]
    start = time.perf_counter()
    output = subprocess.run(command, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=timeout)
    elapsed = time.perf_counter() - start
    log = ROOT / "logs" / f"{label}.log"
    log.parent.mkdir(exist_ok=True)
    log.write_text(output.stdout + "\n" + output.stderr, encoding="utf-8")
    if output.returncode:
        raise RuntimeError(f"{label} failed ({output.returncode}); see {log}: {output.stderr[-1600:]}")
    return output.stdout, {"argv": argv, "image_id": image, "seconds": elapsed, "log_sha256": digest(log)}


def fasta_map(text):
    import io
    result = {}
    for record in SeqIO.parse(io.StringIO(text), "fasta"):
        identifier = record.id
        if identifier.startswith("_R_"):
            identifier = identifier[3:]
        assert identifier not in result
        result[identifier] = str(record.seq)
    return result


def write_fasta(path, values):
    with Path(path).open("w", encoding="ascii", newline="\n") as handle:
        for identifier, sequence in values.items():
            handle.write(f">{identifier}\n{sequence}\n")


def fit_reference():
    prepare()
    destination = ROOT / "reference_model.json"
    if destination.exists():
        saved = read(destination)
        assert saved["panel_sha256"] == digest(ROOT / "panel_manifest.json")
        for name, checksum in saved["file_sha256"].items():
            assert digest(ROOT / name) == checksum
        return saved
    runs = {}
    for program, args in [("epa", ["epa-ng", "-v"]), ("gappa", ["gappa", "--help"]), ("iqtree", ["iqtree2", "--version"]), ("vsearch", ["vsearch", "--version"]), ("mafft", ["mafft", "--version"])]:
        stdout, runs[program + "_version"] = container(args, program + "_version")
    stdout, runs["reference_alignment"] = container(["mafft", "--thread", "4", "--auto", "--adjustdirectionaccurately", "reference.fasta"], "reference_alignment")
    aligned = fasta_map(stdout)
    assert set(aligned) == {row["alias"] for row in external.coverage.evidence.tsv(ROOT / "reference_aliases.tsv")}
    assert len({len(sequence) for sequence in aligned.values()}) == 1
    write_fasta(ROOT / "reference.aln.fasta", aligned)
    (ROOT / "constraint").mkdir(exist_ok=True)
    stdout, runs["constraint"] = container(["gappa", "prepare", "taxonomy-tree", "--taxon-list-file", "taxonomy.tsv", "--out-dir", "constraint", "--threads", "4"], "constraint")
    (ROOT / "tree").mkdir(exist_ok=True)
    stdout, runs["tree"] = container(["iqtree2", "-s", "reference.aln.fasta", "-T", "4", "-fast", "-keep-ident", "-m", "GTR+G4", "-g", "constraint/taxonomy_tree.newick", "-seed", str(read(PROTOCOL)["seed"]), "-pre", "tree/reference"], "tree", timeout=1800)
    # IQ-TREE's report contains one final parameter block; convert exactly to EPA's model syntax.
    report = (ROOT / "tree/reference.iqtree").read_text(encoding="utf-8")
    rates = []
    for a, b in [("A", "C"), ("A", "G"), ("A", "T"), ("C", "G"), ("C", "T"), ("G", "T")]:
        match = re.search(rf"{a}-{b}:\s*([0-9.eE+-]+)", report)
        assert match, f"Missing {a}-{b} rate"
        rates.append(float(match.group(1)))
    frequencies = []
    for base in "ACGT":
        match = re.search(rf"pi\({base}\)\s*=\s*([0-9.eE+-]+)", report)
        assert match, f"Missing {base} frequency"
        frequencies.append(float(match.group(1)))
    match = re.search(r"Gamma shape alpha:\s*([0-9.eE+-]+)", report)
    assert match
    alpha = float(match.group(1))
    model = "GTR{" + "/".join(map(str, rates)) + "}+FU{" + "/".join(map(str, frequencies)) + "}+G4{" + str(alpha) + "}"
    (ROOT / "epa_model.txt").write_text(model + "\n", encoding="ascii")
    stdout, runs["sintax_db"] = container(["vsearch", "--makeudb_usearch", "sintax_reference.fasta", "--output", "sintax.udb"], "sintax_db")
    files = ["reference.aln.fasta", "constraint/taxonomy_tree.newick", "tree/reference.treefile", "tree/reference.iqtree", "epa_model.txt", "sintax.udb"]
    saved = {"panel_sha256": digest(ROOT / "panel_manifest.json"), "image": read(IMAGE_META), "model": model, "rates": rates, "frequencies": frequencies, "alpha": alpha, "runs": runs,
             "file_sha256": {name: digest(ROOT / name) for name in files}, "reference_only_fit": True}
    save_json(destination, saved)
    return saved


def predict():
    reference_model = fit_reference()
    result = {}
    refs = fasta_map((ROOT / "reference.aln.fasta").read_text(encoding="ascii"))
    for panel in ["calibration", "development", "external"]:
        directory = ROOT / panel
        destination = directory / "run.json"
        if destination.exists():
            saved = read(destination)
            assert saved["reference_model_sha256"] == digest(ROOT / "reference_model.json")
            for name, checksum in saved["file_sha256"].items():
                assert digest(directory / name) == checksum
            result[panel] = saved["runs"]
            continue
        directory.mkdir(exist_ok=True)
        runs = {}
        stdout, runs["query_alignment"] = container(["mafft", "--thread", "4", "--addfragments", f"{panel}.fasta", "--keeplength", "--adjustdirectionaccurately", "reference.aln.fasta"], panel + "_alignment")
        combined = fasta_map(stdout)
        assert all(combined[key] == seq for key, seq in refs.items()), "Query alignment changed reference coordinates"
        queries = {key: seq for key, seq in combined.items() if key not in refs}
        assert set(queries) == set(fasta_map((ROOT / f"{panel}.fasta").read_text(encoding="ascii")))
        write_fasta(directory / "queries.aln.fasta", queries)
        (directory / "placement").mkdir(exist_ok=True)
        stdout, runs["epa"] = container(["epa-ng", "--tree", "tree/reference.treefile", "--ref-msa", "reference.aln.fasta", "--query", f"{panel}/queries.aln.fasta", "--out-dir", f"{panel}/placement", "--model", reference_model["model"], "--threads", "4"], panel + "_epa")
        (directory / "taxonomy").mkdir(exist_ok=True)
        stdout, runs["gappa"] = container(["gappa", "examine", "assign", "--jplace-path", f"{panel}/placement/epa_result.jplace", "--taxon-file", "taxonomy.tsv", "--root-outgroup", "outgroup.txt", "--ranks-string", "kingdom|class|genus|species", "--out-dir", f"{panel}/taxonomy", "--per-query-results", "--threads", "4"], panel + "_gappa")
        stdout, runs["sintax"] = container(["vsearch", "--sintax", f"{panel}.fasta", "--sintax_random", "--db", "sintax.udb", "--tabbedout", f"{panel}/sintax.tsv", "--strand", "both", "--randseed", str(read(PROTOCOL)["seed"]), "--threads", "1"], panel + "_sintax")
        files = ["queries.aln.fasta", "placement/epa_result.jplace", "taxonomy/per_query.tsv", "sintax.tsv"]
        saved = {"reference_model_sha256": digest(ROOT / "reference_model.json"), "runs": runs, "reference_coordinates_unchanged": True,
                 "file_sha256": {name: digest(directory / name) for name in files}}
        save_json(destination, saved)
        result[panel] = runs
        print(f"Completed mature-method predictions: {panel}", flush=True)
    return {panel: {name: round(row["seconds"], 3) for name, row in runs.items()} for panel, runs in result.items()}


def descend_profile(profile):
    """Author benchmark's observed-child vs unallocated-parent-mass rule, exact path matching."""
    prefix, parent_mass = (), 1.0
    for depth in range(1, 5):
        children = sorted([(path, mass) for path, mass in profile.items() if len(path) == depth and path[:-1] == prefix], key=lambda row: (-row[1], row[0]))
        if not children:
            return {"species": None, "score": 0.0, "reason": f"no_observed_rank_{depth}"}
        total = sum(mass for path, mass in children)
        # Gappa's TSV is rounded to ~4 significant digits. Match the author's
        # text-output workflow, allowing only the corresponding rounding budget.
        rounding = lambda value: .5 * 10 ** (math.floor(math.log10(value)) - 3) if value > 0 else 0
        budget = rounding(parent_mass) + sum(rounding(value) for path, value in children) + 1e-12
        assert total <= parent_mass + budget, "Taxonomic profile mass exceeds its rounding budget"
        residual = max(0.0, parent_mass - total)
        path, mass = children[0]
        if residual > mass + 1e-12:
            return {"species": None, "score": residual, "reason": f"novel_or_unrepresented_rank_{depth}"}
        if len(children) > 1 and abs(mass - children[1][1]) <= 1e-12:
            return {"species": None, "score": mass, "reason": f"ambiguous_rank_{depth}"}
        prefix, parent_mass = path, mass
    return {"species": prefix[-1].replace("_", " "), "score": parent_mass, "reason": "observed_species_best"}


def parse_epa(panel):
    profiles = defaultdict(dict)
    with (ROOT / panel / "taxonomy/per_query.tsv").open(encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith("name"):
                continue
            fields = line.rstrip("\n").split()
            assert len(fields) == 6
            identifier, mass, path = fields[0], float(fields[4]), tuple(fields[5].split(";"))
            assert path not in profiles[identifier]
            profiles[identifier][path] = mass
    return {identifier: descend_profile(profile) for identifier, profile in profiles.items()}


def parse_sintax(panel):
    result = {}
    with (ROOT / panel / "sintax.tsv").open(encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            assert fields[0] not in result
            match = re.search(r"(?:^|,)s:([^,()]+)\(([0-9.]+)\)", fields[1] if len(fields) > 1 else "")
            result[fields[0]] = {"species": match.group(1).replace("_", " ") if match else None, "score": float(match.group(2)) if match else 0.0,
                                 "reason": "sintax_bootstrap" if match else "no_sintax_species"}
    return result


def self_check():
    assert descend_profile({("Animalia",): 1, ("Animalia", "Fish"): 1, ("Animalia", "Fish", "A"): 1,
                            ("Animalia", "Fish", "A", "A_one"): .8, ("Animalia", "Fish", "A", "A_two"): .1})["species"] == "A one"
    assert descend_profile({("Animalia",): 1, ("Animalia", "Fish"): 1, ("Animalia", "Fish", "A"): 1,
                            ("Animalia", "Fish", "A", "A_one"): .3})["reason"] == "novel_or_unrepresented_rank_4"
    assert descend_profile({("Animalia",): 1, ("Animalia", "Fish"): 1, ("Animalia", "Fish", "A"): 1,
                            ("Animalia", "Fish", "A", "A_one"): .5, ("Animalia", "Fish", "A", "A_two"): .5})["species"] is None


def decide(rows, calls, threshold):
    result = []
    for row in rows:
        call = calls.get(row["alias"], {"species": None, "score": 0.0, "reason": "missing_prediction"})
        accept = call["species"] is not None and call["score"] + 1e-12 >= threshold
        result.append({**row, "assigned_species": call["species"] if accept else None, "acceptance_score": call["score"], "threshold": threshold,
                       "decision_reason": call["reason"] if accept or call["species"] is None else "below_threshold", "status": "species_assigned" if accept else "review_required"})
    return result


def calibrate():
    prepare()
    self_check()
    destination = ROOT / "policy_manifest.json"
    assert not destination.exists(), "Policies already frozen; preserve operating points"
    rows = [row for row in read(ROOT / "metadata.json") if row["panel"] == "calibration"]
    assert len(rows) == 960
    policies = {}
    for engine, calls, default in [("epa", parse_epa("calibration"), 0.0), ("sintax", parse_sintax("calibration"), .8)]:
        grid = []
        for i in range(101):
            threshold = i / 100
            score = metrics(decide(rows, calls, threshold))
            grid.append({"threshold": threshold, **coverage.previous.brief(score)})
        feasible = [row for row in grid if row["known_correct"] + 1e-12 >= .95]
        if feasible:
            chosen = max(feasible, key=lambda row: (round(row["balanced_utility"], 12), row["known_correct"], -abs(row["threshold"] - default), -row["threshold"]))
        else:
            chosen = next(row for row in grid if abs(row["threshold"] - default) < 1e-12)
        policies[engine + "_default"] = {"engine": engine, "threshold": default, "kind": "published_default"}
        policies[engine + "_calibrated"] = {"engine": engine, "threshold": chosen["threshold"], "kind": "calibration_selection" if feasible else "infeasible_floor_default_retained",
                                            "known_floor_met": bool(feasible), "calibration": chosen}
        write_tsv(ROOT / f"{engine}_threshold_grid.tsv", grid)
    result = {"policies": policies, "protocol_sha256": digest(PROTOCOL), "panel_manifest_sha256": digest(ROOT / "panel_manifest.json"),
              "reference_model_sha256": digest(ROOT / "reference_model.json"), "calibration_run_sha256": digest(ROOT / "calibration/run.json"),
              "shared_known_correct_floor": .95, "replay_used_for_calibration": False}
    save_json(destination, result)
    return result


def evaluate():
    self_check()
    prepare()
    assert not (ROOT / "summary.json").exists(), "Completed comparison must be preserved"
    policies = read(ROOT / "policy_manifest.json")
    assert policies["protocol_sha256"] == digest(PROTOCOL) and policies["panel_manifest_sha256"] == digest(ROOT / "panel_manifest.json")
    metadata = read(ROOT / "metadata.json")
    all_rows, results, comparisons = [], {}, {}
    for panel in ["calibration", "development", "external"]:
        rows = [row for row in metadata if row["panel"] == panel]
        calls = {"epa": parse_epa(panel), "sintax": parse_sintax(panel)}
        result = {}
        for name, policy in policies["policies"].items():
            result[name] = decide(rows, calls[policy["engine"]], policy["threshold"])
        if panel in ["calibration", "development"]:
            fold = "calibration" if panel == "calibration" else "validation"
            old_rows = read(coverage.ROOT / f"ref4/{fold}.json")
            result["blast_rule"] = coverage.previous.rule_rows(old_rows, 95, .8)
            definition = read(coverage.ROOT / "training_manifest.json")["models"]["ref4_rf_base"]
            import joblib
            import numpy as np
            bundle = joblib.load(coverage.ROOT / "models/ref4_rf_base.joblib")
            x = np.array([[row["features"][key] for key in bundle["features"]] for row in old_rows])
            result["rf_base"] = coverage.pilot.decision_rows(old_rows, coverage.pilot.score_model(bundle["model"], x), definition["threshold"])
        else:
            with (external.ROOT / "native_decisions.tsv").open(encoding="utf-8", newline="") as handle:
                old = list(csv.DictReader(handle, delimiter="\t"))
            for name, old_name in [("blast_rule", "ref4_rule_tuned"), ("rf_base", "ref4_rf_base")]:
                result[name] = [{**row, "assigned_species": row["assigned_species"] or None} for row in old if row["method"] == old_name]
        for name, values in result.items():
            index = {row["query_id"]: row for row in rows}
            assert set(index) == {row["query_id"] for row in values}
            for row in values:
                row.update({key: index[row["query_id"]][key] for key in ["genus", "panel"]})
                if panel != "external":
                    row["genus_category"] = index[row["query_id"]]["genus_category"]
        results[panel] = {name: metrics(values) for name, values in result.items()}
        if panel == "external":
            comparisons[panel] = {name: external.genus_bootstrap(values, result["blast_rule"], read(PROTOCOL) | {"bootstrap_replicates": 1000})
                                  for name, values in result.items() if name not in {"blast_rule", "rf_base"}}
        elif panel == "development":
            comparisons[panel] = {name: coverage.bootstrap([(1, values), (-1, result["blast_rule"])], read(PROTOCOL) | {"bootstrap_replicates": 1000})
                                  for name, values in result.items() if name not in {"blast_rule", "rf_base"}}
        fields = ["query_id", "parent_id", "species", "genus", "known_status", "unknown_stratum", "scenario", "query_length", "assigned_species", "status", "acceptance_score", "decision_reason"]
        all_rows.extend({"panel": panel, "method": name, **{key: row.get(key, "") for key in fields}} for name, values in result.items() for row in values)
    write_tsv(ROOT / "decisions.tsv", all_rows)
    save_json(ROOT / "parser_calls.json", {panel: {"epa": parse_epa(panel), "sintax": parse_sintax(panel)} for panel in ["calibration", "development", "external"]})
    shutil.copyfile(__file__, ROOT / "evaluation_snapshot.py")
    result = {"metrics": results, "comparisons": comparisons, "policies": policies["policies"], "reference_model_sha256": digest(ROOT / "reference_model.json"),
              "policy_manifest_sha256": digest(ROOT / "policy_manifest.json"), "runner_sha256": digest(Path(__file__)),
              "scope": "Mature-method selection on previously inspected replay datasets; not a new independent confirmation", "original_final_test_evaluated": False,
              "output_sha256": {name: digest(ROOT / name) for name in ["decisions.tsv", "parser_calls.json"]}}
    save_json(ROOT / "summary.json", result)
    return {panel: {name: coverage.previous.brief(score) for name, score in values.items()} for panel, values in results.items()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("phase", choices=["prepare", "fit", "predict", "calibrate", "evaluate"])
    phase = parser.parse_args().phase
    result = {"prepare": prepare, "fit": fit_reference, "predict": predict, "calibrate": calibrate, "evaluate": evaluate}[phase]()
    if phase == "prepare":
        result = {key: result[key] for key in ["panels", "reference_sequences", "outgroup_sequences"]}
    print(json.dumps(result, indent=2), flush=True)
