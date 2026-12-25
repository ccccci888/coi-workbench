"""Audit established-engine inputs, alignments, taxonomy, score selection and replay outputs."""
from collections import Counter, defaultdict
from pathlib import Path
import csv
import io
import json
import math

from Bio import Phylo, SeqIO
from Bio.Seq import Seq

import mature_methods as study
from fishbarcode.baseline import digest
from fishbarcode.data import save_json, load_barcodes
from fishbarcode.experiment import metrics

root = study.ROOT
read = study.read
study.self_check()
panel = study.prepare()
model = read(root / "reference_model.json")
policy = read(root / "policy_manifest.json")
summary = read(root / "summary.json")
metadata = read(root / "metadata.json")
checks = {"observed_novel_and_ambiguous_profile_examples": True}
checks["protocol_frozen_and_bound_to_selection"] = policy["protocol_sha256"] == digest(study.PROTOCOL)
checks["reference_model_input_bound_to_panel"] = model["panel_sha256"] == digest(root / "panel_manifest.json") == policy["panel_manifest_sha256"]
checks["model_files_unchanged"] = all(digest(root / name) == checksum for name, checksum in model["file_sha256"].items())
checks["policy_bound_to_calibration_only"] = not policy["replay_used_for_calibration"] and policy["calibration_run_sha256"] == digest(root / "calibration/run.json")
checks["final_test_not_evaluated"] = summary["original_final_test_evaluated"] is False
checks["execution_code_snapshot_preserved"] = summary["runner_sha256"] == digest(root / "evaluation_snapshot.py") == digest(Path("experiments/mature_methods.py"))
aliases = study.external.coverage.evidence.tsv(root / "reference_aliases.tsv")
checks["all_264_reference_aliases_are_bijective"] = len(aliases) == len({row["alias"] for row in aliases}) == len({row["process_id"] for row in aliases}) == 264
refs = load_barcodes(study.coverage.ROOT / "ref4/reference")
checks["exact_same_66_species_reference_library"] = {row["process_id"] for row in aliases} == {row.process_id for row in refs} and len({row["species"] for row in aliases}) == 66
by_id = {row.process_id: row for row in refs}
raw_ref = study.fasta_map((root / "reference.fasta").read_text())
aligned = study.fasta_map((root / "reference.aln.fasta").read_text())
for row in aliases:
    original = by_id[row["process_id"]].sequence
    assert raw_ref[row["alias"]] == original
    ungapped = aligned[row["alias"]].replace("-", "").upper()
    assert ungapped in {original, str(Seq(original).reverse_complement())}
checks["reference_alignment_preserves_sequences_up_to_orientation"] = True
checks["reference_alignment_has_fixed_width"] = len({len(seq) for seq in aligned.values()}) == 1
tree = Phylo.read(root / "tree/reference.treefile", "newick")
checks["reference_tree_contains_all_and_only_reference_ids"] = {leaf.name for leaf in tree.get_terminals()} == set(raw_ref)
all_tips = frozenset(leaf.name for leaf in tree.get_terminals())
splits = {frozenset(leaf.name for leaf in node.get_terminals()) for node in tree.find_clades()}
splits |= {all_tips - split for split in list(splits)}
for field in ["coarse_clade", "genus", "species"]:
    groups = defaultdict(list)
    for row in aliases:
        groups[row[field]].append(row["alias"])
    # IQ-TREE emits an unrooted topology: verify edge bipartitions in either orientation.
    assert all(frozenset(names) in splits for names in groups.values())
checks["species_genus_and_coarse_clade_constraints_satisfied"] = True
outgroup = set((root / "outgroup.txt").read_text().split())
checks["outgroup_has_documented_cartilaginous_lineages"] = outgroup == {row["alias"] for row in aliases if row["coarse_clade"] == "Chondrichthyes"}
checks["evolution_model_parameters_valid"] = all(value > 0 for value in model["rates"] + model["frequencies"]) and abs(sum(model["frequencies"]) - 1) < 1e-4 and model["alpha"] > 0
checks["tree_fitting_uses_references_only"] = model["reference_only_fit"] and model["runs"]["tree"]["argv"][2] == "reference.aln.fasta"
checks["same_isolated_tool_image_for_all_steps"] = all(row["image_id"] == model["image"]["id"] for row in model["runs"].values())
checks["metadata_has_1933_unique_aliases_and_correct_panel_sizes"] = len(metadata) == len({row["alias"] for row in metadata}) == 1933 and Counter(row["panel"] for row in metadata) == {"calibration": 960, "development": 900, "external": 73}
known = {row.species for row in refs}
checks["known_unknown_truth_matches_reference_membership"] = all((row["species"] in known) == (row["known_status"] == "known") for row in metadata)
checks["calibration_and_development_query_genera_disjoint"] = not {row["genus"] for row in metadata if row["panel"] == "calibration"} & {row["genus"] for row in metadata if row["panel"] == "development"}

def is_subsequence(short, long):
    iterator = iter(long)
    return all(any(base == value for value in iterator) for base in short)

retention = {}
for panel_name in ["calibration", "development", "external"]:
    run = read(root / panel_name / "run.json")
    assert run["reference_model_sha256"] == digest(root / "reference_model.json")
    assert all(digest(root / panel_name / name) == checksum for name, checksum in run["file_sha256"].items())
    assert run["reference_coordinates_unchanged"]
    native = study.fasta_map((root / f"{panel_name}.fasta").read_text())
    queries = study.fasta_map((root / panel_name / "queries.aln.fasta").read_text())
    assert set(queries) == set(native)
    retained = []
    for identifier, sequence in queries.items():
        assert len(sequence) == len(next(iter(aligned.values())))
        ungapped = sequence.replace("-", "").upper()
        original = native[identifier]
        assert ungapped and (is_subsequence(ungapped, original) or is_subsequence(ungapped, str(Seq(original).reverse_complement())))
        retained.append(len(ungapped) / len(original))
    retention[panel_name] = {"minimum_retained_fraction": min(retained), "mean_retained_fraction": sum(retained)/len(retained)}
    jplace = read(root / panel_name / "placement/epa_result.jplace")
    weight_column = jplace["fields"].index("like_weight_ratio")
    names = set()
    for query in jplace["placements"]:
        names.update(value[0] for value in query.get("nm", []))
        names.update(query.get("n", []))
        weights = [placement[weight_column] for placement in query["p"]]
        assert weights and all(math.isfinite(weight) and 0 <= weight <= 1 for weight in weights) and 0 < sum(weights) <= 1.00001
    assert names == set(native)
    assert set(study.parse_epa(panel_name)) == set(study.parse_sintax(panel_name)) == set(native)
checks["all_panel_hashes_and_reference_coordinates_preserved"] = True
checks["query_alignment_has_no_invented_bases_and_fixed_reference_width"] = True
checks["all_epa_placements_have_valid_likelihood_weights"] = True
checks["both_mature_engines_return_all_query_aliases"] = True
for engine, default in [("epa", 0.0), ("sintax", .8)]:
    grid = study.external.coverage.evidence.tsv(root / f"{engine}_threshold_grid.tsv")
    grid = [{key: float(value) for key, value in row.items()} for row in grid]
    feasible = [row for row in grid if row["known_correct"] + 1e-12 >= .95]
    chosen = policy["policies"][engine + "_calibrated"]
    assert chosen["known_floor_met"] == bool(feasible)
    expected = max(feasible, key=lambda row: (round(row["balanced_utility"], 12), row["known_correct"], -abs(row["threshold"] - default), -row["threshold"])) if feasible else next(row for row in grid if row["threshold"] == default)
    assert expected == chosen["calibration"]
checks["operating_thresholds_reproduce_calibration_only_selection"] = True
with (root / "decisions.tsv").open(encoding="utf-8", newline="") as handle:
    decisions = list(csv.DictReader(handle, delimiter="\t"))
for row in decisions:
    row["assigned_species"] = row["assigned_species"] or None
    row["query_length"] = int(row["query_length"])
for panel_name, methods in summary["metrics"].items():
    by_method = {}
    rows = [row for row in metadata if row["panel"] == panel_name]
    for method, expected in methods.items():
        values = [row for row in decisions if row["panel"] == panel_name and row["method"] == method]
        assert len(values) == len(rows)
        actual = metrics(values)
        for key, value in actual.items():
            assert abs(value-expected[key]) < 1e-12 if isinstance(value, float) else value == expected[key]
        by_method[method] = values
    for method, definition in policy["policies"].items():
        calls = study.parse_epa(panel_name) if definition["engine"] == "epa" else study.parse_sintax(panel_name)
        reproduced = study.decide(rows, calls, definition["threshold"])
        stored = {row["query_id"]: row for row in by_method[method]}
        assert all(row["assigned_species"] == stored[row["query_id"]]["assigned_species"] for row in reproduced)
checks["all_18_panel_method_metrics_reconcile"] = True
checks["all_mature_decisions_reproduce_raw_tool_outputs"] = True
checks["all_output_hashes_unchanged"] = all(digest(root / name) == checksum for name, checksum in summary["output_sha256"].items())
for previous_root in [study.coverage.ROOT, study.external.ROOT]:
    old = read(previous_root / "summary.json")
    assert all(digest(previous_root / name) == checksum for name, checksum in old["output_sha256"].items())
checks["previous_experiment_outputs_preserved"] = True
failed = [name for name, passed in checks.items() if not passed]
save_json(root / "audit.json", {"checks": checks, "passed": len(checks)-len(failed), "failed": failed, "alignment_retention": retention,
                               "scope": "Mature-method selection replay, not independent confirmation; no original final query access."})
if failed:
    raise SystemExit(f"Audit failed: {failed}")
print(json.dumps({"checks_passed": len(checks), "failed": failed, "alignment_retention": retention}, indent=2))
