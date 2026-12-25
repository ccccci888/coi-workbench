"""Source, sequence-overlap, and frozen-model audits; no fitting or new selection."""
from collections import Counter, defaultdict
from copy import deepcopy
from pathlib import Path
import json
import re

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation, Reference
import joblib
import numpy as np

import external_validation as study
from fishbarcode.baseline import digest
from fishbarcode.data import load_barcodes, save_json
from fishbarcode.experiment import metrics

root = study.ROOT
read = study.read
retrieval = study.prepare()
panel = read(root / "panel_manifest.json")
summary = read(root / "summary.json")
feature = read(root / "feature_manifest.json")
training = read(study.coverage.ROOT / "training_manifest.json")
selected = read(root / "accepted_sources.json")
protocol = read(study.PROTOCOL)
checks = {}
checks["all_96_target_searches_completed"] = read(root / "download_manifest.json")["complete"] and len(read(root / "download_manifest.json")["completed_species"]) == 96
checks["evaluation_runner_snapshot_unchanged"] = summary["evaluation_runner_sha256"] == digest(root / "evaluation_snapshot.py") == digest(Path("experiments/external_validation.py"))
checks["curation_snapshot_preserved"] = panel["curation_runner_sha256"] == digest(root / "curation_snapshot.py")
checks["panel_frozen_before_predictions"] = panel["predictions_computed"] is False
checks["original_test_unused_and_no_retraining"] = not summary["original_final_test_evaluated"] and not summary["model_retraining_or_threshold_retuning"]
checks["frozen_models_and_references_bound_to_retrieval"] = retrieval["inputs"]["frozen_training"] == digest(study.coverage.ROOT / "training_manifest.json") == summary["frozen_training_manifest_sha256"]
checks["all_original_source_inputs_unchanged"] = all(digest(Path(name)) == checksum for name, checksum in panel["original_input_sha256"].items())
checks["all_cached_search_and_genbank_bytes_unchanged"] = all(digest(Path(name)) == checksum for name, checksum in panel["raw_input_sha256"].items())
for name, checksum in panel["raw_input_sha256"].items():
    path = Path(name)
    source = read(path.with_suffix(path.suffix + ".source.json"))
    assert source["sha256"] == checksum and source["url"].startswith("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/")
checks["all_downloads_have_official_url_and_matching_sidecars"] = True
checks["all_curated_files_unchanged"] = all(digest(root / name) == checksum for name, checksum in panel["file_sha256"].items())
checks["summary_bound_to_panel_and_features"] = summary["panel_manifest_sha256"] == digest(root / "panel_manifest.json") and summary["feature_manifest_sha256"] == digest(root / "feature_manifest.json")
checks["all_feature_files_unchanged"] = all(digest(root / name) == checksum for name, checksum in feature["file_sha256"].items())
checks["source_country_and_published_reference_available"] = all(row["country"] and row["country"].split(":")[0].lower() != "australia" and row["publication"] and not row["reasons"] for row in selected)
checks["exact_target_names_and_status"] = all(row["source_organism"] == row["target_species"] and retrieval["targets"][row["source_organism"]] == row["known_status"] for row in selected)
checks["unique_accessions_and_sequence_groups"] = len(selected) == len({row["accession"] for row in selected}) == len({row["sequence_group"] for row in selected}) == 73
checks["at_most_three_records_per_species"] = max(Counter(row["source_organism"] for row in selected).values()) <= 3
studies_by_species, titles_by_species, specimen_owners = set(), set(), {}
for row in selected:
    for reference in row["all_publications"]:
        key = (row["source_organism"], reference["study_key"])
        assert key not in studies_by_species
        studies_by_species.add(key)
        title_key = (row["source_organism"], re.sub(r"[^a-z0-9]", "", reference["title"].lower()))
        assert title_key not in titles_by_species
        titles_by_species.add(title_key)
    for identifier in row["source_identifiers"]:
        assert identifier not in specimen_owners
        specimen_owners[identifier] = row["accession"]
checks["one_record_per_species_study_and_normalized_title"] = True
checks["no_strong_specimen_identifier_overlap_among_selected"] = True
old_accessions, old_identifiers, overlap = study.source_exclusions()
checks["no_original_accession_or_specimen_overlap"] = all(row["accession"].split(".")[0] not in old_accessions and not set(row["source_identifiers"]) & old_identifiers for row in selected)
checks["seed_index_rejects_no_accepted_record"] = all(not overlap.overlaps(row["sequence"]) for row in selected)
# Independent exhaustive scan also covers the 47 original records shorter than 500 nt.
originals = [str(row.seq).upper().replace("-", "").replace(".", "") for row in SeqIO.parse("data/raw/DS-AUSDDP_COIsequences_Process_SampleID.fas", "fasta")]
for row in selected:
    sequence = row["sequence"]
    reverse = str(Seq(sequence).reverse_complement())
    assert all(not (sequence in other or other in sequence or reverse in other or other in reverse) for other in originals)
checks["exhaustive_two_strand_containment_absent_against_all_9767_originals"] = len(originals) == 9767
checks["native_sequences_in_length_and_ambiguity_scope"] = all(500 <= len(row["sequence"]) <= 800 and sum(base not in "ACGT" for base in row["sequence"]) / len(row["sequence"]) <= .01 for row in selected)
selected_ids = {row["accession"]: row for row in selected}
for target in retrieval["targets"]:
    path = study.RAW / (target.replace(" ", "_") + ".gb")
    if not path.exists():
        continue
    for record in SeqIO.parse(path, "genbank"):
        if record.id in selected_ids and record.annotations["organism"] == target:
            reconstructed = study.record_candidate(record, target, retrieval["targets"], old_accessions, old_identifiers, overlap)
            assert not reconstructed["reasons"] and reconstructed["sequence"] == selected_ids[record.id]["sequence"]
checks["all_retained_sequences_reconstructed_from_annotated_genbank"] = True

# Isolated quality-control examples; synthetic records are never part of the cohort.
rng = np.random.default_rng(43)
synthetic = "".join(rng.choice(list("ACGT"), 1000))
test_index = study.ExactOverlapIndex([synthetic])
assert test_index.overlaps(synthetic[137:737]) and test_index.overlaps(str(Seq(synthetic[137:737]).reverse_complement()))
assert test_index.overlaps("TGC" + synthetic + "GGT") and not test_index.overlaps("N" * 600)
checks["containment_index_orientation_and_both_length_directions"] = True
record = SeqRecord(Seq("ACGT" * 150), id="TEST000001.1", description="Synthetic audit fixture")
reference = Reference()
reference.title, reference.journal, reference.pubmed_id = "Synthetic fixture publication", "Test Journal 1, 1-2", "1"
reference.authors = "Example,A."
record.annotations.update({"organism": "Example species", "references": [reference]})
record.features = [SeqFeature(FeatureLocation(0, 600), type="source", qualifiers={"organism": ["Example species"], "country": ["China"]}),
                   SeqFeature(FeatureLocation(0, 600, strand=1), type="CDS", qualifiers={"gene": ["COX1"]})]
kwargs = ("Example species", {"Example species": "known"}, set(), set(), study.ExactOverlapIndex([]))
assert not study.record_candidate(record, *kwargs)["reasons"]
bad = deepcopy(record)
bad.features[1].qualifiers["gene"] = ["COX2"]
assert "missing_or_ambiguous_annotated_coi" in study.record_candidate(bad, *kwargs)["reasons"]
bad = deepcopy(record)
bad.features[0].qualifiers["country"] = ["Australia: Tasmania"]
assert "australian_source" in study.record_candidate(bad, *kwargs)["reasons"]
bad = deepcopy(record)
bad.annotations["references"][0].journal = "Unpublished"
assert "no_published_study" in study.record_candidate(bad, *kwargs)["reasons"]
bad = deepcopy(record)
bad.annotations["references"][0].authors = "Ward,R.D."
assert "original_collection_author_overlap" in study.record_candidate(bad, *kwargs)["reasons"]
checks["marker_geography_publication_and_author_negative_controls"] = True

decisions = study.coverage.evidence.tsv(root / "native_decisions.tsv")
for row in decisions:
    row["assigned_species"] = row["assigned_species"] or None
    row["query_length"] = int(row["query_length"])
by_method = {name: [row for row in decisions if row["method"] == name] for name in summary["native"]}
for name, values in by_method.items():
    assert len(values) == len({row["query_id"] for row in values}) == 73
    actual = metrics(values)
    for key, value in actual.items():
        if isinstance(value, float):
            assert abs(value - summary["native"][name][key]) < 1e-12
        else:
            assert value == summary["native"][name][key]
checks["all_twelve_native_metrics_reconcile"] = True
models = {}
for name, definition in training["models"].items():
    size = definition["reference_size"]
    path = study.coverage.ROOT / "models" / f"{name}.joblib"
    assert digest(path) == retrieval["inputs"][name] == definition["model_sha256"]
    stored = joblib.load(path)
    rows = read(root / f"ref{size}/features.json")
    assert all("target" not in row for row in rows)
    assert stored["threshold"] == definition["threshold"]
    x = np.array([[row["features"][key] for key in stored["features"]] for row in rows])
    scores = study.coverage.pilot.score_model(stored["model"], x)
    assert np.isfinite(x).all() and np.isfinite(scores).all()
    output = study.coverage.pilot.decision_rows(rows, scores, stored["threshold"])
    saved = {row["query_id"]: row for row in by_method[name]}
    assert all(row["assigned_species"] == saved[row["query_id"]]["assigned_species"] and abs(row["acceptance_score"] - float(saved[row["query_id"]]["acceptance_score"])) < 1e-12 for row in output)
    models[name] = {"frozen_hash_and_threshold": True, "finite_features_and_scores": True, "all_native_decisions_reproduced_without_fitting": True}
checks["all_eight_models_reproduce_without_training_or_retuning"] = len(models) == 8
known = {row.species for row in load_barcodes(study.coverage.ROOT / "ref4/reference")}
checks["known_unknown_status_matches_frozen_reference_membership"] = all((row["source_organism"] in known) == (row["known_status"] == "known") for row in selected)
same = study.genus_bootstrap(by_method["ref4_rf_base"], by_method["ref4_rf_base"], protocol)
checks["identical_native_bootstrap_pair_zero"] = same["balanced_utility_difference"] == 0 and same["percentile_interval_95"] == [0, 0]
for key, comparator in [("primary_rf4_vs_rule4", "ref4_rule_tuned"), ("secondary_rf4_vs_rf2", "ref2_rf_base")]:
    assert study.genus_bootstrap(by_method["ref4_rf_base"], by_method[comparator], protocol) == summary["comparisons"][key]
checks["both_prespecified_genus_comparisons_reproduce"] = True
checks["external_output_hashes_unchanged"] = all(digest(root / name) == checksum for name, checksum in summary["output_sha256"].items())
internal = read(study.coverage.ROOT / "summary.json")
checks["previous_coverage_outputs_unchanged"] = all(digest(study.coverage.ROOT / name) == checksum for name, checksum in internal["output_sha256"].items())
failed = [name for name, passed in checks.items() if not passed]
save_json(root / "audit.json", {"checks": checks, "passed": len(checks) - len(failed), "failed": failed, "models": models,
                               "exhaustive_original_overlap_check": {"original_sequences": len(originals), "including_shorter_than_500_nt": sum(len(seq) < 500 for seq in originals), "accepted_overlap_records": 0},
                               "scope": "Original final split files not opened; source-wide raw sequences used only for overlap exclusion."})
if failed:
    raise SystemExit(f"Audit failed: {failed}")
print(json.dumps({"checks_passed": len(checks), "models_verified": len(models), "failed": failed}, indent=2))
