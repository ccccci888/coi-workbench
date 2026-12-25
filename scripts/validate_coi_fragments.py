"""Evaluate short fragments from the frozen, external COI comparison samples."""
import argparse
from collections import Counter, defaultdict
from pathlib import Path

from fishbarcode.baseline import digest
from fishbarcode.data import read_fasta, save_json, write_tsv
from fishbarcode.workbench.assets import Assets, ROOT
from fishbarcode.workbench.comparison import compare_species, make_aligner, reference_groups
from fishbarcode.workbench.fragments import MIN_COVERAGE_PERCENT, fragment_window, orient
from validate_coi_comparison import PAIRS


LENGTHS = (50, 100, 150, 200, 300, 400)
STEP = 25
OUTCOMES = ("correct", "wrong", "tie", "insufficient_coverage")


def windows(sequence_length, fragment_length):
    last = sequence_length - fragment_length
    offsets = list(range(0, last + 1, STEP))
    if offsets and offsets[-1] != last:
        offsets.append(last)
    return offsets


def evaluate_sample(sample, left, right, groups, comparison, aligner):
    species = sample.description.split(maxsplit=1)[1]
    anchor = comparison["anchor"]
    anchor_sequence = groups[anchor["species"]][anchor["id"]]
    oriented, coordinates = orient(aligner, anchor_sequence, sample.seq)
    references = [[orient(aligner, anchor_sequence, ref)[0] for ref in groups[name].values()]
                  for name in (left, right)]
    sites = {site["position"]: site for site in comparison["sites"]}
    expected = "left" if species == left else "right"
    for length_label in (*LENGTHS, "full"):
        length = len(oriented) if length_label == "full" else length_label
        for start in windows(len(oriented), length):
            result = fragment_window(aligner, oriented, coordinates, references, sites, start, length)
            retained = [site["position"] for site in result["sites"]]
            expected_sites = sum(site["base"] == site[expected] for site in result["sites"])
            left_score, right_score = result["scores"]
            outcome = result["status"]
            prediction = ""
            if outcome == "favored":
                prediction = (left, right)[result["winner"]]
                outcome = "correct" if prediction == species else "wrong"
            yield {
                "pair": f"{left} / {right}", "accession": sample.id, "expected_species": species,
                "length_group": length_label, "fragment_length": length, "sample_start": start + 1,
                "sample_end": start + length, "anchor_id": anchor["id"], "anchor_start": result["anchor_start"],
                "anchor_end": result["anchor_end"], "covered_sites": len(retained),
                "covered_site_positions": ",".join(map(str, retained)), "sites_matching_expected": expected_sites,
                "left_score": left_score, "right_score": right_score, "predicted_species": prediction,
                "outcome": outcome,
            }


def summarize(rows):
    grouped = defaultdict(Counter)
    for row in rows:
        grouped[(row["pair"], row["length_group"], bool(row["covered_sites"]))][row["outcome"]] += 1
    return [{"pair": pair, "length_group": length, "any_site": any_site, "fragments": sum(counts.values()),
             **{outcome: counts[outcome] for outcome in OUTCOMES}}
            for (pair, length, any_site), counts in grouped.items()]


def run():
    library = Assets(ROOT / "app_assets/coi-expanded-v1")
    groups = reference_groups(library.directory)
    sample_path = ROOT / "data/examples/coi-comparison-external.fasta"
    samples = read_fasta(sample_path)
    aligner = make_aligner()
    rows = []
    for left, right in PAIRS:
        comparison = compare_species(groups, left, right)
        for sample in samples:
            if sample.description.split(maxsplit=1)[1] in (left, right):
                rows.extend(evaluate_sample(sample, left, right, groups, comparison, aligner))
    return rows, {
        "reference_version": library.manifest["id"], "snapshot_sha256": library.manifest_hash,
        "external_fasta_sha256": digest(sample_path), "external_samples": len(samples), "lengths_bp": LENGTHS,
        "window_step_bp": STEP, "minimum_alignment_coverage_percent": MIN_COVERAGE_PERCENT,
        "evaluations": len(rows), "by_pair_length_and_site_coverage": summarize(rows),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "reports")
    args = parser.parse_args()
    rows, summary = run()
    write_tsv(args.output_dir / "coi_fragment_experiment.tsv", rows)
    save_json(args.output_dir / "coi_fragment_experiment.json", summary)
    print(f"Evaluated {len(rows)} fragments and full-length controls from {summary['external_samples']} samples.")
