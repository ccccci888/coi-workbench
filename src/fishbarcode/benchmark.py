"""Generate reproducible development stress queries without opening final-test data."""
from __future__ import annotations

from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import random

from Bio.Seq import Seq

from .baseline import digest
from .data import load_barcodes, save_json, sequence_group, write_tsv
from .split import order_key


def seeded_random(seed: int, label: str) -> random.Random:
    return random.Random(int(order_key(seed, label), 16))


def mutate_fragment(fragment: str, positions: list[int], changes: dict[int, str], count: int) -> str:
    result = list(fragment)
    for position in positions[:count]:
        result[position] = changes[position]
    return "".join(result)


def prepare_benchmark(splits: Path, protocol_path: Path, output: Path) -> dict:
    protocol = json.loads(protocol_path.read_text(encoding="utf-8"))
    seed = protocol["seed"]
    if protocol["windows_per_length_per_parent"] != 1:
        raise ValueError("This protocol implementation supports one window per length")
    reference = load_barcodes(splits / "reference")
    parents = load_barcodes(splits / "dev_known") + load_barcodes(splits / "dev_unknown")
    known_species = {row.species for row in reference}
    reference_genera = {row.genus for row in reference}
    parent_partition = {row.process_id: "known" if row.species in known_species else "unknown" for row in parents}
    by_species = defaultdict(list)
    for row in parents:
        by_species[row.species].append(row)
    assignment = {}
    known = sorted(known_species, key=lambda name: order_key(seed, "known:" + name))
    cut = int(len(known) * protocol["known_calibration_fraction"])
    if not 0 < cut < len(known):
        raise ValueError("Calibration and validation both need known species")
    for i, species in enumerate(known):
        assignment[species] = "calibration" if i < cut else "validation"
    unknown_strata = {}
    for genus_present in [True, False]:
        names = sorted((name for name in by_species if name not in known_species
                        and (name.split()[0] in reference_genera) == genus_present),
                       key=lambda name: order_key(seed, "unknown:" + name))
        cut = protocol["unknown_calibration_species_per_stratum"]
        if not 0 < cut < len(names):
            raise ValueError("Each unknown stratum needs calibration and validation species")
        for i, species in enumerate(names):
            assignment[species] = "calibration" if i < cut else "validation"
            unknown_strata[species] = "congeneric_unknown" if genus_present else "novel_genus_unknown"
    source_hashes = {path.relative_to(splits).as_posix(): digest(path)
                     for name in ["reference", "dev_known", "dev_unknown"]
                     for path in [splits / name / "sequences.fasta", splits / name / "metadata.tsv"]}
    expected = {"protocol": protocol, "source_sha256": source_hashes}
    manifest_path = output / "manifest.json"
    if manifest_path.exists():
        previous = json.loads(manifest_path.read_text(encoding="utf-8"))
        if any(previous[key] != value for key, value in expected.items()):
            raise ValueError("Benchmark inputs/protocol changed; use a new output directory")
        for filename, checksum in previous["output_sha256"].items():
            if digest(output / filename) != checksum:
                raise ValueError(f"Benchmark file changed: {filename}")
        return previous
    output.mkdir(parents=True, exist_ok=True)
    metadata, sequences = [], []
    for parent in sorted(parents, key=lambda row: row.process_id):
        common = {"parent_id": parent.process_id, "sample_id": parent.sample_id, "species": parent.species,
                  "genus": parent.genus, "known_status": parent_partition[parent.process_id],
                  "unknown_stratum": unknown_strata.get(parent.species, "known"), "fold": assignment[parent.species],
                  "parent_sequence_group": parent.sequence_group}
        def add(sequence: str, length_label: str, start: int, end: int, orientation: str, rate: float, count: int):
            scenario = f"{length_label}_sub{round(100 * rate):02d}"
            query_id = f"{parent.process_id}__{scenario}"
            metadata.append({"query_id": query_id, **common, "scenario": scenario,
                             "length_label": length_label, "query_length": len(sequence),
                             "source_start_zero_based": start, "source_end_exclusive": end,
                             "orientation": orientation, "requested_substitution_rate": rate,
                             "substitutions_added": count, "realized_substitution_rate": count / len(sequence),
                             "derived_sequence_group": sequence_group(sequence)})
            sequences.append((query_id, sequence))
        if protocol["include_full_clean"]:
            add(parent.sequence, "full", 0, len(parent.sequence), "+", 0.0, 0)
        for length in protocol["fragment_lengths_bp"]:
            if length > len(parent.sequence):
                raise ValueError(f"Parent {parent.process_id} shorter than planned {length} bp")
            rng = seeded_random(seed, f"fragment:{parent.process_id}:{length}")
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
                if count > len(positions):
                    raise ValueError("Too few unambiguous bases to simulate planned substitutions")
                sequence = mutate_fragment(fragment, positions, changes, count)
                add(sequence, str(length), start, start + length, orientation, rate, count)
    with (output / "queries.fasta").open("w", encoding="ascii", newline="\n") as handle:
        for identifier, sequence in sequences:
            handle.write(f">{identifier}\n{sequence}\n")
    write_tsv(output / "queries.tsv", metadata)
    fold_parents = {fold: {row["parent_id"] for row in metadata if row["fold"] == fold}
                    for fold in ["calibration", "validation"]}
    if fold_parents["calibration"] & fold_parents["validation"]:
        raise AssertionError("A parent spans development folds")
    derived = defaultdict(set)
    for row in metadata:
        derived[row["derived_sequence_group"]].add(row["fold"])
    fold_stats = {}
    for fold in ["calibration", "validation"]:
        rows = [row for row in metadata if row["fold"] == fold]
        fold_stats[fold] = {"queries": len(rows), "parents": len({row["parent_id"] for row in rows}),
                            "known_species": len({row["species"] for row in rows if row["known_status"] == "known"}),
                            "unknown_species": len({row["species"] for row in rows if row["known_status"] == "unknown"}),
                            "unknown_strata_species": {stratum: len({row["species"] for row in rows if row["unknown_stratum"] == stratum})
                                                        for stratum in ["congeneric_unknown", "novel_genus_unknown"]}}
    manifest = {**expected, "fold_counts": fold_stats, "total_queries": len(metadata),
                "scenario_counts": dict(Counter(row["scenario"] for row in metadata)),
                "shared_derived_sequence_groups_across_folds": sum(len(folds) > 1 for folds in derived.values()),
                "parent_fold_assignment": {row.process_id: assignment[row.species] for row in parents},
                "output_sha256": {filename: digest(output / filename) for filename in ["queries.fasta", "queries.tsv"]},
                "notes": ["Final test directories were not loaded.",
                          "All descendants of a species and parent stay in one development fold.",
                          "Derived fragments can match across parents even after original full-sequence deduplication; reported separately.",
                          "Substitutions are simulations, not empirical sequencing errors or independent biological specimens."]}
    save_json(manifest_path, manifest)
    return manifest


def read_query_metadata(path: Path) -> list[dict]:
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    for row in rows:
        row["query_length"] = int(row["query_length"])
    return rows


def search_benchmark(benchmark: Path, reference: Path, database: Path, output: Path,
                     tool_dir: Path | None = None, threads: int = 2) -> dict:
    from .baseline import identify

    manifest = json.loads((benchmark / "manifest.json").read_text(encoding="utf-8"))
    for filename, checksum in manifest["output_sha256"].items():
        if digest(benchmark / filename) != checksum:
            raise ValueError(f"Benchmark file changed: {filename}")
    inputs = {"query_sha256": digest(benchmark / "queries.fasta"),
              "reference_sha256": digest(reference / "sequences.fasta"),
              "reference_metadata_sha256": digest(reference / "metadata.tsv")}
    if inputs["reference_sha256"] != manifest["source_sha256"]["reference/sequences.fasta"]:
        raise ValueError("Reference differs from benchmark generation")
    if inputs["reference_metadata_sha256"] != manifest["source_sha256"]["reference/metadata.tsv"]:
        raise ValueError("Reference metadata differs from benchmark generation")
    cache_path = output / "search_manifest.json"
    if cache_path.exists():
        previous = json.loads(cache_path.read_text(encoding="utf-8"))
        if previous["inputs"] != inputs:
            raise ValueError("Search inputs changed; use a new output directory")
        for filename, checksum in previous["output_sha256"].items():
            if digest(output / filename) != checksum:
                raise ValueError(f"Cached search output changed: {filename}")
        return previous
    result = identify(benchmark / "queries.fasta", reference, database, output, tool_dir, threads)
    cached = {"inputs": inputs, "run": result["run"],
              "output_sha256": {name: digest(output / name) for name in ["predictions.json", "hits.tsv", "run.json"]}}
    save_json(cache_path, cached)
    return cached
