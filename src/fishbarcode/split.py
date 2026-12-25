"""Deterministic, specimen- and exact-sequence-group-disjoint reference/dev/test splits."""
from __future__ import annotations

from collections import defaultdict
import hashlib
from pathlib import Path

from .data import Barcode, load_barcodes, save_json, write_barcodes, write_tsv


def order_key(seed: int, text: str) -> str:
    return hashlib.sha256(f"{seed}:{text}".encode("utf-8")).hexdigest()


def connected_groups(records: list[Barcode]) -> list[list[Barcode]]:
    """Union exact sequences and physical specimens, including transitive links."""
    parents = list(range(len(records)))
    def root(i: int) -> int:
        while parents[i] != i:
            parents[i] = parents[parents[i]]
            i = parents[i]
        return i
    index = {}
    for i, record in enumerate(records):
        for key in [("sample", record.sample_id), ("sequence", record.sequence_group)]:
            if key in index:
                parents[root(i)] = root(index[key])
            else:
                index[key] = i
    groups: dict[int, list[Barcode]] = defaultdict(list)
    for i, record in enumerate(records):
        groups[root(i)].append(record)
    return [sorted(group, key=lambda row: row.process_id) for group in groups.values()]


def make_splits(source: Path, output: Path, *, seed: int = 20261206, known_species: int = 80,
                unknown_dev_species: int = 10, unknown_test_species: int = 10,
                max_groups_per_species: int = 8) -> dict:
    if min(known_species, unknown_dev_species, unknown_test_species) < 1 or max_groups_per_species < 3:
        raise ValueError("Require positive species counts and at least three groups per known species")
    records = load_barcodes(source)
    grouped = connected_groups(records)
    by_species = defaultdict(list)
    for group in grouped:
        if len({row.species for row in group}) != 1:
            raise ValueError("Conflicting labels remain in a connected specimen/sequence group")
        representative = min(group, key=lambda row: row.process_id)
        by_species[representative.species].append((representative, group))
    eligible = sorted((name for name, groups in by_species.items() if len(groups) >= 3),
                      key=lambda name: order_key(seed, name))
    required = known_species + unknown_dev_species + unknown_test_species
    if len(eligible) < required:
        raise ValueError(f"Need {required} species with >=3 independent groups; found {len(eligible)}")
    known = set(eligible[:known_species])
    known_genera = {name.split()[0] for name in known}
    remaining = [name for name in eligible if name not in known]
    same_genus = [name for name in remaining if name.split()[0] in known_genera]
    novel_genus = [name for name in remaining if name.split()[0] not in known_genera]
    selected_unknown: set[str] = set()
    prior_novel_genera: set[str] = set()
    def choose_unknown(count: int) -> set[str]:
        # Include near-relative challenges instead of only species from absent genera.
        matched_count = count // 2
        matched = [name for name in same_genus if name not in selected_unknown][:matched_count]
        novel = [name for name in novel_genus if name not in selected_unknown
                 and name.split()[0] not in prior_novel_genera][:count - matched_count]
        if len(matched) + len(novel) != count:
            raise ValueError("Insufficient eligible species for genus-matched and novel-genus unknown strata")
        chosen = set(matched + novel)
        selected_unknown.update(chosen)
        prior_novel_genera.update(name.split()[0] for name in novel)
        return chosen
    unknown_dev = choose_unknown(unknown_dev_species)
    unknown_test = choose_unknown(unknown_test_species)
    partitions: dict[str, list[Barcode]] = {name: [] for name in ["reference", "dev_known", "dev_unknown", "test_known", "test_unknown"]}
    provenance = []
    for species in sorted(known | unknown_dev | unknown_test):
        groups = sorted(by_species[species], key=lambda pair: order_key(seed, pair[0].sequence_group))[:max_groups_per_species]
        for i, (representative, members) in enumerate(groups):
            if species in unknown_dev:
                partition = "dev_unknown"
            elif species in unknown_test:
                partition = "test_unknown"
            else:
                partition = "dev_known" if i == 0 else "test_known" if i == 1 else "reference"
            partitions[partition].append(representative)
            provenance.append({"process_id": representative.process_id, "partition": partition,
                               "species": species, "sequence_group": representative.sequence_group,
                               "member_process_ids": ";".join(row.process_id for row in members),
                               "member_sample_ids": ";".join(sorted({row.sample_id for row in members}))})
    checks = []
    for field in ["member_process_ids", "member_sample_ids"]:
        owners = {}
        for row in provenance:
            for identifier in row[field].split(";"):
                if identifier in owners and owners[identifier] != row["partition"]:
                    raise ValueError(f"Member leakage detected: {field}/{identifier}")
                owners[identifier] = row["partition"]
    names = list(partitions)
    for i, left in enumerate(names):
        for right in names[i + 1:]:
            for key in ["sample_id", "sequence_group", "process_id"]:
                overlap = {getattr(row, key) for row in partitions[left]} & {getattr(row, key) for row in partitions[right]}
                if overlap:
                    raise ValueError(f"Leakage detected: {left}/{right}/{key}")
            checks.append(f"{left}/{right}: identifiers, specimen IDs and canonical exact-sequence groups disjoint")
    for name, rows in partitions.items():
        rows.sort(key=lambda row: row.process_id)
        write_barcodes(output / name, rows)
    write_tsv(output / "membership.tsv", provenance)
    reference_genera = {row.genus for row in partitions["reference"]}
    report = {
        "seed": seed, "eligible_species": len(eligible), "selected_species": required,
        "max_groups_per_species": max_groups_per_species,
        "species_assignment": {"known": sorted(known), "unknown_dev": sorted(unknown_dev), "unknown_test": sorted(unknown_test)},
        "partitions": {name: {"records": len(rows), "species": len({row.species for row in rows}),
                               "genera": len({row.genus for row in rows})} for name, rows in partitions.items()},
        "unknown_queries_with_genus_in_reference": {
            name: sum(row.genus in reference_genera for row in partitions[name]) for name in ["dev_unknown", "test_unknown"]},
        "unknown_species_with_genus_in_reference": {
            name: len({row.species for row in partitions[name] if row.genus in reference_genera})
            for name in ["dev_unknown", "test_unknown"]},
        "leakage_checks": checks,
        "notes": ["One representative per connected group; exact reverse complements share a group.",
                  "Species need >=3 independent groups; this is a convenience benchmark, not a representative sample of all fish.",
                  "Near-identical but nonidentical sequences can occur across known-species partitions; no homology-independent claim is made.",
                  "Unknown species are stratified: half have congeneric species in the reference, half have absent genera. Novel genera are disjoint between dev and test.",
                  "Threshold development uses dev partitions only; final test partitions remain unevaluated at this stage."],
    }
    save_json(output / "split_manifest.json", report)
    return report
