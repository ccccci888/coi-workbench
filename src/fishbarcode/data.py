"""Source-aware COI validation. Raw files are never modified."""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
import csv
import hashlib
import json
from pathlib import Path
import re

from Bio import SeqIO
from Bio.Seq import Seq
from openpyxl import load_workbook

IUPAC_DNA = frozenset("ACGTRYSWKMBDHVN")
BINOMIAL = re.compile(r"[A-Z][a-z]+ [a-z][a-z-]+")


@dataclass(frozen=True)
class Barcode:
    process_id: str
    sample_id: str
    species: str
    genus: str
    sequence: str
    sequence_group: str
    raw_length: int
    gap_count: int
    ambiguous_count: int


def canonical_sequence(sequence: str) -> str:
    """Treat an exact reverse complement as the same molecular sequence."""
    return min(sequence, str(Seq(sequence).reverse_complement()))


def sequence_group(sequence: str) -> str:
    return hashlib.sha256(canonical_sequence(sequence).encode("ascii")).hexdigest()


def read_fasta(path: Path) -> list:
    # Explicitly close the handle on success and failure; never use the OS default encoding.
    with path.open(encoding="utf-8-sig") as handle:
        return list(SeqIO.parse(handle, "fasta"))


def save_json(path: Path, data: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def write_tsv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fields is None:
        fields = list(rows[0]) if rows else []
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_barcodes(directory: Path, records: list[Barcode]) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / "sequences.fasta").open("w", encoding="ascii", newline="\n") as handle:
        for record in records:
            handle.write(f">{record.process_id}\n{record.sequence}\n")
    rows = [{k: v for k, v in asdict(record).items() if k != "sequence"} for record in records]
    write_tsv(directory / "metadata.tsv", rows, [k for k in Barcode.__dataclass_fields__ if k != "sequence"])


def load_barcodes(directory: Path) -> list[Barcode]:
    sequences = {}
    for record in read_fasta(directory / "sequences.fasta"):
        if record.id in sequences:
            raise ValueError(f"Duplicate FASTA identifier: {record.id}")
        sequences[record.id] = str(record.seq)
    with (directory / "metadata.tsv").open(encoding="utf-8", newline="") as handle:
        metadata = list(csv.DictReader(handle, delimiter="\t"))
    if len({row["process_id"] for row in metadata}) != len(metadata):
        raise ValueError("Duplicate metadata process_id")
    if set(sequences) != {row["process_id"] for row in metadata}:
        raise ValueError("FASTA and metadata identifiers do not match")
    return [Barcode(**{**row, "sequence": sequences[row["process_id"]],
                       **{k: int(row[k]) for k in ["raw_length", "gap_count", "ambiguous_count"]}})
            for row in metadata]


def read_specimens(path: Path) -> dict[str, dict]:
    workbook = load_workbook(path, read_only=True, data_only=True)
    try:
        rows = workbook["Lab Sheet"].iter_rows(values_only=True)
        header = None
        for row in rows:
            if "Process ID" in row and "Identification" in row:
                header = [str(value).strip() if value is not None else "" for value in row]
                break
        if header is None:
            raise ValueError("Cannot find specimen-table header")
        specimens = {}
        for row in rows:
            data = dict(zip(header, row))
            process_id = str(data.get("Process ID") or "").strip()
            if not process_id:
                continue
            if process_id in specimens:
                raise ValueError(f"Duplicate specimen Process ID: {process_id}")
            specimens[process_id] = data
        return specimens
    finally:
        workbook.close()


def audit_dataset(fasta: Path, specimen_file: Path, output: Path, *, min_length: int = 500,
                  max_length: int = 800, max_ambiguity: float = 0.01) -> dict:
    if not (0 < min_length <= max_length and 0 <= max_ambiguity <= 1):
        raise ValueError("Invalid audit thresholds")
    specimens = read_specimens(specimen_file)
    candidates, rejected, raw_lengths = [], [], []
    characters: Counter = Counter()
    seen = set()
    transformations: Counter = Counter()
    for record in read_fasta(fasta):
        parts = record.description.split("|")
        process_id = parts[0].strip()
        if process_id in seen:
            raise ValueError(f"Duplicate sequence Process ID: {process_id}")
        seen.add(process_id)
        raw = str(record.seq).upper()
        raw_lengths.append(len(raw))
        characters.update(raw)
        reasons = []
        metadata = specimens.get(process_id)
        species = " ".join(parts[1].split()) if len(parts) == 3 else ""
        sample_id = parts[2].strip() if len(parts) == 3 else ""
        if len(parts) != 3:
            reasons.append("invalid_fasta_header")
        if metadata is None:
            reasons.append("missing_specimen_metadata")
        else:
            if species != " ".join(str(metadata.get("Identification") or "").split()):
                reasons.append("species_label_mismatch")
            if sample_id != str(metadata.get("Sample ID") or "").strip():
                reasons.append("sample_id_mismatch")
            for flag in ["Contamination", "Stop Codon", "Flagged Record"]:
                if str(metadata.get(flag) or "").strip().lower() not in {"", "no", "false", "0"}:
                    reasons.append("source_" + flag.lower().replace(" ", "_"))
        # Strictly named binomials only: sp., cf., aff., numbered and hybrid labels are excluded.
        if not BINOMIAL.fullmatch(species):
            reasons.append("unresolved_species_label")
        sequence = raw.replace("-", "")
        if raw.count("-"):
            transformations["records_with_alignment_gaps_removed"] += 1
        if set(sequence) - IUPAC_DNA:
            reasons.append("invalid_dna_characters")
        if not min_length <= len(sequence) <= max_length:
            reasons.append("length_outside_bounds")
        ambiguous = sum(base not in "ACGT" for base in sequence)
        if not sequence or ambiguous / len(sequence) > max_ambiguity:
            reasons.append("excess_ambiguity")
        if reasons:
            rejected.append({"process_id": process_id, "species": species, "reasons": ";".join(reasons)})
        else:
            candidates.append(Barcode(process_id, sample_id, species, species.split()[0], sequence,
                                      sequence_group(sequence), len(raw), raw.count("-"), ambiguous))

    # A physical specimen and its exact sequence groups must never appear on opposite sides of a split.
    sample_labels: dict[str, set] = defaultdict(set)
    group_labels: dict[str, set] = defaultdict(set)
    for record in candidates:
        sample_labels[record.sample_id].add(record.species)
        group_labels[record.sequence_group].add(record.species)
    conflict_samples = {key for key, labels in sample_labels.items() if len(labels) > 1}
    conflict_groups = {key for key, labels in group_labels.items() if len(labels) > 1}
    accepted = []
    conflicts = []
    for record in candidates:
        reasons = []
        if record.sample_id in conflict_samples:
            reasons.append("cross_species_specimen_conflict")
        if record.sequence_group in conflict_groups:
            reasons.append("cross_species_exact_sequence_conflict")
        if reasons:
            row = {"process_id": record.process_id, "species": record.species, "reasons": ";".join(reasons)}
            rejected.append(row)
            conflicts.append({**row, "sequence_group": record.sequence_group})
        else:
            accepted.append(record)
    accepted.sort(key=lambda row: row.process_id)
    write_barcodes(output, accepted)
    write_tsv(output / "excluded.tsv", rejected, ["process_id", "species", "reasons"])
    write_tsv(output / "conflicts.tsv", conflicts, ["process_id", "species", "reasons", "sequence_group"])
    by_species: dict[str, list[Barcode]] = defaultdict(list)
    for record in accepted:
        by_species[record.species].append(record)
    species_rows = [{"species": name, "specimens": len(rows),
                     "unique_sequence_groups": len({row.sequence_group for row in rows})}
                    for name, rows in sorted(by_species.items())]
    write_tsv(output / "species_counts.tsv", species_rows,
              ["species", "specimens", "unique_sequence_groups"])
    report = {
        "parameters": {"min_ungapped_length": min_length, "max_ungapped_length": max_length,
                       "max_ambiguous_fraction": max_ambiguity},
        "source_fasta_records": len(seen), "source_specimen_rows": len(specimens),
        "unmatched_metadata_ids": sorted(set(specimens) - seen),
        "raw_length_range": [min(raw_lengths), max(raw_lengths)] if raw_lengths else [],
        "raw_characters": dict(characters), "transformations": dict(transformations),
        "pre_conflict_accepted": len(candidates),
        "cross_species_conflicting_sequence_groups": len(conflict_groups),
        "cross_species_conflicting_sample_ids": len(conflict_samples),
        "accepted_records": len(accepted), "excluded_records": len(rejected),
        "exclusion_reason_counts": dict(Counter(reason for row in rejected for reason in row["reasons"].split(";"))),
        "accepted_species": len(by_species), "accepted_genera": len({row.genus for row in accepted}),
        "unique_sequence_groups": len({row.sequence_group for row in accepted}),
        "species_with_at_least_3_unique_groups": sum(row["unique_sequence_groups"] >= 3 for row in species_rows),
        "notes": ["Genus is derived from the first token of the supplied binomial; no new taxonomic validation is claimed.",
                  "Gap removal restores ungapped source sequences; original source bytes remain unchanged.",
                  "Exact cross-species conflicts are quarantined; this reduces benchmark ambiguity and must be reported.",
                  "No independent re-sequencing, marker verification, contamination or translation-based validation has been performed."],
    }
    assert len(accepted) + len(rejected) == len(seen)
    save_json(output / "audit.json", report)
    return report
