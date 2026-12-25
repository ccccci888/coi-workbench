"""Local BLAST+ top-hit baseline; similarity is never presented as a probability."""
from __future__ import annotations

from collections import defaultdict
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import time

from .data import IUPAC_DNA, load_barcodes, read_fasta, save_json, write_tsv

OUT_FIELDS = "qseqid sseqid pident length mismatch gaps qstart qend sstart send evalue bitscore qlen slen qseq sseq".split()


def executable(name: str, tool_dir: Path | None = None) -> str:
    filename = name + (".exe" if os.name == "nt" else "")
    local = (tool_dir or Path("tools/blast/bin")) / filename
    if local.is_file():
        return str(local.resolve())
    installed = shutil.which(name)
    if installed:
        return installed
    raise FileNotFoundError(f"Cannot find {filename}; install BLAST+ or pass --tool-dir")


def invoke(arguments: list[str], timeout: int = 300, cwd: Path | None = None) -> str:
    process = subprocess.run(arguments, capture_output=True, text=True, encoding="utf-8",
                             errors="replace", timeout=timeout, check=False, cwd=cwd)
    if process.returncode:
        raise RuntimeError(f"{Path(arguments[0]).name} failed ({process.returncode}): {process.stderr}")
    return process.stdout


def digest(path: Path) -> str:
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def build_database(reference: Path, output: Path, tool_dir: Path | None = None) -> dict:
    records = load_barcodes(reference)
    if not records:
        raise ValueError("Reference library is empty")
    output.parent.mkdir(parents=True, exist_ok=True)
    program = executable("makeblastdb", tool_dir)
    # NCBI's Windows binaries cannot reliably resolve a Chinese working-directory path.
    # Stage inputs in an isolated OS temp directory, then copy results back to the workspace.
    command = [program, "-in", "reference.fasta", "-dbtype", "nucl",
               "-parse_seqids", "-out", output.name, "-title", "DS-AUSDDP curated development reference"]
    with tempfile.TemporaryDirectory(prefix="fishbarcode-build-") as temporary:
        staging = Path(temporary)
        shutil.copyfile(reference / "sequences.fasta", staging / "reference.fasta")
        log = invoke(command, cwd=staging).replace(temporary, "<temporary-workdir>")
        database_files = []
        for built in sorted(staging.glob(output.name + ".*")):
            if built.name != "reference.fasta":
                shutil.copyfile(built, output.parent / built.name)
                database_files.append({"filename": built.name, "sha256": digest(built),
                                       "size_bytes": built.stat().st_size})
    report = {"reference": str(reference), "records": len(records),
              "reference_sha256": digest(reference / "sequences.fasta"),
              "reference_metadata_sha256": digest(reference / "metadata.tsv"),
              "database_files": database_files,
              "tool_version": invoke([program, "-version"]).strip(),
              "command": [Path(command[0]).name, *command[1:]], "log": log}
    save_json(output.with_suffix(".build.json"), report)
    return report


def parse_hits(path: Path, taxonomy: dict[str, object]) -> dict[str, list[dict]]:
    hits: dict[str, list[dict]] = defaultdict(list)
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            values = line.rstrip("\n").split("\t")
            if len(values) != len(OUT_FIELDS):
                raise ValueError("Unexpected BLAST output column count")
            row = dict(zip(OUT_FIELDS, values))
            reference_id = row["sseqid"].removeprefix("lcl|")
            if reference_id not in taxonomy:
                raise ValueError(f"BLAST returned unknown reference ID: {reference_id}")
            reference = taxonomy[reference_id]
            hit = {"reference_id": reference_id, "species": reference.species, "genus": reference.genus,
                   "identity_percent": float(row["pident"]), "alignment_length": int(row["length"]),
                   "query_coverage_fraction": (abs(int(row["qend"]) - int(row["qstart"])) + 1) / int(row["qlen"]),
                   "bit_score": float(row["bitscore"]), "evalue": float(row["evalue"]),
                   "query_start": int(row["qstart"]), "query_end": int(row["qend"]),
                   "reference_start": int(row["sstart"]), "reference_end": int(row["send"]),
                   "strand": "+" if int(row["send"]) >= int(row["sstart"]) else "-",
                   "query_alignment": row["qseq"], "reference_alignment": row["sseq"]}
            hits[row["qseqid"]].append(hit)
    return hits


def rank_species(hits: list[dict]) -> list[dict]:
    """One best hit per species, so duplicate reference records do not act as votes."""
    ranked = sorted(hits, key=lambda row: (-row["bit_score"], -row["query_coverage_fraction"],
                                         -row["identity_percent"], row["species"], row["reference_id"]))
    best = {}
    for hit in ranked:
        best.setdefault(hit["species"], hit)
    return list(best.values())


def identify(query: Path, reference: Path, database: Path, output: Path,
             tool_dir: Path | None = None, threads: int = 2, *, word_size: int = 7,
             minimum_identity: float | None = None, task: str = "blastn") -> dict:
    if threads < 1:
        raise ValueError("threads must be positive")
    records = read_fasta(query)
    if not records:
        raise ValueError("No query records")
    if len({record.id for record in records}) != len(records):
        raise ValueError("Duplicate query identifiers")
    for record in records:
        if not str(record.seq) or set(str(record.seq).upper()) - IUPAC_DNA:
            raise ValueError(f"Invalid or gapped query DNA sequence: {record.id}")
        if not set(str(record.seq).upper()) & set("ACGT"):
            raise ValueError(f"Query has no unambiguous DNA bases: {record.id}")
    refs = load_barcodes(reference)
    taxonomy = {record.process_id: record for record in refs}
    build = json.loads(database.with_suffix(".build.json").read_text(encoding="utf-8"))
    if (build["reference_sha256"] != digest(reference / "sequences.fasta")
            or build["reference_metadata_sha256"] != digest(reference / "metadata.tsv")):
        raise ValueError("Reference files changed after database build; rebuild the database")
    for item in build["database_files"]:
        if Path(item["filename"]).name != item["filename"]:
            raise ValueError("Invalid database file manifest")
        built = database.parent / item["filename"]
        if not built.is_file() or digest(built) != item["sha256"]:
            raise ValueError(f"Database file missing or changed: {item['filename']}; rebuild the database")
    output.mkdir(parents=True, exist_ok=True)
    raw_output = output / "hits.tsv"
    program = executable("blastn", tool_dir)
    command = [program, "-task", task, "-query", "queries.fasta", "-db", database.name,
               "-out", "hits.tsv", "-outfmt", "6 " + " ".join(OUT_FIELDS),
               "-word_size", str(word_size), "-dust", "no", "-soft_masking", "false", "-strand", "both",
               "-evalue", "1e-5", "-max_hsps", "1", "-max_target_seqs", str(len(refs)),
               "-num_threads", str(threads)]
    if minimum_identity is not None:
        command.extend(["-perc_identity", str(minimum_identity)])
    with tempfile.TemporaryDirectory(prefix="fishbarcode-search-") as temporary:
        staging = Path(temporary)
        shutil.copyfile(query, staging / "queries.fasta")
        for item in build["database_files"]:
            built = database.parent / item["filename"]
            shutil.copyfile(built, staging / built.name)
        started = time.perf_counter()
        invoke(command, cwd=staging)
        elapsed = time.perf_counter() - started
        shutil.copyfile(staging / "hits.tsv", raw_output)
    hits = parse_hits(raw_output, taxonomy)
    predictions = []
    for record in records:
        candidates = rank_species(hits.get(record.id, []))
        best = candidates[0] if candidates else None
        predictions.append({"query_id": record.id, "query_length": len(record),
                            "status": "candidate_match" if best else "no_hit",
                            "predicted_species": best["species"] if best else None,
                            "predicted_genus": best["genus"] if best else None,
                            "top_score_tied_species": [hit["species"] for hit in candidates if hit["bit_score"] == best["bit_score"]] if best else [],
                            "candidate_species_count": len(candidates), "candidates": candidates[:10]})
    save_json(output / "predictions.json", predictions)
    run = {"algorithm": "BLAST top bit-score baseline; deterministic secondary sort, no calibrated rejection",
           "query_count": len(records), "reference_records": len(refs),
           "elapsed_search_seconds": round(elapsed, 6), "tool_version": invoke([program, "-version"]).strip(),
           "command": [Path(command[0]).name, *command[1:]], "query_sha256": digest(query),
           "reference_sha256": digest(reference / "sequences.fasta"),
           "reference_metadata_sha256": digest(reference / "metadata.tsv"),
           "notes": ["Similarity percentages and bit scores are not calibrated probabilities.",
                     "All reference records are requested as targets; retained display candidates are distinct species.",
                     "A missing hit means no match under these search settings, not proof of a novel species.",
                     "A single best HSP is used; coverage is the aligned query interval divided by query length."]}
    save_json(output / "run.json", run)
    return {"run": run, "predictions": predictions}


def smoke(splits: Path, database: Path, output: Path, tool_dir: Path | None = None) -> dict:
    """Development partitions only. Final test data are never loaded here."""
    summary = {"evaluation_scope": "development baseline only; final test partitions not evaluated", "partitions": {}}
    for name in ["dev_known", "dev_unknown"]:
        truth = {row.process_id: row for row in load_barcodes(splits / name)}
        result = identify(splits / name / "sequences.fasta", splits / "reference", database, output / name, tool_dir)
        predictions = result["predictions"]
        correct = sum(row["predicted_species"] == truth[row["query_id"]].species for row in predictions)
        genus_correct = sum(row["predicted_genus"] == truth[row["query_id"]].genus for row in predictions)
        matched = sum(row["predicted_species"] is not None for row in predictions)
        rows = [{"query_id": row["query_id"], "true_species": truth[row["query_id"]].species,
                 "predicted_species": row["predicted_species"], "species_correct": row["predicted_species"] == truth[row["query_id"]].species,
                 "top_score_species_tie": len(row["top_score_tied_species"]) > 1} for row in predictions]
        write_tsv(output / name / "evaluation.tsv", rows)
        metrics = {"queries": len(predictions), "matched_queries": matched, "correct_species": correct,
                   "correct_genus": genus_correct, "top_score_species_ties": sum(row["top_score_species_tie"] for row in rows),
                   "elapsed_search_seconds": result["run"]["elapsed_search_seconds"]}
        if name == "dev_known":
            metrics["top1_species_accuracy"] = correct / len(predictions) if predictions else None
            metrics["top1_genus_accuracy"] = genus_correct / len(predictions) if predictions else None
        else:
            if correct:
                raise AssertionError("An unknown species unexpectedly exists in the reference library")
            metrics["false_species_assignment_rate"] = matched / len(predictions) if predictions else None
        summary["partitions"][name] = metrics
    save_json(output / "summary.json", summary)
    return summary
