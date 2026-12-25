"""Portable evidence snapshots; reviews never modify original machine output."""
import csv
import io
import json
import zipfile
from .inputs import normalized_fasta, parse_batch, sha_bytes


def encoded(value):
    return (json.dumps(value, ensure_ascii=False, indent=2) + "\n").encode("utf-8")


def safe_cell(value):
    value = str(value or "")
    return "'" + value if value.lstrip().startswith(("=", "+", "-", "@")) else value


def export_bundle(job, reviews, assets, directory):
    assets.validate()
    if job["snapshot_sha256"] != assets.manifest_hash:
        raise ValueError("当前资源与任务版本不一致。")
    files = {"input.fasta": job["fasta_text"].encode("utf-8"),
             "normalized.fasta": normalized_fasta(parse_batch(job["fasta_text"])).encode("ascii"),
             "result.json": encoded(job["result"]), "reviews.json": encoded(reviews),
             "job.json": encoded({k: job[k] for k in ["id", "title", "method", "snapshot_sha256", "replay_of"]})}
    for name in ["manifest.json", "README.txt", *assets.manifest["files"]]:
        files["assets/" + name] = (assets.directory / name).read_bytes()
    for name in ["hits.tsv", "run.json", "predictions.json"]:
        files["search/" + name] = (directory / "search" / name).read_bytes()
    output = io.StringIO(newline="")
    writer = csv.writer(output)
    writer.writerow(["identifier", "source_label", "method", "assigned_species", "workflow_status", "flags", "latest_review"])
    for q in job["result"]["queries"]:
        history = [r for r in reviews if r["query_key"] == q["key"]]
        writer.writerow([safe_cell(v) for v in [q["identifier"], q["source_label"], job["method"],
                         q["methods"][job["method"]]["assigned_species"], q["workflow_status"], ";".join(q["flags"]),
                         history[-1]["verdict"] if history else ""]])
    files["summary.csv"] = b"\xef\xbb\xbf" + output.getvalue().encode("utf-8")
    files["README.txt"] = ("COI Workbench evidence bundle\n"
        "Includes original input, normalized internal IDs (mapping in result.json), raw BLAST evidence, frozen reference/models and append-only review snapshot.\n"
        "SHA256SUMS.json covers bundle file bytes. Local file integrity is not a digital signature or biological truth guarantee.\n"
        "To rerun: install this project's locked workbench environment and BLAST+ 2.17.0, extract this bundle, then run from the project root:\n"
        "  python scripts/replay_workbench_bundle.py PATH_TO_EXTRACTED_BUNDLE --output NEW_EMPTY_OUTPUT_DIR\n"
        "Model files are pickle-based: only load your own trusted exports, never third-party uploads.\n"
        "Compare query decisions/features/evidence; timestamps, run IDs and search duration can differ. Compatible fish COI is assumed, not verified.\n").encode("utf-8")
    files["SHA256SUMS.json"] = encoded({name: sha_bytes(data) for name, data in sorted(files.items())})
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as archive:
        for name, data in files.items():
            archive.writestr(name, data)
    return buffer.getvalue()
