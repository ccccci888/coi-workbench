"""Rerun your own trusted exported bundle (never accept third-party model pickles)."""
import argparse
import json
from pathlib import Path
from fishbarcode.baseline import digest
from fishbarcode.workbench.assets import Assets
from fishbarcode.workbench.engine import Engine

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("bundle", type=Path)
parser.add_argument("--output", required=True, type=Path)
args = parser.parse_args()
bundle = args.bundle.resolve()
if args.output.exists():
    raise SystemExit("Output must be a new directory.")
checks = json.loads((bundle / "SHA256SUMS.json").read_text(encoding="utf-8"))
for name, expected in checks.items():
    path = (bundle / name).resolve()
    if not path.is_relative_to(bundle) or not path.is_file() or digest(path) != expected:
        raise SystemExit(f"Bundle checksum failed: {name}")
job = json.loads((bundle / "job.json").read_text(encoding="utf-8"))
job["fasta_text"] = (bundle / "input.fasta").read_bytes().decode("utf-8")
engine = Engine(Assets(bundle / "assets"), args.output)
result = engine(job, args.output / "result", print)
original = json.loads((bundle / "result.json").read_text(encoding="utf-8"))
same = result["queries"] == original["queries"]
print(json.dumps({"query_outputs_identical": same, "summary": result["summary"]}))
raise SystemExit(0 if same else 1)
