"""Fetch the pinned CSIRO v3 snapshot; never silently accept changed source bytes."""
import hashlib
import json
from pathlib import Path

from fetch_source import download

ROOT = Path("data/raw")
BASE = "https://data.csiro.au/dap/ws/v2/collections/64190"
SOURCES = [
    ("DS-AUSDDP_COIsequences_Process_SampleID.fas", "76171503",
     "7e0363f2a85d395b470a842e886f176a47de9f65d2a1c244bc31b4505b010eda"),
    ("DS-AUSDDP_specimen_sheets.xlsx", "76171502",
     "6721abbed4487b811b89f3fe7e5e3f2a7bfc7a1e88e78b47adf4c80e03c967fb"),
]


def main() -> None:
    ROOT.mkdir(parents=True, exist_ok=True)
    metadata = ROOT / "csiro_v3_metadata.json"
    if not metadata.exists():
        download(BASE, metadata, accept="application/json")
    info = json.loads(metadata.read_text(encoding="utf-8"))
    if info["versionNumber"] != 3 or info["doi"] != "10.25919/8haz-aa91":
        raise ValueError("Unexpected source dataset/version")
    for name, file_id, expected in SOURCES:
        target = ROOT / name
        if not target.exists():
            download(f"{BASE}/data/{file_id}", target)
        actual = hashlib.sha256(target.read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f"Source changed or corrupted: {name}; expected {expected}, got {actual}")
        print(f"Verified {name}: {actual}", flush=True)
    print(f"Dataset v3 licence: {info['licence']}")


if __name__ == "__main__":
    main()
