"""Verify the upstream checksum and unpack only the required portable BLAST binaries."""
import hashlib
import json
from pathlib import Path
import shutil
import tarfile

archive = Path("tools/downloads/ncbi-blast-2.17.0-win64.tar.gz")
checksum = archive.with_suffix(archive.suffix + ".md5")
expected = checksum.read_text().split()[0].lower()
actual = hashlib.md5(archive.read_bytes()).hexdigest()
if actual != expected:
    raise SystemExit(f"BLAST archive checksum mismatch: {actual} != {expected}")
destination = Path("tools/blast/bin")
destination.mkdir(parents=True, exist_ok=True)
extracted = []
with tarfile.open(archive, "r:gz") as package:
    for member in package:
        name = Path(member.name).name
        if member.isfile() and (name in {"blastn.exe", "makeblastdb.exe"} or name.endswith(".dll")):
            source = package.extractfile(member)
            if source is None:
                raise RuntimeError(f"Cannot read {member.name}")
            with source, (destination / name).open("wb") as target:
                shutil.copyfileobj(source, target)
            extracted.append(name)
if not {"blastn.exe", "makeblastdb.exe"}.issubset(extracted):
    raise SystemExit("Archive does not contain the expected executables")
print(json.dumps({"upstream_md5_verified": actual, "extracted": extracted}, indent=2))
