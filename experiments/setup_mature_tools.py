"""Pin official prebuilt phylogenetic tools in a dedicated, isolated Docker image."""
from concurrent.futures import ThreadPoolExecutor
import argparse
import hashlib
import io
import json
from pathlib import Path
import subprocess
import tarfile
from urllib.request import Request, urlopen

ROOT = Path("tools/mature")
BUILD = ROOT / "build"
IMAGE = "fishbarcode-mature-tools:20261209"


def fetch(url, path, expected=None):
    if not path.exists():
        with urlopen(Request(url, headers={"User-Agent": "FishBarcodeResearch/0.1"}), timeout=90) as response:
            data = response.read()
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    data = path.read_bytes()
    sha = hashlib.sha256(data).hexdigest()
    if expected:
        assert sha == expected
    return data, sha


def prepare():
    BUILD.mkdir(parents=True, exist_ok=True)
    (BUILD / "bin").mkdir(exist_ok=True)
    tasks = []
    for package, basename in [("epa-ng", "linux-64/epa-ng-0.3.8-h077b44d_6.tar.bz2"), ("gappa", "linux-64/gappa-0.8.5-h077b44d_3.tar.bz2")]:
        data = json.loads((ROOT / "source_metadata" / f"{package}_conda.json").read_text())
        item = next(row for row in data["files"] if row["basename"] == basename)
        tasks.append((package, "https:" + item["download_url"], ROOT / "downloads" / Path(basename).name, item.get("sha256") or item.get("attrs", {}).get("sha256")))
    tasks.append(("iqtree2", "https://github.com/iqtree/iqtree2/releases/download/v2.4.0/iqtree-2.4.0-Linux-intel.tar.gz", ROOT / "downloads/iqtree-2.4.0-Linux-intel.tar.gz", None))
    def get(task):
        name, url, path, expected = task
        raw, sha = fetch(url, path, expected)
        with tarfile.open(fileobj=io.BytesIO(raw)) as archive:
            member = next(row for row in archive.getmembers() if row.isfile() and (row.name == f"bin/{name}" or row.name.endswith(f"/bin/{name}")))
            (BUILD / "bin" / name).write_bytes(archive.extractfile(member).read())
            licenses = {row.name: archive.extractfile(row).read().decode("utf-8", errors="replace") for row in archive.getmembers() if row.isfile() and "license" in row.name.lower() and row.size < 100000}
        return {"name": name, "url": url, "sha256": sha, "licenses": licenses}
    with ThreadPoolExecutor(max_workers=3) as pool:
        sources = list(pool.map(get, tasks))
    inspected = json.loads(subprocess.check_output(["docker", "image", "inspect", "python:3.12-slim"], text=True))[0]
    base = inspected["RepoDigests"][0]
    dockerfile = f"""FROM {base}
RUN sed -i 's|http://|https://|g' /etc/apt/sources.list.d/debian.sources \\
 && apt-get update -o Acquire::Retries=2 -o Acquire::https::Timeout=30 \\
 && apt-get install -y --no-install-recommends mafft vsearch libgomp1 libstdc++6 \\
 && apt-get clean
COPY bin/epa-ng bin/gappa bin/iqtree2 /usr/local/bin/
RUN chmod +x /usr/local/bin/epa-ng /usr/local/bin/gappa /usr/local/bin/iqtree2 \\
 && epa-ng -v && gappa --help && iqtree2 --version && mafft --version && vsearch --version
WORKDIR /work
"""
    (BUILD / "Dockerfile").write_text(dockerfile, encoding="utf-8")
    manifest = {"image_tag": IMAGE, "base_image": base, "sources": sources, "scope": "Only this project's isolated image; no host package installation"}
    (ROOT / "sources.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(json.dumps({"base_image": base, "sources": [{k: row[k] for k in ["name", "sha256"]} for row in sources]}, indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("phase", choices=["prepare", "build"])
    phase = parser.parse_args().phase
    if phase == "prepare":
        prepare()
    else:
        subprocess.run(["docker", "build", "--progress=plain", "-t", IMAGE, str(BUILD)], check=True)
        result = json.loads(subprocess.check_output(["docker", "image", "inspect", IMAGE], text=True))[0]
        (ROOT / "image.json").write_text(json.dumps({"id": result["Id"], "tag": IMAGE, "created": result["Created"]}, indent=2), encoding="utf-8")
