"""Download a public source, preserving bytes and a provenance sidecar."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import time
from urllib.parse import urlsplit, urlunsplit
from urllib.request import Request, urlopen


def download(url: str, target: Path, *, accept: str = "*/*") -> dict:
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.exists():
        raise FileExistsError(f"Refusing to overwrite source snapshot: {target}")
    partial = target.with_suffix(target.suffix + ".partial")
    for attempt in range(3):
        try:
            request = Request(url, headers={"User-Agent": "FishBarcodeResearch/0.1", "Accept": accept})
            with urlopen(request, timeout=90) as response, partial.open("wb") as output:
                digest = hashlib.sha256()
                size = 0
                started = time.monotonic()
                for block in iter(lambda: response.read(1024 * 1024), b""):
                    output.write(block)
                    digest.update(block)
                    size += len(block)
                    if size % (20 * 1024 * 1024) < len(block):
                        print(f"Downloaded {size / 1048576:.1f} MiB", flush=True)
                metadata = {
                    "requested_url": url,
                    # S3 redirects include expiring signatures; preserve a stable location only.
                    "resolved_url": urlunsplit((*urlsplit(response.url)[:3], "", "")),
                    "retrieved_at_utc": datetime.now(timezone.utc).isoformat(),
                    "sha256": digest.hexdigest(),
                    "size_bytes": size,
                    "content_type": response.headers.get("Content-Type"),
                    "etag": response.headers.get("ETag"),
                    "last_modified": response.headers.get("Last-Modified"),
                    "elapsed_seconds": round(time.monotonic() - started, 3),
                }
            partial.replace(target)
            target.with_suffix(target.suffix + ".source.json").write_text(
                json.dumps(metadata, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
            )
            print(json.dumps({"saved": str(target), **metadata}, ensure_ascii=False), flush=True)
            return metadata
        except Exception:
            if partial.exists():
                partial.unlink()
            if attempt == 2:
                raise
            time.sleep(2 ** attempt)
    raise AssertionError("unreachable")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("url")
    parser.add_argument("output", type=Path)
    parser.add_argument("--accept", default="*/*")
    args = parser.parse_args()
    download(args.url, args.output, accept=args.accept)

