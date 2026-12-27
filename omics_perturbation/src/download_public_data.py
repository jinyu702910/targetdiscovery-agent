from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import time
import urllib.request


CHUNK_SIZE = 8 * 1024 * 1024
CONTENT_RANGE_RE = re.compile(r"^bytes (\d+)-(\d+)/(\d+)$")


class PinnedHashMismatch(IOError):
    pass


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(CHUNK_SIZE):
            digest.update(chunk)
    return digest.hexdigest()


def quarantine(path: Path, reason: str) -> Path:
    stamp = int(time.time())
    quarantined = path.with_name(f"{path.name}.invalid-{stamp}")
    path.replace(quarantined)
    print(
        f"QUARANTINE {path.name}: {reason}; kept as {quarantined.name}",
        flush=True,
    )
    return quarantined


def download(
    url: str,
    destination: Path,
    expected_size: int,
    prior_sha256: str | None = None,
) -> dict:
    destination.parent.mkdir(parents=True, exist_ok=True)
    partial = destination.with_suffix(destination.suffix + ".part")

    if destination.exists() and destination.stat().st_size == expected_size:
        digest = sha256_file(destination)
        if prior_sha256 is None or digest == prior_sha256:
            print(f"SKIP {destination.name}: size/hash verified", flush=True)
            return {
                "status": "existing",
                "size_bytes": expected_size,
                "sha256": digest,
            }
        print(f"REDOWNLOAD {destination.name}: pinned SHA-256 mismatch", flush=True)
        quarantine(destination, "pinned SHA-256 mismatch")

    if destination.exists():
        quarantine(
            destination,
            f"size mismatch (expected {expected_size}, got {destination.stat().st_size})",
        )

    if partial.exists() and partial.stat().st_size > expected_size:
        print(f"RESET {destination.name}: oversized partial file", flush=True)
        partial.unlink()
    if partial.exists() and partial.stat().st_size == expected_size:
        os.replace(partial, destination)
        digest = sha256_file(destination)
        if prior_sha256 is not None and digest != prior_sha256:
            quarantine(destination, "completed partial hash mismatch")
            raise PinnedHashMismatch(
                f"pinned SHA-256 mismatch for {destination.name}"
            )
        else:
            return {
                "status": "resumed_complete",
                "size_bytes": expected_size,
                "sha256": digest,
            }

    for attempt in range(1, 4):
        offset = partial.stat().st_size if partial.exists() else 0
        headers = {"User-Agent": "Codex dataset pilot/1.0"}
        if offset:
            headers["Range"] = f"bytes={offset}-"
        request = urllib.request.Request(url, headers=headers)
        try:
            with urllib.request.urlopen(request, timeout=60) as response:
                resumed = offset > 0 and response.status == 206
                if offset and not resumed:
                    partial.unlink(missing_ok=True)
                    offset = 0
                if resumed:
                    content_range = response.headers.get("Content-Range", "")
                    match = CONTENT_RANGE_RE.fullmatch(content_range)
                    if (
                        match is None
                        or int(match.group(1)) != offset
                        or int(match.group(3)) != expected_size
                    ):
                        partial.unlink(missing_ok=True)
                        raise IOError(
                            f"invalid Content-Range for resume: {content_range!r}"
                        )
                mode = "ab" if resumed else "wb"
                downloaded = offset
                next_report = max(downloaded + 128 * 1024 * 1024, 128 * 1024 * 1024)
                with partial.open(mode) as handle:
                    while chunk := response.read(CHUNK_SIZE):
                        handle.write(chunk)
                        downloaded += len(chunk)
                        if downloaded >= next_report or downloaded == expected_size:
                            pct = 100 * downloaded / expected_size
                            print(
                                f"DOWNLOADING {destination.name}: "
                                f"{downloaded / 1024**2:.1f} MiB / "
                                f"{expected_size / 1024**2:.1f} MiB ({pct:.1f}%)",
                                flush=True,
                            )
                            next_report += 128 * 1024 * 1024
            actual = partial.stat().st_size
            if actual != expected_size:
                raise IOError(f"size mismatch: expected {expected_size}, got {actual}")
            os.replace(partial, destination)
            digest = sha256_file(destination)
            if prior_sha256 is not None and digest != prior_sha256:
                quarantine(destination, "new download does not match pinned SHA-256")
                raise PinnedHashMismatch(
                    f"pinned SHA-256 mismatch for {destination.name}"
                )
            print(f"DONE {destination.name}: sha256={digest}", flush=True)
            return {"status": "downloaded", "size_bytes": actual, "sha256": digest}
        except PinnedHashMismatch:
            raise
        except Exception as exc:
            print(
                f"RETRY {destination.name}: attempt {attempt}/3 failed: "
                f"{type(exc).__name__}: {exc}",
                flush=True,
            )
            if attempt == 3:
                raise
            time.sleep(2 * attempt)
    raise RuntimeError("unreachable")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("manifest", type=Path)
    parser.add_argument("project_root", type=Path)
    args = parser.parse_args()

    manifest = json.loads(args.manifest.read_text(encoding="utf-8"))
    prior_report_path = args.project_root / "logs" / "download_results.json"
    prior_sha = {}
    if prior_report_path.exists():
        for item in json.loads(prior_report_path.read_text(encoding="utf-8")):
            prior_sha[(item["accession"], item["name"])] = item.get("sha256")
    results = []
    for dataset in manifest["datasets"]:
        accession = dataset["accession"]
        for item in dataset["files"]:
            destination = args.project_root / "data" / "raw" / accession / item["name"]
            print(f"START {accession}/{item['name']}", flush=True)
            result = download(
                item["url"],
                destination,
                int(item["size_bytes"]),
                item.get("sha256") or prior_sha.get((accession, item["name"])),
            )
            results.append(
                {
                    "accession": accession,
                    "role": dataset["role"],
                    "name": item["name"],
                    "url": item["url"],
                    **result,
                }
            )

    report_path = args.project_root / "logs" / "download_results.json"
    report_path.write_text(
        json.dumps(results, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    checksum_path = args.project_root / "logs" / "checksums.sha256"
    checksum_path.write_text(
        "".join(
            f"{item['sha256']}  data/raw/{item['accession']}/{item['name']}\n"
            for item in results
        ),
        encoding="utf-8",
    )
    print(f"WROTE {report_path}", flush=True)
    print(f"WROTE {checksum_path}", flush=True)


if __name__ == "__main__":
    main()
