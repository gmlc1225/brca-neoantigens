"""Verify the GitHub checkout or complete release using only the Python standard library."""

import argparse
import csv
import hashlib
from pathlib import Path, PurePosixPath

ROOT = Path(__file__).resolve().parent
MANIFEST = ROOT / "release_manifest.tsv"


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def verify(complete=False):
    seen = set()
    bulk = set()
    skipped = 0
    errors = []
    with MANIFEST.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            name = row["File"]
            rel = PurePosixPath(name)
            if (
                not name
                or rel.is_absolute()
                or ".." in rel.parts
                or "\\" in name
                or name in seen
            ):
                raise ValueError(f"Invalid manifest path {name}")
            seen.add(name)
            if row["Location"] not in {"main", "complete"}:
                raise ValueError(f"Unknown location for {name}")
            if row["Location"] == "complete":
                bulk.add(name)
            path = ROOT / rel
            if not path.is_file():
                if not complete and row["Location"] == "complete" and not path.exists():
                    skipped += 1
                    continue
                errors.append(f"Missing {name}")
            elif path.stat().st_size != int(row["Bytes"]) or digest(path) != row["SHA256"]:
                errors.append(f"Changed {name}")
    # Check the v1.0.0 file count, required entries and bulk list. A truncated manifest
    # must not make either mode silently accept an incomplete distribution.
    required = {
        "README.md",
        "verify.py",
        "results/audit.json",
        "src/16_audit.py",
        "results/batch_inputs.tsv",
        "provenance/pairs.tsv",
        "explorer.html",
    }
    if len(seen - bulk) != 120 or not required <= seen - bulk:
        raise ValueError("Main manifest is incomplete")
    if errors:
        raise ValueError("\n".join(errors))
    with (ROOT / "results" / "batch_inputs.tsv").open(encoding="utf-8", newline="") as handle:
        batches = [row["Batch"] for row in csv.DictReader(handle, delimiter="\t")]
    expected = {f"results/predictions/{name}.tsv.gz" for name in batches}
    if (
        len(batches) != 46
        or len(expected) != 46
        or bulk != expected | {"results/gene_by_sample_TPM.tsv.gz"}
    ):
        raise ValueError("Bulk manifest differs from the required matrix and 46 batches")
    print(f"SHA-256 verified for {len(seen) - skipped} files. Bulk files absent: {skipped}.")
    return sorted(seen)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--complete", action="store_true", help="Require all release files.")
    verify(parser.parse_args().complete)
