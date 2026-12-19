"""Build a deterministic data release from the frozen results and verified long exports.

This is a maintainer utility. Use verify.py to test an existing copy without
re-indexing it. Indexing includes files with eligible suffixes in the designated
directories. Review the inventory before distribution. The research archive for
this release excludes raw GDC inputs, third-party predictors and environments.
"""

import argparse
import csv
import gzip
import hashlib
import os
import shutil
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZIP_STORED, ZipFile, ZipInfo

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verify import MANIFEST, ROOT, digest, verify

VERSION = "v1.0.0"
DOCUMENTS = [
    "README.md",
    "FINDINGS.md",
    "METHODS.md",
    "DATA_DICTIONARY.md",
    "REPRODUCE.md",
    "analysis_plan.md",
]
ROOT_FILES = DOCUMENTS + [
    "LONG_TABLES.md",
    ".gitignore",
    "explorer.html",
    "requirements.txt",
    "requirements-affinity.txt",
    "run.sh",
    "verify.py",
]
BULK = "results/gene_by_sample_TPM.tsv.gz"
LONG = ["neoantigens_I.tsv.gz", "neoantigens_II.tsv.gz"]


def shape(path):
    if ".tsv" not in path.suffixes:
        return "NA", "NA"
    with gzip.open(path, "rb") if path.suffix == ".gz" else path.open("rb") as handle:
        header = handle.readline()
        if not header:
            raise ValueError(path)
        rows = sum(block.count(b"\n") for block in iter(lambda: handle.read(2**20), b""))
        return rows, header.count(b"\t") + 1


def index():
    # Only the known output directories, extensions and frozen top-level files.
    names = list(ROOT_FILES)
    for folder, suffixes in (
        ("src", (".py", ".html")),
        ("results", (".tsv", ".tsv.gz", ".json")),
        ("results/predictions", (".tsv.gz",)),
        ("figures", (".svg", ".png")),
        ("provenance", (".tsv", ".tsv.gz", ".json")),
    ):
        for path in (ROOT / folder).iterdir():
            if (
                not path.name.startswith(".")
                and path.is_file()
                and path.name.endswith(suffixes)
            ):
                names.append(path.relative_to(ROOT).as_posix())
    rows = []
    for name in sorted(names):
        file = ROOT / name
        if file.is_symlink() or not file.is_file():
            raise ValueError(file)
        category = (
            "complete" if name == BULK or name.startswith("results/predictions/") else "main"
        )
        rows.append([name, category, file.stat().st_size, *shape(file), digest(file)])
    if sum(r[1] == "complete" for r in rows) != 47:
        raise ValueError("Expected the expression matrix and 46 prediction batches")
    with MANIFEST.open("w", encoding="utf-8", newline="") as h:
        w = csv.writer(h, delimiter="\t", lineterminator="\n")
        w.writerow(["File", "Location", "Bytes", "DataRows", "Columns", "SHA256"])
        w.writerows(rows)


def write_archive(destination, sources):
    with ZipFile(destination, "w", allowZip64=True) as z:
        for key, path in sorted(sources.items()):
            info = ZipInfo(key, (2026, 12, 19, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            info.compress_type = ZIP_STORED if path.suffix in (".gz", ".png") else ZIP_DEFLATED
            with path.open("rb") as src, z.open(info, "w") as dst:
                shutil.copyfileobj(src, dst, 2**20)
    with ZipFile(destination) as z:
        if z.namelist() != sorted(sources) or z.testzip() is not None:
            raise ValueError("Archive readback failed")
        for key, path in sources.items():
            with z.open(key) as f:
                if hashlib.file_digest(f, "sha256").hexdigest() != digest(path):
                    raise ValueError(f"Archive member changed: {key}")


def package(out):
    names = verify(complete=True)
    long = Path(os.environ.get("BRCA_CACHE", ROOT / ".cache")) / "long-joined"
    with (long / "long_checksums.tsv").open(newline="") as h:
        rows = list(csv.DictReader(h, delimiter="\t"))
    if [r["File"] for r in rows] != LONG:
        raise ValueError("Wrong peptide exports")
    for r in rows:
        path = long / r["File"]
        if (
            digest(path) != r["SHA256"]
            or path.stat().st_size != int(r["Bytes"])
            or shape(path) != (int(r["DataRows"]), 46)
        ):
            raise ValueError(f"Corrupt or incomplete peptide export: {path}")
    base = "brca-neoantigens"
    extra = "brca-peptides-long"
    archives = {
        f"{base}-{VERSION}.zip": {f"{base}/{n}": ROOT / n for n in names + [MANIFEST.name]},
        f"{extra}-{VERSION}.zip": {
            **{f"{extra}/{n}": long / n for n in LONG + ["long_checksums.tsv"]},
            "brca-peptides-long/README.md": ROOT / "LONG_TABLES.md",
        },
    }
    out.mkdir(exist_ok=True, parents=True)
    files = [*archives, "SHA256SUMS.txt"]
    if any((out / name).exists() for name in files):
        raise FileExistsError("Use a fresh output directory")
    with TemporaryDirectory(dir=out) as work:
        stage = Path(work)
        lines = []
        for filename, items in archives.items():
            write_archive(stage / filename, items)
            lines.append(f"{digest(stage / filename)}  {filename}\n")
            print(filename, len(items), (stage / filename).stat().st_size)
        (stage / files[-1]).write_text("".join(lines), encoding="ascii")
        for f in files:
            (stage / f).rename(out / f)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--index", action="store_true", help="Regenerate the manifest after release review"
    )
    p.add_argument(
        "--output", type=Path, help="Destination directory for both zip files and hashes"
    )
    options = p.parse_args()
    if not options.index and not options.output:
        p.error("Choose --index and/or --output")
    if options.index:
        index()
    if options.output:
        package(options.output)
