"""Shared paths and deterministic tabular I/O. BRCA_CACHE overrides the local cache path."""

import gzip
import hashlib
import io
import json
import os
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
CACHE = Path(os.environ.get("BRCA_CACHE", ROOT / ".cache")).resolve()
MAN = ROOT / "provenance"
OUT = ROOT / "results"
FIG = ROOT / "figures"
for folder in [CACHE, MAN, OUT, FIG]:
    folder.mkdir(parents=True, exist_ok=True)


def require(condition, msg):
    if not condition:
        raise ValueError(msg)


def sha(path, alg="sha256"):
    with open(path, "rb") as handle:
        return hashlib.file_digest(handle, alg).hexdigest()


def write(df, path, **kwargs):
    path = Path(path)
    path.parent.mkdir(exist_ok=True, parents=True)
    if path.suffix == ".gz":
        with (
            open(path, "wb") as fh,
            gzip.GzipFile(filename="", fileobj=fh, mode="wb", compresslevel=5, mtime=0) as gz,
            io.TextIOWrapper(gz, encoding="utf8", newline="") as f,
        ):
            df.to_csv(f, sep="\t", index=False, na_rep="NA", lineterminator="\n", **kwargs)
    else:
        df.to_csv(path, sep="\t", index=False, na_rep="NA", lineterminator="\n", **kwargs)


def read(path, **kwargs):
    return pd.read_csv(path, sep="\t", keep_default_na=False, na_values=["NA"], **kwargs)


def dump(x, path):
    path.write_text(
        json.dumps(x, indent=2, sort_keys=True, allow_nan=False, default=lambda a: a.item())
        + "\n"
    )
