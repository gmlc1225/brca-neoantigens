"""Verify the pinned reference FASTAs and academic software, compile, run vendor checks."""

import argparse
import subprocess as sp

import numpy as np
from assets import software_paths, staged, unpack_verified, verified_asset
from common import CACHE, MAN, OUT, dump, read, require

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "--fetch-academic-tools",
    action="store_true",
    help="Fetch software for eligible academic non-commercial use. Read the upstream licences first.",
)
parser.add_argument(
    "--reference-only",
    action="store_true",
    help="Fetch or check just the public GENCODE FASTAs and GTF. Skip all predictor software.",
)
args = parser.parse_args()
assets = read(MAN / "resources.tsv")
for r in assets.itertuples():
    f = CACHE / r.name
    if args.reference_only and f.suffix != ".gz":
        continue
    verified_asset(f, r.url, r.sha256, fetch=(f.suffix == ".gz" or args.fetch_academic_tools))
    if f.suffix == ".zip":
        unpack_verified(
            f, CACHE / f.stem, rebuilt=("PRIME.x", "MixMHC2pred", "MixMHC2pred_unix")
        )
if args.reference_only:
    print("Verified public GENCODE reference files")
    raise SystemExit(0)

m1, pr, m2 = software_paths()
mix, prime, ii = m1.parent, pr.parent, m2.parent
# Build for the local CPU from the unmodified upstream sources.
sp.run(["c++", "-O3", "-std=c++17", "PRIME.cc", "-o", "PRIME.x"], cwd=prime / "lib", check=True)
sp.run(["make", "-B", "-j2", "LDFLAGS="], cwd=ii / "bin", check=True)
names = "A0101,A2501,B0801,B1801"
testII = [
    "DRB1_15_01",
    "DRB5_01_01",
    "DPA1_02_01__DPB1_01_01",
    "DQA1_01_02__DQB1_05_01",
    "DQA1_01_02__DQB1_06_02",
]
tests = [
    (m1, mix / "input/test.txt", mix / "output/out_compare.txt", ["-a", names]),
    (
        pr,
        prime / "test/test.txt",
        prime / "test/out_compare.txt",
        ["-a", names, "-mix", str(m1)],
    ),
    (m2, ii / "test/testData.txt", ii / "test/out_compare.txt", ["-a"] + testII),
]
report = {}
for exe, input_f, ref, options in tests:
    name = "MixMHC2pred" if exe == m2 else exe.name
    with staged(CACHE / (name + ".check.tsv")) as out:
        sp.run(
            [str(exe), "-i", str(input_f), "-o", str(out), *options], cwd=exe.parent, check=True
        )
        require(out.is_file(), f"{name} produced no new fixture output")
        a = read(out, comment="#")
        b = read(ref, comment="#")
        require(a.shape == b.shape and list(a) == list(b), name + " test dimensions")
        nums = b.select_dtypes("number").columns
        for col in b.columns.difference(nums):
            require(a[col].equals(b[col]), name + " nonnumeric mismatch " + col)
        delta = np.abs(a[nums].values - b[nums].values)
        report[name] = dict(
            rows=len(b),
            columns=len(b.columns),
            max_numeric_difference=float(np.nanmax(delta)),
            n_numeric_different=int((delta > 0).sum()),
        )
        print(report, flush=True)
        np.testing.assert_allclose(a[nums], b[nums], rtol=1e-5, atol=1e-5, equal_nan=True)
with staged(OUT / "software_validation.json") as dest:
    dump(report, dest)
