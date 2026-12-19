"""Run local predictors on peptides, fixed HLA lists and class II sequence contexts."""

import argparse
import subprocess as sp
import time

import numpy as np
import pandas as pd
from assets import software_paths, staged
from common import CACHE, OUT, read, require, sha, write
from peptides import II, I

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--length", choices=[9, 15], type=int)
ap.add_argument("--batch")
args = ap.parse_args()
mix, prime, ii = software_paths()
dest = CACHE / "scores"
dest.mkdir(exist_ok=True)
batches = read(OUT / "batch_inputs.tsv")
if args.length is not None:
    batches = batches[batches.Length.eq(args.length)]
if args.batch is not None:
    batches = batches[batches.Batch.eq(args.batch)]
require(len(batches) > 0, "No prediction batch matches the requested length and batch ID")
for row in batches.itertuples():
    start = time.time()
    src = CACHE / "windows" / (row.Batch + ".tsv")
    require(sha(src) == row.InputSHA256, "invalid input")
    pairs = read(src)
    raw = dest / (row.Batch + ".input")

    def run(exe, options, suffix, row=row, raw=raw):
        # Some vendor wrappers exit zero even when a subcommand fails. Only a new,
        # nonempty parsed output can satisfy this call, irrespective of cache history.
        with staged(dest / (row.Batch + suffix)) as o:
            sp.run(
                [str(exe), "-i", str(raw), "-o", str(o), *options],
                check=True,
                cwd=dest,
                stdout=sp.DEVNULL,
            )
            require(o.is_file(), f"{exe.name} produced no new output for {row.Batch}")
            result = read(o, comment="#")
            require(not result.empty, f"{exe.name} produced empty output for {row.Batch}")
            return result

    if row.Length == 9:
        peptides = sorted(set(pairs.MT) | set(pairs.WT))
        raw.write_text("\n".join(peptides) + "\n")
        opts = ["-a", ",".join(I)]
        x = run(mix, opts, ".mix")
        y = run(prime, opts + ["-mix", str(mix)], ".prime")
        require(x.Peptide.to_list() == y.Peptide.to_list() == peptides, "I sequence alignment")
        for a in I:
            np.testing.assert_allclose(
                x["%Rank_" + a], y["%RankBinding_" + a], rtol=0, atol=0.00051
            )
            for col in ("Score_", "%Rank_"):
                x["Prime" + col + a] = y[col + a]
        panel = I
    else:
        both = pd.DataFrame(
            sorted(
                set(zip(pairs.WT, pairs.WTContext, strict=True))
                | set(zip(pairs.MT, pairs.MTContext, strict=True))
            ),
            columns=["Peptide", "Context"],
        )
        both.to_csv(raw, sep="\t", index=False, header=False)
        x = run(ii, ["-a", *II, "-e"], ".mix2")
        require(
            x.Peptide.equals(both.Peptide) and x.Context.equals(both.Context),
            "II sequence/context alignment",
        )
        panel = II
    for a in panel:
        for col in ["%Rank_", "Prime%Rank_"] if row.Length == 9 else ["%Rank_"]:
            require(x[col + a].between(0, 100).all(), "rank domain")
        require(np.isfinite(x["Score_" + a]).all(), "presentation score")
        if row.Length == 9:
            require(np.isfinite(x["PrimeScore_" + a]).all(), "PRIME score")
        if row.Length == 15:
            require(x["CoreP1_" + a].between(1, 7).all(), "class II core")
    with staged(dest / (row.Batch + ".tsv")) as output:
        write(x, output)
    print(row.Batch, len(x), round(time.time() - start, 2), "seconds", flush=True)
