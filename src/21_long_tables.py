"""Join the optional full long-form shards into one gzip TSV per class, then read them back.

Run 14_export.py --scope full first. These tables duplicate the paired results in a
format convenient for single-peptide queries under BRCA_CACHE/long-joined.
The default cache is .cache in the checkout.
"""

import gzip

import numpy as np
import pandas as pd
from assets import staged
from common import CACHE, OUT, read, require, sha, write


def verify(frame, pairs, length, variants):
    """Independently compare both sides and all populated scores with the paired table."""
    require(len(frame) == 2 * len(pairs), "long table length")
    keys = [
        "VariantID",
        "GeneName",
        "GeneID",
        "HGVSc",
        "HGVSp",
        "GeneLevelTPM",
        "CarrierMedianTPM",
        "Carriers",
        "CarriersGE1",
        "ReferenceProtein",
        "ReferenceTranscript",
        "Start",
        "Length",
        "MutPos",
        "HLA",
        "RankGain",
        "SharedScreen",
    ]
    for i, side in enumerate(["WT", "MT"]):
        half = frame.iloc[i::2].reset_index(drop=True)
        require(half.PeptideType.eq(side).all(), "type")
        pd.testing.assert_frame_equal(half[keys], pairs[keys], check_dtype=False)
        g = variants.loc[half.VariantID].reset_index(drop=True)
        coords = ["Build", "Chromosome", "Position", "Ref", "Alt", "Fraction"]
        pd.testing.assert_frame_equal(half[coords], g[coords], check_dtype=False)
        cols = {
            "MTReferenceMatch": "ReferenceMatch",
            "PairPass": "Pass",
            "Peptide": side,
            "Score": side + "Score",
            "Rank": side + "Rank",
            "Tier": side + "Tier",
        }
        if length == 9:
            cols.update(
                Affinity_nM=side + "nM",
                ImmuneRank=side + "PrimeRank",
                ImmuneScore=side + "PrimeScore",
                Fold="Fold",
            )
            absent = "Context CoreStart SubSpec".split()
            tools = {
                "PresentationTool": "MixMHCpred",
                "AffinityTool": "MHCflurry",
                "ImmuneTool": "PRIME",
            }
        else:
            cols.update(
                Context=side + "Context", CoreStart=side + "CoreStart", SubSpec=side + "SubSpec"
            )
            absent = "AffinityTool AffinityVersion AffinityMode Affinity_nM ImmuneTool ImmuneVersion ImmuneMode ImmuneScore ImmuneRank Fold".split()
            tools = {"PresentationTool": "MixMHC2pred"}
        require(half[absent].isna().all().all(), "missing marker")
        for dst, source in cols.items():
            np.testing.assert_array_equal(half[dst].values, pairs[source].values)
        for column, tool in tools.items():
            require(half[column].eq(tool).all(), "tool name")


def assemble():
    output = CACHE / "long-joined"
    output.mkdir(exist_ok=True)
    versions = read(OUT / "integrated_variants.tsv.gz").set_index("VariantID")
    batches = read(OUT / "batch_inputs.tsv")
    manifest = []
    for k, tag, nalleles in [(9, "I", 5), (15, "II", 3)]:
        jobs = batches[batches.Length == k]
        destination = output / f"neoantigens_{tag}.tsv.gz"
        header = None
        count = 0
        with staged(destination) as temp:
            with (
                open(temp, "wb") as stream,
                gzip.GzipFile(
                    filename="", fileobj=stream, mode="wb", mtime=0, compresslevel=5
                ) as merged,
            ):
                for job in jobs.itertuples():
                    path = CACHE / "long" / (job.Batch + ".tsv.gz")
                    frame = read(path)
                    pairs = read(OUT / "predictions" / path.name)
                    verify(frame, pairs, k, versions)
                    with gzip.open(path, "rb") as part:
                        h = part.readline()
                        if header is None:
                            header = h
                            merged.write(h)
                        require(h == header, "schema")
                        while chunk := part.read(1024 * 1024):
                            merged.write(chunk)
                            count += chunk.count(b"\n")
                    print("Verified", job.Batch, len(frame), flush=True)
            require(count == 2 * nalleles * jobs.Pairs.sum(), "row count")
            with gzip.open(temp, "rb") as check:
                require(check.readline() == header, "saved header")
                observed = 0
                while chunk := check.read(1024 * 1024):
                    observed += chunk.count(b"\n")
                require(observed == count, "archive readback")
        manifest.append([destination.name, count, destination.stat().st_size, sha(destination)])
    write(
        pd.DataFrame(manifest, columns=["File", "DataRows", "Bytes", "SHA256"]),
        output / "long_checksums.tsv",
    )
    print(manifest)


if __name__ == "__main__":
    assemble()
