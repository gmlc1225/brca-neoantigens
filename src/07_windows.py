"""All valid single-substitution pairs. Batch by variant to simplify exact enumeration."""

import csv
import gzip
from collections import Counter

import pandas as pd
from Bio.SeqIO.FastaIO import SimpleFastaParser
from common import CACHE, OUT, read, require, sha, write
from peptides import AA, windows

batch = CACHE / "windows"
batch.mkdir(exist_ok=True)
v = read(OUT / "variants.tsv.gz").merge(
    read(OUT / "reference_checks.tsv.gz")[["VariantID", "ReferenceTranscript", "Status"]],
    on="VariantID",
    validate="one_to_one",
)
v = (
    v[v.Status == "verified"]
    .sort_values(["Carriers", "VariantID"], ascending=[False, True])
    .reset_index(drop=True)
)
refseq = dict(line.strip().split("\t") for line in (CACHE / "verified_proteins.tsv").open())
coverage = []
skipped = []
jobs = []
for k in (9, 15):
    peptides = set()
    count = Counter()
    for start in range(0, len(v), 2400):
        name = f"{k:02d}_{start // 2400:03d}"
        with (batch / (name + ".tsv")).open("w") as out:
            tsv = csv.writer(out, delimiter="\t", lineterminator="\n")
            tsv.writerow(["VariantID", "Start", "MutPos", "WT", "MT", "WTContext", "MTContext"])
            npairs = 0
            for r in v.iloc[start : start + 2400].itertuples():
                prot = refseq[r.ReferenceTranscript]
                m = int(r.Protein_position.split("/")[0])
                a, b = r.Amino_acids.split("/")
                n, total = 0, 0
                for i, j, wt, mt, cw, cm in windows(prot, m, a, b, k):
                    total += 1
                    require(
                        len(wt) == len(mt) == k
                        and mt[j - 1] == b
                        and wt[j - 1] == a
                        and i + j - 1 == m
                        and sum(w != m2 for w, m2 in zip(wt, mt, strict=True)) == 1,
                        "pair error",
                    )
                    if set(wt) - AA:
                        skipped.append(
                            [r.VariantID, k, i, j, wt, mt, "nonstandard_in_reference_window"]
                        )
                        continue
                    tsv.writerow([r.VariantID, i, j, wt, mt, cw, cm])
                    n += 1
                    peptides.add(mt)
                expected = max(0, min(k, m, len(prot) - m + 1, len(prot) - k + 1))
                require(total == expected, "incomplete windows")
                coverage.append([r.VariantID, k, total, n, name])
                npairs += n
                count["all"] += total
                count["scorable"] += n
        jobs.append([name, k, npairs, sha(batch / (name + ".tsv"))])
    # Exact human reference match anywhere, including other transcripts/genes.
    hits = set()
    with gzip.open(CACHE / "gencode.v36.pc_translations.fa.gz", "rt") as fh:
        for _, seq in SimpleFastaParser(fh):
            for i in range(len(seq) - k + 1):
                frag = seq[i : i + k]
                if frag in peptides:
                    hits.add(frag)
    print(k, count, "unique mutant", len(peptides), "reference matches", len(hits), flush=True)
    write(pd.DataFrame({"MT": sorted(hits)}), OUT / f"reference_matches_{k}.tsv.gz")
write(
    pd.DataFrame(coverage, columns=["VariantID", "Length", "InBounds", "ScoredPairs", "Batch"]),
    OUT / "window_coverage.tsv.gz",
)
write(
    pd.DataFrame(
        skipped, columns=["VariantID", "Length", "Start", "MutPos", "WT", "MT", "Reason"]
    ),
    OUT / "excluded_windows.tsv",
)
write(
    pd.DataFrame(jobs, columns=["Batch", "Length", "Pairs", "InputSHA256"]),
    OUT / "batch_inputs.tsv",
)
