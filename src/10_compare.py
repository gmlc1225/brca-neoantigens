"""Allele-matched comparisons. Export all rows in independently readable parts."""

import argparse

import numpy as np
import pandas as pd
from common import CACHE, OUT, read, require, write
from peptides import II, I, hla
from screen import gates

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--length", choices=[9, 15], type=int)
ap.add_argument("--batch")
args = ap.parse_args()
d = OUT / "predictions"
d.mkdir(exist_ok=True)
meta = read(OUT / "integrated_variants.tsv.gz").set_index("VariantID")
ref = read(OUT / "reference_checks.tsv.gz").set_index("VariantID")
info = meta[
    [
        "GeneName",
        "GeneID",
        "HGVSc",
        "HGVSp",
        "Carriers",
        "GeneLevelTPM",
        "CarrierMedianTPM",
        "CarriersGE1",
    ]
].join(ref[["ReferenceTranscript", "ReferenceProtein"]])
matches = {k: set(read(OUT / f"reference_matches_{k}.tsv.gz").MT) for k in [9, 15]}
for r in read(OUT / "batch_inputs.tsv").itertuples():
    if args.length and r.Length != args.length or args.batch and r.Batch != args.batch:
        continue
    k = r.Length
    name = r.Batch + ".tsv"
    p = read(CACHE / "windows" / name)
    s = read(CACHE / "scores" / name)
    require(len(p) == r.Pairs, "pair count")
    if k == 9:
        aff = read(CACHE / "flurry" / name)
        require(aff.Peptide.equals(s.Peptide), "affinity alignment")
        s = s.join(aff[I])
        index = pd.Index(s.Peptide)
        p = p.drop(columns=["WTContext", "MTContext"])
    else:
        index = pd.MultiIndex.from_frame(s[["Peptide", "Context"]])
    require(index.is_unique, "ambiguous prediction keys")
    joined = {}
    for side in ("MT", "WT"):
        key = p[side] if k == 9 else pd.MultiIndex.from_frame(p[[side, side + "Context"]])
        idx = index.get_indexer(key)
        require((idx >= 0).all(), "missing score keys")
        joined[side] = s.iloc[idx].reset_index(drop=True)
        require(joined[side].Peptide.equals(p[side]), "peptide order")
        if k == 15:
            require(joined[side].Context.equals(p[side + "Context"]), "context order")
    p["ReferenceMatch"] = p.MT.isin(matches[k]).astype(int)
    p["Length"] = k
    p = p.join(info, on="VariantID", validate="many_to_one")
    require(not p.isna().any().any(), "unresolved metadata")
    res = []
    for a in I if k == 9 else II:
        x = p.copy()
        x["HLA"] = hla(a)
        for side, scores in joined.items():
            x[side + "Rank"] = scores["%Rank_" + a]
            x[side + "Score"] = scores["Score_" + a]
            x[side + "Tier"] = np.select(
                [
                    x[side + "Rank"].le(0.5 if k == 9 else 1),
                    x[side + "Rank"].le(2 if k == 9 else 5),
                ],
                ["high", "intermediate"],
                default="low",
            )
            if k == 9:
                x[side + "nM"] = scores[a]
                x[side + "PrimeScore"] = scores["PrimeScore_" + a]
                x[side + "PrimeRank"] = scores["Prime%Rank_" + a]
            else:
                x[side + "CoreStart"] = scores["CoreP1_" + a]
                x[side + "SubSpec"] = scores["SubSpec_" + a]
        if k == 9:
            x["Fold"] = (x.WTnM / x.MTnM).round(8)
        x["RankGain"] = (x.WTRank - x.MTRank).round(8)
        x["Pass"] = np.logical_and.reduce(list(gates(x, k).values())).astype(int)
        x["SharedScreen"] = ((x.Pass == 1) & (x.CarriersGE1 >= 2) & (x.Carriers >= 2)).astype(
            int
        )
        res.append(x)
    full = pd.concat(res, ignore_index=True)
    require(
        len(full) == r.Pairs * len(res)
        and not full.duplicated(["VariantID", "HLA", "Start"]).any(),
        "pair cardinality",
    )
    f = d / (name + ".gz")
    # Replace each completed file atomically. Use --batch to rerun a specific part.
    temp = f.with_suffix(".part.gz")
    write(full, temp)
    temp.replace(f)
    print(name, len(full), int(full.Pass.sum()), int(full.SharedScreen.sum()), flush=True)
