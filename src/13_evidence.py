"""Assemble traceable carrier evidence and cohort-level descriptive checks.

The two expression summaries answer different questions. Intersecting carriers across classes
does not count patients with known HLA. DNA read support is descriptive and unadjusted.
"""

from collections import defaultdict

import pandas as pd
from common import OUT, dump, read, require, write

samples = read(OUT / "sample_qc.tsv")
ev = read(OUT / "matched_events.tsv.gz")
variants = read(OUT / "integrated_variants.tsv.gz")
genes = read(OUT / "gene_summary.tsv.gz")
coverage = read(OUT / "window_coverage.tsv.gz")
stats = {}
v = variants.set_index("VariantID")
links = defaultdict(list)
ev["ProteinPos"] = ev.VariantID.map(v.Protein_position.str.split("/").str[0].astype(int))
ev["TranscriptID"] = ev.VariantID.map(v.TranscriptID)
require((ev.t_depth >= ev.t_alt_count).all() and (ev.t_depth > 0).all(), "read count bounds")
ev["AltFraction"] = ev.t_alt_count / ev.t_depth
ev["ReadSupport"] = (
    (ev.t_depth >= 20) & (ev.t_alt_count >= 5) & (ev.AltFraction >= 0.05)
).astype(int)
ev["CallersN"] = ev.callers.str.count(";") + 1
for call in ev.itertuples():
    links[(call.Sample, call.TranscriptID)].append((call.ProteinPos, call.VariantID))
support = []
review = []
selected = set()
aff = read(OUT / "affinity_overlap.tsv.gz")
for label in ["I", "II"]:
    hit = read(OUT / f"recurrent_pairs_{label}.tsv")
    selected.update(hit.VariantID)
    head = read(OUT / f"recurrent_leads_{label}.tsv")
    stats[label] = {
        "carriers": ev.loc[ev.VariantID.isin(head.VariantID), "Sample"].nunique(),
        "genes": head.GeneID.nunique(),
        "variants": len(head),
        "pairs": len(hit),
    }
    for r in hit.itertuples():
        a = ev.loc[ev.VariantID == r.VariantID].copy()
        require(len(a) == r.Carriers, "carrier mismatch")
        a["OtherWindowCalls"] = [
            ",".join(
                vid
                for pos, vid in links[(z.Sample, z.TranscriptID)]
                if vid != r.VariantID and r.Start <= pos < r.Start + r.Length
            )
            or "-"
            for z in a.itertuples()
        ]
        a["HLA"] = r.HLA
        a["Start"] = r.Start
        a["MT"] = r.MT
        a["Length"] = r.Length
        a["GeneName"] = r.GeneName
        a["ProteinChange"] = v.at[r.VariantID, "HGVSp_Short"]
        support.append(a)
        expressed = a.AtLeast1TPM.eq(1)
        nreads = int((expressed & a.ReadSupport.eq(1)).sum())
        ncallers = int((expressed & a.CallersN.ge(3)).sum())
        train = None
        if label == "I":
            o = aff[
                (aff.VariantID == r.VariantID) & (aff.Start == r.Start) & (aff.HLA == r.HLA)
            ]
            require(len(o) == 1, "training join")
            train = int(o.MTTrainExact.iat[0] > 0 or o.WTTrainExact.iat[0] > 0)
        core_start = r.Start + r.MTCoreStart - 1 if label == "II" else None
        core = r.MT[r.MTCoreStart - 1 : r.MTCoreStart + 8] if label == "II" else None
        review.append(
            dict(
                Class=label,
                VariantID=r.VariantID,
                GeneName=r.GeneName,
                ProteinChange=v.at[r.VariantID, "HGVSp_Short"],
                HLA=r.HLA,
                Start=r.Start,
                WT=r.WT,
                MT=r.MT,
                MutPos=r.MutPos,
                CoreProteinStart=core_start,
                MutantCore=core,
                Carriers=r.Carriers,
                CarriersGE1=r.CarriersGE1,
                CarrierMedianTPM=r.CarrierMedianTPM,
                MinTPM=a.MatchedTPM.min(),
                MaxTPM=a.MatchedTPM.max(),
                MinDepth=a.t_depth.min(),
                MinAlt=a.t_alt_count.min(),
                MedianAltFraction=a.AltFraction.median(),
                ExpressedWithReadSupport=nreads,
                ExpressedWithThreeCallers=ncallers,
                OtherWindowCarriers=a.OtherWindowCalls.ne("-").sum(),
                ExactTrainingPair=train,
                MTRank=r.MTRank,
                WTRank=r.WTRank,
                MTnM=getattr(r, "MTnM", None),
                Fold=getattr(r, "Fold", None),
                MTPrimeRank=getattr(r, "MTPrimeRank", None),
                Canonical=v.at[r.VariantID, "Canonical"],
            )
        )
support = pd.concat(support, ignore_index=True)
review = pd.DataFrame(review)
review[["CoreProteinStart", "ExactTrainingPair"]] = review[
    ["CoreProteinStart", "ExactTrainingPair"]
].astype("Int64")
write(support, OUT / "carrier_evidence.tsv", float_format="%.9g")
write(review, OUT / "candidate_evidence.tsv", float_format="%.9g")
stats["combined"] = {
    "distinct_variants": len(selected),
    "distinct_cases": support.Sample.nunique(),
    "distinct_genes": support.GeneID.nunique(),
    "distinct_events": len(support.drop_duplicates(["VariantID", "Sample"])),
    "individual_pairs": len(support),
    "overlap_case_windows": support.OtherWindowCalls.ne("-").sum(),
}
stats["without_exact_class_I_training_pairs"] = {
    "variants": review.loc[review.ExactTrainingPair.eq(0), "VariantID"].nunique(),
    "pairs": review.ExactTrainingPair.eq(0).sum(),
}
stats["gene_level"] = {
    "median": genes.GeneLevelTPM.median(),
    "q1": genes.GeneLevelTPM.quantile(0.25),
    "q3": genes.GeneLevelTPM.quantile(0.75),
    "zero": genes.GeneLevelTPM.eq(0).sum(),
    "variant_weighted_median": v.GeneLevelTPM.median(),
    "overlap_top10": len(
        set(read(OUT / "frequent_genes.tsv").GeneID)
        & set(read(OUT / "high_expression_genes.tsv").GeneID)
    ),
}
stats["burden"] = {
    "median": samples.RetainedCalls.median(),
    "q1": samples.RetainedCalls.quantile(0.25),
    "q3": samples.RetainedCalls.quantile(0.75),
    "top10_calls": int(samples.RetainedCalls.nlargest(10).sum()),
    "all_calls": len(ev),
    "min": int(samples.RetainedCalls.min()),
    "max": int(samples.RetainedCalls.max()),
}
stats["singleton_variants"] = v.Carriers.eq(1).sum()
stats["no_scorable_9_or_15"] = coverage.groupby("VariantID").ScoredPairs.sum().eq(0).sum()
cross = []
for name, block in [
    ("all", v),
    ("recurrent", v[v.Carriers >= 2]),
    ("singleton", v[v.Carriers == 1]),
]:
    for cohort_high in [0, 1]:
        for matched_high in [0, 1]:
            mask = (block.GeneLevelTPM.ge(1) == cohort_high) & (
                block.CarrierMedianTPM.ge(1) == matched_high
            )
            cross.append(
                [
                    name,
                    cohort_high,
                    matched_high,
                    int(mask.sum()),
                    len(block),
                    int(block[mask].Carriers.sum()),
                ]
            )
write(
    pd.DataFrame(
        cross, columns="Set CohortGE1 CarrierMedianGE1 Variants TotalVariants Events".split()
    ),
    OUT / "expression_agreement.tsv",
)
dump(stats, OUT / "descriptive_checks.json")
print(stats)
