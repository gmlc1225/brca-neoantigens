"""Summarise the released pairs without model installations or raw GDC files."""

import argparse
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
from common import OUT, read, require, write
from peptides import II, I, hla
from screen import gates, rank_rows

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--length", type=int, choices=(9, 15))
args = ap.parse_args()
v = read(OUT / "integrated_variants.tsv.gz").set_index("VariantID")
ev = read(OUT / "matched_events.tsv.gz")
refs = read(OUT / "reference_checks.tsv.gz").set_index("VariantID")
samples = read(OUT / "sample_qc.tsv")
modal_workflow = samples.WorkflowVersion.mode().iat[0]
batches = read(OUT / "batch_inputs.tsv")
recurrent = set(v.index[v.Carriers >= 2])
high = set(samples.nlargest(int(np.ceil(0.01 * len(samples))), "RetainedCalls")["sample"])
bulk = ev[ev.MatchedTPM >= 1]
dominant = set(samples.loc[samples.WorkflowVersion == modal_workflow, "sample"])
well_supported = bulk[
    (bulk.t_depth >= 20) & (bulk.t_alt_count >= 5) & (bulk.t_alt_count >= 0.05 * bulk.t_depth)
]
two_depth = set(well_supported.groupby("VariantID").size().loc[lambda s: s >= 2].index)
two_version = set(
    bulk[bulk.Sample.isin(dominant)].groupby("VariantID").size().loc[lambda s: s >= 2].index
)
two3 = set(
    bulk[bulk.callers.str.count(";") >= 2]
    .groupby("VariantID")
    .size()
    .loc[lambda s: s >= 2]
    .index
)
twoLow = set(
    bulk[~bulk.Sample.isin(high)].groupby("VariantID").size().loc[lambda s: s >= 2].index
)
two5 = set(ev[ev.MatchedTPM >= 5].groupby("VariantID").size().loc[lambda s: s >= 2].index)
for k in [args.length] if args.length else [9, 15]:
    label = "I" if k == 9 else "II"
    aa = I if k == 9 else II
    H = list(map(hla, aa))

    def save(df, name, label=label):
        compress = name in ("all_recurrent", "best_presentation") or (
            label == "I" and name == "passing_pairs"
        )
        write(df, OUT / (name + "_" + label + ".tsv" + (".gz" if compress else "")))

    pairs = defaultdict(Counter)
    variants = defaultdict(set)
    results = []
    common_rows = []
    distribution = []
    full_best = []

    def add(name, frame, pairs=pairs, variants=variants):
        pairs[name].update({"rows": len(frame)})
        variants[name].update(frame.VariantID)

    for r in batches[batches.Length == k].itertuples():
        a = read(OUT / "predictions" / (r.Batch + ".tsv.gz"))
        require(len(a) == r.Pairs * len(aa) and set(a.HLA) == set(H), "incomplete HLA panel")
        recurrent_mask = a.Carriers.ge(2)
        common_rows.append(a[recurrent_mask])
        both = pd.Series(True, index=a.index)
        add("all", a)
        add("recurrent", a[recurrent_mask])
        for name, mask in gates(a, k).items():
            both &= mask
            add("all_" + name, a[both])
            add("recurrent_" + name, a[both & recurrent_mask])
        require(np.array_equal(a.Pass, both.astype(int)), "pass mismatch")
        shared = both & recurrent_mask & a.CarriersGE1.ge(2)
        require(np.array_equal(a.SharedScreen, shared.astype(int)), "recurrent mismatch")
        add("recurrent_two_expressed", a[shared])
        results.append(a[both])
        full_best.append(rank_rows(a).drop_duplicates("VariantID"))
        for name, sub in a.groupby("HLA"):
            distribution.append(
                [
                    name,
                    len(sub),
                    sub.MTTier.eq("high").sum(),
                    sub.WTTier.eq("high").sum(),
                    sub.Pass.sum(),
                    sub.SharedScreen.sum(),
                ]
            )
    hit = rank_rows(pd.concat(results, ignore_index=True))
    strict = hit[hit.SharedScreen == 1]
    lead = strict.drop_duplicates("VariantID")
    rc = pd.concat(common_rows, ignore_index=True)
    require(set(rc.VariantID) == recurrent, "recurrent coverage gap")
    save(rc, "all_recurrent")
    summary = pd.DataFrame(
        [[k1, f["rows"], len(variants[k1])] for k1, f in pairs.items()],
        columns=["Stage", "Comparisons", "Variants"],
    )
    save(summary, "funnel")
    save(hit, "passing_pairs")
    save(strict, "recurrent_pairs")
    save(lead, "recurrent_leads")
    best = rank_rows(pd.concat(full_best, ignore_index=True)).drop_duplicates("VariantID")
    save(best, "best_presentation")
    byhla = (
        pd.DataFrame(
            distribution,
            columns=["HLA", "Comparisons", "HighMT", "HighWT", "Passing", "Shared"],
        )
        .groupby("HLA")
        .sum()
    )
    byhla["SharedVariants"] = (
        strict.groupby("HLA").VariantID.nunique().reindex(byhla.index, fill_value=0)
    )
    save(byhla.reset_index(), "allele_counts")
    status = rank_rows(rc).drop_duplicates("VariantID").copy()
    status["FirstFailure"] = "none"
    for name, mask in list(gates(status, k).items())[::-1]:
        status.loc[~mask, "FirstFailure"] = name
    status.loc[(status.FirstFailure == "none") & (status.CarriersGE1 < 2), "FirstFailure"] = (
        "two_expressed"
    )
    status["AnySharedPass"] = status.VariantID.isin(lead.VariantID).astype(int)
    save(
        status.sort_values(["Carriers", "VariantID"], ascending=[False, True]), "recurrent_best"
    )
    # Perturb one rule at a time, conditioning on the same HLA and peptide.
    replacements = [
        ("primary", {}),
        ("stronger_rank", {"presentation": rc.MTRank.le(0.25 if k == 9 else 0.5)}),
        ("weaker_rank", {"presentation": rc.MTRank.le(1 if k == 9 else 2)}),
        ("omit_WT_rank", {"WTcontrast": True}),
        ("positive_rank_gain", {"WTcontrast": rc.RankGain > 0}),
        (
            "two_at_5_TPM",
            {"expression": rc.CarrierMedianTPM.ge(5), "two": rc.VariantID.isin(two5)},
        ),
        ("cohort_median_only", {"expression": rc.GeneLevelTPM.ge(1), "two": True}),
        ("three_carriers", {"two": (rc.CarriersGE1 >= 2) & (rc.Carriers >= 3)}),
        ("two_with_three_callers", {"two": rc.VariantID.isin(two3)}),
        ("two_outside_top_burden", {"two": rc.VariantID.isin(twoLow)}),
        ("two_with_DNA_support", {"two": rc.VariantID.isin(two_depth)}),
        ("two_modal_RNA_workflow", {"two": rc.VariantID.isin(two_version)}),
        ("complete_CDS", {"complete": rc.VariantID.map(refs.PartialCDS).eq(0)}),
        ("canonical", {"canonical": rc.VariantID.map(v.Canonical).eq(1)}),
    ]
    if k == 9:
        replacements.extend(
            [
                ("prime_0.25", {"immunogenicity": rc.MTPrimeRank.le(0.25)}),
                ("affinity_100nM", {"affinity": rc.MTnM.le(100) & rc.Fold.ge(2)}),
            ]
        )
    else:
        replacements.append(("allow_flank", {"in_core": True}))
    for allele in H:
        replacements.append(("omit_" + allele, {"included": rc.HLA.ne(allele)}))
    sensitivity = []
    for setting, updates in replacements:
        rules = {**gates(rc, k), "two": rc.CarriersGE1.ge(2), **updates}
        passed = pd.Series(True, index=rc.index)
        for mask in rules.values():
            passed &= mask
        yes = set(rc.loc[passed, "VariantID"])
        base = set(lead.VariantID)
        if setting == "omit_WT_rank":
            save(rank_rows(rc[passed & ~rc.VariantID.isin(base)]), "extra_without_WT")
        if setting == "primary":
            require(yes == base, "primary reset")
        sensitivity.append(
            [
                setting,
                int(passed.sum()),
                len(yes),
                len(yes & base),
                len(yes - base),
                len(base - yes),
                ",".join(sorted(yes - base)) or "-",
                ",".join(sorted(base - yes)) or "-",
            ]
        )
    save(
        pd.DataFrame(
            sensitivity,
            columns=[
                "Setting",
                "Comparisons",
                "Variants",
                "Retained",
                "Gained",
                "Lost",
                "AddedIDs",
                "DroppedIDs",
            ],
        ),
        "sensitivity",
    )
    if k == 9:
        rows = []
        for mut, al, src in [
            ("ALHGGWTTK", "HLA-A*03:01", "PMC9117146"),
            ("HMTEVVRHC", "HLA-A*02:01", "PMC13643599"),
            ("KILCATYVK", "HLA-A*03:01", "PMC9609887"),
        ]:
            row = rc[(rc.MT == mut) & (rc.HLA == al)].copy()
            require(len(row) == 1, "literature mapping")
            row["LiteratureID"] = src
            row["FailedCriteria"] = (
                ",".join(n for n, t in gates(row, k).items() if not t.all()) or "none"
            )
            rows.append(row)
        write(pd.concat(rows), OUT / "literature_checks.tsv")
    print(
        label,
        "unique variants with passing pairs",
        hit.VariantID.nunique(),
        "shared",
        len(lead),
    )
    print(summary.to_string(index=False))
