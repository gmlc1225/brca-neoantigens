"""Secondary analyses of portion, analyte, RNA workflow, burden and recurrent carrier support.

The sample exclusions recompute carrier medians. The random thinning calculation instead
conditions on the original lead list and tests whether at least two carriers remain
at or above 1 TPM for the source gene.
"""

from math import comb

import numpy as np
import pandas as pd
from common import MAN, OUT, dump, read, require, write


def cohort():
    cat = read(MAN / "catalogue.tsv.gz").set_index("file_id")
    c = read(OUT / "cohort.tsv").query("Disposition=='included'").copy()
    dna = c.dna.map(cat.aliquots)
    rna = c.rna.map(cat.aliquots)
    require(
        dna.str[:16].eq(c["sample"]).all() and rna.str[:16].eq(c["sample"]).all(), "vial match"
    )
    require(
        dna.str.len().eq(28).all() and rna.str.len().eq(28).all(),
        "one complete aliquot per file",
    )
    c["DNAAnalyte"] = dna.str[19]
    c["RNAAnalyte"] = rna.str[19]
    c["DNAPortion"] = dna.str[17:19]
    c["RNAPortion"] = rna.str[17:19]
    c["SamePortion"] = dna.str[:19].eq(rna.str[:19]).astype(int)
    c["ModalRNA"] = c.rna.map(cat.version).eq(c.rna.map(cat.version).mode().iat[0]).astype(int)
    c["TopBurden"] = (
        c.RetainedCalls.rank(ascending=False, method="first")
        .le(np.ceil(0.01 * len(c)))
        .astype(int)
    )
    c["RetainedCalls"] = c.RetainedCalls.astype(int)
    require(
        set(c.DNAAnalyte) == {"D", "W"} and set(c.RNAAnalyte) == {"R"}, "unexpected analyte"
    )
    return c[
        [
            "sample",
            "DNAAnalyte",
            "RNAAnalyte",
            "DNAPortion",
            "RNAPortion",
            "SamePortion",
            "ModalRNA",
            "TopBurden",
            "RetainedCalls",
        ]
    ]


def thinning(labels, ev, k, n):
    # Exact expectation when drawing k of n tumours uniformly. No independence of variants
    # is assumed. Gain/loss of a median expression condition is not included in this check.
    out = {}
    for tag, ids in labels.items():
        groups = (
            ev[ev.VariantID.isin(ids) & (ev.MatchedTPM >= 1)]
            .groupby("VariantID")
            .Sample.agg(set)
        )
        require(len(groups) == len(ids) and groups.map(len).min() >= 2, "primary recurrence")

        def keep_probability(m):
            return 1 - (comb(n - k, m) + k * comb(n - k, m - 1)) / comb(n, m)

        out[tag] = {
            "variants": len(groups),
            "expected_with_two": float(sum(keep_probability(len(z)) for z in groups)),
        }
        if (
            len(groups) == 2
            and all(len(z) == 2 for z in groups)
            and len(set.union(*groups)) == 4
        ):
            out[tag]["probability_neither_retains_two"] = (
                1 - 2 * comb(k, 2) / comb(n, 2) + comb(k, 4) / comb(n, 4)
            )
    out["N"] = n
    out["SubsetSize"] = int(k)
    return out


def main():
    samples = cohort()
    write(samples, OUT / "sample_preparation.tsv")
    variants = (
        read(OUT / "integrated_variants.tsv.gz").query("Carriers>=2").set_index("VariantID")
    )
    e = read(OUT / "matched_events.tsv.gz")
    ev = e[e.VariantID.isin(variants.index)].merge(
        samples, left_on="Sample", right_on="sample", validate="many_to_one"
    )
    base = {}
    rc = {}
    counts = variants[["GeneName", "HGVSp_Short", "Carriers", "CarriersGE1"]].copy()
    for tag in ("I", "II"):
        base[tag] = set(read(OUT / f"recurrent_leads_{tag}.tsv").VariantID)
        rc[tag] = read(OUT / f"all_recurrent_{tag}.tsv.gz")
        counts["Primary" + tag] = counts.index.isin(base[tag]).astype(int)
    for code in ("D", "W"):
        sub = ev[ev.DNAAnalyte == code]
        counts[code + "_Carriers"] = (
            sub.groupby("VariantID").size().reindex(counts.index, fill_value=0)
        )
        counts[code + "_GE1"] = (
            sub.groupby("VariantID").AtLeast1TPM.sum().reindex(counts.index, fill_value=0)
        )
    require(
        counts.D_Carriers.add(counts.W_Carriers).eq(counts.Carriers).all()
        and counts.D_GE1.add(counts.W_GE1).eq(counts.CarriersGE1).all(),
        "analyte split",
    )
    counts["PortionMatchedGE1"] = (
        ev[ev.SamePortion == 1]
        .groupby("VariantID")
        .AtLeast1TPM.sum()
        .reindex(counts.index, fill_value=0)
    )
    write(
        counts.reset_index().sort_values(["Carriers", "VariantID"], ascending=[False, True]),
        OUT / "recurrent_support.tsv",
    )
    sets = {
        "full": samples,
        "same_portion": samples[samples.SamePortion == 1],
        "modal_RNA": samples[samples.ModalRNA == 1],
        "outside_top_burden": samples[samples.TopBurden == 0],
        "D_only": samples[samples.DNAAnalyte == "D"],
        "W_only": samples[samples.DNAAnalyte == "W"],
    }
    output = []
    for name, subset in sets.items():
        kept = ev[ev.Sample.isin(subset["sample"])]
        info = kept.groupby("VariantID").agg(
            n=("Sample", "nunique"),
            median=("MatchedTPM", "median"),
            expressed=("AtLeast1TPM", "sum"),
        )
        newly_eligible = info.index[
            (info.n >= 2) & (info["median"] >= 1) & (info.expressed >= 2)
        ]
        for tag, frame in rc.items():
            # Only expression and recurrence are recalculated. HLA and peptide scores stay fixed.
            ok = (frame.ReferenceMatch == 0) & frame.VariantID.isin(newly_eligible)
            if tag == "I":
                ok &= (
                    (frame.MTRank <= 0.5)
                    & (frame.WTRank > 2)
                    & (frame.MTPrimeRank <= 0.5)
                    & (frame.MTnM <= 500)
                    & (frame.Fold >= 2)
                )
            else:
                ok &= (
                    (frame.MTRank <= 1)
                    & (frame.WTRank > 5)
                    & (frame.MutPos - frame.MTCoreStart).between(0, 8)
                )
            hits = set(frame[ok].VariantID)
            if name == "full":
                require(hits == base[tag], "unperturbed variant IDs")
            supported = base[tag] & set(info.index[info.expressed >= 2])
            output.append(
                [
                    name,
                    tag,
                    len(subset),
                    int(subset.RetainedCalls.sum()),
                    int((info.n >= 2).sum()),
                    int(ok.sum()),
                    len(hits),
                    len(hits & base[tag]),
                    len(supported),
                    ",".join(sorted(hits - base[tag])) or "-",
                    ",".join(sorted(base[tag] - hits)) or "-",
                ]
            )
    table = pd.DataFrame(
        output,
        columns="Subset Class Tumours Calls RecurrentVariants PassingPairs PassingVariants RetainedPrimary PrimaryWithTwo AddedIDs DroppedIDs".split(),
    )
    write(table, OUT / "subset_sensitivity.tsv")
    dump(
        thinning(base, ev, int(samples.DNAAnalyte.eq("D").sum()), len(samples)),
        OUT / "subsampling.json",
    )
    print(table.iloc[:, :9].to_string(index=False))


if __name__ == "__main__":
    main()
