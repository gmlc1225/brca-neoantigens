"""Audit the frozen release from its exported tables, independently of the screening code.

The default check needs the complete results bundle. --reference additionally uses the
hash-verified public GENCODE translations, which can be cached without the prediction tools.
Failed checks raise exceptions. Numeric comparisons use the stated tolerances.
Reference mode rewrites results/audit.json. The default mode reads it for comparison.
"""

import argparse
import gzip
import json
import re
from collections import defaultdict
from itertools import zip_longest

import numpy as np
import pandas as pd
from common import CACHE, MAN, OUT, dump, read, require, sha

ALLELES = {
    9: ["HLA-A*01:01", "HLA-A*02:01", "HLA-A*03:01", "HLA-A*24:02", "HLA-B*07:02"],
    15: ["HLA-DRB1*01:01", "HLA-DRB1*04:01", "HLA-DRB1*15:01"],
}
AA = set("ACDEFGHIKLMNPQRSTVWY")


def cohort():
    cat = read(MAN / "catalogue.tsv.gz")
    c = read(OUT / "cohort.tsv")
    ids = cat.query("n_primary==1 and aliquots!=''").sort_values(
        ["sample", "kind", "aliquots", "file_id"]
    )
    first = (
        ids.drop_duplicates(["sample", "kind"])
        .pivot(index="sample", columns="kind", values="file_id")
        .dropna()
    )
    keep = first[~first.index.str[:12].duplicated()]
    require(keep.index.tolist() == c["sample"].tolist(), "specimen identity")
    require(
        keep[["dna", "rna"]].values.tolist() == c[["dna", "rna"]].values.tolist(),
        "manifest linkage",
    )
    require(c["case"].is_unique and c["case"].equals(c["sample"].str[:12]), "cases")
    require(c["sample"].str.slice(13, 15).eq("01").all(), "primary tumours only")
    require(c.MAFRows.gt(0).equals(c.Disposition.eq("included")), "cohort exclusion")
    included = c[c.Disposition == "included"].reset_index(drop=True)
    counts = (len(first), len(keep), len(included))
    require(counts == (976, 966, 965), f"Matched vials, selected cases, analysed tumours {counts}")
    return included


def check_matrix(c, v, e):
    sample = c["sample"].tolist()
    idx = {s: j for j, s in enumerate(sample)}
    expected = defaultdict(set)
    for r in e.itertuples():
        expected[r.VariantID].add(idx[r.Sample])
    require(sum(len(s) for s in expected.values()) == len(e), "duplicate event")
    counts = np.zeros(len(sample), int)
    with (
        gzip.open(OUT / "mutation_by_sample.tsv.gz", "rb") as one,
        gzip.open(OUT / "integrated_mutation_expression.tsv.gz", "rb") as two,
    ):
        for fh, n in [(one, 5), (two, 8)]:
            require(
                fh.readline().decode().strip().split("\t")[n:] == sample, "DNA sample columns"
            )
        for l1, l2, row in zip_longest(one, two, v.itertuples()):
            x1 = l1.rstrip(b"\n").split(b"\t", 5)
            x2 = l2.rstrip(b"\n").split(b"\t", 8)
            require(
                x1[:5] == x2[:5]
                and [s.decode() for s in x1[:5]]
                == [row.VariantID, row.GeneName, row.GeneID, row.HGVSc, row.HGVSp],
                "DNA identifiers",
            )
            require(x1[-1] == x2[-1], "integrated incidence changed")
            require(
                float(x2[5]) == row.GeneLevelTPM
                and float(x2[6]) == row.CarrierMedianTPM
                and int(x2[7]) == row.Carriers,
                "integrated expression join",
            )
            b = x1[-1]
            require(
                len(b) == 2 * len(sample) - 1 and b[1::2] == b"\t" * (len(sample) - 1),
                "binary delimiters",
            )
            calls = np.frombuffer(b[::2], dtype="u1") - 48
            require(
                calls.max() <= 1 and set(np.flatnonzero(calls)) == expected[row.VariantID],
                "sample incidence",
            )
            require(int(calls.sum()) == row.Carriers, "carrier count")
            counts += calls
    np.testing.assert_array_equal(counts, c.RetainedCalls)
    require(
        (
            v.VariantID
            == v.Chromosome + ":" + v.Position.astype(str) + ":" + v.Ref + ":" + v.Alt
        ).all(),
        "GRCh38 allele key",
    )
    np.testing.assert_allclose(v.Fraction, v.Carriers / len(c), atol=1e-11, rtol=0)
    require(v.Build.eq("GRCh38").all() and set(v.GeneID) == set(e.GeneID), "assembly and genes")
    print("Rebuilt event sets and both incidence matrices", flush=True)


def check_rna(c, v, e):
    s = c["sample"].tolist()
    q = read(OUT / "sample_qc.tsv")
    summary = read(OUT / "expression_summary.tsv.gz")
    require(q["sample"].tolist() == s and summary.GeneID.is_unique, "RNA columns")
    stats = json.loads((OUT / "expression_qc.json").read_text())
    x = np.empty((len(summary), len(s)), dtype=float)
    with gzip.open(OUT / "gene_by_sample_TPM.tsv.gz", "rt") as handle:
        require(
            handle.readline().strip().split("\t")
            == ["GeneID", "GeneName", "VersionedID", "GeneType"] + s,
            "TPM header",
        )
        for i, (line, row) in enumerate(zip_longest(handle, summary.itertuples())):
            fields = line.rstrip("\n").split("\t", 4)
            require(
                fields[:4] == [row.GeneID, row.GeneName, row.VersionedID, row.GeneType],
                "TPM gene labels",
            )
            require(
                re.sub(r"\.[0-9]+(?=_PAR_Y$|$)", "", row.VersionedID) == row.GeneID, "stable ID"
            )
            x[i, :] = np.fromstring(fields[4], sep="\t")
    require(
        np.isfinite(x).all()
        and x.min() >= 0
        and int(np.count_nonzero(x == 0)) == stats["zero_cells"],
        "RNA values",
    )
    np.testing.assert_allclose(x.sum(axis=0), q.TPMTotal, rtol=0, atol=0.000051)
    np.testing.assert_array_equal((x > 0).sum(axis=0), q.DetectedGenes)
    np.testing.assert_array_equal((x > 0).sum(axis=1), summary.NonzeroSamples)
    np.testing.assert_allclose(
        np.percentile(x, [25, 50, 75], axis=1).T,
        summary[["Q1", "GeneLevelTPM", "Q3"]],
        rtol=0,
        atol=1e-8,
    )
    rowid = dict(zip(summary.GeneID, range(len(summary)), strict=True))
    columnid = {sample: n for n, sample in enumerate(s)}
    np.testing.assert_allclose(
        x[e.GeneID.map(rowid).values, e.Sample.map(columnid).values],
        e.MatchedTPM,
        rtol=0,
        atol=1e-8,
    )
    require(e.AtLeast1TPM.eq(e.MatchedTPM >= 1).all(), "expression indicator")
    carrier = e.groupby("VariantID").MatchedTPM
    np.testing.assert_allclose(
        v.CarrierMedianTPM, carrier.median().reindex(v.VariantID), atol=1e-8, rtol=0
    )
    np.testing.assert_array_equal(
        v.CarriersGE1, e.groupby("VariantID").AtLeast1TPM.sum().reindex(v.VariantID)
    )
    np.testing.assert_array_equal(
        v.GeneLevelTPM, v.GeneID.map(summary.set_index("GeneID").GeneLevelTPM)
    )
    require(
        e.VariantID.map(v.set_index("VariantID").GeneID).equals(e.GeneID),
        "event gene assignment",
    )
    g = read(OUT / "gene_summary.tsv.gz")
    np.testing.assert_array_equal(
        g.Carriers, e.groupby("GeneID").Sample.nunique().reindex(g.GeneID)
    )
    require(g.GeneID.is_unique and set(g.GeneID) == set(v.GeneID), "mutated genes")
    for col, fn in [
        ("Carriers", "frequent_genes.tsv"),
        ("GeneLevelTPM", "high_expression_genes.tsv"),
    ]:
        truth = (
            g.sort_values([col, "GeneName", "GeneID"], ascending=[False, True, True])
            .head(10)
            .reset_index(drop=True)
        )
        pd.testing.assert_frame_equal(read(OUT / fn), truth, check_dtype=False)
    print("Verified every expression median and every matched RNA measurement", flush=True)
    return x.size


def sequences():
    from Bio.SeqIO.FastaIO import SimpleFastaParser

    path = CACHE / "gencode.v36.pc_translations.fa.gz"
    require(
        sha(path) == read(MAN / "resources.tsv").set_index("name").at[path.name, "sha256"],
        "reference digest",
    )
    with gzip.open(path, "rt") as handle:
        return {head.split("|")[0]: seq for head, seq in SimpleFastaParser(handle)}


def compare(a, b, cols):
    pd.testing.assert_frame_equal(
        a[cols].reset_index(drop=True),
        b[cols].reset_index(drop=True),
        check_dtype=False,
        rtol=1e-10,
        atol=1e-10,
    )


def peptides(k, variants, protein):
    label = "I" if k == 9 else "II"
    ref = read(OUT / "reference_checks.tsv.gz").set_index("VariantID")
    require(ref.Status.eq("verified").all(), "unresolved substitution")
    meta = variants.set_index("VariantID").join(
        ref[["ReferenceTranscript", "ReferenceProtein", "ReferenceLength"]]
    )
    info = {
        r.VariantID: (
            int(r.Protein_position.split("/")[0]),
            r.ReferenceLength,
            r.Amino_acids[0],
            r.Amino_acids[-1],
            r.ReferenceProtein,
        )
        for r in meta.reset_index().itertuples()
    }
    hits = set(read(OUT / f"reference_matches_{k}.tsv.gz").MT)
    skipped = read(OUT / "excluded_windows.tsv").query("Length==@k")
    coverage = read(OUT / "window_coverage.tsv.gz").query("Length==@k")
    expected = {
        (variant, start)
        for variant, (p, n, _, _, _) in info.items()
        for start in range(max(1, p - k + 1), min(p, n - k + 1) + 1)
    }
    require(len(expected) == coverage.InBounds.sum(), "aggregate window bounds")
    for r in skipped.itertuples():
        expected.remove((r.VariantID, r.Start))
        pos, n, wt, mt, pid = info[r.VariantID]
        require(
            set(r.WT) - AA and r.WT[r.MutPos - 1] == wt and r.Start + r.MutPos - 1 == pos,
            "excluded residue",
        )
        require(r.MT == r.WT[: r.MutPos - 1] + mt + r.WT[r.MutPos :], "excluded substitution")
        if protein:
            require(protein[pid][r.Start - 1 : r.Start - 1 + k] == r.WT, "excluded sequence")
    combined = []
    recurrent = []
    all_mt = set()
    n = 0
    alleles = ALLELES[k]
    keycols = [
        "VariantID",
        "Start",
        "MutPos",
        "WT",
        "MT",
        "ReferenceMatch",
        "Length",
        "GeneID",
        "GeneName",
        "HGVSc",
        "HGVSp",
        "ReferenceProtein",
        "ReferenceTranscript",
        "Carriers",
        "GeneLevelTPM",
        "CarrierMedianTPM",
        "CarriersGE1",
    ]
    if k == 15:
        keycols += ["WTContext", "MTContext"]
    for batch in read(OUT / "batch_inputs.tsv").query("Length==@k").itertuples():
        a = read(OUT / "predictions" / (batch.Batch + ".tsv.gz"))
        require(
            len(a) == batch.Pairs * len(alleles) and a.Length.eq(k).all(), "HLA completeness"
        )
        b = a.iloc[: batch.Pairs]
        for j, allele in enumerate(alleles):
            block = a.iloc[j * len(b) : (j + 1) * len(b)]
            require(block.HLA.eq(allele).all(), "HLA order")
            compare(block, b, keycols)
        counts = b.groupby("VariantID").size()
        obs = coverage[coverage.Batch == batch.Batch].set_index("VariantID").ScoredPairs
        require(counts.reindex(obs.index, fill_value=0).equals(obs), "per-site window counts")
        compare(b, meta.loc[b.VariantID], [c for c in keycols if c in meta])
        require(b.MT.isin(hits).eq(b.ReferenceMatch).all(), "self matches")
        all_mt.update(b.MT)
        for r in b.itertuples():
            pos, plen, wt, mt, pid = info[r.VariantID]
            expected.remove((r.VariantID, r.Start))
            j = pos - r.Start
            require(
                r.MutPos == j + 1 and 0 <= j < k and r.WT[j] == wt and r.MT[j] == mt,
                "peptide position",
            )
            require(
                len(r.MT) == len(r.WT) == k
                and r.MT == r.WT[:j] + mt + r.WT[j + 1 :]
                and set(r.MT) <= AA,
                "aligned pair",
            )
            if protein:
                seq = protein[pid]
                start = r.Start - 1
                require(len(seq) == plen and seq[start : start + k] == r.WT, "GENCODE peptide")
                if k == 15:
                    # Derive a centred context from a padded full protein.
                    flank = "---" + seq + "---"
                    before = flank[start : start + 3]
                    after = flank[start + k + 3 : start + k + 6]
                    for text, ctx in [(r.WT, r.WTContext), (r.MT, r.MTContext)]:
                        expected_ctx = before + text[:3] + text[-3:] + after
                        require(
                            ctx
                            == "".join(x if x in AA or x == "-" else "X" for x in expected_ctx),
                            "context",
                        )
        n += len(a)
        require(
            not a.isna().any().any() and np.isfinite(a.select_dtypes("number").values).all(),
            "non-finite output",
        )
        for side in ["WT", "MT"]:
            rank = a[side + "Rank"]
            require(rank.between(0, 100).all(), "rank range")
            tier = np.where(
                rank <= (0.5 if k == 9 else 1),
                "high",
                np.where(rank <= (2 if k == 9 else 5), "intermediate", "low"),
            )
            np.testing.assert_array_equal(tier, a[side + "Tier"])
            if k == 9:
                require(
                    a[side + "PrimeRank"].between(0, 100).all() and a[side + "nM"].gt(0).all(),
                    "class I fields",
                )
            else:
                require(a[side + "CoreStart"].between(1, 7).all(), "core range")
        np.testing.assert_allclose(a.WTRank - a.MTRank, a.RankGain, rtol=0, atol=5.1e-9)
        ok = (a.ReferenceMatch == 0) & (a.CarrierMedianTPM >= 1)
        if k == 9:
            np.testing.assert_allclose(a.Fold, a.WTnM / a.MTnM, rtol=1e-12, atol=5.1e-9)
            ok &= (
                (a.MTRank <= 0.5)
                & (a.WTRank > 2)
                & (a.MTPrimeRank <= 0.5)
                & (a.MTnM <= 500)
                & (a.WTnM >= 2 * a.MTnM)
            )
        else:
            offset = a.MutPos - a.MTCoreStart
            ok &= (a.MTRank <= 1) & (a.WTRank > 5) & (offset >= 0) & (offset < 9)
        np.testing.assert_array_equal(ok, a.Pass)
        shared = ok & (a.Carriers >= 2) & (a.CarriersGE1 >= 2)
        np.testing.assert_array_equal(shared, a.SharedScreen)
        combined.append(a[ok].copy())
        recurrent.append(a[a.Carriers >= 2].copy())
    require(not expected and hits <= all_mt, "missing or unaccounted windows")
    rc = pd.concat(recurrent, ignore_index=True)
    compare(rc, read(OUT / f"all_recurrent_{label}.tsv.gz"), list(rc))
    long = read(OUT / f"peptides_{label}.tsv.gz")
    for i, side in enumerate(["WT", "MT"]):
        form = long.iloc[i::2]
        compare(form, rc, ["VariantID", "HLA", "Start", "MutPos", "SharedScreen", "RankGain"])
        require(form.PeptideType.eq(side).all(), "long type")
        for col, suffix in [
            ("Peptide", ""),
            ("Rank", "Rank"),
            ("Score", "Score"),
            ("Tier", "Tier"),
        ] + (
            [("Affinity_nM", "nM"), ("ImmuneScore", "PrimeScore"), ("ImmuneRank", "PrimeRank")]
            if k == 9
            else [("Context", "Context"), ("CoreStart", "CoreStart")]
        ):
            np.testing.assert_array_equal(form[col].values, rc[side + suffix].values)
    if k == 15:
        require(
            long[["Affinity_nM", "ImmuneScore", "ImmuneRank", "Fold"]].isna().all().all(),
            "class II placeholders",
        )
    ordered = pd.concat(combined, ignore_index=True).sort_values(
        ["MTRank", "WTRank", "VariantID", "HLA", "Start"],
        ascending=[True, False, True, True, True],
    )
    strict = ordered[ordered.SharedScreen.eq(1)]
    leads = strict.drop_duplicates("VariantID")
    for name, block in [
        ("passing_pairs", ordered),
        ("recurrent_pairs", strict),
        ("recurrent_leads", leads),
    ]:
        path = OUT / (name + "_" + label + ".tsv")
        if not path.exists():
            path = path.with_suffix(".tsv.gz")
        compare(read(path), block, list(ordered))
    primary = read(OUT / f"sensitivity_{label}.tsv").set_index("Setting").loc["primary"]
    require(
        primary.Variants == len(leads) and primary.Comparisons == len(strict),
        "sensitivity baseline",
    )
    require(
        set(ordered.VariantID[ordered.SharedScreen == 1])
        == set(read(OUT / "candidate_evidence.tsv").query("Class==@label").VariantID),
        "evidence",
    )
    print("Verified class", label, n, "paired comparisons", flush=True)
    return dict(
        in_bounds=int(coverage.InBounds.sum()),
        excluded=len(skipped),
        distinct_mutant_sequences=len(all_mt),
        exact_reference_sequences=len(hits),
        comparisons=n,
        scored_variants=int((coverage.ScoredPairs > 0).sum()),
        passed_pairs=len(ordered),
        passed_variants=ordered.VariantID.nunique(),
        shared_pairs=len(strict),
        shared_variants=len(leads),
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--reference", action="store_true")
    args = ap.parse_args()
    c = cohort()
    v = read(OUT / "integrated_variants.tsv.gz")
    e = read(OUT / "matched_events.tsv.gz")
    require(
        v.VariantID.is_unique and not e.duplicated(["VariantID", "Sample"]).any(),
        "nonunique event or variant",
    )
    check_matrix(c, v, e)
    cells = check_rna(c, v, e)
    proteins = sequences() if args.reference else None
    checks = {tag: peptides(k, v, proteins) for tag, k in [("I", 9), ("II", 15)]}
    checks.update(
        dict(
            cases=len(c),
            calls=len(e),
            alleles=len(v),
            mutated_genes=v.GeneID.nunique(),
            expression_cells=cells,
            paired_comparisons=checks["I"]["comparisons"] + checks["II"]["comparisons"],
        )
    )
    if args.reference:
        dump(checks, OUT / "audit.json")
    else:
        require(
            checks == json.loads((OUT / "audit.json").read_text()), "reference audit differs"
        )
    print("All checks passed", checks)


if __name__ == "__main__":
    main()
