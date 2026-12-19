"""Post hoc checks of model-data overlap and two additional class II specificities.

Use the released recurrent comparisons so the perturbation is local to the HLA choices.
Do not pool this experiment with the fixed primary panel.
"""

import subprocess

import numpy as np
import pandas as pd
from assets import software_paths, staged
from common import CACHE, OUT, read, require, sha, write
from screen import gates, rank_rows


def check_affinity_overlap():
    """Use exact matches to flag non-independent examples, without redistributing training data."""
    comparisons = read(OUT / "all_recurrent_I.tsv.gz")
    left = comparisons[["VariantID", "HLA", "Start", "MT", "WT", "SharedScreen"]].copy()
    for key, stem, digest in [
        (
            "Train",
            "train_data",
            "da310aad1251ea225af7f8e9330266fb13bc7aee4b67e4dfd55c3aff55bc7468",
        ),
        (
            "Selection",
            "model_selection_data",
            "22997c4b688c7315edb8fb242b56e9356c9fe35765007c2215a26e69eda2eef2",
        ),
    ]:
        path = CACHE / "flurry" / "models.combined" / (stem + ".csv.bz2")
        require(sha(path) == digest, "validation source changed")
        pairs = pd.read_csv(path, usecols=["peptide", "allele"], keep_default_na=False)
        require(set(left.HLA) <= set(pairs.allele), "incompatible HLA names")
        counts = pairs.groupby(["peptide", "allele"]).size()
        any_count = pairs.peptide.value_counts()
        for side in ["MT", "WT"]:
            index = pd.MultiIndex.from_arrays([left[side], left.HLA])
            left[side + key + "Exact"] = counts.reindex(index, fill_value=0).to_numpy()
            left[side + key + "Any"] = left[side].map(any_count).fillna(0).astype(int)
            require(
                (left[side + key + "Any"] >= left[side + key + "Exact"]).all(), "overlap counts"
            )
    write(left, OUT / "affinity_overlap.tsv.gz")
    print("Any overlap per column in the recurrent screen and among its primary hits")
    for sub in [left, left[left.SharedScreen == 1]]:
        print(sub.iloc[:, 6:].gt(0).sum().to_dict(), flush=True)


def extra_class_ii():
    primary = read(OUT / "all_recurrent_II.tsv.gz")
    baseline = primary[primary.HLA == "HLA-DRB1*15:01"].reset_index(drop=True)
    require(
        not baseline.duplicated(["VariantID", "Start"]).any(), "duplicated reference window"
    )
    controls = {"DRB1_15_01": "HLA-DRB1*15:01"}
    extra = {
        "DPA1_01_03__DPB1_04_01": "HLA-DPA1*01:03/DPB1*04:01",
        "DRB4_01_03": "HLA-DRB4*01:03",
    }
    combined = set()
    for side in ("WT", "MT"):
        combined.update(zip(baseline[side], baseline[side + "Context"], strict=True))
    inputs = pd.DataFrame(sorted(combined), columns=["Peptide", "Context"])
    src = CACHE / "expanded.input"
    inputs.to_csv(src, sep="\t", header=False, index=False)
    _, _, exe = software_paths()
    with staged(CACHE / "expanded.output") as out:
        subprocess.run(
            [str(exe), "-i", str(src), "-o", str(out), "-a", *controls, *extra, "-e"],
            cwd=CACHE,
            check=True,
            stdout=subprocess.DEVNULL,
        )
        scores = read(out, comment="#")
    require(scores[["Peptide", "Context"]].equals(inputs), "class II order")
    idx = pd.MultiIndex.from_frame(inputs)
    results = []
    for code, allele in {**controls, **extra}.items():
        test = baseline.copy()
        test["HLA"] = allele
        for side in ["WT", "MT"]:
            keys = pd.MultiIndex.from_frame(test[[side, side + "Context"]])
            positions = idx.get_indexer(keys)
            require((positions >= 0).all(), "missing sequence/context")
            block = scores.iloc[positions].reset_index(drop=True)
            for col, name in [
                ("%Rank_", "Rank"),
                ("Score_", "Score"),
                ("CoreP1_", "CoreStart"),
                ("SubSpec_", "SubSpec"),
            ]:
                test[side + name] = block[col + code]
                if code in controls:
                    np.testing.assert_allclose(
                        test[side + name], baseline[side + name], atol=0, rtol=0
                    )
            r = test[side + "Rank"]
            require(
                r.between(0, 100).all() and test[side + "CoreStart"].between(1, 7).all(),
                "score or core domain",
            )
            test[side + "Tier"] = np.select(
                [r <= 1, r <= 5], ["high", "intermediate"], default="low"
            )
        if code in controls:
            continue
        test["RankGain"] = (test.WTRank - test.MTRank).round(8)
        test = test.drop(columns=["Pass", "SharedScreen"])
        test["ExploratoryPass"] = (
            np.logical_and.reduce(list(gates(test, 15).values())) & test.CarriersGE1.ge(2)
        ).astype(int)
        results.append(test)
    expanded = rank_rows(pd.concat(results, ignore_index=True))
    write(expanded, OUT / "additional_HLA_II.tsv.gz")
    top = expanded[expanded.ExploratoryPass.eq(1)]
    write(top, OUT / "additional_hits_II.tsv")
    print(
        "Exploratory HLA checks",
        len(baseline),
        "replicated DR windows",
        len(expanded),
        "extra pairs",
        len(top),
        "passes",
        top.VariantID.nunique(),
        "variants",
        flush=True,
    )


if __name__ == "__main__":
    check_affinity_overlap()
    extra_class_ii()
