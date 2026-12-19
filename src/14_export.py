"""Write one row per peptide form, genomic allele, window start and modelled HLA.

The default covers all scored comparisons for recurrent alleles. --scope full writes
all scored comparisons by batch under BRCA_CACHE/long. Unscorable windows are excluded.
The two sides of each comparison share a key, a rank difference and a decision.
"""

import argparse

import numpy as np
import pandas as pd
from common import CACHE, OUT, read, require, write


def long_form(p, variants, k):
    """Normalize one complete set of paired scores without mixing class-specific models."""
    parts = []
    meta = variants[["Chromosome", "Position", "Ref", "Alt", "Fraction", "Build"]]
    p = p.join(meta, on="VariantID", validate="many_to_one")
    require(p.Fraction.notna().all(), "missing genomic annotation")
    shared_cols = "VariantID Build Chromosome Position Ref Alt GeneName GeneID ReferenceTranscript ReferenceProtein HGVSc HGVSp Carriers Fraction GeneLevelTPM CarrierMedianTPM CarriersGE1 Start Length MutPos HLA".split()
    for side in ("WT", "MT"):
        x = p[shared_cols].copy()
        x["PeptideType"] = side
        x["Peptide"] = p[side]
        x["Rank"] = p[side + "Rank"]
        x["Score"] = p[side + "Score"]
        x["Tier"] = p[side + "Tier"]
        x["PresentationTool"] = "MixMHCpred" if k == 9 else "MixMHC2pred"
        x["PresentationVersion"] = "3.0" if k == 9 else "2.0.2"
        x["PresentationMode"] = "peptide" if k == 9 else "full_context"
        x["Context"] = p[side + "Context"] if k == 15 else pd.NA
        x["CoreStart"] = p[side + "CoreStart"] if k == 15 else pd.NA
        x["SubSpec"] = p[side + "SubSpec"] if k == 15 else pd.NA
        x["AffinityTool"] = "MHCflurry" if k == 9 else pd.NA
        x["AffinityVersion"] = "2.3.0" if k == 9 else pd.NA
        x["AffinityMode"] = "pan_class_I" if k == 9 else pd.NA
        x["Affinity_nM"] = p[side + "nM"] if k == 9 else pd.NA
        x["ImmuneTool"] = "PRIME" if k == 9 else pd.NA
        x["ImmuneVersion"] = "2.1" if k == 9 else pd.NA
        x["ImmuneMode"] = "MixMHCpred_3.0" if k == 9 else pd.NA
        x["ImmuneScore"] = p[side + "PrimeScore"] if k == 9 else pd.NA
        x["ImmuneRank"] = p[side + "PrimeRank"] if k == 9 else pd.NA
        x["MTReferenceMatch"] = p.ReferenceMatch
        x["RankGain"] = p.RankGain
        x["Fold"] = p.Fold if k == 9 else pd.NA
        x["PairPass"] = p.Pass
        x["SharedScreen"] = p.SharedScreen
        parts.append(x)
    combined = pd.concat(parts, ignore_index=True)
    order = np.arange(len(p) * 2).reshape(2, len(p)).T.flatten()
    both = combined.iloc[order].reset_index(drop=True)
    require(len(both) == 2 * len(p) and both.Peptide.str.len().eq(k).all(), "long export")
    require(
        not both.duplicated(["VariantID", "Start", "HLA", "PeptideType"]).any(),
        "duplicate peptide row",
    )
    return both


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scope", choices=["recurrent", "full"], default="recurrent")
    opts = parser.parse_args()
    meta = read(OUT / "integrated_variants.tsv.gz").set_index("VariantID")
    if opts.scope == "recurrent":
        jobs = [
            (k, OUT / f"all_recurrent_{label}.tsv.gz", OUT / f"peptides_{label}.tsv.gz")
            for k, label in [(9, "I"), (15, "II")]
        ]
    else:
        jobs = [
            (
                r.Length,
                OUT / "predictions" / (r.Batch + ".tsv.gz"),
                CACHE / "long" / (r.Batch + ".tsv.gz"),
            )
            for r in read(OUT / "batch_inputs.tsv").itertuples()
        ]
    for k, src, dest in jobs:
        both = long_form(read(src), meta, k)
        write(both, dest)
        print(dest.name, len(both), flush=True)


if __name__ == "__main__":
    main()
