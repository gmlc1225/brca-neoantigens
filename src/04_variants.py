"""Select one representative GDC transcript annotation per retained GRCh38 missense SNV.

Keep all consequence terms from that annotation and build the binary incidence matrix.
"""

import csv
import gzip
from collections import Counter

import numpy as np
import pandas as pd
from common import CACHE, MAN, OUT, read, require, sha, write

cat = read(MAN / "catalogue.tsv.gz")
pairs = read(MAN / "pairs.tsv")
meta = cat.set_index("file_id")
keep = [
    "Hugo_Symbol",
    "Gene",
    "Chromosome",
    "Start_Position",
    "Reference_Allele",
    "Tumor_Seq_Allele2",
    "HGVSc",
    "HGVSp",
    "HGVSp_Short",
    "Transcript_ID",
    "ENSP",
    "Consequence",
    "Protein_position",
    "Amino_acids",
    "Codons",
    "TRANSCRIPT_STRAND",
    "CANONICAL",
    "MANE",
    "t_depth",
    "t_alt_count",
    "callers",
    "RNA_Support",
]
freq = Counter()
totals = {}
events = []
for p in pairs.itertuples():
    spec = meta.loc[p.dna]
    require(
        spec["sample"] == meta.loc[p.rna, "sample"] == p.sample and p.sample[:12] == p.case,
        "pair mismatch",
    )
    f = CACHE / "dna" / p.dna
    require(sha(f, "md5") == spec.md5, "bad MAF " + p.dna)
    n = 0
    with gzip.open(f, "rt") as src:
        reader = csv.DictReader(
            (line for line in src if not line.startswith("#")), delimiter="\t"
        )
        require(set(keep).issubset(reader.fieldnames), "MAF schema")
        for r in reader:
            n += 1
            require(
                r["NCBI_Build"] == "GRCh38"
                and r["case_id"] == spec.case_uuid
                and r["Tumor_Sample_Barcode"] == spec.aliquots
                and r["Tumor_Sample_Barcode"][:16] == p.sample,
                "MAF case, sample, build or aliquot mismatch",
            )
            freq["01_all_rows"] += 1
            if r["Mutation_Status"] != "Somatic":
                continue
            freq["02_somatic"] += 1
            if r["Variant_Classification"] != "Missense_Mutation":
                continue
            freq["03_missense"] += 1
            if r["Variant_Type"] != "SNP" or r["Start_Position"] != r["End_Position"]:
                continue
            freq["04_single_base"] += 1
            if r["BIOTYPE"] != "protein_coding":
                continue
            freq["05_protein_coding"] += 1
            if (
                r["GDC_FILTER"] not in ("", "PASS", ".")
                or len(set(r["callers"].split(";")) - {""}) < 2
            ):
                continue
            freq["06_unflagged_multicaller"] += 1
            ref, alt = r["Reference_Allele"], r["Tumor_Seq_Allele2"]
            require(
                ref != alt and {ref, alt} <= set("ACGT") and r["Tumor_Seq_Allele1"] == ref,
                "invalid SNP",
            )
            require(r["Feature"] == r["Transcript_ID"], "transcript mismatch")
            if "missense_variant" not in r["Consequence"].split(";"):
                continue
            if not all(
                r[k]
                for k in [
                    "Gene",
                    "HGVSc",
                    "HGVSp",
                    "ENSP",
                    "Transcript_ID",
                    "Amino_acids",
                    "Codons",
                ]
            ):
                continue
            freq["07_annotated"] += 1
            vid = ":".join([r["Chromosome"], r["Start_Position"], ref, alt])
            events.append([vid, p.sample] + [r[k] or None for k in keep])
    totals[p.sample] = n
pairs["MAFRows"] = pairs["sample"].map(totals)
pairs["Disposition"] = np.where(pairs.MAFRows > 0, "included", "empty_maf")
sample = pairs.query("MAFRows>0")["sample"].tolist()
events = pd.DataFrame(events, columns=["VariantID", "Sample"] + keep)
events = events.rename(
    columns=dict(
        Hugo_Symbol="GeneName",
        Gene="GeneID",
        Start_Position="Position",
        Reference_Allele="Ref",
        Tumor_Seq_Allele2="Alt",
        Transcript_ID="TranscriptID",
        ENSP="ProteinID",
    )
)
events["Position"] = events.Position.astype(int)
events["Canonical"] = events.CANONICAL.eq("YES").fillna(False).astype(int)
events = events.drop(columns="CANONICAL")
cols = [
    "VariantID",
    "GeneName",
    "GeneID",
    "Chromosome",
    "Position",
    "Ref",
    "Alt",
    "HGVSc",
    "HGVSp",
    "HGVSp_Short",
    "TranscriptID",
    "ProteinID",
    "Consequence",
    "Protein_position",
    "Amino_acids",
    "Codons",
    "TRANSCRIPT_STRAND",
    "Canonical",
    "MANE",
]
v = events[cols].drop_duplicates()
require(v.VariantID.is_unique, "inconsistent representative annotation")
events = (
    events.drop_duplicates(["VariantID", "Sample"])
    .sort_values(["VariantID", "Sample"])
    .reset_index(drop=True)
)
freq["08_unique_sample_calls"] = len(events)
freq["09_unique_alleles"] = len(v)
v = v.sort_values(["GeneName", "GeneID", "Chromosome", "Position", "Ref", "Alt"]).reset_index(
    drop=True
)
v["Carriers"] = v.VariantID.map(events.VariantID.value_counts())
v["Fraction"] = v.Carriers / len(sample)
v["Build"] = "GRCh38"
v["Class"] = "Missense_Mutation"
pairs["RetainedCalls"] = pairs["sample"].map(events.Sample.value_counts()).fillna(0).astype(int)
pairs.loc[pairs.MAFRows == 0, "RetainedCalls"] = np.nan
indices = pd.Index(v.VariantID).get_indexer(events.VariantID)
samples = pd.Index(sample).get_indexer(events.Sample)
require(min(indices) >= 0 and min(samples) >= 0, "variant outside selection")
mat = np.zeros((len(v), len(sample)), dtype=np.uint8)
mat[indices, samples] = 1
require((mat.sum(axis=1) == v.Carriers.values).all() and mat.sum() == len(events), "incidence")
write(pairs, OUT / "cohort.tsv")
write(pd.DataFrame(sorted(freq.items()), columns=["Stage", "N"]), OUT / "filter_counts.tsv")
write(
    events[["VariantID", "Sample", "t_depth", "t_alt_count", "callers", "RNA_Support"]],
    OUT / "events.tsv.gz",
)
write(v, OUT / "variants.tsv.gz", float_format="%.12g")
small = v[["VariantID", "GeneName", "GeneID", "HGVSc", "HGVSp"]]
write(
    pd.concat([small, pd.DataFrame(mat, columns=sample)], axis=1),
    OUT / "mutation_by_sample.tsv.gz",
)
print(
    freq,
    "n samples",
    len(sample),
    "genes",
    v.GeneID.nunique(),
    "zero filtered",
    sum(mat.sum(axis=0) == 0),
)
print(
    v.nlargest(10, "Carriers")[["VariantID", "GeneName", "HGVSp", "Carriers"]].to_string(
        index=False
    )
)
