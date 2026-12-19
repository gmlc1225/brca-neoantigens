"""Read GDC gene TPMs and calculate matched-carrier and cohort summaries."""

from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
from common import CACHE, MAN, OUT, dump, read, require, sha, write

cohort = read(OUT / "cohort.tsv").query('Disposition=="included"')
samples = cohort["sample"].tolist()
cat = read(MAN / "catalogue.tsv.gz").set_index("file_id")


def parse(row):
    path = CACHE / "rna" / row.rna
    info = cat.loc[row.rna]
    require(
        info.aliquots[:16] == row.sample and sha(path, "md5") == info.md5,
        "RNA identifier or MD5",
    )
    with path.open() as f:
        require(f.readline().strip() == "# gene-model: GENCODE v36", "RNA gene model")
        cols = f.readline().strip().split("\t")
        require(cols[6] == "tpm_unstranded", "unexpected expression units")
        for x in ("N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous"):
            require(f.readline().split("\t")[0] == x, "STAR summary row")
        a = pd.read_csv(
            f,
            sep="\t",
            names=cols,
            usecols=["gene_id", "gene_name", "gene_type", "tpm_unstranded"],
            keep_default_na=False,
            dtype={"tpm_unstranded": float},
        )
    t = a.pop("tpm_unstranded").to_numpy()
    require(
        np.isfinite(t).all()
        and np.min(t) >= 0
        and abs(t.sum() - 1e6) <= len(t) * 0.00005 + 1e-4,
        "TPM check " + row.sample,
    )
    return a, t


# Bounded concurrency to retain a single gene index and numeric matrix.
data = None
with ThreadPoolExecutor(3) as pool:
    rows = list(cohort.itertuples())
    for start in range(0, len(rows), 12):
        for j, (index, t) in enumerate(pool.map(parse, rows[start : start + 12]), start):
            if data is None:
                idx = index
                data = np.empty((len(t), len(rows)), dtype=np.float64)
            require(idx.equals(index), "annotation or order difference at " + samples[j])
            data[:, j] = t
        if start % 120 == 0:
            print(start, "RNA columns read", flush=True)
idx = idx.rename(
    columns={"gene_id": "VersionedID", "gene_name": "GeneName", "gene_type": "GeneType"}
)
idx["GeneID"] = idx.VersionedID.str.replace(r"\.\d+(?=_PAR_Y$|$)", "", regex=True)
require(
    idx.GeneID.is_unique and idx.GeneID.str.match(r"^ENSG\d+(_PAR_Y)?$").all(),
    "stable ID collision",
)
idx = idx[["GeneID", "GeneName", "VersionedID", "GeneType"]]
d = pd.DataFrame(data, columns=samples, index=idx.GeneID)
stats = idx.copy()
for q, col in [(0.25, "Q1"), (0.50, "GeneLevelTPM"), (0.75, "Q3")]:
    stats[col] = np.quantile(data, q, axis=1)
stats["NonzeroSamples"] = (data > 0).sum(axis=1)
stats["SymbolMultiplicity"] = stats.groupby("GeneName").GeneID.transform("size")
stats = stats.set_index("GeneID", drop=False)
v = read(OUT / "variants.tsv.gz")
v["GeneLevelTPM"] = v.GeneID.map(stats.GeneLevelTPM)
v["ExpressionSymbol"] = v.GeneID.map(stats.GeneName)
e = read(OUT / "events.tsv.gz").merge(
    v[["VariantID", "GeneID"]], on="VariantID", validate="many_to_one"
)
gi = d.index.get_indexer(e.GeneID)
si = d.columns.get_indexer(e.Sample)
require(min(si) >= 0, "sample join")
e["MatchedTPM"] = np.where(gi >= 0, data[gi, si], np.nan)
e["AtLeast1TPM"] = e.MatchedTPM.ge(1).where(e.MatchedTPM.notna()).astype("Int64")
car = e.groupby("VariantID").agg(
    CarrierMedianTPM=("MatchedTPM", "median"),
    CarriersMeasured=("MatchedTPM", "count"),
    CarriersGE1=("AtLeast1TPM", "sum"),
)
v = v.join(car, on="VariantID")
v.loc[v.CarriersMeasured == 0, "CarriersGE1"] = pd.NA
g = e.groupby("GeneID").agg(
    Carriers=("Sample", "nunique"),
    DistinctVariants=("VariantID", "nunique"),
    Events=("Sample", "size"),
)
g = g.join(v.groupby("GeneID").GeneName.first()).join(
    stats[["GeneLevelTPM", "Q1", "Q3", "SymbolMultiplicity"]]
)
g["Fraction"] = g.Carriers / len(samples)
g = g.reset_index().sort_values(
    ["Carriers", "GeneName", "GeneID"], ascending=[False, True, True]
)
write(e, OUT / "matched_events.tsv.gz", float_format="%.4f")
write(stats, OUT / "expression_summary.tsv.gz", float_format="%.6f")
write(g, OUT / "gene_summary.tsv.gz", float_format="%.9g")
write(g.head(10), OUT / "frequent_genes.tsv", float_format="%.9g")
write(
    g.sort_values(["GeneLevelTPM", "GeneName", "GeneID"], ascending=[False, True, True]).head(
        10
    ),
    OUT / "high_expression_genes.tsv",
    float_format="%.9g",
)
write(v, OUT / "integrated_variants.tsv.gz", float_format="%.12g")
qc = cohort[["sample", "MAFRows", "RetainedCalls"]].copy()
qc["TPMTotal"] = data.sum(axis=0)
qc["DetectedGenes"] = (data > 0).sum(axis=0)
qc["WorkflowVersion"] = cohort.rna.map(cat.version)
write(qc, OUT / "sample_qc.tsv", float_format="%.4f")
audit = dict(
    measured_genes=len(d),
    samples=len(samples),
    symbol_count=idx.GeneName.nunique(),
    duplicate_symbols=int(idx.GeneName.value_counts().gt(1).sum()),
    missing_cells=int(np.isnan(data).sum()),
    zero_cells=int(np.sum(data == 0)),
    matrix_cells=int(data.size),
    missing_variant_medians=int(v.GeneLevelTPM.isna().sum()),
    missing_event_TPM=int(e.MatchedTPM.isna().sum()),
    missing_mutated_genes=int(g.GeneLevelTPM.isna().sum()),
    mutated_genes=len(g),
    symbol_differences=int(
        (v.ExpressionSymbol.ne(v.GeneName) & v.ExpressionSymbol.notna()).sum()
    ),
    min_total=float(data.sum(axis=0).min()),
    max_total=float(data.sum(axis=0).max()),
)
print(audit, flush=True)
dump(audit, OUT / "expression_qc.json")
# One copy of the binary data on disk in each of the two requested matrix views.
binary = read(OUT / "mutation_by_sample.tsv.gz", dtype={s: "uint8" for s in samples})
require(binary.VariantID.equals(v.VariantID), "variant order")
write(
    pd.concat(
        [
            v[
                [
                    "VariantID",
                    "GeneName",
                    "GeneID",
                    "HGVSc",
                    "HGVSp",
                    "GeneLevelTPM",
                    "CarrierMedianTPM",
                    "Carriers",
                ]
            ],
            binary[samples],
        ],
        axis=1,
    ),
    OUT / "integrated_mutation_expression.tsv.gz",
    float_format="%.6f",
)
write(
    pd.concat([idx, d.reset_index(drop=True)], axis=1),
    OUT / "gene_by_sample_TPM.tsv.gz",
    float_format="%.4f",
)
