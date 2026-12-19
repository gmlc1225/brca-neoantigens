"""Reconcile published measurements with source GDC columns using independent readers.

Run after 02 and after unzipping the full release, or after the pipeline. Reproduces selected
source checks without compiling or executing any prediction tools. No network calls.
"""

import csv
import gzip
from collections import Counter
from itertools import zip_longest

import numpy as np
import pandas as pd
from common import CACHE, MAN, OUT, dump, read, require, sha, write


def audit_rna(cases):
    use = cases[cases.Disposition == "included"].reset_index(drop=True)
    n = len(use)
    gene_index = read(OUT / "expression_summary.tsv.gz")
    annotation = list(
        zip(gene_index.VersionedID, gene_index.GeneName, gene_index.GeneType, strict=True)
    )
    # Store both sides in 0.0001 TPM units to test every reported decimal place.
    fixed = np.empty((len(annotation), n), dtype=np.int64)
    with gzip.open(OUT / "gene_by_sample_TPM.tsv.gz", "rt") as h:
        require(
            h.readline().rstrip("\n").split("\t")[4:] == use["sample"].to_list(),
            "RNA matrix header",
        )
        for i, (line, fields) in enumerate(zip_longest(h, annotation)):
            gid, sym, version, kind, values = line.rstrip("\n").split("\t", 4)
            require(
                (version, sym, kind) == fields and gid == gene_index.GeneID.iat[i], "gene axis"
            )
            column = np.fromstring(values, sep="\t")
            require(len(column) == n, "TPM vector width")
            fixed[i, :] = np.rint(column * 10000)
    for j, row in enumerate(use.itertuples()):
        with (CACHE / "rna" / row.rna).open() as src:
            require(src.readline().strip() == "# gene-model: GENCODE v36", "gene model")
            head = src.readline().rstrip("\n").split("\t")
            require(head.index("tpm_unstranded") == 6, "TPM column")
            for _ in range(4):
                require(src.readline().startswith("N_"), "STAR summary")
            observed = []
            for line, ids in zip_longest(src, annotation):
                fields = line.split("\t", 7)
                if tuple(fields[:3]) != ids:
                    raise ValueError("gene labels " + row.sample)
                whole, frac = fields[6].split(".")
                if len(frac) > 4:
                    raise ValueError("source precision changed")
                observed.append(10000 * int(whole) + int(frac.ljust(4, "0")))
            np.testing.assert_array_equal(fixed[:, j], observed, err_msg=row.sample)
        if (j + 1) % 200 == 0:
            print("RNA columns checked", j + 1, flush=True)
    return fixed.size


def audit_dna(cases):
    annotations = read(OUT / "integrated_variants.tsv.gz").set_index("VariantID")
    events = read(OUT / "matched_events.tsv.gz")
    wanted = {
        (r.Sample, r.VariantID): (r.t_depth, r.t_alt_count, r.callers, r.RNA_Support)
        for r in events.itertuples()
    }
    leads = set(read(OUT / "candidate_evidence.tsv").VariantID)
    record = []
    sums = Counter()
    for case in cases.itertuples():
        source = CACHE / "dna" / case.dna
        n = 0
        with gzip.open(source, "rt") as handle:
            header = (
                next(line for line in handle if line.startswith("Hugo_Symbol\t"))
                .rstrip("\n")
                .split("\t")
            )
            for values in csv.reader(handle, delimiter="\t"):
                n += 1
                z = dict(zip(header, values, strict=True))
                require(z["Tumor_Sample_Barcode"][:16] == case.sample, "MAF vial")
                if (
                    z["Variant_Classification"],
                    z["Variant_Type"],
                    z["BIOTYPE"],
                    z["Mutation_Status"],
                ) != ("Missense_Mutation", "SNP", "protein_coding", "Somatic"):
                    continue
                vid = ":".join(
                    z[key]
                    for key in (
                        "Chromosome",
                        "Start_Position",
                        "Reference_Allele",
                        "Tumor_Seq_Allele2",
                    )
                )
                if (
                    z["GDC_FILTER"] not in ("PASS", ".", "")
                    or len(set(z["callers"].split(";")) - {""}) < 2
                ):
                    why = "filter_or_caller_support"
                elif not (
                    "missense_variant" in z["Consequence"].split(";")
                    and z["HGVSp"]
                    and z["HGVSc"]
                ):
                    why = "missing_missense_annotation"
                else:
                    why = None
                if why:
                    record.append(
                        [
                            case.sample,
                            vid,
                            z["Hugo_Symbol"],
                            z["HGVSc"] or None,
                            z["HGVSp"] or None,
                            z["Consequence"],
                            z["GDC_FILTER"] or None,
                            z["callers"],
                            why,
                        ]
                    )
                    continue
                depth, alt = int(z["t_depth"]), int(z["t_alt_count"])
                require(
                    wanted.pop((case.sample, vid))
                    == (depth, alt, z["callers"], z["RNA_Support"]),
                    "event mismatch",
                )
                r = annotations.loc[vid]
                require(
                    (r.GeneID, r.GeneName, r.HGVSc, r.HGVSp, r.TranscriptID, r.ProteinID)
                    == tuple(
                        z[k]
                        for k in [
                            "Gene",
                            "Hugo_Symbol",
                            "HGVSc",
                            "HGVSp",
                            "Transcript_ID",
                            "ENSP",
                        ]
                    ),
                    "annotation mismatch",
                )
                sums["retained_events"] += 1
                sums["empty_GDC_FILTER"] += int(z["GDC_FILTER"] == "")
                sums["unknown_RNA_support"] += int(z["RNA_Support"] == "Unknown")
                if vid in leads:
                    ref = int(z["t_ref_count"])
                    sums["shortlisted_events"] += 1
                    sums["normal_alt_blank"] += int(not z["n_alt_count"])
                    sums["depth_differs_from_ref_plus_alt"] += int(depth != ref + alt)
                    sums["five_percent_class_differs"] += int(
                        (20 * alt >= depth) != (20 * alt >= ref + alt)
                    )
        require(n == case.MAFRows, "raw MAF row count")
        sums["raw_events"] += n
    require(not wanted, "exported event missing from source")
    write(
        pd.DataFrame(
            record,
            columns="Sample VariantID GeneName HGVSc HGVSp Consequence GDC_FILTER callers Exclusion".split(),
        ),
        OUT / "late_exclusions.tsv",
    )
    return dict(sums)


def main():
    cat = read(MAN / "catalogue.tsv.gz").query("disposition=='selected'")
    c = read(OUT / "cohort.tsv")
    require(set(cat.file_id) == set(c.dna) | set(c.rna), "inventory")
    for r in cat.itertuples():
        file = CACHE / r.kind / r.file_id
        require(
            file.stat().st_size == r.size and sha(file, "md5") == r.md5,
            "source hash " + r.file_id,
        )
    stats = audit_dna(c)
    stats["files_verified"] = len(cat)
    stats["TPM_cells_verified"] = audit_rna(c)
    annot = read(OUT / "expression_summary.tsv.gz").set_index("GeneID")
    v = read(OUT / "integrated_variants.tsv.gz")
    diff = v.loc[
        v.GeneID.map(annot.GeneType) != "protein_coding",
        ["VariantID", "GeneID", "GeneName", "HGVSc", "HGVSp", "TranscriptID", "Carriers"],
    ].copy()
    diff["GeneType"] = diff.GeneID.map(annot.GeneType)
    for label in ["I", "II"]:
        passed = read(
            OUT / ("passing_pairs_I.tsv.gz" if label == "I" else "passing_pairs_II.tsv")
        )
        diff["Passed" + label] = diff.VariantID.isin(passed.VariantID).astype(int)
    write(diff, OUT / "gene_type_exceptions.tsv")
    stats["multiple_transcript_genes"] = int(
        (v.groupby("GeneID").TranscriptID.nunique() > 1).sum()
    )
    stats["distinct_transcripts"] = v.TranscriptID.nunique()
    stats["mutated_ids_with_nonunique_symbol"] = int(
        annot.loc[v.GeneID.unique()].SymbolMultiplicity.gt(1).sum()
    )
    dump(stats, OUT / "source_audit.json")
    print(stats)


if __name__ == "__main__":
    main()
