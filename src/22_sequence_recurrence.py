"""Secondary check of identical passing pairs from distinct genomic alleles.

Keep the original per-variant rules intact and require individual gene expression
before counting distinct tumours. No HLA or mutant expression is inferred.
"""

import argparse
import gzip
import re
from collections import defaultdict

import pandas as pd
from Bio.Seq import reverse_complement
from Bio.SeqIO.FastaIO import SimpleFastaParser
from common import CACHE, MAN, OUT, read, require, sha, write

KEY = ["Class", "WT", "MT", "HLA"]


def combine():
    events = read(OUT / "matched_events.tsv.gz")
    expressed = events[events.AtLeast1TPM.eq(1)].copy()
    require(
        expressed.MatchedTPM.ge(1).all()
        and not expressed.duplicated(["VariantID", "Sample"]).any(),
        "carrier lookup",
    )
    specimens = read(OUT / "sample_preparation.tsv").rename(columns={"sample": "Sample"})
    selected = []
    for label, path in (("I", "passing_pairs_I.tsv.gz"), ("II", "passing_pairs_II.tsv")):
        pairs = read(OUT / path)
        require(pairs.Pass.eq(1).all(), "unfiltered comparisons")
        a = pairs.merge(expressed, on=["VariantID", "GeneID"])
        require(len(a) == pairs.CarriersGE1.sum(), "lost or repeated carrier")
        a["Class"] = label
        selected.append(a)
    obs = pd.concat(selected, ignore_index=True).merge(
        specimens, on="Sample", validate="many_to_one"
    )
    obs["AltFraction"] = obs.t_alt_count / obs.t_depth
    for name in ("D", "W"):
        obs[name] = obs.Sample.where(obs.DNAAnalyte.eq(name))
    counts = obs.groupby(KEY, as_index=False).agg(
        SourceVariants=("VariantID", "nunique"),
        SourceGenes=("GeneID", "nunique"),
        ExpressingTumours=("Sample", "nunique"),
        PrimaryPair=("SharedScreen", "max"),
        SourceSymbols=("GeneName", lambda s: ",".join(sorted(set(s)))),
        SourceIDs=("VariantID", lambda s: ",".join(sorted(set(s)))),
        D_GE1=("D", "nunique"),
        W_GE1=("W", "nunique"),
    )
    require(
        counts.D_GE1.add(counts.W_GE1).eq(counts.ExpressingTumours).all(), "analyte partition"
    )
    counts["SharedSequence"] = counts.ExpressingTumours.ge(2).astype(int)
    require(counts.PrimaryPair.le(counts.SharedSequence).all(), "missing primary pair")
    # Test whether dropping WT from the grouping introduces new mutant/HLA hits.
    by_mutant = obs.groupby(["Class", "MT", "HLA"]).Sample.nunique()
    same = set(
        counts.loc[counts.SharedSequence == 1, ["Class", "MT", "HLA"]].itertuples(
            index=False, name=None
        )
    )
    require(
        set(by_mutant[by_mutant >= 2].index) == same,
        "WT relaxation changed set; revisit interpretation",
    )
    focus = counts[(counts.SourceVariants > 1) | (counts.SharedSequence == 1)].sort_values(
        ["Class", "PrimaryPair", "ExpressingTumours", "MT", "HLA"],
        ascending=[True, False, False, True, True],
    )
    write(focus, OUT / "sequence_groups.tsv")
    cross = obs.merge(focus[focus.SourceVariants > 1], on=KEY, validate="many_to_one")
    cols = "Class WT MT HLA SourceVariants ExpressingTumours SharedSequence VariantID GeneID GeneName HGVSc HGVSp ReferenceTranscript Start MutPos Sample MatchedTPM t_depth t_alt_count AltFraction callers DNAAnalyte SamePortion ModalRNA TopBurden RetainedCalls MTRank WTRank MTnM Fold MTPrimeRank SharedScreen".split()
    cross = cross.sort_values(KEY + ["VariantID", "Sample"])
    write(cross[cols], OUT / "cross_locus.tsv", float_format="%.10g")
    print(focus.groupby(["Class", "PrimaryPair", "SharedSequence"]).size().to_string())
    print("Multi-locus rows", len(cross))
    return obs.merge(focus, on=KEY, validate="many_to_one").drop_duplicates(
        KEY + ["VariantID", "Start"]
    )


def reference(pairs):
    """Count distinct versioned gene IDs containing each exact reference string."""
    resources = read(MAN / "resources.tsv").set_index("name")
    protein = "gencode.v36.pc_translations.fa.gz"
    rna = "gencode.v36.pc_transcripts.fa.gz"
    for name in (rna, protein):
        require(sha(CACHE / name) == resources.at[name, "sha256"], "wrong reference")
    offsets = read(OUT / "reference_checks.tsv.gz").set_index("VariantID").CDSOffset
    tids = set(pairs.ReferenceTranscript)
    ref = {}
    with gzip.open(CACHE / rna, "rt") as h:
        for header, seq in SimpleFastaParser(h):
            tid = header.split("|")[0]
            if tid in tids:
                block = re.search(r"\|CDS:(\d+)-(\d+)\|", header)
                require(block and tid not in ref, "ambiguous CDS")
                ref[tid] = (int(block[1]) - 1, seq)
    windows = {}
    for row in pairs.itertuples():
        begin, seq = ref[row.ReferenceTranscript]
        c = re.fullmatch(r"c\.(\d+)([ACGT])>([ACGT])", row.HGVSc)
        i = begin + int(c[1]) - 1 - int(offsets.at[row.VariantID])
        require(
            i >= 37 and i + 37 < len(seq) and seq[i] == c[2], "incomplete transcript window"
        )
        windows[row.VariantID] = seq[i - 37 : i + 38]

    def find(name, tokens, index):
        hits = defaultdict(set)
        with gzip.open(CACHE / name, "rt") as h:
            for header, seq in SimpleFastaParser(h):
                for token in tokens:
                    if token in seq:
                        hits[token].add(header.split("|")[index])
        return hits

    amino = find(protein, set(pairs.WT) | set(pairs.MT), 2)
    # Look up either strand in one pass. A full match also contains the 31-base centre.
    probes = defaultdict(set)
    for vid, window in windows.items():
        for token in (window, reverse_complement(window)):
            probes[token[22:53]].add((vid, token[12:63], token))
    dna = defaultdict(set)
    with gzip.open(CACHE / rna, "rt") as fh:
        for header, seq in SimpleFastaParser(fh):
            for centre, variants in probes.items():
                if centre in seq:
                    gene = header.split("|")[1]
                    for vid, mid, full in variants:
                        dna[vid, 31].add(gene)
                        if mid in seq:
                            dna[vid, 51].add(gene)
                            if full in seq:
                                dna[vid, 75].add(gene)
    cols = KEY + [
        "VariantID",
        "GeneID",
        "GeneName",
        "ReferenceTranscript",
        "Start",
        "PrimaryPair",
        "SharedSequence",
    ]
    result = pairs[cols].sort_values(KEY + ["VariantID", "Start"]).copy()
    for row in result.itertuples():
        for hits in (amino[row.WT], dna[row.VariantID, 75]):
            require(any(k.startswith(row.GeneID + ".") for k in hits), "expected source absent")
        require(not amino[row.MT], "unexpected mutant reference hit")
    result["WTGeneCount"] = [len(amino[s]) for s in result.WT]
    result["MTGeneCount"] = [len(amino[s]) for s in result.MT]
    for size in (31, 51, 75):
        result[f"LocalGenes{size}"] = [len(dna[v, size]) for v in result.VariantID]
    for v in result.VariantID:
        require(dna[v, 75] <= dna[v, 51] <= dna[v, 31], "invalid length nesting")
    result["LocalIDs51"] = [",".join(sorted(dna[v, 51])) for v in result.VariantID]
    write(result, OUT / "sequence_reference.tsv")
    print("Checked reference gene counts for", len(result), "source pairs")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", action="store_true")
    args = parser.parse_args()
    source = combine()
    if args.reference:
        reference(source)
