"""Post hoc transcript and class II core checks for the frozen shortlists.

Keep one row per primary peptide pair and same-gene GTF protein_coding transcript.
A transcript must have a complete CDS covering the site, a CDS FASTA and a protein
FASTA for a sequence comparison. A missing test is distinct from a mismatch.
No RNA isoform usage is inferred. None of these checks alters the primary screen.
"""

import gzip
import re
from collections import Counter, defaultdict

import pandas as pd
from Bio.Seq import Seq
from Bio.SeqIO.FastaIO import SimpleFastaParser
from common import CACHE, MAN, OUT, read, require, sha, write

GTF = "gencode.v36.annotation.gtf.gz"
RNA = "gencode.v36.pc_transcripts.fa.gz"
PROTEINS = "gencode.v36.pc_translations.fa.gz"
AA = frozenset("ACDEFGHIKLMNPQRSTVWY")


def coding_models(genes):
    """Index versioned GTF transcript records and their closed, one-based CDS intervals."""
    models = defaultdict(dict)
    blocks = defaultdict(list)
    partial = set()
    with gzip.open(CACHE / GTF, "rt") as handle:
        for line in handle:
            if "\tCDS\t" not in line and "\ttranscript\t" not in line:
                continue
            gene = line.partition('gene_id "')[2].partition(".")[0]
            if gene not in genes or 'transcript_type "protein_coding"' not in line:
                continue
            chrom, _, kind, left, right, _, strand, phase, attributes = line.split("\t")
            tid = attributes.split('transcript_id "')[1].split('"')[0]
            if "cds_start_NF" in attributes or "cds_end_NF" in attributes:
                partial.add(tid)
            if kind == "transcript":
                require(tid not in models[gene], "duplicate GTF transcript")
                models[gene][tid] = (chrom, strand, int('tag "MANE_Select"' in attributes))
            else:
                blocks[tid].append((int(left), int(right), int(phase)))
    require(set(models) == genes, "missing gene in coding GTF")
    return models, blocks, partial


def coding_sequences(genes):
    cds = {}
    with gzip.open(CACHE / RNA, "rt") as handle:
        for head, sequence in SimpleFastaParser(handle):
            tid, gid, *_ = head.split("|")
            if gid.split(".")[0] not in genes:
                continue
            region = re.search(r"\|CDS:(\d+)-(\d+)\|", head)
            if region:
                require(tid not in cds, "duplicate transcript FASTA ID")
                cds[tid] = sequence[int(region[1]) - 1 : int(region[2])]
    return cds


def class_ii_cores(primary, extra):
    """Compare both sequences at the mutant core register, independent of WT register."""
    records = []
    for label, hits in [("primary", primary), ("additional", extra)]:
        for r in hits.itertuples():
            left = r.MTCoreStart - 1
            require(r.Length == 15 and 0 <= left <= 6, "unexpected core start")
            require(left < r.MutPos <= left + 9, "mutation outside core")
            records.append(
                dict(
                    Panel=label,
                    VariantID=r.VariantID,
                    GeneName=r.GeneName,
                    ReferenceProtein=r.ReferenceProtein,
                    HLA=r.HLA,
                    Start=r.Start,
                    MT=r.MT,
                    MTCoreStart=r.MTCoreStart,
                    CoreProteinStart=r.Start + left,
                    MutantCore=r.MT[left : left + 9],
                    WTAtMutantCore=r.WT[left : left + 9],
                )
            )
    return pd.DataFrame(records)


def scan_proteins(genes, cores):
    """Count matching FASTA entries, once per sequence record even with repeat hits."""
    needles = set(cores.MutantCore) | set(cores.WTAtMutantCore)
    counts = Counter()
    proteins = {}
    n = 0
    with gzip.open(CACHE / PROTEINS, "rt") as handle:
        for head, sequence in SimpleFastaParser(handle):
            n += 1
            for text in needles:
                if text in sequence:
                    counts[text] += 1
            pid, tid, gid, *_ = head.split("|")
            if gid.split(".")[0] in genes:
                require(tid not in proteins, "duplicate translation FASTA ID")
                proteins[tid] = (pid, sequence)
    cores["ReferenceEntries"] = n
    cores["MutantMatches"] = [counts[x] for x in cores.MutantCore]
    cores["WTMatches"] = [counts[x] for x in cores.WTAtMutantCore]
    require(cores.WTMatches.gt(0).all(), "missing wild-type control")
    return proteins


def context(protein, start, peptide):
    """Three flanking and three internal residues at each terminus, in sequence order."""
    padded = "---" + protein + "---"
    end = start + len(peptide)
    sequence = (
        padded[start : start + 3] + peptide[:3] + peptide[-3:] + padded[end + 3 : end + 6]
    )
    return "".join(letter if letter in AA or letter == "-" else "X" for letter in sequence)


def test_transcript(r, tid, model, intervals, partial, cds, proteins):
    """Map the genomic change into a transcript, preserving the peptide-relative position."""
    chrom, position, ref, alt = r.VariantID.split(":")
    pos = int(position)
    contig, strand, mane = model
    require(contig == chrom and strand in ("+", "-"), "unexpected locus or strand")
    pid, protein = proteins.get(tid, (None, None))
    overlap = any(a <= pos <= b for a, b, _ in intervals)
    row = dict(
        VariantID=r.VariantID,
        GeneID=r.GeneID,
        GeneName=r.GeneName,
        HLA=r.HLA,
        Start=r.Start,
        Length=r.Length,
        MutPos=r.MutPos,
        WT=r.WT,
        MT=r.MT,
        ReferenceTranscript=r.ReferenceTranscript,
        TestTranscript=tid,
        TestProtein=pid,
        IsSource=int(tid == r.ReferenceTranscript),
        MANESelect=mane,
        Strand=strand,
        OverlapsCDS=int(overlap),
        PartialCDS=int(tid in partial),
        Eligible=0,
    )
    for skip, reason in [
        (not overlap, "site_outside_CDS"),
        (tid in partial, "partial_CDS"),
        (tid not in cds, "missing_CDS_sequence"),
        (protein is None, "missing_protein"),
    ]:
        if skip:
            return {**row, "Status": reason}
    row["Eligible"] = 1
    dna = cds[tid]
    offset = 0
    indices = []
    for a, b, phase in sorted(intervals, reverse=strand == "-"):
        require(phase == (-offset) % 3, "inconsistent GTF frame " + tid)
        if a <= pos <= b:
            indices.append(offset + (b - pos if strand == "-" else pos - a))
        offset += b - a + 1
    require(len(indices) == 1, "ambiguous CDS position " + tid)
    # In these complete v36 records the transcript FASTA includes the terminal stop,
    # while the GTF CDS blocks omit it. Translation uses the nuclear genetic code.
    index = indices[0]
    if strand == "-":
        ref, alt = str(Seq(ref + alt).complement())
    row.update(
        CDSPosition=index + 1,
        ProteinPosition=index // 3 + 1,
        ReferenceBaseOK=int(index < len(dna) and dna[index] == ref),
        TranslationOK=int(
            len(dna) == offset + 3 and str(Seq(dna).translate()) == protein + "*"
        ),
    )
    if not row["ReferenceBaseOK"] or not row["TranslationOK"]:
        return {**row, "Concordant": 0, "Status": "CDS_reference_mismatch"}
    codon = dna[index - index % 3 : index - index % 3 + 3]
    changed = codon[: index % 3] + alt + codon[index % 3 + 1 :]
    ref_aa, alt_aa = protein[index // 3], str(Seq(changed).translate())
    j = r.MutPos - 1
    start = index // 3 - j
    row.update(
        RefCodon=codon,
        AltCodon=changed,
        RefAA=ref_aa,
        AltAA=alt_aa,
        SubstitutionOK=int((ref_aa, alt_aa) == (r.WT[j], r.MT[j])),
    )
    if start < 0 or start + r.Length > len(protein):
        return {**row, "Concordant": 0, "Status": "window_out_of_bounds"}
    wt = protein[start : start + r.Length]
    mt = wt[:j] + alt_aa + wt[j + 1 :]
    row.update(
        TestStart=start + 1,
        TestWT=wt,
        TestMT=mt,
        WTMatch=int(wt == r.WT),
        MTMatch=int(mt == r.MT),
    )
    tests = ["SubstitutionOK", "WTMatch", "MTMatch"]
    if r.Length == 15:
        for side, peptide in [("WT", wt), ("MT", mt)]:
            segment = context(protein, start, peptide)
            row["Test" + side + "Context"] = segment
            check = side + "ContextMatch"
            row[check] = int(segment == getattr(r, side + "Context"))
            tests.append(check)
    failed = [test for test in tests if not row[test]]
    row.update(
        Concordant=int(not failed), Status="failed_" + "_".join(failed) if failed else "match"
    )
    return row


def main():
    resources = read(MAN / "resources.tsv").set_index("name")
    for name in (GTF, RNA, PROTEINS):
        require(sha(CACHE / name) == resources.at[name, "sha256"], "GENCODE digest " + name)
    class_i = read(OUT / "recurrent_pairs_I.tsv")
    class_ii = read(OUT / "recurrent_pairs_II.tsv")
    extra = read(OUT / "additional_hits_II.tsv")
    primary = pd.concat([class_i, class_ii], ignore_index=True)
    keys = ["VariantID", "HLA", "Start"]
    require(
        not primary.duplicated(keys).any() and primary.SharedScreen.eq(1).all(), "primary hits"
    )
    require(extra.ExploratoryPass.eq(1).all(), "additional HLA hits")
    genes = set(primary.GeneID)
    cores = class_ii_cores(class_ii, extra)
    models, blocks, partial = coding_models(genes)
    cds = coding_sequences(genes)
    proteins = scan_proteins(genes, cores)
    records = [
        test_transcript(r, tid, model, blocks[tid], partial, cds, proteins)
        for r in primary.itertuples()
        for tid, model in sorted(models[r.GeneID].items())
    ]
    checks = pd.DataFrame(records).convert_dtypes()
    require(
        not checks.duplicated(keys + ["TestTranscript"]).any(), "duplicated transcript check"
    )
    source = checks[checks.IsSource == 1]
    require(
        len(source) == len(primary) and source.Status.eq("match").all(), "source reproduction"
    )
    require(source.TestStart.eq(source.Start).all(), "source peptide start")
    write(checks, OUT / "isoform_checks.tsv")
    write(cores, OUT / "core_checks.tsv")
    print("Transcript checks", checks.Status.value_counts().to_dict())
    print(
        "Distinct class II mutant cores",
        cores.MutantCore.nunique(),
        "with reference matches",
        cores.loc[cores.MutantMatches > 0, "MutantCore"].nunique(),
    )


if __name__ == "__main__":
    main()
