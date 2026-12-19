"""Verify the reported GRCh38 allele against v36 CDS coordinates, bases, codons and protein."""

import gzip
import re
from collections import defaultdict

import pandas as pd
from Bio.Seq import translate
from Bio.SeqIO.FastaIO import SimpleFastaParser
from Bio.SeqUtils import seq3
from common import CACHE, OUT, read, require, write

v = read(OUT / "variants.tsv.gz")
wanted = set(v.TranscriptID)
proteins, cds = {}, {}
with gzip.open(CACHE / "gencode.v36.pc_translations.fa.gz", "rt") as fh:
    for head, seq in SimpleFastaParser(fh):
        pid, tid, gid, *_ = head.split("|")
        k = tid.split(".")[0]
        if k in wanted and "_PAR_Y" not in tid:
            require(k not in proteins, "multiple proteins per transcript")
            proteins[k] = (pid, tid, gid, seq)
with gzip.open(CACHE / "gencode.v36.pc_transcripts.fa.gz", "rt") as fh:
    for head, seq in SimpleFastaParser(fh):
        tid = head.split("|")[0]
        m = re.search(r"\|CDS:(\d+)-(\d+)\|", head)
        if m and tid.split(".")[0] in wanted:
            cds[tid] = seq[int(m.group(1)) - 1 : int(m.group(2))]
segments = defaultdict(list)
with gzip.open(CACHE / "gencode.v36.annotation.gtf.gz", "rt") as fh:
    for line in fh:
        if "\tCDS\t" not in line:
            continue
        chrom, _, _, a, b, _, strand, phase, attrs = line.split("\t")
        tid = attrs.split('transcript_id "', 1)[1].split('"')[0]
        if tid.split(".")[0] in wanted:
            segments[tid].append(
                (
                    chrom,
                    int(a),
                    int(b),
                    strand,
                    int(phase),
                    "cds_start_NF" in attrs,
                    "cds_end_NF" in attrs,
                )
            )
# Nonzero offsets here align the unknown first residue (X) with a partial codon.
# Use only the reported nucleotides. The offset is for indexing, not CDS length.
padding = {}
for tid, parts in segments.items():
    parts.sort(key=lambda z: z[1], reverse=parts[0][3] == "-")
    first = parts[0]
    padding[tid] = (-first[4]) % 3 if first[5] else 0
print(len(wanted), len(proteins), len(cds), len(segments), flush=True)
aa = set("ACDEFGHIKLMNPQRSTVWY")


def validate(row):
    if row.TranscriptID not in proteins:
        return "no_translation"
    pid, tid, gid, prot = proteins[row.TranscriptID]
    if gid.split(".")[0] != row.GeneID or pid.split(".")[0] != row.ProteinID:
        return "identifier_mismatch"
    if tid not in cds or tid not in segments:
        return "no_coding_reference"
    dna = cds[tid]
    m = re.fullmatch(r"c\.(\d+)([ACGT])>([ACGT])", row.HGVSc)
    pp = re.fullmatch(r"p\.([A-Z])(\d+)([A-Z])", row.HGVSp_Short)
    if not (m and pp):
        return "notation"
    c = int(m[1]) - 1
    pos = int(pp[2])
    ref, alt = pp[1], pp[3]
    if ref == alt or {ref, alt} - aa or c // 3 != pos - 1:
        return "incompatible_residue"
    if row.HGVSp != f"p.{seq3(ref)}{pos}{seq3(alt)}" or row.Amino_acids != ref + "/" + alt:
        return "protein_notation"
    strand = "+" if int(row.TRANSCRIPT_STRAND) == 1 else "-"
    bases = row.Ref + row.Alt
    if strand == "-":
        bases = bases.translate(str.maketrans("ACGT", "TGCA"))
    if bases != m[2] + m[3]:
        return "strand_or_base"
    # Map 1-based CDS position back to a single genomic coordinate, including split codons.
    offset = padding[tid]
    if offset and prot[0] != "X":
        return "partial_start_conflict"
    remainder = c - offset
    if remainder < 0:
        return "unknown_first_codon"
    dna = "N" * offset + dna
    for ch, left, right, sign, *_ in segments[tid]:
        if ch != row.Chromosome or sign != strand:
            return "chromosome_or_strand"
        if remainder < right - left + 1:
            genomic = left + remainder if sign == "+" else right - remainder
            if genomic != row.Position:
                return "genomic_position"
            break
        remainder -= right - left + 1
    else:
        return "outside_coding_sequence"
    if c >= len(dna) or dna[c] != m[2]:
        return "reference_nucleotide"
    original = dna[3 * (pos - 1) : 3 * pos]
    derived = original[: c % 3] + m[3] + original[(c % 3) + 1 :]
    if len(original) != 3 or row.Codons.upper() != original + "/" + derived:
        return "codon_pair"
    if translate(original) != ref or translate(derived) != alt:
        return "translation"
    if pos > len(prot) or prot[pos - 1] != ref:
        return "protein_residue"
    if row.Protein_position != f"{pos}/{len(prot)}":
        return "protein_length"
    return "verified"


out = []
with (CACHE / "verified_proteins.tsv").open("w") as cache:
    used = set()
    for r in v.itertuples():
        status = validate(r)
        pid, tid, gid, prot = proteins.get(r.TranscriptID, (None, None, None, ""))
        if status == "verified" and tid not in used:
            print(tid, prot, sep="\t", file=cache)
            used.add(tid)
        out.append(
            [
                r.VariantID,
                r.GeneName,
                r.GeneID,
                r.HGVSp,
                r.TranscriptID,
                r.ProteinID,
                r.Carriers,
                tid,
                pid,
                len(prot) or None,
                status,
            ]
        )
info = pd.DataFrame(
    out,
    columns=[
        "VariantID",
        "GeneName",
        "GeneID",
        "HGVSp",
        "TranscriptID",
        "ProteinID",
        "Carriers",
        "ReferenceTranscript",
        "ReferenceProtein",
        "ReferenceLength",
        "Status",
    ],
)
info["ReferenceLength"] = info.ReferenceLength.astype("Int64")
info["CDSOffset"] = info.ReferenceTranscript.map(padding)
info["PartialCDS"] = info.ReferenceTranscript.map(
    {t: int(any(a[5] or a[6] for a in items)) for t, items in segments.items()}
)
write(info, OUT / "reference_checks.tsv.gz")
write(info[info.Status != "verified"], OUT / "unresolved_annotations.tsv")
print(info.groupby("Status").Carriers.agg(["size", "sum", "max"]))
