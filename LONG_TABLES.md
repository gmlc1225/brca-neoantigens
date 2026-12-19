# Peptide-Level Data for the TCGA-BRCA Screen

**Grace Li** · Research intern under the supervision of Yi Shi  
12 December 2026 · GRCh38 · GENCODE v36 · [Research repository](https://github.com/gmlc1225/brca-neoantigens/tree/v1.0.0) · [Methods](https://github.com/gmlc1225/brca-neoantigens/blob/v1.0.0/METHODS.md)

The long-format archive contains **all scored comparisons in the primary panel**, including non-recurrent and failed pairs. These tables reshape the full paired predictions. They do not add biological observations. They omit the separate two-allele post hoc class II analysis. The two smaller files named `results/peptides_I.tsv.gz` and `results/peptides_II.tsv.gz` in the repository have the same schema restricted to variants with at least two DNA carriers.

| File | Length | Paired comparisons | Data rows |
|---|---:|---:|---:|
| `neoantigens_I.tsv.gz` | 9 | 2,410,910 | 4,821,820 |
| `neoantigens_II.tsv.gz` | 15 | 2,389,131 | 4,778,262 |

Each gzip stream contains one UTF-8 tab-separated header and 46 fields per row. `long_checksums.tsv` lists each compressed filename, number of data rows, bytes and SHA-256. Use a streaming reader or query engine. Each table exceeds the [Excel worksheet row limit](https://support.microsoft.com/en-us/office/excel-specifications-and-limits-1672b34d-7043-467e-8e27-269d656771c3).

## How to Read a Pair

Within a class, group by `VariantID`, `Start` and `HLA`. Each key has a WT row followed by an MT row. Do not join on peptide sequence alone. If stacking both classes, retain `Length` in the key. Fields with no applicable prediction contain `NA`. Scores are model-specific. Each rank is a percentile in percentage units, with smaller values more favourable.

| Fields | Meaning |
|---|---|
| `VariantID`, `Build`, `Chromosome`, `Position`, `Ref`, `Alt` | GRCh38 genomic key and components, using one-based forward-strand coordinates. |
| `GeneName`, `GeneID`, `ReferenceTranscript`, `ReferenceProtein`, `HGVSc`, `HGVSp` | Gene symbol, stable Ensembl gene ID, versioned v36 transcript and translation, coding substitutions and predicted protein consequences as recorded in the MAF. |
| `Carriers`, `Fraction` | Distinct tumours with this retained allele and proportion of 965 tumours. The analysis did not use patient-specific HLA genotypes. |
| `GeneLevelTPM`, `CarrierMedianTPM`, `CarriersGE1` | Bulk gene medians across the cohort and the variant's carriers, then carriers with at least 1 TPM. Gene abundance does not prove transcription of the altered allele. |
| `Start`, `Length`, `MutPos` | One-based start in the reference protein, peptide length and one-based altered position within the peptide. |
| `HLA`, `PeptideType`, `Peptide` | Modelled HLA, WT or MT row, and corresponding amino acid string. |
| `Rank`, `Score`, `Tier` | Ligand rank, raw presentation score (higher is favourable) and presentation tier. High is ≤0.5% for I or ≤1% for II. Low is >2% for I or >5% for II. Everything in between is intermediate. Class II scores and ranks are averaged separately and can order a pair differently. The screen uses percentile ranks. |
| `PresentationTool`, `PresentationVersion`, `PresentationMode` | MixMHCpred 3.0 in peptide mode for I or MixMHC2pred 2.0.2 with full context for II. |
| `Context`, `CoreStart`, `SubSpec` | Class II only. Twelve-character sequence context, one-based start of the nine-residue core within the peptide, and predictor subspecificity label. Core registers may differ between rows. |
| `AffinityTool`, `AffinityVersion`, `AffinityMode`, `Affinity_nM` | MHCflurry 2.3.0 pan-class I model and predicted IC50 in nM. Lower favours binding. |
| `ImmuneTool`, `ImmuneVersion`, `ImmuneMode`, `ImmuneScore`, `ImmuneRank` | PRIME 2.1 using MixMHCpred 3.0, class I only. Higher raw scores and lower ranks favour predicted immunogenicity. |
| `MTReferenceMatch`, `RankGain`, `Fold` | Pair-level fields. Exact full MT string in the protein reference (1 if present), WT minus MT presentation rank in percentage points, and WT divided by MT predicted IC50 for class I. |
| `PairPass`, `SharedScreen` | Pair meets all class-specific criteria and carrier median ≥1 TPM. The second indicator additionally requires two or more distinct carriers ≥1 TPM. Both decisions are repeated on the two rows. |

For `PairPass` the mutant must be high tier and WT low tier, with no exact MT reference match. Class I also requires MT PRIME rank ≤0.5%, MT IC50 ≤500 nM and fold ≥2. Class II requires the substitution within the mutant core. These are prioritization rules. They cannot establish HLA carriage, presentation in a tumour or T-cell recognition.

## Count Selected Pairs without Double Counting

Run in the extracted long-format folder using Python 3.11 or newer. The two sets of expected counts are 14 pairs at 13 class I variants and three pairs at two class II variants.

```python
import csv
import gzip
import hashlib
from pathlib import Path

with Path("long_checksums.tsv").open(newline="") as manifest:
    for entry in csv.DictReader(manifest, delimiter="\t"):
        path = Path(entry["File"])
        with path.open("rb") as raw:
            assert hashlib.file_digest(raw, "sha256").hexdigest() == entry["SHA256"]
        with gzip.open(path, "rt", newline="") as data:
            hits = [r for r in csv.DictReader(data, delimiter="\t")
                    if r["PeptideType"] == "MT" and r["SharedScreen"] == "1"]
        print(path, len(hits), len({r["VariantID"] for r in hits}))
```

The data are derived from the [TCGA Research Network](https://www.cancer.gov/tcga) through [NCI GDC](https://portal.gdc.cancer.gov/projects/TCGA-BRCA). For exact software sources, acknowledgements, study limitations and rerun commands, see the [complete record](https://github.com/gmlc1225/brca-neoantigens/blob/v1.0.0/REPRODUCE.md).
