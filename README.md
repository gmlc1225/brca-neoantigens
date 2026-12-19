# Recurrent Breast Tumour Mutations and Candidate Neoantigens

**Grace Li** · Research intern under the supervision of Yi Shi  
Computational research · TCGA-BRCA · 12 December 2026

[Findings](FINDINGS.md) · [Methods](METHODS.md) · [Data dictionary](DATA_DICTIONARY.md) · [Reproduce](REPRODUCE.md) · [Download the release](https://github.com/gmlc1225/brca-neoantigens/releases/tag/v1.0.0)

Which recurrent missense substitutions in primary breast tumours encode candidate peptides with more favourable presentation predictions than their wild types? How much RNA from the source gene was detected in the tumours carrying each substitution?

**PIK3CA N345K is the strongest lead for follow-up on recurrence grounds.** All 17 carriers had PIK3CA expression of at least 1 TPM. For the 9-mer `KILCATYVK` on `HLA-A*03:01`, the mutant presentation rank was 0.192% and the wild-type rank was 6.087%. A lower rank is more favourable. This is a prediction under a fixed HLA scenario. The data do not establish the carriers' HLA types, transcription of the mutant allele, surface presentation or T-cell recognition.

![Paired mutant and wild-type presentation ranks for the recurrent leads and two published examples missed by the screen.](figures/paired_ranks.png)

**Figure 3** · [Editable SVG](figures/paired_ranks.svg) · [Candidate pairs](results/candidate_evidence.tsv) · [Literature comparisons](results/literature_checks.tsv)

## What the Screen Retained

The Python workflow matched tumour DNA and bulk RNA by case and specimen vial for **965 evaluable primary breast tumours**. Of 54,814 retained missense calls, 54,180 were distinct genomic substitutions and 263 recurred. The screen made **4,800,041 matched comparisons** of mutant and wild-type peptides. Each comparison holds the source substitution, peptide start and HLA constant between the two sequences.

| Primary analysis | Class I | Class II |
|---|---:|---:|
| Peptide length | 9 residues | 15 residues |
| HLA specificities | 5 | 3 |
| All paired comparisons | 2,410,910 | 2,389,131 |
| Comparisons for recurrent variants | 11,715 | 11,625 |
| Qualifying recurrent pairs | [14](results/recurrent_pairs_I.tsv) | [3](results/recurrent_pairs_II.tsv) |
| Distinct recurrent variants retained | [13](results/recurrent_leads_I.tsv) | [2](results/recurrent_leads_II.tsv) |

The 15 variants span 11 genes and occur in 51 distinct tumours. Requiring weak predicted wild-type presentation strongly affected the shortlist. Omitting that one condition expands the lists to 26 and 19 variants. It also recovers the experimentally studied [PIK3CA H1047L epitope](https://doi.org/10.1038/s41591-022-01786-3) in the class I screen. [Read the interpretation and limitations](FINDINGS.md), including the separate check for identical peptides encoded at different loci.

## Inspect a Result

1. **Explore the recurrent variants.** Download [explorer.html](explorer.html) with GitHub's download button and open the file locally in a browser. The offline explorer contains all 23,340 recurrent comparisons, including failures. Filter by gene, allele or decision, inspect matched evidence and export a selection.
2. **Trace a candidate.** For PIK3CA N345K, search for `chr3:179203765:T:A` in [candidate evidence](results/candidate_evidence.tsv) and [carrier evidence](results/carrier_evidence.tsv). Two different peptide windows pass. The 17 carriers repeat across those windows. Deduplicate by `Sample` and `VariantID` when counting events.
3. **Inspect exclusions.** Compare the best presentation pair for each recurrent variant in [class I](results/recurrent_best_I.tsv) and [class II](results/recurrent_best_II.tsv) with the best pair that actually passed. The [analysis plan](analysis_plan.md) records the primary rules. [Methods](METHODS.md) explains the secondary analyses.

## Choose a Download

The [versioned release](https://github.com/gmlc1225/brca-neoantigens/releases/tag/v1.0.0) contains two independently usable formats.

| Download | Contents |
|---|---|
| `brca-neoantigens-v1.0.0.zip` | Complete research folder. Includes the repository, the 60,660 × 965 gene TPM matrix, and all 46 batches of paired predictions. Start here for a full audit. |
| `brca-peptides-long-v1.0.0.zip` | [Long-format tables](LONG_TABLES.md) for all 9,600,082 individual peptide rows, separated by HLA class. WT and mutant are consecutive rows. These are the same predictions reshaped for analysis. |
| Main branch or GitHub source archive | Code, provenance, figures, explorer, [mutation matrix](results/mutation_by_sample.tsv.gz), [integrated matrix](results/integrated_mutation_expression.tsv.gz), summaries and all recurrent comparisons. The full TPM matrix and 46 batches are available in the complete archive. |

All data tables use tab separators. Files ending in `.gz` are gzip compressed. See [release_manifest.tsv](release_manifest.tsv) for file sizes, table dimensions and exact SHA-256 hashes. From the research folder, check the local files with Python 3.11 or newer.

```bash
python3 verify.py
# For the complete archive
python3 verify.py --complete
```

For an offline rebuild of the figures, evidence tables and explorer after package installation, use [the quick run](REPRODUCE.md). The full workflow uses Python 3.12, MixMHCpred 3.0, PRIME 2.1, MHCflurry 2.3.0 and MixMHC2pred 2.0.2. Dependencies, model provenance, software acknowledgements and rerun instructions are in [REPRODUCE.md](REPRODUCE.md).

## Source and Scope

The analysis used open [NCI GDC TCGA-BRCA](https://portal.gdc.cancer.gov/projects/TCGA-BRCA) masked somatic WXS and STAR RNA-seq data retrieved on 12 December 2026 UTC, with GRCh38 and [GENCODE v36](https://www.gencodegenes.org/human/release_36.html). The [source catalogue](provenance/catalogue.tsv.gz) and [paired UUIDs](provenance/pairs.tsv) specify the snapshot. The results are based on data generated by the [TCGA Research Network](https://www.cancer.gov/tcga), with thanks to the participants and investigators who made this work possible.

This study analysed public tumour-tissue data. It involved no specimen collection or handling, plasma measurements, wet-lab validation or clinical outcome analysis. The supervisory affiliation does not imply review or endorsement of the findings.

This repository consolidates the research in a new [versioned release](REPRODUCE.md#version-record). Technical assistance covered developing and running the analysis software, checking the results and preparing the research documentation.
