# Methods and Decisions

**Question.** Which recurrent missense substitutions in primary breast tumours encode candidate peptides with more favourable presentation predictions than their wild types? How much RNA from the source gene was detected in the tumours carrying each substitution?

This exploratory analysis uses public tumour data. The [analysis plan](analysis_plan.md) records the primary screening rules. The literature comparisons, preparation and isoform checks, model-data overlap assessment, extra class II alleles and sensitivity analyses are secondary. No procedure estimates a patient-level probability of response.

## 1. Rationale and Scope

The gene-level mutation features used in [Hou et al., deepGene-BC, sections 2.1 and 4](https://doi.org/10.3390/cancers18040570) motivated a different representation for this question. Subtype prediction can aggregate mutations by gene. A peptide analysis needs to preserve the exact allele, transcript and local sequence. An association with subtype does not establish peptide presentation. The distinction between tissue and circulating DNA also matters. This analysis has no plasma samples or subtype labels and makes no claim about cell-free DNA detection.

[Shi et al., DeepAntigen](https://doi.org/10.1093/bioinformatics/btaa596) and [Tran, Robbins and Rosenberg](https://doi.org/10.1038/ni.3682) motivate separating candidate generation, predicted binding, peptide display and immune recognition. Gene expression and computational predictions guided candidate selection. No 3D genome, T-cell receptor repertoire, intervention or vaccine efficacy data enter the analysis.

## 2. Data and Population

The source is [NCI GDC project TCGA-BRCA](https://portal.gdc.cancer.gov/projects/TCGA-BRCA), breast invasive carcinoma. The open files were retrieved on **12 December 2026 UTC** from GDC release 46.0 (release date 10 August 2026, API 8.5.0). [Exact queries and status](provenance/gdc.json) · [All matching file UUIDs and MD5 values](provenance/catalogue.tsv.gz) · [Selected file pairs](provenance/pairs.tsv).

| Assay | GDC metadata | Files in discovery | Analysed columns |
|---|---|---|---|
| DNA | Illumina WXS, Masked Somatic Mutation, Aliquot Ensemble Somatic Variant Merging and Masking | 992, comprising 986 primary tumour files and 6 metastatic | 965 primary |
| RNA | Illumina RNA-Seq, Gene Expression Quantification, STAR - Counts | 1,231, comprising 1,111 primary, 113 solid tissue normal and 7 metastatic | 965 primary, 0 normal |

GDC reports the platform family. The analysis does not assume a single instrument model. The GDC project ID and file UUIDs identify the DNA and RNA inputs. No GEO accession was used. Normal material associated with tumour–normal somatic calling is distinct from a normal expression comparator. No normal sample was added to the tumour matrices.

1. Require a file with one identifiable primary tumour, GDC tissue type Tumor and sample type code 01. Match on the case and all 16 characters of the TCGA sample/vial barcode.
2. Resolve duplicate files within each assay and vial by lexicographic tumour aliquot barcode, then file UUID. Retain the first exact vial match per case in barcode order. This deterministic rule does not select on mutation burden, library size or model scores.
3. Check the 1,932 selected files against published byte sizes and MD5s. Their total size is 4,129,927,679 bytes. The 966 selected pairs yield 965 evaluable tumours. A header-only masked MAF (`TCGA-AC-A2FK-01A`) cannot establish an evaluable negative. Excluding that pair is a conservative denominator choice. A nonempty MAF with two records and no retained substitutions (`TCGA-AO-A1KO-01A`) remains in all matrices.
4. Verify the case, sample, tumour aliquot and build on every MAF row. RNA files are linked by their GDC UUID and aliquot metadata. All 966 selected pairs matched through vial, and 964 also matched through portion (the first 19 barcode characters). Among the 965 evaluable pairs, 963 matched through portion. The exceptions are `TCGA-A7-A0CG-01A` (DNA portion 11, RNA 12) and `TCGA-E9-A1NC-01A` (12 and 21). Neither carries a primary lead. A vial match cannot guarantee identical cell composition.
5. Use the [NCI barcode definitions](https://docs.gdc.cancer.gov/Encyclopedia/pages/TCGA_Barcode/) and [analyte code table](https://gdc.cancer.gov/resources-tcga-users/tcga-code-tables/portion-analyte-codes) to identify 754 DNA analytes coded D and 211 whole-genome-amplified DNA analytes coded W. RNA analytes are coded R. Among analysed RNA files the three workflow version hashes occur 958, 5 and 2 times. The same v36 gene order and labels were verified in every analysed file. No batch correction was applied.

## 3. Variants and Expression

Use the representative transcript annotation from the [GDC MAF](https://docs.gdc.cancer.gov/Data/File_Formats/MAF_Format/) on **GRCh38**. The [GDC masking workflow](https://docs.gdc.cancer.gov/Encyclopedia/pages/Aliquot_Ensemble_Somatic_Variant_Merging_and_Masking/) supplies somatic calls. No new variant calling was done. The analysis was restricted to missense single-nucleotide variants (SNVs), excluding indels, multinucleotide substitutions and synonymous variants. The analysis did not assess gene fusions or model splice effects. Of the distinct retained SNVs, 1,513 also carry the `splice_region_variant` annotation. Only their missense consequences were evaluated. Five of these variants recurred, including the secondary PIK3CA G118D candidate. None entered the primary shortlist.

| Sequential requirement | Remaining | Unit |
|---|---:|---|
| All input rows | 88,233 | records |
| Somatic | 88,233 | records |
| `Missense_Mutation` | 55,149 | records |
| SNP with equal start and end | 55,147 | records |
| MAF transcript biotype `protein_coding` | 54,829 | records |
| Unflagged and at least two distinct callers | 54,815 | records |
| Missense consequence and required annotation fields | 54,814 | records |
| Unique sample and allele | 54,814 | events |
| Unique genomic allele | 54,180 | variants |

An unflagged call has a blank, dot or PASS in `GDC_FILTER`. `GDC_FILTER` was blank in all 54,814 retained records. Caller sets were drawn from MuSE, MuTect2 and VarScan2. Multiple callers can share reads and biases. Fourteen omitted records had the `gdc_pon` flag, including six SF3B1 K700E calls. The `GDC_FILTER` rule excluded these records. A flag alone does not establish that a call is false. One TSBP1 record (`c.451-2C>A`) had a coding-sequence consequence without a missense protein annotation. See the [late exclusions](results/late_exclusions.tsv). The per-stage [counts](results/filter_counts.tsv) also account for earlier exclusions.

Use `chromosome:position:reference:alternate` on the genomic forward strand as the allele key, with one-based positions. Require consistent representative annotations across carriers. Separate alleles in the same gene or at the same position remain separate rows. A binary 1 indicates an observed retained event. A 0 is absence from the filtered table, which can also reflect missed calls or unavailable coverage. It is not a certified wild-type genotype. Gene prevalence is the proportion of the 965 analysed tumours with at least one retained event in that gene. Each tumour contributes at most once per gene. A genomic allele's frequency is its carrier count divided by 965. The 54,180 alleles span 54,046 positions. The 263 recurrent alleles span 258 positions, with five positions having two recurrent alternate bases. For example, PIK3CA H1047R and H1047L are separate entries at chr3:179234297.

Use the [GDC STAR workflow](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/Expression_mRNA_Pipeline/) field `tpm_unstranded` as supplied. Remove the four STAR summary rows. Retain reported zero TPM values, check for finite nonnegative values and reconcile each column with one million TPM within rounding precision. Never log-transform the values used for decisions. The histogram uses log₁₀(1 + TPM) for display.

Match on stable Ensembl gene ID. Strip the numeric version suffix from the RNA ID and preserve any `_PAR_Y` suffix. Carry the original version, type and symbol through the join. The 60,660 rows have 59,427 distinct symbols. A total of 1,343 rows belong to 110 repeated symbol groups, including 22 mutated IDs. No symbol-based averaging or imputation was needed. All 14,579 mutated IDs joined, with no symbol discrepancies. For 24 singleton variants in six genes, GENCODE v36 assigns the gene type `polymorphic_pseudogene` and the selected transcript type `protein_coding`. These [annotation fields](https://www.gencodegenes.org/pages/data_format.html) describe different levels. All 24 passed the codon checks. None had a passing peptide comparison. [Affected sites](results/gene_type_exceptions.tsv)

**GeneLevelTPM** is the median across the 965 tumours including zeros and non-carriers. **CarrierMedianTPM** is the median of the gene in the exact carriers of one genomic allele. **MatchedTPM** is the individual carrier measurement. The expression matrix has 58,536,900 cells, of which 27,248,048 are zero and none missing (0%). The column totals range from 999,999.9761 to 1,000,000.0213. The alternate-read fraction is `t_alt_count / t_depth`. In 13 of 51 shortlisted events, depth differed from the sum of reference and alternate counts. Substituting that sum would not move an event across the 5% threshold. Neither ratio adjusts for purity or copy number. Matched-normal alternate counts were blank in every shortlisted event. All 54,814 MAF `RNA_Support` values were Unknown.

## 4. Transcript and Peptide Reconstruction

Use the GDC-selected transcript per allele to keep its reported coding and protein consequences paired. This choice permits direct comparison with the source annotation. It is not an assertion that every transcript is MANE Select, canonical or predominant in the tumour. There are 14,615 distinct transcript IDs. Thirty-four genes use multiple representative transcripts across sites.

The workflow resolved each transcript to its exact [GENCODE human release 36](https://www.gencodegenes.org/human/release_36.html) protein-coding transcript, translation and GTF coding intervals. [Reference file hashes](provenance/resources.tsv) pin the versions. A separate check mapped the reported coding base back to its one-based genomic coordinate in transcript order, complementing the alleles on the negative strand. Checks included gene, protein, coding base, reference and mutated codons, translations, both protein descriptions supplied in the MAF, protein length and the original amino acid. This verifies annotation consistency against v36. It cannot verify the underlying sequencing reads.

Of 95 variants on transcripts with incomplete coding sequence (CDS) annotations, 25 required a nonzero frame offset. For transcripts marked `cds_start_NF`, the workflow computed the indexing offset as `(-phase) mod 3` from the first CDS segment in transcript order. The [GTF phase](https://www.gencodegenes.org/pages/data_format.html) locates the first complete codon. It cannot establish the total length of any missing upstream sequence. For nonzero offsets, the workflow required an initial unknown residue in the translation. The offset served only for indexing. All three bases of the altered codon had to be observed. All 54,180 distinct substitutions reconciled. All 95 variants on incomplete transcripts occurred only once, so requiring a complete CDS left all 263 recurrent variants eligible for that check.

For protein length `L`, position `m` and length `k`, use every integer start `s` from `max(1, m − k + 1)` through `min(m, L − k + 1)` inclusive. The peptide mutation position is `m − s + 1`. Replace the reference residue at the variant position with the alternate residue. The two strings must differ at precisely that position. Do not infer compound haplotypes. Among the 51 primary carriers no other retained missense call on the same representative transcript lay inside a shortlisted window. Germline or uncalled variation, other consequence types and variants in flanks remain possible.

| Window | In bounds | Excluded | Scored pairs before HLA expansion | Distinct mutant strings | Exact v36 mutant strings found |
|---|---:|---:|---:|---:|---:|
| 9-mer | 482,197 | 15 | 482,182 | 481,145 | 3,489 |
| 15-mer | 796,405 | 28 | 796,377 | 795,520 | 1,355 |

All 43 excluded pairs contained selenocysteine (U) in the reference sequence. For SELENOP R346G none of the 9- or 15-mers was scorable. The variant remains in the matrices. All 263 recurrent variants and 54,179 total variants have scores at each length. A self-match flag means an exact full mutant string anywhere in the v36 protein-coding translation FASTA. Retain these comparisons in the tables but exclude them from the shortlist. An unmatched sequence can still have near matches or cross-reactive epitopes.

## 5. Predictors, Directions and Prioritization

Run all predictors locally. The class I panel comprises `HLA-A*01:01`, `A*02:01`, `A*03:01`, `A*24:02` and `B*07:02`. The class II panel comprises `HLA-DRB1*01:01`, `DRB1*04:01` and `DRB1*15:01`. These are fixed scenarios enabling direct within-HLA comparisons. There is no ancestry weighting, subject HLA typing, class I C-locus panel or population-coverage calculation.

| Software | Input and mode | Interpretation |
|---|---|---|
| [MixMHCpred 3.0](https://doi.org/10.1186/s13073-025-01450-8) | 9-mer, peptide scoring, per allele | Higher raw score and lower ligand rank favour presentation. Negative raw scores are possible. |
| [PRIME 2.1](https://github.com/GfellerLab/PRIME/tree/7b18d4e11042141e7102f7c69be2b0e03d138dab) · [method](https://doi.org/10.1016/j.cels.2022.12.002) | 9-mer with the MixMHCpred 3.0 rank as a binding input | Higher raw score and lower rank favour predicted immunogenicity. The prediction shares information with the presentation model. |
| [MHCflurry 2.3.0](https://github.com/openvax/mhcflurry/releases/tag/2.3.0) | Pan-allele class I affinity ensemble with automatic device selection | Lower predicted IC50 in nM favours binding. Only the affinity model was used. |
| [MixMHC2pred 2.0.2](https://github.com/GfellerLab/MixMHC2pred/releases/tag/v2.0.2.2) · [method](https://doi.org/10.1016/j.immuni.2023.03.009) | 15-mer in full-context mode with extended output | Higher neural-network score and lower presentation rank are favourable. Core start is one-based. No separate nM or immunogenicity model was used for class II. |

Class I scores use each unique peptide within a batch and map back to every occurrence. Class II scores use each distinct sequence–context pair. The 12 context characters are the three residues immediately upstream, the first and last three residues inside the peptide and three immediately downstream, in that order. Use `-` at a protein boundary, `X` for a nonstandard external residue, and recalculate the internal context for the mutant. Allow a change of binding register. Require the mutation in the predicted mutant nine-residue core from `CoreStart` through `CoreStart + 8`. The [upstream definition](https://github.com/GfellerLab/MixMHC2pred/tree/v2.0.2.2) distinguishes presentation from the auxiliary PWM scores.

MixMHC2pred averages raw scores and percentile ranks separately across model runs. They can order the two peptide forms differently. This occurred in 34 of 11,625 recurrent class II comparisons. None of those 34 passed the primary rules. The presentation cutoffs apply to the reported percentile ranks.

Percentile ranks are reported in **percentage units**. Lower is better. A rank is relative to a model's reference distribution. It does not measure statistical significance or the probability of a response. For class I the high, intermediate and low tiers are ≤0.5%, >0.5% through 2%, and >2%. Class II uses ≤1%, >1% through 5%, and >5%. These are operational tiers for this study. `RankGain = WTRank − MTRank` is in percentage points and `Fold = WTnM / MTnM` is dimensionless. A positive gain or a ratio above one favours the mutant.

Apply the [primary rules](analysis_plan.md) within a single row. Require the high mutant and low WT tiers. For class I also require PRIME mutant rank ≤0.5%, predicted mutant IC50 ≤500 nM and fold ≥2. For class II require the core condition. Both require no full-length self match and carrier median ≥1 TPM. This defines `Pass`, even for a singleton. `SharedScreen` additionally requires at least two distinct expressing carriers. Sort by ascending mutant rank, descending WT rank, variant ID, HLA and start. Take one passing pair per variant per class. A variant's pair with the lowest mutant presentation rank before filtering can fail while a different pair passes. This occurs for TP53 C238F, EGFR E114K and TBX3 H187Y.

## 6. Secondary Checks and Inference

The two sensitivity tables change one rule at a time on the recurrent comparisons. Membership is compared at the variant level. `two_outside_top_burden` and `two_modal_RNA_workflow` keep the original medians while testing carrier support. The separate subset analysis recomputes carrier medians after each exclusion. Variants that were singleton in the full cohort cannot become recurrent by subsampling.

The size-only check samples `k = 754` of `N = 965` tumours uniformly without replacement, holding primary candidates and RNA indicators fixed. For `m` expressing carriers of a variant, the chance of retaining at least two is

```text
1 − [C(N−k, m) + k × C(N−k, m−1)] / C(N, m)
```

where `C` is the binomial coefficient. Sum the probabilities over variants for the expectation. The two primary class II variants each have two carriers, all four distinct. Inclusion–exclusion gives the probability that neither retains both carriers as `1 − 2 C(k,2)/C(N,2) + C(k,4)/C(N,4)`. This is a reference calculation, without an exchangeability claim for the actual D and W groups.

For each recurrent class I comparison, the workflow checked both peptide forms against the MHCflurry training and model-selection tables. The workflow counted exact peptide matches twice, first requiring the same HLA allele and then without restricting the allele or species. The additional breakdown introduced in the previous repository’s v1.0.3 release uses the allele names in `train_data.csv.bz2` from the [pinned archive](REPRODUCE.md#5-software-and-validation-record). For each comparison without a same-HLA match, the analysis checked whether either sequence had any match with an `HLA-` prefix. The remaining matches had only `DLA-`, `H2-` or `Mamu-` prefixes. This breakdown does not change eligibility. These files can overlap. Absence of an exact occurrence cannot exclude related sequences or exposure in other models. The additional class II analyses considered `DPA1*01:03/DPB1*04:01` and `DRB4*01:03` based on [Islam et al.](https://doi.org/10.1007/s00262-025-04156-3) and [a breast cancer class II study](https://doi.org/10.1186/s12885-025-13992-6). Re-scoring all 3,875 recurrent 15-mer windows on `DRB1*15:01` alongside the two additional specificities reproduced both sides of the original per-allele ranks, scores, cores and subspecificities exactly.

For the primary pairs the workflow mapped each genomic allele into same-gene v36 protein-coding transcripts. An evaluable transcript has complete CDS annotation covering the site and both sequence references. The checks covered GTF phase, full CDS translation, the altered codon, peptide strings at the preserved peptide-relative mutation position and class II context. The nine-residue class II core search used the mutant register and a WT control at the same offset. Counts refer to FASTA entries containing the string, regardless of internal repetitions.

### 6.1 Recurrence of an Identical Peptide across Loci

A secondary analysis linked each passing pair, including singleton variants, to individual carriers whose matched gene TPM reached 1. Within each class, the grouping used the exact WT sequence, mutant sequence and HLA, ignoring the source locus and peptide start. Each tumour counted once per group, even when it carried two source variants. At least two such tumours define a shared sequence. Dropping WT from the key added no mutant–HLA combination. The analysis retained groups with multiple contributing alleles from a single tumour to identify double counting.

For each source of a shared or multi-allele group, count distinct versioned v36 gene IDs containing either peptide in the protein translation reference. Also search the protein-coding transcript FASTA, including UTRs, for the reference sequence centred on the substituted base in the chosen transcript. Use odd lengths of 31, 51 and 75 bases in either orientation. These exploratory lengths test dependence on local context. They do not represent measured read lengths. Overlapping genes can share the same genomic sequence. For the ASL example, both `ENST00000304874.14` and `ENST00000450043.2` have a CDS feature covering the same substitution in the pinned GTF. This exercise does not simulate mapping, splicing, sequencing error or the full genome.

All analyses are descriptive. Overlaps across windows, variants, people and models prevent treating individual scores as independent tests. There is no clinical endpoint, calibrated error rate, external breast tumour validation cohort or correction that would convert the shortlist into confirmed antigens.

[Findings](FINDINGS.md) · [Reproduction and software notices](REPRODUCE.md) · [Output dictionary](DATA_DICTIONARY.md)
