# Which Recurrent Breast Tumour Mutations Merit a Closer Look?

**Grace Li** · Research intern under the supervision of Yi Shi  
Computational laboratory note · TCGA-BRCA · 12 December 2026

The most useful lead for follow-up is **PIK3CA N345K in the `HLA-A*03:01` scenario**. It was the most frequent qualifying substitution. All 17 carriers had gene expression ≥1 TPM, and the predicted presentation ranks strongly favoured the mutant. Among passing recurrent class I pairs, COL12A1 S395L had the most favourable mutant presentation rank (0.0459%). It occurred in only two tumours. Its mutant and wild-type peptide–HLA pairs both occur in the affinity model's training table. Both recurrence and the independence of the evidence matter when choosing a lead for follow-up.

The [analysis plan](analysis_plan.md) defines the primary screen. The primary rules remained fixed during the literature review and secondary analyses. All results are conditional on the chosen models, panel, peptide lengths and input call set.

## 1. From Tumour Calls to Recurrent Variants

DNA and RNA data matched for 976 primary tumour vials across 966 cases. The workflow selected one matched vial per case. One selected mutation file contained no variant records. The remaining 965 tumours included one with no calls surviving filtering. Across them, 88,233 somatic records yielded 54,814 retained sample–variant events, 54,180 distinct genomic substitutions and 14,579 mutated gene IDs. **Only 263 substitutions occurred in two or more tumours.** The other 53,917 occurred once. TTN illustrates why the distinction matters. Its 234 substitutions spanned 154 tumours, yet none occurred in a second tumour.

The median tumour had 27 retained calls (interquartile range 18–50). The ten highest counts contributed 13,065 events, 23.84% of all retained calls. Gene prevalence counts each tumour once per affected gene and uses 965 as the denominator. For example, 345 PIK3CA calls represent 313 tumours (32.44%). TP53 was affected in 196 (20.31%) and TTN in 154 (15.96%). These descriptive frequencies are conditional on coding missense SNVs, the filters and the matched cohort. Gene length, opportunity for mutation and coverage were not modelled, so this is not a driver-gene test.

![The most frequently mutated genes and the most abundant mutated genes show no overlap in their top tens.](figures/gene_rankings.png)

**Figure 1** · [Editable SVG](figures/gene_rankings.svg) · [Mutation counts](results/frequent_genes.tsv) · [Median expression](results/high_expression_genes.tsv)

The most recurrent substitution, PIK3CA H1047R, occurred in 116 tumours. Its best class I scenario was `ARHGGWTTK` on `HLA-A*03:01`, with a mutant rank of 0.789%, above the 0.5% cutoff. Recurrence alone would have placed it first. FTL led the expression ranking among mutated genes at 6,448.13 TPM but had a retained call in just one tumour. [Full gene statistics](results/gene_summary.tsv.gz) · [Best recurrent class I pairs](results/recurrent_best_I.tsv)

## 2. Matching RNA to the Carriers Changes Interpretation

The median of the 14,579 gene medians was 8.8916 TPM (quartiles 0.64625 and 27.6111). For 1,255 genes the median was zero. Weighting genes by their number of distinct variants changes the median to 7.8203 TPM. Each gene contributes one observation to the plotted distribution.

![Gene expression distribution and a four-cell table comparing the all-tumour median with the carrier median at 1 TPM.](figures/expression.png)

**Figure 2** · [Editable SVG](figures/expression.svg) · [Gene medians](results/gene_summary.tsv.gz) · [Variant counts](results/expression_agreement.tsv)

Of 54,180 variants, 2,000 had a cohort median ≥1 TPM but a carrier median below 1 TPM. Another 1,649 showed the reverse. Only 11 of the 263 recurrent variants switched sides. Replacing the carrier criteria with cohort median ≥1 TPM left the two final variant lists unchanged in this dataset. That agreement after selection does not make a population median a reliable substitute for a carrier's expression. For the 53,917 singletons, the carrier median is one observation. [Expression cross-tabulation](results/expression_agreement.tsv)

## 3. Selection and Interpretation

The recurrent screen used the same HLA and peptide start for both forms. A variant survived a stage if at least one pair passed every criterion up to that point. Counts below refer to distinct recurrent genomic variants. A dash marks a criterion outside the model's scope.

| Cumulative condition | Class I | Class II |
|---|---:|---:|
| At least two DNA carriers | 263 | 263 |
| High mutant presentation tier | 123 | 45 |
| Weak predicted WT presentation | 24 | 2 |
| PRIME rank ≤0.5% | 20 | — |
| Mutant IC50 ≤500 nM and WT/MT ≥2 | 17 | — |
| Altered residue in predicted mutant core | — | 2 |
| No exact mutant match in the v36 translation reference | 17 | 2 |
| Carrier median ≥1 TPM | 14 | 2 |
| At least two carriers ≥1 TPM | **13** | **2** |

The 15 distinct variants span 11 genes and 51 different tumours. Seventeen matched comparisons of mutant and wild-type peptides passed. They represent 34 distinct combinations of a peptide and an HLA specificity. The additional pair for PIK3CA N345K uses a different 9-mer. The two passing TBX3 windows share one predicted core. The counts do not estimate how many patients can present these peptides. The models and criteria differ across classes, so the difference in yields does not measure relative CD8 and CD4 immunity.

![Mutant versus wild-type presentation ranks for every lead variant and two literature examples excluded by the rules.](figures/paired_ranks.png)

**Figure 3** · [Editable SVG](figures/paired_ranks.svg) · [Candidate pairs](results/candidate_evidence.tsv) · [Literature comparisons](results/literature_checks.tsv)

### 3.1 PIK3CA N345K

The GRCh38 allele `chr3:179203765:T:A` maps to `ENST00000263967.4:c.1035T>A`. The [predicted protein consequence](https://hgvs-nomenclature.org/recommendations/protein/substitution/) is `ENSP00000263967.3:p.(Asn345Lys)`. All 17 carriers had PIK3CA expression ≥1 TPM (median 8.9602, range 1.4525–33.7514), depth ≥39 and at least ten alternate reads. Fourteen had D-coded DNA. These observations concern DNA and bulk gene expression.

| `HLA-A*03:01` pair, WT → mutant | Start | Changed position | Mutant / WT presentation rank | Mutant / WT predicted IC50 | WT/MT | Mutant PRIME rank |
|---|---:|---:|---:|---:|---:|---:|
| `KILCATYVN` → `KILCATYVK` | 337 | 9 | 0.192% / 6.087% | 38.35 / 22,225.70 nM | 579.47× | 0.066% |
| `NVNIRDIDK` → `KVNIRDIDK` | 345 | 1 | 0.444% / 3.375% | 165.43 / 4,284.88 nM | 25.90× | 0.290% |

[Ruangapirom et al., Table 3](https://doi.org/10.3390/vaccines10101597) and [Ragone et al., Table 3](https://doi.org/10.1186/s12967-024-05110-0) previously predicted the mutant 9-mer `KILCATYVK` with `HLA-A*03:01`. Both studies used NetMHCpan 4.1. The reviewed sources provided no direct experimental confirmation of this exact class I combination. [Islam et al., Fig. 2](https://link.springer.com/article/10.1007/s00262-025-04156-3) reported N345K-specific T-cell recognition through class II `HLA-DPA1*01:03/DPB1*04:01` using receptors from a patient with colon cancer and engineered target cells. This evidence leaves the class I restriction, the 9-mer and its presentation in this cohort unresolved.

### 3.2 What Could Change the Shortlist?

![One-rule changes in the number of variants selected by class.](figures/sensitivity.png)

**Figure 4** · [Editable SVG](figures/sensitivity.svg) · [Class I counts](results/sensitivity_I.tsv) · [Class II counts](results/sensitivity_II.tsv)

* **Wild-type cutoff.** Omitting only the WT presentation-rank condition gives 26 class I variants and 19 class II. Replacing that cutoff with the requirement that the mutant rank be lower than the WT rank gives 26 and 16, respectively. Both analyses retain all other criteria, including the class I affinity thresholds. The extra candidates are separated in [class I](results/extra_without_WT_I.tsv) and [class II](results/extra_without_WT_II.tsv).
* **Recurrence and read support.** Requiring three DNA carriers retains four class I variants and no class II variants. Of the three FOXA1 S250F events, the alternate/total read counts were 6/19, 4/12 and 4/30. None meets both depth ≥20 and alternate reads ≥5. Requiring two expressed carriers with those criteria and alternate fraction ≥5% removes this variant. Requiring three callers in two expressing carriers instead removes ASL F396L. [Event evidence](results/carrier_evidence.tsv)
* **Specimen preparation.** Excluding the two portion mismatches or the seven nonmodal RNA workflow cases separately does not change the primary variant lists. Excluding the ten highest call counts leaves 192 recurrent variants and removes AGTPBP1 R874W from the shortlist. Restricting to the 754 D-coded DNA specimens gives nine class I and zero class II variants. Each class II variant has one D and one W carrier. In a uniform random draw of 754 of the 965 tumours without replacement, an expected 9.25 primary class I variants and 1.22 primary class II variants would retain at least two carriers with source-gene expression ≥1 TPM. Under that size-only calculation there is a 15.14% chance neither class II variant would retain both carriers. The data do not isolate an amplification effect. [Subset results](results/subset_sensitivity.tsv) · [Calculation](results/subsampling.json)
* **Class II specificity.** The two primary leads depend entirely on `HLA-DRB1*15:01`. AGTPBP1 R874W also fails the 5 TPM sensitivity check. TBX3 H187Y yields overlapping windows starting at 181 and 182 with the same predicted mutant core `MYIYPDSPA` at protein position 184. The 15-mers are correlated evidence. In a separate literature-motivated check of two additional class II specificities, three variants passed the same rules, PIK3CA G118D on `DRB4*01:03` and TP53 S215I and COL12A1 S395L on `DPA1*01:03/DPB1*04:01`. PIK3CA G118D also carries a splice-region annotation. The prediction assumes its missense consequence. Splicing was not assessed. These [additional results](results/additional_hits_II.tsv) do not enter the primary counts.
* **Transcript and reference checks.** Requiring the MAF canonical flag leaves 11 class I variants and one class II variant. Reconstructing each lead across complete, same-gene coding transcripts covering its site reproduced the sequences in all 127 evaluable pair–transcript combinations, including class II contexts. Thirty-four other combinations lacked coding overlap and nine had an incomplete overlapping CDS. None of the five distinct mutant class II cores across both panels matched the reference exactly. Neither isoform expression nor cross-reactivity follows from these results. [Transcript checks](results/isoform_checks.tsv) · [Core checks](results/core_checks.tsv)
* **Training overlap.** The MHCflurry training and model-selection tables both contain the exact mutant peptide and HLA combinations for COL12A1 S395L and TP53 R248W. The matched WT is also present for COL12A1. Setting these pairs aside leaves 11 primary class I variants. The records are qualitative. Treating them as measured IC50 values would be inappropriate. See the [bladder-cancer screen](https://doi.org/10.3389/fimmu.2020.576603) and [HLA stabilization assay, Table I](https://www.spandidos-publications.com/10.3892/ol.2023.13910). Among 11,617 recurrent class I comparisons with no same-HLA training match for either peptide, 572 had at least one sequence in the training table. Of these, 527 matched another human HLA allele and 45 matched only nonhuman MHC records. Related sequences and overlap with other predictors’ training data were not assessed. [Overlap table](results/affinity_overlap.tsv.gz)

### 3.3 Can Different Loci Encode the Same Peptide?

The primary question counts recurrent **genomic alleles**. A second question asks whether different alleles in multiple tumours can encode the same WT and mutant sequences under the same HLA scenario. With a threshold of 1 TPM for each carrier’s source gene, three additional class I groups qualified and none qualified for class II. Every source allele in the three groups occurred once.

| Source genes | WT → mutant | HLA | Distinct tumours | Genes encoding the WT string in v36 |
|---|---|---|---:|---:|
| H2BC21, H2BC4, H2BC8 | `ELAKHAVSE` → `ELAKHAVSK` | `HLA-A*03:01` | 3 | 21 |
| TUBG1, TUBG2 | `GIVEEFATE` → `GIVEEFATK` | `HLA-A*03:01` | 2 | 2 |
| ZNF433, ZNF627 | `RTHTGEKPY` → `RTDTGEKPY` | `HLA-A*01:01` | 2 | 190 |

Counting tumours matters here. Two events in the **same tumour**, one in SAA1 and one in SAA2, encoded the same candidate peptide, `RSFFSFLGK`, in the `HLA-A*03:01` scenario. They provide no evidence of recurrence across people. One of the seven tumours in the table also carried a primary lead.

Shared sequence complicates attribution. The 31-base reference transcript window centred on the substitution matched multiple gene IDs at H2BC21, H2BC4 and ZNF627. At 75 bases all seven source windows matched only their respective gene in the coding transcript reference. Gene IDs can also refer to overlapping annotations. At the primary ASL site, ASL and AC068533.4 share the GRCh38 coding interval `chr7:66092557–66092663` in v36. These string searches cannot certify or disprove correct read alignment. Interpreting these cross-locus results requires a review of mapping quality and locus-specific read evidence. All three groups remain outside the primary counts.

[Sequence groups](results/sequence_groups.tsv) · [Source events](results/cross_locus.tsv) · [Reference matches](results/sequence_reference.tsv)

### 3.4 Published Examples Expose Blind Spots

**PIK3CA H1047L** occurred in 13 tumours. For `ALHGGWTTK` and `HLA-A*03:01`, mutant rank was 0.0608%, PRIME rank 0.024%, predicted mutant IC50 25.01 nM and WT/MT 70.25. The WT rank of 1.212% alone failed the primary rule. [Chandran et al., Fig. 3 and Extended Data Fig. 2](https://doi.org/10.1038/s41591-022-01786-3) reported presentation and mutation-specific recognition in experimental systems. Their stability measurements are a different endpoint from IC50.

**TP53 R175H** occurred in 19 tumours. `HMTEVVRHC` on `HLA-A*02:01` failed the mutant and WT rank, PRIME and affinity criteria. [Lo et al.](https://doi.org/10.1158/2326-6066.CIR-18-0686) reported recognition of cells expressing the mutation by patient-derived T-cell receptors. [Haratani et al., Figs. S6A and S6B](https://doi.org/10.1016/j.immuni.2026.08.011) also observed recognition of cells expressing the mutation. In separate assays (Fig. 7), the peptide failed to stabilize `HLA-A*02:01`, and competing peptides reduced activation of cells expressing an R175H-specific receptor. Both this and the H1047L mutant pairs occur in the affinity training data. These are [illustrative checks](results/literature_checks.tsv), neither a held-out benchmark nor an estimate of sensitivity.

**PIK3CA E545K** occurred in 65 tumours. [Islam et al., Fig. 3](https://link.springer.com/article/10.1007/s00262-025-04156-3) reported recognition through `DRB1*04:01` involving the 11-mer `EITKQEKDFLW`. The best of the 15 screened 15-mers on that allele ranked at 24.5%. The best window containing the complete reported 11-mer ranked at 27.6%. This comparison illustrates the limits of the length and model choices. It does not test the exact experimental peptide.

## 4. What Would Resolve the Uncertainty?

1. **Establish the genetic context.** Obtain appropriately consented tumour and matched-normal evidence, specimen-specific HLA types, locus-level callability and independent confirmation of low-depth or flagged sites. Check phased neighbouring variants, HLA loss and copy number before interpreting individual cases.
2. **Resolve the expressed product.** Obtain allele- and isoform-specific RNA evidence and tumour purity estimates. Bulk gene expression may include RNA from [non-malignant cells](https://www.nature.com/articles/ncomms9971). The study did not estimate tumour purity or cell-type contributions. Protein abundance and processing remain unknown.
3. **Separate presentation from recognition.** Look for direct evidence of the exact peptide and HLA on relevant tumours and independent evidence of mutant-selective T-cell recognition relative to the WT. Histology, HLA restriction, experimental system and endpoint must travel with each piece of evidence.
4. **Evaluate generalizability.** Freeze the rules before applying them in an independent cohort with comparable annotation and broader HLA representation. Assess evidence for missed candidates as well as retained ones. No clinical utility, treatment eligibility, plasma detectability or population coverage was estimated here.

[Methods and assumptions](METHODS.md) · [Reproduce the analysis](REPRODUCE.md) · [Table definitions](DATA_DICTIONARY.md)
