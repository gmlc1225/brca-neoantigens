# Analysis Decisions

> **Clarification from the previous repository’s v1.0.3 release.** The [original plan](#original-plan) records the exploratory decisions. The updated wording below clarifies what was inferred and what the models estimate. The cohort definition, panel, thresholds and ranking rules are unchanged.

The research question is whether recurrent missense substitutions in primary breast tumours encode candidate mutant peptides that score favourably relative to their matched wild types. All rules are exploratory. This is a descriptive analysis of a single cohort, without a registered protocol, held-out validation set or clinical end point. Thresholds below were specified for the screen before examining its candidate rankings. Sample counts, gene frequencies and expression distributions had already been inspected.

## Population and Units

Use one exact TCGA primary tumour specimen and vial match per case. Use all evaluable pairs, including cases with variants but no retained substitutions. Exclude empty masked files from the principal denominator. Count distinct GRCh38 alleles separately. A recurrent allele occurs in at least two different cases. Keep singletons, with an explicit distinction between evidence for an individual variant and evidence that an observation recurs. A tumour with multiple variants in the same gene contributes once to that gene’s prevalence.

## Fixed Panel

Use five class I scenarios (`HLA-A*01:01`, `A*02:01`, `A*03:01`, `A*24:02` and `B*07:02`) and three class II DR scenarios (`DRB1*01:01`, `DRB1*04:01` and `DRB1*15:01`). This tractable panel spans multiple specificities and permits controlled comparisons of the same substitution. It is not weighted for ancestry or representative of global HLA coverage. No patient HLA type is inferred. A positive scenario cannot establish that a carrier has the allele.

## Screen

1. Represent each substitution by all verified in-bounds 9- and 15-residue pairs. Retain the original single-site wild type, allele and start position as the comparator. Exclude windows with nonstandard residues from inference. Keep a ledger. Set aside mutant strings found exactly anywhere in the GENCODE v36 protein reference.
2. For class I require a MixMHCpred mutant rank ≤0.5%, wild-type rank >2%, PRIME mutant rank ≤0.5%, MHCflurry mutant IC50 ≤500 nM and wild-type/mutant predicted IC50 ratio ≥2. Higher ratios favour the mutant. PRIME includes presentation information and cannot provide independent validation of MixMHCpred.
3. For class II require a MixMHC2pred mutant rank ≤1% and wild-type rank >5%, with the substitution in the predicted mutant binding core. A shift in predicted register is allowed. The analysis uses no separate class II affinity or immunogenicity predictor.
4. For both classes require the median matched carrier expression of the gene to reach 1 TPM. For the recurrent shortlist, require at least two separate carriers at or above 1 TPM. Retain the class and rank all qualifying pairs within class by mutant presentation rank, then by wild-type rank (descending), then by variant, HLA and start. Report the best qualifying pair for each allele of DNA in each class, along with the full qualifying set. Use variant as the main unit to avoid turning overlapping peptides into independent discoveries.
5. Vary the mutant presentation cutoff, expression threshold and wild-type requirement. Examine how eligibility changes if transcript completeness or stricter recurrence is required. Describe synthesis across models without estimating predictive accuracy.

These are deliberately selective operational cutoffs. They are neither experimentally calibrated decision boundaries for this dataset nor estimates of the probability of a T-cell response. In particular, rank is a model-specific reference percentile, not a significance test or a concentration. The wild-type filter can exclude experimentally recognized epitopes when both peptide forms score well. This analysis does not estimate sensitivity. Report even an empty shortlist as observed.

## Original plan

The text below preserves the initial exploratory plan. The reference to sensitivity describes an anticipated trade-off. The study did not measure sensitivity against a set of known positive and negative cases.

<details>
<summary>Original wording of the screening plan</summary>

~~~text
# Analysis decisions

The research question is whether recurrent missense substitutions in primary breast tumours produce identifiable mutant peptides that score favourably relative to their matched wild types. All rules are exploratory. This is a descriptive analysis of a single cohort, without a registered protocol, held-out validation set or clinical end point. Thresholds below were specified for the screen before examining its candidate rankings. Sample counts, gene frequencies and expression distributions had already been inspected.

## Population and units

Use one exact TCGA primary tumour specimen and vial match per case. Use all evaluable pairs, including cases with variants but no retained substitutions. Exclude empty masked files from the principal denominator. Count distinct GRCh38 alleles separately. A recurrent allele occurs in at least two different cases. Keep singletons, with an explicit distinction between evidence for an individual variant and evidence that an observation recurs. A tumour with multiple variants in the same gene contributes once to that gene’s prevalence.

## Fixed panel

Use five class I scenarios (HLA-A*01:01, A*02:01, A*03:01, A*24:02 and B*07:02) and three class II DR scenarios (DRB1*01:01, DRB1*04:01 and DRB1*15:01). This tractable panel spans multiple specificities and permits controlled comparisons of the same substitution. It is not weighted for ancestry or representative of global HLA coverage. No patient HLA type is inferred. A positive scenario cannot establish that a carrier has the allele.

## Screen

1. Represent each substitution by all verified in-bounds 9- and 15-residue pairs. Retain the original single-site wild type, allele and start position as the comparator. Exclude windows with nonstandard residues from inference. Keep a ledger. Set aside mutant strings found exactly anywhere in the GENCODE v36 protein reference.
2. For class I require a MixMHCpred mutant rank ≤0.5%, wild-type rank >2%, PRIME mutant rank ≤0.5%, MHCflurry mutant IC50 ≤500 nM and wild-type/mutant predicted IC50 ratio ≥2. Higher ratios favour the mutant. PRIME includes presentation information and cannot provide independent validation of MixMHCpred.
3. For class II require a MixMHC2pred mutant rank ≤1% and wild-type rank >5%, with the substitution in the predicted mutant binding core. A shift in predicted register is allowed. There is no class II affinity or immunogenicity model in this analysis.
4. For both classes require the median matched carrier expression of the gene to reach 1 TPM. For the recurrent shortlist, require at least two separate carriers at or above 1 TPM. Retain the class and rank all qualifying pairs within class by mutant presentation rank, then by wild-type rank (descending), then by variant, HLA and start. Report the best qualifying pair for each allele of DNA in each class, along with the full qualifying set. Use variant as the main unit to avoid turning overlapping peptides into independent discoveries.
5. Vary the mutant presentation cutoff, expression threshold and wild-type requirement. Examine how eligibility changes if transcript completeness or stricter recurrence is required. Describe synthesis across models without estimating predictive accuracy.

These are deliberately selective operational cutoffs. They are neither experimentally calibrated decision boundaries for this dataset nor estimates of the probability of a T-cell response. In particular, rank is a model-specific reference percentile, not a significance test or a concentration. Some real antigens can bind in both forms, so the wild-type filter trades sensitivity for predicted contrast. Report even an empty shortlist as observed.
~~~

</details>
