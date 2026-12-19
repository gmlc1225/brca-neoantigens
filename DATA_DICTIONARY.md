# Table and Field Guide

[Study](README.md) · [Methods](METHODS.md) · [File manifest](release_manifest.tsv) · [Peptide-level schema](LONG_TABLES.md)

Filenames below are relative to `results/` unless specified. The [manifest](release_manifest.tsv) lists exact paths, dimensions, byte counts and SHA-256 hashes. `Location=main` files are in both the repository and the complete ZIP. `Location=complete` adds the full expression matrix and 46 prediction batches. `DataRows` excludes the header and `Columns` includes metadata. `File` is relative to the research folder. `Bytes` and `SHA256` apply to the stored file, before decompression.

Read `.tsv` as tab-separated UTF-8 with one header. Decompress `.tsv.gz` first or use a gzip-aware reader. Treat identifiers, aliquot portions, gene symbols, peptide sequences and software versions as text. The missing-value marker is `NA`. A hyphen in a list of IDs means an empty list. Context hyphens indicate protein boundaries. Indicator columns use 1 for yes and 0 for no. A zero TPM value is a reported measurement. It cannot establish biological absence of transcription. Every position and start in a released sequence or coordinate table is one-based.

## 1. Keys and Denominators

| Unit | Key | Where to start |
|---|---|---|
| Tumour | `sample` or `Sample`, a 16-character TCGA barcode including vial | [Cohort](results/cohort.tsv) |
| Genomic substitution | `VariantID` | [Integrated annotations](results/integrated_variants.tsv.gz) |
| Sample–variant event | `Sample` + `VariantID` | [Matched events](results/matched_events.tsv.gz) |
| Gene | `GeneID` | [Mutated genes](results/gene_summary.tsv.gz) |
| Peptide comparison | `VariantID` + `Length` + `Start` + `HLA` | [Class I](results/all_recurrent_I.tsv.gz) · [Class II](results/all_recurrent_II.tsv.gz) |
| One side of a pair | Comparison key + `PeptideType` | [Class I](results/peptides_I.tsv.gz) · [Class II](results/peptides_II.tsv.gz) |

There are 965 included tumours, one per person. A recurrence count refers to distinct people with a retained DNA event. It does not depend on whether the person carries the HLA. The class is implicit in each class-specific filename. Classes I and II use 9 and 15 residues respectively. For carrier evidence add `Sample` to the comparison key. In files without `Length`, use the class or the length of `MT`.

## 2. Input Provenance and Sample Tracking

* [`provenance/gdc.json`](provenance/gdc.json) stores the GDC API base, serialized DNA and RNA queries, release status and UTC discovery time. [`provenance/resources.tsv`](provenance/resources.tsv) lists local archive `name`, SHA-256 `sha256` and upstream `url`. The MHCflurry archive is pinned separately in [08_affinity.py](src/08_affinity.py).
* [`provenance/catalogue.tsv.gz`](provenance/catalogue.tsv.gz) contains one row per discovery result. `kind` is dna or rna. `case` and `case_uuid` are the TCGA case barcode and GDC UUID. `sample` is the eligible primary vial when unambiguous. `n_primary` is the number of qualifying primaries linked to the file. `aliquots` lists primary tumour aliquots and `sample_types` lists linked types, including normal when present. Absent identifiers can be blank. `file_id`, `name`, `size` and `md5` are source UUID, filename, bytes and GDC checksum. `strategy`, `platform`, `workflow` and `version` come from assay and processing metadata. `disposition` distinguishes selected files, other files at the selected vial, other vials of the selected case, no exact pair or no unique qualifying primary.
* [`provenance/pairs.tsv`](provenance/pairs.tsv) contains the 966 selected case and sample pairs. `dna` and `rna` are the selected file UUIDs. Join each to `file_id` separately. [`cohort.tsv`](results/cohort.tsv) adds source record count `MAFRows`, inclusion `Disposition` (`included` or `empty_maf`) and filtered event count `RetainedCalls`. The header-only MAF has no evaluable burden.
* [`sample_qc.tsv`](results/sample_qc.tsv) gives each included tumour's burden, `TPMTotal` across all gene rows, `DetectedGenes` with positive TPM and RNA `WorkflowVersion`. The separate [`sample_preparation.tsv`](results/sample_preparation.tsv) links `sample` and `RetainedCalls` to `DNAAnalyte` (D or W), `RNAAnalyte` (R), `DNAPortion` and `RNAPortion` from the aliquot barcodes. `SamePortion` compares through the portion. `ModalRNA` indicates the most frequent RNA workflow version. `TopBurden` marks the ten tumours with the most retained calls, breaking ties in cohort order.

## 3. Matrices, Source Calls and Annotations

Every matrix has the same ordered 965 sample columns after the fields listed below.

| File | Rows | Columns before the tumour measurements | Cell definition |
|---|---:|---|---|
| [`mutation_by_sample.tsv.gz`](results/mutation_by_sample.tsv.gz) | 54,180 | `VariantID`, `GeneName`, `GeneID`, `HGVSc`, `HGVSp` | 1 for a retained event, 0 otherwise |
| `gene_by_sample_TPM.tsv.gz` | 60,660 | `GeneID`, `GeneName`, `VersionedID`, `GeneType` | Original STAR `tpm_unstranded` |
| [`integrated_mutation_expression.tsv.gz`](results/integrated_mutation_expression.tsv.gz) | 54,180 | Same five variant fields, then `GeneLevelTPM`, `CarrierMedianTPM`, `Carriers` | Same binary cells as the mutation matrix |

A zero in the mutation matrix can reflect incomplete callability. **Use [`matched_events.tsv.gz`](results/matched_events.tsv.gz) to recover actual carrier RNA values**. The integrated matrix's 965 sample cells remain mutation indicators.

[`variants.tsv.gz`](results/variants.tsv.gz) contains the allele annotation. [`integrated_variants.tsv.gz`](results/integrated_variants.tsv.gz) adds the expression summaries. Columns recur across exports with these meanings.

| Fields | Definitions |
|---|---|
| `Build`, `Chromosome`, `Position`, `Ref`, `Alt`, `VariantID` | GRCh38, chromosome with chr prefix, genomic position, reference and alternate on the forward strand, and those last four components joined by colons. |
| `GeneName`, `GeneID`, `ExpressionSymbol` | Gene symbol in the source table, stable Ensembl gene ID used for joins, and symbol in the expression table. |
| `Class`, `Consequence` | In variant annotations `Class` is the MAF classification `Missense_Mutation`. `Consequence` retains the source consequence string. In candidate and subset summaries `Class` means HLA I or II. |
| `TranscriptID`, `ProteinID`, `Canonical`, `MANE` | Unversioned source transcript and protein IDs, indicator for a MAF canonical YES and the source MANE field, usually a RefSeq accession when populated. |
| `HGVSc`, `HGVSp`, `HGVSp_Short`, `ProteinChange` | MAF coding substitution and predicted protein descriptions in three-letter and one-letter notation. `ProteinChange` also uses one-letter notation. The tables retain the source annotations. Interpret them with the selected transcript or protein. No protein sequence was measured in this analysis. |
| `Protein_position`, `ProteinPos`, `Amino_acids`, `Codons`, `TRANSCRIPT_STRAND` | Protein position/length, position alone, WT/MT residues, WT/MT coding triplets, and coding orientation (+1 or −1). |
| `Carriers`, `Fraction`, `CarriersMeasured`, `CarriersGE1` | Distinct tumours, proportion of 965, carriers with a gene measurement, and carriers with gene TPM ≥1. In gene summaries count distinct tumours with any retained variant in that gene. |

[`events.tsv.gz`](results/events.tsv.gz) has one event per row. `t_depth` is tumour depth and `t_alt_count` counts reads assigned to the alternate allele. `callers` lists the contributing callers separated by semicolons. `RNA_Support` is the source MAF status, Unknown throughout. `matched_events.tsv.gz` adds `GeneID`, `MatchedTPM` for that gene in that tumour and `AtLeast1TPM` for values ≥1.

[`filter_counts.tsv`](results/filter_counts.tsv) lists sequential `Stage` and remaining `N`. Its last rows change from records to events to alleles. [`late_exclusions.tsv`](results/late_exclusions.tsv) records `GDC_FILTER` (the original blank is `NA`) and `Exclusion` reason after the transcript-biotype filter. [`gene_type_exceptions.tsv`](results/gene_type_exceptions.tsv) lists variants with a `protein_coding` transcript and a gene-level `GeneType` of `polymorphic_pseudogene`. Both labels agree with GENCODE v36. `PassedI` and `PassedII` flag any passing pair for each variant.

## 4. Expression and Gene Summaries

[`expression_summary.tsv.gz`](results/expression_summary.tsv.gz) covers all RNA rows. `VersionedID` is the original versioned Ensembl ID. `GeneType` and `GeneName` come from STAR. `Q1`, `GeneLevelTPM` and `Q3` are the 25th, 50th and 75th percentiles across all tumours, including zeros. `NonzeroSamples` counts positive values. `SymbolMultiplicity` counts rows with that symbol across the entire RNA reference. Repeated symbols remain separate.

[`gene_summary.tsv.gz`](results/gene_summary.tsv.gz) covers mutated IDs. `DistinctVariants` counts alleles and `Events` counts sample–variant observations. [`frequent_genes.tsv`](results/frequent_genes.tsv) and [`high_expression_genes.tsv`](results/high_expression_genes.tsv) give the respective top tens by `Carriers` and `GeneLevelTPM`. `CarrierMedianTPM` instead refers to the median over the carriers of **one exact variant**.

[`expression_agreement.tsv`](results/expression_agreement.tsv) cross-tabulates `CohortGE1` and `CarrierMedianGE1`, indicators for the two medians reaching 1 TPM. Each `Set` (all, recurrent or singleton) has four rows. `Variants` counts the cell, `TotalVariants` gives the set denominator and `Events` counts corresponding sample–variant observations.

## 5. Transcript and Window Checks

| File | Columns and interpretation |
|---|---|
| [`reference_checks.tsv.gz`](results/reference_checks.tsv.gz) | `ReferenceTranscript` and `ReferenceProtein` are the versioned v36 matches. `ReferenceLength` is the number of residues. `Status` records validation. `CDSOffset` is the number of positions added for frame indexing at an incomplete first codon. `PartialCDS` marks incomplete CDS annotation. |
| [`unresolved_annotations.tsv`](results/unresolved_annotations.tsv) | Same fields, restricted to failures. The released file contains a header and no data rows. |
| [`window_coverage.tsv.gz`](results/window_coverage.tsv.gz) | One row per allele and `Length`. `InBounds` counts all mutation-containing windows and `ScoredPairs` counts scorable WT/MT pairs before HLA expansion. `Batch` links to the prediction file stem. |
| [`excluded_windows.tsv`](results/excluded_windows.tsv) | Window sequences and positions with exclusion `Reason`. These rows were never assigned scores. |
| [`reference_matches_9.tsv.gz`](results/reference_matches_9.tsv.gz), [`reference_matches_15.tsv.gz`](results/reference_matches_15.tsv.gz) | Unique `MT` strings found exactly in the reference translations at each length. |
| [`batch_inputs.tsv`](results/batch_inputs.tsv) | For each `Batch` and `Length`, `Pairs` counts scorable windows before HLA expansion. `InputSHA256` hashes the uncompressed window input in the build cache. |

## 6. Predictions and Selection

`predictions/09_000.tsv.gz` through `09_022.tsv.gz` and `predictions/15_000.tsv.gz` through `15_022.tsv.gz` are the paired class I and class II outputs. Within a length, concatenate batches by row and keep only one header. Each row includes the two peptide strings and one modelled HLA. The full long export contains the same measurements on separate rows with explicit tool metadata. See [LONG_TABLES.md](LONG_TABLES.md) for all 46 long-format fields and a working query.

| Paired fields | Meaning |
|---|---|
| `Start`, `Length`, `MutPos`, `HLA` | Start in the source protein, number of residues, altered residue's position within the peptide and the HLA scenario. The protein mutation position equals `Start + MutPos − 1`. |
| `WT`, `MT`, `ReferenceMatch` | Wild type, single-site mutant and indicator for an exact full-length mutant sequence somewhere in v36 translations. |
| `WTScore`, `MTScore`, `WTRank`, `MTRank` | Higher raw scores and lower percentile ranks favour predicted presentation. Ranks are in percentage units. Class I uses MixMHCpred. Class II uses MixMHC2pred, which averages scores and ranks separately. When they order a pair differently, the percentile ranks determine eligibility. |
| `WTTier`, `MTTier` | Study presentation tiers. Class I high ≤0.5%, intermediate >0.5% through 2%, low >2%. Class II high ≤1%, intermediate >1% through 5%, low >5%. |
| `WTnM`, `MTnM`, `Fold` | Class I MHCflurry predicted IC50 in nanomolar units, then WT divided by MT. Lower IC50 and larger fold favour mutant binding when comparing to WT. |
| `WTPrimeScore`, `MTPrimeScore`, `WTPrimeRank`, `MTPrimeRank` | Class I PRIME immunogenicity scores and percentile ranks. Higher scores and lower ranks are favourable. |
| `WTContext`, `MTContext`, `WTCoreStart`, `MTCoreStart`, `WTSubSpec`, `MTSubSpec` | Class II context strings, one-based start of the predicted nine-residue core in each peptide, and model subspecificity labels. [Methods](METHODS.md) defines the 12 context characters. |
| `RankGain`, `Pass`, `SharedScreen` | WT minus MT presentation rank in percentage points. `Pass` requires all within-row class criteria, no exact MT match and carrier median ≥1 TPM. `SharedScreen` adds at least two distinct carriers with TPM ≥1. In long files the equivalent fields are `RankGain`, `PairPass` and `SharedScreen`. |

The following stems have separate `_I` and `_II` files. See [the manifest](release_manifest.tsv) for their compression suffixes.

| Stem | Contents |
|---|---|
| `all_recurrent` | All comparisons from the 263 recurrent genomic alleles, including failures. |
| `peptides` | The same comparisons in long form. There are 23,430 class I and 23,250 class II data rows. |
| `passing_pairs` | Every `Pass=1` comparison including singleton variants, 2,094 for I and 947 for II. |
| `recurrent_pairs` | All `SharedScreen=1` rows. The basis of the primary recurrent counts. |
| `recurrent_leads` | One best qualifying row per variant within class. Ties use descending WT rank, then variant ID, HLA and start in ascending order. |
| `best_presentation` | One lowest mutant presentation rank per scored variant before filtering. |
| `recurrent_best` | Lowest mutant rank per recurrent variant before filtering. `FirstFailure` is the first missed condition on this row or none. `AnySharedPass` tests whether **any** pair for the variant met the primary rule. |
| `funnel` | Cumulative `Comparisons` and distinct `Variants` after each `Stage`. The `all_` and `recurrent_` series have different starting populations. |
| `allele_counts` | Total `Comparisons`, high-tier counts `HighMT` and `HighWT`, `Passing` pairs, `Shared` pairs and `SharedVariants` per HLA. A variant can contribute to multiple HLA rows. |
| `extra_without_WT` | Pairs for **newly included variants** when the WT rank gate is dropped. Original decision flags remain unchanged. |
| `sensitivity` | One `Setting` at a time. `Comparisons` and `Variants` give the resulting sizes. `Retained`, `Gained`, `Lost` and the lists `AddedIDs` and `DroppedIDs` compare variant sets with the primary screen. |

The [sensitivity code](src/11_summarise.py) specifies exact settings. Stronger and weaker mutant rank cutoffs are 0.25% and 1% for class I or 0.5% and 2% for class II. The 5 TPM setting requires both a median ≥5 and two carriers ≥5. The cohort-only setting replaces both carrier-expression requirements. Three carriers requires three DNA carriers with the original two-carrier expression rule. Other tests restrict support by caller count, read depth and alternate fraction, burden, RNA workflow, canonical or complete CDS status, PRIME, affinity, mutation in the class II core, or omit one HLA.

## 7. Carrier Support, Model Checks and Secondary Analyses

* [`candidate_evidence.tsv`](results/candidate_evidence.tsv) summarizes each of the 17 primary pairs. `MinTPM`, `MaxTPM`, `MinDepth`, `MinAlt` and `MedianAltFraction` summarize **all** its carriers. `ExpressedWithReadSupport` and `ExpressedWithThreeCallers` count expressing carriers meeting each secondary condition. `OtherWindowCarriers` counts carriers with another retained substitution in the same transcript window. `ExactTrainingPair` flags an exact WT or MT peptide with the same HLA in the affinity training data. It is NA for class II.
* [`carrier_evidence.tsv`](results/carrier_evidence.tsv) contains 70 pair-by-carrier rows representing 51 different events. `AltFraction` divides `t_alt_count` by `t_depth`. `ReadSupport` requires depth ≥20, alternate reads ≥5 and fraction ≥0.05. `CallersN` counts callers. `OtherWindowCalls` lists other retained same-transcript variants in that carrier's window.
* [`recurrent_support.tsv`](results/recurrent_support.tsv) flags recurrent variant membership in `PrimaryI` and `PrimaryII`. `D_Carriers` and `W_Carriers` count DNA carriers by analyte. `D_GE1` and `W_GE1` count the corresponding carriers ≥1 TPM. `PortionMatchedGE1` counts expressing carriers with matching portions.
* [`subset_sensitivity.tsv`](results/subset_sensitivity.tsv) recomputes recurrence and carrier expression in each `Subset` by `Class`. `Tumours` and `Calls` refer to all included tumours and events in that subset. `RecurrentVariants` precedes scoring. `PassingPairs`, `PassingVariants` and `RetainedPrimary` count qualifying pairs, distinct variants, and variants shared with the original list. `PrimaryWithTwo` counts original leads retaining at least two expressing carriers regardless of their new median. Added and dropped IDs use the same definition as in the sensitivity files.
* [`affinity_checks.tsv`](results/affinity_checks.tsv) gives the number `Tested` and `MaxRelativeError` for each batch and allele across two MHCflurry inference routes. [`affinity_overlap.tsv.gz`](results/affinity_overlap.tsv.gz) records counts of matching rows in training (`Train`) and model selection (`Selection`) data for each side. `MTTrainExact`, `WTTrainExact`, `MTSelectionExact` and `WTSelectionExact` match sequence plus allele. `MTTrainAny`, `WTTrainAny`, `MTSelectionAny` and `WTSelectionAny` count exact peptide matches without restricting the allele or species. These fields can include nonhuman MHC records. Counts are database rows, potentially repeated.
* [`additional_HLA_II.tsv.gz`](results/additional_HLA_II.tsv.gz) has 7,750 rows for two extra class II scenarios. `ExploratoryPass` applies the recurrent rules to those alleles only. [`additional_hits_II.tsv`](results/additional_hits_II.tsv) contains the qualifying rows. [`literature_checks.tsv`](results/literature_checks.tsv) uses `LiteratureID` for PubMed Central identifiers and `FailedCriteria` for the unmet pair conditions of three selected class I examples. These comparisons are descriptive.

### 7.1 Isoforms and Reference Sequences

In [`isoform_checks.tsv`](results/isoform_checks.tsv), add `TestTranscript` to the source pair key. `TestProtein` identifies the corresponding translation. `IsSource` marks the original transcript. `MANESelect` records the v36 GTF tag. `Strand` gives genomic orientation. `OverlapsCDS`, `PartialCDS` and `Eligible` distinguish a site in the coding interval, incomplete annotation and an evaluable comparison. `Status` gives the outcome. An unevaluated test has NA concordance.

* `CDSPosition` and `ProteinPosition` refer to the tested transcript, which can be the source. `ReferenceBaseOK` and `TranslationOK` check the base and coding-sequence translation. `RefCodon`, `AltCodon`, `RefAA`, `AltAA` and `SubstitutionOK` record the two codons, residues and agreement with the expected substitution.
* `TestStart`, `TestWT`, `TestMT`, `WTMatch` and `MTMatch` compare windows at the same peptide-relative altered position. `TestWTContext`, `TestMTContext`, `WTContextMatch` and `MTContextMatch` compare class II flanks and termini. `Concordant` summarizes the applicable checks.
* [`core_checks.tsv`](results/core_checks.tsv) identifies the primary or additional `Panel`. `CoreProteinStart` and `MutantCore` give the mutant register in the source protein and the nine residues. `WTAtMutantCore` uses the same offset. `ReferenceEntries` counts translation FASTA entries searched. `MutantMatches` and `WTMatches` count entries containing the corresponding exact string, once per entry.

[`sequence_groups.tsv`](results/sequence_groups.tsv) groups passing pairs by class, WT, MT and HLA after restricting to expressing carriers. It keeps groups with at least two tumours or source variants. `SourceVariants` and `SourceGenes` count distinct alleles and genes, with IDs and symbols listed in `SourceIDs` and `SourceSymbols`. Those two lists are sorted independently. Join by `VariantID` in [`cross_locus.tsv`](results/cross_locus.tsv) or [`sequence_reference.tsv`](results/sequence_reference.tsv) to map alleles to genes. `ExpressingTumours` counts distinct tumours, partitioned by `D_GE1` and `W_GE1`. `PrimaryPair` flags any original primary pair. `SharedSequence` requires at least two distinct expressing tumours in the group. `cross_locus.tsv` expands the multi-allele groups to source events, including the one-tumour example of potential double counting.

`sequence_reference.tsv` has one row per contributing source comparison. `WTGeneCount` and `MTGeneCount` count distinct versioned v36 gene IDs encoding the entire string. `LocalGenes31`, `LocalGenes51` and `LocalGenes75` count genes containing the respective centred reference transcript string or its reverse complement in the v36 coding-transcript FASTA. `LocalIDs51` lists the 51-base matches. An identical interval may be assigned to more than one gene ID.

## 8. Machine-Readable Checks

| File | Scope |
|---|---|
| [`expression_qc.json`](results/expression_qc.json) | Matrix dimensions, ID and symbol accounting, absent and zero values, and extrema of TPM column sums. |
| [`audit.json`](results/audit.json) | Reconstructed cohort, matrix and paired prediction totals. The class-specific counts distinguish distinct sequences, pairs and genomic alleles. |
| [`source_audit.json`](results/source_audit.json) | GDC checksums verified, events and TPM cells re-read, transcript counts and read-depth checks. |
| [`software_validation.json`](results/software_validation.json) | Vendor test dimensions and numerical deviations. |
| [`descriptive_checks.json`](results/descriptive_checks.json) | Primary class, carrier and gene counts, burden and expression distributions, and overlap exclusions. `individual_pairs` counts the pair-by-carrier rows. |
| [`subsampling.json`](results/subsampling.json) | Population `N`, `SubsetSize`, fixed primary variant counts, expected number of primary variants retaining at least two carriers with source-gene expression ≥1 TPM, and the probability that neither primary class II variant retains both carriers. |

[Interpretation](FINDINGS.md) · [Reproduction and validation](REPRODUCE.md)
