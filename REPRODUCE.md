# Reproducing the TCGA-BRCA Analysis

The bundled verifier uses Python 3.11 or newer and the standard library. The [main branch](https://github.com/gmlc1225/brca-neoantigens) supports exploration and replotting. For an audit of every prediction use `brca-neoantigens-v1.0.0.zip` from [the release](https://github.com/gmlc1225/brca-neoantigens/releases/tag/v1.0.0). It includes the full research folder. Extract into a fresh location. Keep an untouched copy because reruns overwrite the relevant derived outputs.

## 1. Check the Files

If both release ZIPs and `SHA256SUMS.txt` are in one directory, run `shasum -a 256 -c SHA256SUMS.txt` there on macOS or `sha256sum -c SHA256SUMS.txt` on Linux. To check one ZIP separately, compare its SHA-256 with the corresponding line. Inside the extracted research folder, run either command.

```bash
python3 verify.py               # GitHub checkout, also checks any bulk files present
python3 verify.py --complete    # also require all 47 bulk files
```

The verifier checks bytes and SHA-256 against the [file manifest](release_manifest.tsv). Its coverage excludes the manifest itself, external caches and extra unlisted files. The hashes establish fidelity to this snapshot. They cannot validate the underlying biology. The separate [long-form export](LONG_TABLES.md) has its own checksums.

## 2. Start with the Offline Analysis

Use Python 3.12.16 for the tested environment. Run these commands from the root of a writable copy. Package installation needs a package index or local wheels.

```bash
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m pip check
bash run.sh quick
```

The default `quick` run executes nine regression tests and recreates the evidence summaries, recurrent long tables, figures, specimen checks, offline explorer and sequence-group analysis. It uses the included tables, without predictor installations or remote queries. Open `explorer.html` directly in a browser. The explorer contains aggregated evidence and omits specimen barcodes. Use the paired prediction tables for the stored score precision and the carrier tables for case-level traceability. Summary tables may round values.

With the **complete archive** and the same environment, choose the depth of verification.

| Command | What it checks or recreates | Additional inputs |
|---|---|---|
| `bash run.sh audit` | Test suite, event sets, both incidence matrices, every measured TPM median, matched RNA values, paired scores, rules and key result counts | None |
| `bash run.sh rebuild` | Rebuild the primary summaries and sensitivity runs from 46 comparison batches, rerun downstream views and the output audit | None |
| `bash run.sh references` | Verify or fetch GENCODE v36, reconstruct WT windows, compare self-match flags with the stored lists, review isoforms, cores and sequence redundancy | Three public reference files |
| `bash run.sh sources` | Verify or fetch the frozen GDC files and compare retained events and TPM values with the original data. Prefix the command with `GDC_OFFLINE=1` to use the GDC cache only. | 1,932 open GDC files |

The audit and rebuild modes need no GDC files, GENCODE download or prediction programs. An audit of saved model output tests the joins and calculations. To actually recompute predictions use `full`. The exhaustive reference search is part of step 07 in `full`. The `references` mode also rescans the sequences in the core and cross-locus analyses. The extra two-allele class II runs and the training overlap require the model files to regenerate.

## 3. Recompute from the Source Data

The tested host used macOS 27.3 on Apple silicon, Python 3.12.16, Apple Clang 21.0.0 and Perl 5.34.1. Use Bash, Perl, GNU-compatible `make`, a C compiler available as `gcc`, a C++17 compiler available as `c++`, `awk`, `xargs`, `tar` with bzip2, `unzip` and `curl` with `--retry-all-errors`. Linux wrapper selection is included but has not been tested on Linux. The two pip requirement files pin the installed package versions for the tested platform. A different architecture may need different wheels. Only the affinity step uses the second environment.

Budget about 12–15 GB of free disk for input files, environments, intermediate scores, outputs and temporary extraction. Allow more for multiple copies. The original GDC inputs alone occupy 4,129,927,679 bytes. A clean local replay with cached downloads and three class II processes took about 13 minutes before optional full long-format export. Network speed, CPU, memory and storage can materially change elapsed time.

1. Review the academic non-commercial terms at the software links below. Use the download option only if eligible and authorized. The research archive excludes all third-party predictor source, binaries, model weights, source publications and original GDC files.
2. Use a clean working directory and a short, private cache path without spaces or shell metacharacters. `BRCA_CACHE` defaults to `.cache` in this checkout. Keep each simultaneous run in a separate checkout and cache. Set `PYTHON_MAIN` and `PYTHON_AFFINITY` to absolute interpreter paths to override the defaults.
3. Install the main environment as above and then the affinity environment. The pipeline uses exact file UUIDs from the supplied manifests. It does not run discovery again.

```bash
python3.12 -m venv .affinity
.affinity/bin/python -m pip install -r requirements-affinity.txt
.affinity/bin/python -m pip check
export BRCA_CACHE="${BRCA_CACHE:-$PWD/.cache}"
PREDICT_JOBS=3 bash run.sh full --fetch-academic-tools
python3 verify.py --complete
```

If the three approved software archives are already available, place them under the names `I.zip`, `II.zip` and `PRIME.zip` in `BRCA_CACHE` and omit `--fetch-academic-tools`. This flag controls only the three academic archives. Their URLs and checksums are in [resources.tsv](provenance/resources.tsv). `PREDICT_JOBS` accepts 1–4, defaults to one and only parallelizes class II batches. GDC retrieval uses four workers by default.

For a cached replay use `GDC_OFFLINE=1 PREDICT_JOBS=3 bash run.sh full`. The `GDC_OFFLINE=1` setting disables GDC retrieval in both `full` and `sources`. It does not control downloads of reference files or predictor assets. For a fully offline replay, prepopulate all three GENCODE files, the academic archives and `mhcflurry-pan.tar.bz2` in the same cache, and the original UUID-named files in `dna/` and `rna/`. Missing public references and model archives can otherwise trigger downloads. Use `.venv/bin/python src/02_fetch.py --offline` to check just the cached GDC files.

### 3.1 Execution Order and Recovery

[run.sh](run.sh) defines the dependencies. The numbering separates original processing, model validation and subsequent checks.

* **01–03**. Discovery is optional. `.venv/bin/python src/01_catalogue.py --discover` writes an independent current snapshot under `BRCA_CACHE/discovery`. Comparing that directory with [provenance](provenance) exposes drift. The full run first checks the pinned references and predictor fixtures (03), then verifies the GDC download (02). Byte counts and MD5 values must match the catalogue. The public GDC source is [TCGA-BRCA](https://portal.gdc.cancer.gov/projects/TCGA-BRCA), release 46.0, queried 12 December 2026 UTC.
* **04–07**. Filter and deduplicate somatic calls, build the matrices, verify the transcript coordinates and generate windows. `batch_inputs.tsv` records a SHA-256 for each uncompressed input batch. No variant is split between batches of the same length.
* **08–12**. Estimate class I affinity, predict presentation and immunogenicity, join scores to each side of every pair, compute the primary results, then check overlaps and additional HLA specificities.
* **13–20 and 22**. Generate evidence tables, exports, plots, specimen analyses, the explorer and the sequence checks. Audit the inputs and outputs separately, including alternative transcripts and every TPM measurement. Steps 21 and 23 are optional distribution steps described below.

Check questionable GDC inputs with `GDC_OFFLINE=1 bash run.sh sources` or `.venv/bin/python src/02_fetch.py --offline` before an online run. The online GDC downloader can replace an invalid cached file after verifying a fresh copy against its recorded size and MD5. Existing reference or model archives with incorrect hashes stop the corresponding asset check. Keep suspect files for diagnosis and use a fresh cache for recovery. The workflow compares the vendor source trees with clean extractions and rebuilds the compiled targets. Reconcile changes in upstream content before proceeding. A failed run can leave outputs from different runs together. Rerun in a fresh working copy and check its hashes.

Differences in libraries, floating point, font rendering and compression may change byte hashes across platforms. For any mismatch, compare table keys, sizes, numerical deltas and decision flags before interpreting a result. Preserve the original manifest. Never re-index a differing copy simply to make a verification pass.

## 4. Optional Full Long-Format Export

From the complete archive or a completed full run, use the main environment. The first step writes per-batch WT and mutant rows. The second verifies the data against the paired tables, creates one gzip stream per class and reads each back.

```bash
export BRCA_CACHE="${BRCA_CACHE:-$PWD/.cache}"
.venv/bin/python src/14_export.py --scope full
.venv/bin/python src/21_long_tables.py
```

Look under `$BRCA_CACHE/long-joined/` for `neoantigens_I.tsv.gz`, `neoantigens_II.tsv.gz` and `long_checksums.tsv`. See the [46-field schema and streaming example](LONG_TABLES.md). To reconstruct both ZIPs and their external checksum file from the verified research folder and these tables, use `.venv/bin/python src/23_package.py --output ../rebuilt-release` with a fresh destination. The separate `--index` option regenerates the file inventory for a maintainer preparing a new version. It is unnecessary for verification.

## 5. Software and Validation Record

The local models and reference files were obtained on 12 December 2026 UTC. The archived workflow runs the predictors locally with peptide sequences, class II context strings where applicable and fixed HLA lists. The predictor inputs contain no specimen identifiers.

| Model | Exact source | Local check |
|---|---|---|
| [MixMHCpred 3.0](https://github.com/GfellerLab/MixMHCpred/tree/c29e4db17abe6266bfee72750efb713459540d18) | [Tadros et al.](https://doi.org/10.1186/s13073-025-01450-8) | 1,000 vendor rows |
| [PRIME 2.1](https://github.com/GfellerLab/PRIME/tree/7b18d4e11042141e7102f7c69be2b0e03d138dab) | [Schmidt et al.](https://doi.org/10.1016/j.xcrm.2021.100194) and [Gfeller et al.](https://doi.org/10.1016/j.cels.2022.12.002). PRIME was compiled locally and run with a separately obtained MixMHCpred 3.0. | 146 vendor rows |
| [MixMHC2pred 2.0.2](https://github.com/GfellerLab/MixMHC2pred/releases/tag/v2.0.2.2) | [Racle et al. 2019](https://doi.org/10.1038/s41587-019-0289-6) and [2023](https://doi.org/10.1016/j.immuni.2023.03.009), compiled locally from the retagged archive | 500 vendor rows |
| [MHCflurry 2.3.0](https://github.com/openvax/mhcflurry/releases/tag/2.3.0) | [O’Donnell et al. 2018](https://doi.org/10.1016/j.cels.2018.05.014) and [2020](https://doi.org/10.1016/j.cels.2020.06.010) · [Release notes](https://github.com/openvax/mhcflurry/blob/2.3.0/RELEASE_NOTES_2.3.0.md). Only the selected pan-allele affinity ensemble was used. | 1,495 same-model API comparisons |

The [vendor checks](results/software_validation.json) reproduced all numeric fixture values exactly on this machine. The acceptance tolerances in [03](src/03_resources.py) are `rtol=1e-5` and `atol=1e-5`. Vendor C++ compilation emitted warnings including variable-length arrays and deprecated `sprintf` calls in PRIME. The upstream code was left unchanged.

MHCflurry used [models_class1_pan.selected.20260928.tar.bz2](https://github.com/openvax/mhcflurry/releases/download/2.3.0/models_class1_pan.selected.20260928.tar.bz2), SHA-256 `cad3f90a84ef532b72758c00e98513421de3a74d2e0c81bfe1c3de46565d05ef`. The archive's `info.txt` reports `mhcflurry 2.3.1rc3` for model creation. Inference used MHCflurry 2.3.0 with automatic device selection, three PyTorch CPU threads, seed 123 and a batch size of 2,048 peptides. The original run did not record which device MHCflurry selected. The [per-allele checks](results/affinity_checks.tsv) compared 13 approximately evenly spaced peptide indices per batch and allele with the Cartesian API. The largest absolute relative difference was 1.453 × 10⁻⁶. These tests check implementation consistency without measuring biological accuracy.

An [independent parser](src/20_source_audit.py) recounted all 88,233 MAF records, checked their vial identifiers, reconciled the 54,814 retained events and selected annotations with the source, and checked all 58,536,900 released TPM measurements against the STAR files at 0.0001 TPM precision. The [output audit](results/audit.json) accounts for 4,800,041 paired comparisons. All evaluated source annotations resolved, and the [exclusion ledger](results/excluded_windows.tsv) retains the unscorable windows. See [Findings](FINDINGS.md) for the biological limits of the evidence.

### 5.1 Required Software Acknowledgements

The MixMHCpred (version 3.0) program was made available through the generosity of Ludwig Institute for Cancer Research Ltd.

The PRIME (version 2.1) program was made available through the generosity of Ludwig Institute for Cancer Research Ltd.

The MixMHC2pred (version 2.0) program was made available through the generosity of Ludwig Institute for Cancer Research Ltd.

Use of these programs is subject to the respective upstream terms. The analysis code and outputs do not grant rights to redistribute the programs.

## Version record

Version 1.0.0 is the first release of this consolidated repository. Version numbering starts again here. The previous repository used the same address and included an earlier release called v1.0.0. Use the `SHA256SUMS.txt` supplied with this release to distinguish the downloads.

The 113 files under `results/` and the four files under `provenance/` are byte-for-byte identical to those in the previous repository’s final release, v1.0.3. The documentation and packaging metadata changed. Both archives have new checksums. The [analysis plan](analysis_plan.md#original-plan) includes the earlier wording so it can be checked without access to the previous repository.

The data retrieval date is 12 December 2026. The fixed ZIP entry date of 19 December 2026 supports reproducible packaging. Neither the ZIP date nor the new repository’s creation date measures the duration of the research.
