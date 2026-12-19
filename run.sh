#!/usr/bin/env bash
# One checkout per run. Never run two full builds in the same cache.
set -euo pipefail
cd "$(dirname "$0")"
MAIN="${PYTHON_MAIN:-$PWD/.venv/bin/python}"
AFFINITY="${PYTHON_AFFINITY:-$PWD/.affinity/bin/python}"
export BRCA_CACHE="${BRCA_CACHE:-$PWD/.cache}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-$BRCA_CACHE/matplotlib}"
export PYTHONDONTWRITEBYTECODE=1
export PATH="$(dirname "$MAIN"):$PATH"
JOB_COUNT="${PREDICT_JOBS:-1}"
test -x "$MAIN" || { echo "Set up .venv first. See REPRODUCE.md." >&2; exit 2; }
step() {
    printf '\nRunning %s\n' "$1"
    "$MAIN" -u "src/$1" "${@:2}"
}
view_results() {
    step 13_evidence.py
    step 14_export.py
    step 15_figures.py
    step 17_specimens.py
    step 18_explorer.py
    step 22_sequence_recurrence.py "$@"
}
fetch_gdc_inputs() {
    if [[ "${GDC_OFFLINE:-0}" == 1 ]]; then
        step 02_fetch.py --offline
    else
        step 02_fetch.py
    fi
}
case "${1:-quick}" in
    quick)
        step test_methods.py
        view_results
        ;;
    audit)
        step test_methods.py
        step 16_audit.py
        ;;
    references)
        step 03_resources.py --reference-only
        step 16_audit.py --reference
        step 19_isoforms.py
        step 22_sequence_recurrence.py --reference
        ;;
    sources)
        fetch_gdc_inputs
        step 20_source_audit.py
        ;;
    rebuild)
        step 11_summarise.py
        view_results
        step 16_audit.py
        ;;
    full)
        test -x "$AFFINITY" || { echo "Set up .affinity first. See REPRODUCE.md." >&2; exit 2; }
        case "$JOB_COUNT" in 1|2|3|4) ;; *) echo "Choose PREDICT_JOBS from 1 to 4." >&2; exit 2;; esac
        case "${2:-}" in
          --fetch-academic-tools) step 03_resources.py --fetch-academic-tools ;;
          "") step 03_resources.py ;;
          *) echo "Optional flag for full runs is --fetch-academic-tools." >&2; exit 2 ;;
        esac
        step test_methods.py
        fetch_gdc_inputs
        step 04_variants.py
        step 05_expression.py
        step 06_annotation.py
        step 07_windows.py
        printf '\nRunning 08_affinity.py in the affinity environment\n'
        "$AFFINITY" -u src/08_affinity.py
        step 09_presentation.py --length 9
        if [[ "$JOB_COUNT" == 1 ]]; then
            step 09_presentation.py --length 15
        else
            awk -F '\t' '$2 == 15 {print $1}' results/batch_inputs.tsv |
                xargs -n 1 -P "$JOB_COUNT" "$MAIN" -u src/09_presentation.py --batch
        fi
        step 10_compare.py
        step 11_summarise.py
        step 12_model_checks.py
        view_results --reference
        step 16_audit.py --reference
        step 19_isoforms.py
        step 20_source_audit.py
        ;;
    *) echo "Choose quick, audit, references, sources, rebuild or full. See REPRODUCE.md." >&2; exit 2 ;;
esac
printf '\nCompleted %s\n' "${1:-quick}"
