#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

fail() {
    echo "ERROR: $*" >&2
    exit 1
}

required_files=(
    create-toy-reference.sh
    run-index-smoke.R
    common.sh
    test-conda.sh
    test-apptainer.sh
    test-pak.sh
    run-all.sh
)

for file in "${required_files[@]}"; do
    [[ -f "$SCRIPT_DIR/$file" ]] || fail "missing $file"
done

for script in "$SCRIPT_DIR"/*.sh; do
    bash -n "$script"
done

Rscript -e 'parse(file = commandArgs(trailingOnly = TRUE)[[1]])' \
    "$SCRIPT_DIR/run-index-smoke.R" >/dev/null

rg -q 'r-mpaqt=2\.5\.1"' "$SCRIPT_DIR/test-conda.sh" ||
    fail "Conda test is not pinned to MPAQT 2.5.1"
rg -q -- '-c defaults' "$SCRIPT_DIR/test-conda.sh" ||
    fail "Conda package test does not explicitly enable defaults for r-gpboost"
rg -q -- '-c defaults' "$SCRIPT_DIR/test-pak.sh" ||
    fail "pak dependency environment does not explicitly enable defaults for r-gpboost"
rg -q 'library://csglab/mpaqt/mpaqt:2\.5\.1' "$SCRIPT_DIR/test-apptainer.sh" ||
    fail "Apptainer test is not pinned to the stable v2.5.1 image"
rg -Fq 'pak::pak("csglab/MPAQT")' "$SCRIPT_DIR/test-pak.sh" ||
    fail "pak test does not use the required installation command"
rg -q 'mpaqt_index\(' "$SCRIPT_DIR/run-index-smoke.R" ||
    fail "shared smoke test does not call mpaqt_index()"
rg -q 'packageVersion\("mpaqt"\).*2\.5\.1|2\.5\.1.*packageVersion\("mpaqt"\)' \
    "$SCRIPT_DIR/run-index-smoke.R" ||
    fail "shared smoke test does not verify MPAQT 2.5.1"

# A renamed repository must also update the installed-package identity check.
rg -Fq 'description[["RemoteRepo"]], "MPAQT"' "$SCRIPT_DIR/test-pak.sh" || fail "pak test expects the wrong GitHub repository"

# Catch stale native names before building the distribution packages.
symbols=$(rg -o '"_mpaqt_[[:alnum:]_]+"' "$SCRIPT_DIR/run-index-smoke.R") ||
    fail "shared smoke test does not check native routines"
while read -r symbol; do
    rg -Fq "{$symbol," "$SCRIPT_DIR/../../src/RcppExports.cpp" ||
        fail "$symbol is missing from the package registration table"
done <<< "$symbols"

echo "Installation smoke harness checks passed."
