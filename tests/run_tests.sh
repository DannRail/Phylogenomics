#!/usr/bin/env bash
# Build the synthetic test set, run the whole pipeline on it, then check it with pytest.
# Usage: tests/run_tests.sh [extra snakemake args, e.g. --keep-going]
set -euo pipefail
cd "$(dirname "$0")/.."
export PATH="$(conda info --base)/envs/phylo/bin:$PATH"
export PHYLO_TESTDIR="${PHYLO_TESTDIR:-$HOME/phylo_test}"
[ "$(uname -sm)" = "Darwin arm64" ] && export CONDA_SUBDIR=osx-64   # D11

rm -rf "$PHYLO_TESTDIR"
python3 tests/make_testset.py
snakemake -s "$PWD/workflow/Snakefile" -d "$PHYLO_TESTDIR" --cores 4 --sdm conda "$@"
python3 -m pytest -v tests/test_pipeline.py
