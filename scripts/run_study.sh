#!/usr/bin/env bash
set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
venv="${HOME}/.venv-neuron-bac"
workers="${WORKERS:-6}"
seed="${SEED:-20261218}"
n_samples="${N_SAMPLES:-8}"

if [[ ! -x "${venv}/bin/python" ]]; then
    python3 -m venv "${venv}"
fi

"${venv}/bin/python" -m pip install -r "${repo_root}/requirements-bac.txt"

cd "${repo_root}"
echo "=== [1/3] Baseline protocol suite ==="
"${venv}/bin/python" -m src.protocols --output-dir results/baseline_validation

echo "=== [2/3] Validation test suite (30 tests) ==="
"${venv}/bin/python" -m unittest discover -s tests -v

echo "=== [3/3] Exploratory uncertainty sweep ==="
"${venv}/bin/python" -m src.sweep \
    --dose-levels 0.0 0.25 0.5 0.75 1.0 \
    --n-samples "${n_samples}" \
    --seed "${seed}" \
    --workers "${workers}" \
    --output-dir results/exploratory_sweep
