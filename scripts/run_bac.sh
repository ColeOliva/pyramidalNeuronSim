#!/usr/bin/env bash
set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
venv="${HOME}/.venv-neuron-bac"

if [[ ! -x "${venv}/bin/python" ]]; then
    python3 -m venv "${venv}"
fi

"${venv}/bin/python" -m pip install -r "${repo_root}/requirements-bac.txt"
exec "${venv}/bin/python" "${repo_root}/src/reproduce_bac.py" "$@"
