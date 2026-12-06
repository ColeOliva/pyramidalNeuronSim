# Hay et al. (2011) model snapshot

## Selected baseline

- **ModelDB accession:** 139653
- **ModelDB repository:** <https://github.com/ModelDBRepository/139653>
- **Upstream revision:** `50a4aab3ce5c295ad16a134c5d9261b7cc3fbe58`
- **Retrieved:** 2026-12-05
- **BAC protocol:** `simulationcode/BAC_firing.hoc`
- **Model variant:** `models/L5PCbiophys3.hoc`, the paper's model constrained
  for both BAC firing and perisomatic step-current firing (Figure 4).
- **Reference demo image:** `screenshot1.png` from the same upstream revision.

The archive is stored unmodified in
[`139653-50a4aab3ce5c295ad16a134c5d9261b7cc3fbe58/`](139653-50a4aab3ce5c295ad16a134c5d9261b7cc3fbe58/).
File-level SHA-256 checksums are recorded in
[`MODELDB_139653_SHA256SUMS.txt`](MODELDB_139653_SHA256SUMS.txt). The selected
BAC HOC protocol uses a 1.9 nA, 5 ms somatic pulse and a distal EPSP-like input
at 620 μm with a 5 ms delay; the model records voltage at the soma, proximal
apical dendrite, and distal apical dendrite.

## Provenance and license

The downloaded archive is pinned to the revision above; no local edits have
been made inside it. The upstream archive contains no explicit license file.
Do not infer a license or redistribute the model separately without checking
the ModelDB terms and the original authors' conditions. Keep local adapters,
compiled mechanisms, and generated outputs outside the snapshot.

## Running

The original ModelDB instructions use `nrnivmodl` (Linux/Unix) or `mknrndll`
(Windows/macOS), then launch `init.hoc` to open its demonstration panel. The
project's reproducible baseline runner is
[`../../scripts/run_bac.sh`](../../scripts/run_bac.sh). From Ubuntu/WSL, install
`g++`, `make`, and `python3-venv`, then run `bash scripts/run_bac.sh` from the
repository root. The pinned environment and simulation summary are documented
in the top-level README. The runner leaves this upstream snapshot unchanged.
