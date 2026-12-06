# Generated results

Simulation tables and figures belong here locally and are excluded from Git.
The first baseline BAC run writes `bac_fig4a.png`, `bac_fig4a_traces.csv`, and
`bac_fig4a_run.json` to `results/bac_baseline/`. The JSON records the pinned
ModelDB revision, source HOC checksum, software versions, observed spike
times, and output checksums.

For each run, retain a machine-readable manifest alongside outputs containing
at least: run ID, model-set identifier and source revision, configuration
snapshot or hash, dose, sampled parameter values, sampling method and seed,
software versions, protocol version, outcome definitions, run status, and
failure or invalid-physiology reason.

Do not drop failed simulations silently. Store a separate status/reason for
failed or physiologically invalid runs so denominators and robustness summaries
remain auditable.
