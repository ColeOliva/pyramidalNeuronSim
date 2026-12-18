# Research and reproducibility protocol

## Scope and interpretation

The project tests whether candidate psychedelic-like and anesthetic-like
parameter perturbations move dendrite–soma coupling in opposite directions in
the Hay et al. (2011) multicompartment L5b pyramidal-cell model, and whether
those directions are robust to uncertainty in the mapping from drug class to
model parameters.

The perturbations are hypotheses about mechanisms, not measured drug effects,
concentrations, receptor occupancies, or validated pharmacological models. Do
not assume opposite directions. A null, opposite, fragile, or invalid result is
reportable. Keep direct experimental observations, cross-study analogies,
model assumptions, and analyst-selected uncertainty ranges distinguishable.

## Evidence notes

- **Hay et al. (2011):** experimentally constrained L5b models that reproduce
  perisomatic firing and active dendritic properties, including BAC firing.
  ModelDB entry 139653 contains several parameter sets; select and identify a
  specific set before simulation.
- **Suzuki and Larkum (2020):** reports anesthesia-related disruption of
  distal-apical-to-soma signaling in mouse L5 pyramidal neurons. This supports
  an anesthetic-like coupling hypothesis, but it does not identify increased
  inhibition, Ih modulation, or calcium-conductance changes as the cause.
- **Stephens et al. (2018):** reports 5-HT-evoked firing increases in a selected
  subset of mouse medial prefrontal L5 callosal/commissural projection neurons.
  Kv7 blockade with XE991 reduced the serotonergic excitation, and the paper
  also identifies additional calcium-sensitive/calcium-permeable cation and
  afterdepolarization mechanisms. This is evidence about serotonin in that
  neuronal subpopulation, not psychedelic exposure or the Hay model.
- **Ekins et al. (2023):** the cited DOI resolves to a bioRxiv preprint, labeled
  as not peer reviewed in the PMC record. It reports reduced intrinsic firing,
  increased spontaneous EPSC frequency, and pharmacological evidence that
  Kv7/M-current contributes to some NBOH-related firing changes: XE991
  attenuated spike-frequency adaptation and firing suppression at 1 and
  10 μM, but did not prevent suppression at 100 μM. Its conductance model
  increases maximal M/Kv7 conductance to reproduce observations. This is
  pharmacological and model-based support for M-current involvement, not a
  direct measurement of psychedelic-induced M-current in the Hay model. Its
  experiments do not establish altered distal tuft drive or dendrite–soma
  coupling.

See [`../references.bib`](../references.bib) for bibliographic records and
[`../configs/`](../configs/) for the current, deliberately non-quantitative
hypotheses.

## Research sequence

1. **Establish provenance.** Completed for the baseline: ModelDB 139653,
   revision `50a4aab3ce5c295ad16a134c5d9261b7cc3fbe58`, and the `L5PCbiophys3`
   model set are recorded in [`../models/hay2011/README.md`](../models/hay2011/README.md).
   A SHA-256 manifest covers the 54 upstream files; the archive has no explicit
   license file, so no license is inferred.
2. **Reproduce the baseline.** Completed for both `BAC_firing.hoc` and
   `Step_current_firing.hoc` with NEURON 9.0.2 (`L5PCbiophys3` + `cell1.asc`).
   [`../src/reproduce_bac.py`](../src/reproduce_bac.py) runs a temporary copy
   of the upstream Figure 4A HOC script (removing only GUI/plot calls).
   [`../src/protocols.py`](../src/protocols.py) loads the pinned snapshot
   directly in Python with external SHA-256-cached MOD compilation, reproduces
   all four `BAC_firing.hoc` modes (`BAP`, `EPSP`, `CaBurst`, `BAC`) and all
   three `Step_current_firing.hoc` presets (`0.619`, `0.793`, `1.507 nA`), and
   resolves the upstream `CVode` endpoint overshoot via `cvode.event(tstop)`
   plus exact solved-state endpoint appending (`cvode_exact_tstop`). Parity
   checks match the upstream `BAC` manifest and headless
   `Step_current_firing.hoc` (`0.793 nA`) bit-for-bit on spike times and
   interior peaks; sequential in-process runs match fresh-process runs.
3. **Freeze the outcome definition.** Completed (`METRIC_SPEC_VERSION = "1.0.0"`)
   in [`../src/metrics.py`](../src/metrics.py) and frozen below **before** any
   drug-like perturbation simulations have been executed.
4. **Validate the implementation.** Completed for baselines and metrics in
   [`../tests/test_metrics.py`](../tests/test_metrics.py) (13 pure-NumPy unit
   and baseline CSV regression tests) and
   [`../tests/test_protocols.py`](../tests/test_protocols.py) (7 upstream HOC
   parity, NEURON baseline regression, and sequential-run isolation tests).
   All 20 tests pass in WSL (`python -m unittest discover -s tests -v`).
   Deterministic sampling and manifest tests will be added alongside
   `effectors.py` and `sweep.py`.
5. **Specify perturbation hypotheses.** Completed (`schema_version: "1.0.0"`,
   `ready: true`) in [`../configs/psychedelic_like.yaml`](../configs/psychedelic_like.yaml)
   and [`../configs/anesthetic_like.yaml`](../configs/anesthetic_like.yaml),
   implemented and validated in [`../src/effectors.py`](../src/effectors.py).
   Competing directions (`Im` down vs up, `Ih` down vs up) are kept as
   separate scenarios; `dendritic_inhibition` uses a built-in `SEClamp` tonic
   shunt at `-72.0 mV` and `apical_excitatory_drive` uses a built-in `IClamp`
   tonic distal proxy at `620 μm` (leaving `models/hay2011/` untouched). All
   bounds are labeled `analyst_selected_exploratory_sensitivity`. Zero-dose
   identity and physical mechanism behavior are verified in
   [`../tests/test_effectors.py`](../tests/test_effectors.py).
6. **Sweep and analyze.** Completed exploratory sweep (`seed=20261218`,
   `dose_levels=[0.0, 0.25, 0.5, 0.75, 1.0]`, `n_samples=8` per non-zero dose,
   stratified-dose LHS, `include_caburst=True`, `workers=6`) via
   [`../src/sweep.py`](../src/sweep.py). All 330 4-protocol sets completed
   (`status_counts = {"valid": 330}`, zero dropped runs). Outputs, manifest,
   and three plots are written to Git-ignored `results/exploratory_sweep/`.
7. **Compare with independent findings.** Completed in
   [`FINDINGS.md`](FINDINGS.md), distinguishing qualitative agreement from
   validation, documenting tensions (`Ih` decrease, `Im` increase, and tonic
   drive saturation), and listing model limitations.
8. **Package the rerun.** Completed in
   [`../scripts/run_study.sh`](../scripts/run_study.sh) with exact pinned
   dependencies in [`../requirements-bac.txt`](../requirements-bac.txt)
   (verified with `bash -n` and `pip install --dry-run`; all 54 ModelDB files
   pass SHA-256 verification).

## Frozen outcome definition (v1.0.0)

Locked in [`../src/metrics.py`](../src/metrics.py) (`METRIC_SPEC_VERSION = "1.0.0"`)
before running any perturbation sweeps. Any later revision requires a version
bump and documented justification.

### Protocol and recording geometry

- **Stimulus triad (matched per cell parameter set):** `BAP` (1.9 nA, 5 ms
  somatic pulse at `295 ms`), `EPSP` (0.5 nA `epsp`, `tau0=0.5 ms`,
  `tau1=5.0 ms`, `onset=300 ms` at max-diam `apic` near `620 μm`:
  `apic[36](0.9723)`, `617.35 μm`), and `BAC` (both paired with `BACdt=5 ms`).
  `CaBurst` (`3× EPSP`, `1.5 nA`, no somatic pulse) is included as a secondary
  pure-dendritic transfer probe.
- **Recording sites:** `soma[0](0.5)`, proximal apical (`~400 μm`:
  `apic[36](0.0753)`, `390.96 μm`), canonical distal apical (`~620 μm`:
  `apic[36](0.9723)`, `617.35 μm`), and passive hot-zone observer (`~785 μm`:
  `apic[51](0.4468)`, `776.87 μm`, inside `L5PCbiophys3`'s `685–885 μm`
  `Ca_HVA`/`Ca_LVAst` hot zone). Intracellular `[Ca²⁺]` (`cai`) is recorded
  passively at the soma, `620 μm`, and `785 μm` sites.
- **Solver & endpoint handling:** `CVode` (`v_init=-80 mV`, `tstop=600 ms`)
  with `cvode_exact_tstop` (`cvode.event(tstop)` plus exact post-run state
  appended at `tstop` when `tvec[-1] < h.t`, flagged via
  `endpoint_appended: true`).
- **Time windows:** pre-stimulus spike check `[100, 290) ms`, baseline rest
  `[200, 290) ms`, spike window `[285, 400] ms`, response integral/plateau
  window `[295, 400] ms`, late post-response check `[450, 600] ms`, terminal
  rest check `[550, 600] ms`. All window boundaries and threshold crossings are
  linearly interpolated on the adaptive `CVode` grid.
- **Spike detection:** upward crossing of `0.0 mV` with a `2.0 ms` refractory
  lockout (`APCount` at `-10.0 mV` is kept separately in `run_step_protocol`
  for upstream `Step_current_firing.hoc` parity).

### Unbiased metric suite

No single ratio defines coupling; additive, continuous, directional, and
calcium readouts are reported together to prevent ratio blow-up and
baseline-excitability confounding:

- **Co-primary additive synergy (zero-safe):**
  - `delta_spike_synergy = N_BAC - (N_BAP + N_EPSP)`
  - `delta_soma_depol_area_mV_ms = A_soma,BAC - (A_soma,BAP + A_soma,EPSP)`
  - `delta_distal_depol_area_mV_ms = A_dist,BAC - (A_dist,BAP + A_dist,EPSP)`
    (plus `delta_hotzone_depol_area_mV_ms` at `~785 μm`), where `A` is the exact
    trapezoidal integral of `max(V(t) - V_rest, 0)` over `[295, 400] ms`.
- **Always-reported single-input baselines & confound flag:** raw `N_BAP`,
  `N_EPSP`, `N_BAC`, and `CaBurst` spike count/area/plateau. When
  `N_BAP != 1` or `N_EPSP != 0`, `flags` includes
  `"single_input_baseline_shifted"` (informational flag, not an exclusion).
- **Secondary directional transfer (pairing-free):** `epsp_transfer_ratio`
  (soma `ΔV_peak` / distal `ΔV_peak` in `EPSP`) and `bap_invasion_ratio`
  (distal `ΔV_peak` / soma `ΔV_peak` in `BAP`).
- **Secondary distal regenerative & calcium synergy:** `delta_distal_peak_boost_mV`,
  `delta_distal_plateau_dur_ms` (total interpolated time `>= -30 mV`),
  hot-zone equivalents, and `delta_*_cai_integral_mM_ms` (positive `[Ca²⁺]`
  area above baseline).
- **Guarded normalized ratios & zero/near-zero rules:** returned as `None`
  with an explanatory entry in `metric_notes` whenever a denominator falls
  below its threshold:
  - `spike_synergy_ratio`: requires `N_BAP + N_EPSP >= 1`.
  - `*_area_synergy_index`: requires `A_BAP + A_EPSP >= 50.0 mV·ms`.
  - `epsp_transfer_ratio`: requires distal `ΔV_peak >= 1.0 mV`.
  - `bap_invasion_ratio`: requires somatic `ΔV_peak >= 10.0 mV`.

### Uniform validity gating

Every run is classified as `"valid"`, `"invalid_physiology"`, or
`"solver_failure"` with explicit `reasons` (finite raw measurements are still
retained for `invalid_physiology` runs):

- `solver_failure`: missing/non-finite/non-monotonic traces or missing
  `[200, 400] ms` coverage.
- `invalid_physiology`: somatic rest outside `[-100, -55] mV`, any spike in
  `[100, 290) ms` (`pre_stim_spontaneous_firing`), somatic `V >= -40 mV`
  continuously for `>= 50 ms` or terminal `[550, 600] ms` mean `>= -40 mV`
  (`depolarization_block`), or `>= 2` spikes in `[450, 600] ms`
  (`post_stim_runaway_firing`).

## Repository layout

```text
models/hay2011/       Upstream model snapshot; preserve files byte-for-byte
src/                  BAC runner plus protocol, metric, effector, and sweep modules
configs/              Explicit, evidence-linked perturbation hypotheses
notebooks/            Validation and analysis notebooks
results/              Generated outputs and provenance metadata
tests/                Regression and edge-case tests
scripts/              Baseline run command
requirements-bac.txt   Pinned baseline Python dependencies
references.bib        Bibliographic records for cited research
docs/PROTOCOL.md      Research sequence and reproducibility protocol
```

The baseline protocol runners (`reproduce_bac.py`, `protocols.py`), frozen
`v1.0.0` coupling metrics (`metrics.py`), validated perturbation configs
(`configs/*.yaml`), effector loader/applier (`effectors.py`), and LHS sweep
runner (`sweep.py`) are implemented and tested (30/30 passing). The first
exploratory sweep is complete (`results/exploratory_sweep/`, ignored by Git).
Do not interpret normalized scenario dose as a physical drug concentration.

## Reproducibility and data handling

- Record upstream revision and SHA-256 checksums before using model files.
- Never edit files copied from ModelDB; keep adaptations in `src/` and document
  every change to the simulation protocol.
- Record software versions, platform, model-set identifier, configuration
  snapshot, sampling method, and random seed with each run.
- Preserve failed runs and failure reasons in the run manifest rather than
  silently dropping them.
- Keep generated result tables out of version control; commit code, configs,
  notebooks, and concise summaries needed to reproduce and interpret them.
- Do not use a result to tune the metric, protocol, or uncertainty bounds that
  produced it. Version and document any later changes.

## Current milestone

All protocol steps (**1–8**) are complete:

- ModelDB 139653 snapshot verified unchanged via SHA-256.
- All baseline protocols reproduced with exact `tstop` endpoints
  (`cvode_exact_tstop`) and verified against upstream HOC scripts.
- Coupling metrics frozen (`METRIC_SPEC_VERSION = "1.0.0"`) before perturbations.
- 30/30 unit, parity, effector, and smoke tests pass.
- Exploratory sweep completed (`330/330` valid 4-protocol sets, `1,320` NEURON
  runs, `seed = 20261218`).
- Literature comparison, limitations, and provenance recorded in
  [`FINDINGS.md`](FINDINGS.md).
- Single-command rerun packaged in
  [`../scripts/run_study.sh`](../scripts/run_study.sh) with pinned
  [`../requirements-bac.txt`](../requirements-bac.txt).
