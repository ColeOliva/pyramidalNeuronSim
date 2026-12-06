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
2. **Reproduce the baseline.** The Figure 4A BAC protocol has been run with
   NEURON 9.0.2. The runner compiles mechanisms and executes a temporary copy
   of the upstream HOC script, replacing GUI setup with `stdrun.hoc` and
   removing only GUI objects/plot calls. It preserves the model, stimuli,
   solver, and recording declarations. The resulting figure qualitatively
   matches the original ModelDB demo. Somatic step and distal-input-only
   protocols remain to be reproduced.
3. **Freeze the outcome definition.** Specify stimulation locations, timing,
   intensities, recording site, response window, spike detection, calcium
   measure, and coupling calculation before examining perturbation results.
   Include a rule for zero or near-zero single-input responses.
4. **Validate the implementation.** Add tests for protocol construction,
   metric edge cases, and baseline behavior. Preserve canonical baseline
   outputs for regression checks.
5. **Specify perturbation hypotheses.** For every parameter, record its model
   variable, anatomical compartment, units, direction (including unresolved),
   evidence, uncertainty distribution and bounds, and rationale. Do not assign
   numerical bounds until justified and documented.
6. **Sweep and analyze.** Sample dose and parameter uncertainty jointly with a
   recorded method and seed. Report the sampling design, failed simulations,
   invalid physiology (including depolarization block), effect distributions,
   and sensitivity to individual assumptions.
7. **Compare with independent findings.** Distinguish qualitative agreement
   from validation; document disagreements and limitations.
8. **Package the rerun.** Pin the tested software environment and provide a
   single documented command only after the baseline and sweep are runnable.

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

The BAC reproduction runner is executable. The coupling, effector, and sweep
modules and the drug-like configurations remain scaffolds. The YAML files are
marked `ready: false` and leave quantitative bounds unset until evidence
justifies them. Do not interpret normalized scenario dose as a physical drug
concentration.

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

The BAC baseline figure is reproduced and its output/trace/manifest files are
available locally under `results/bac_baseline/` (ignored by Git). No drug-like
perturbations, coupling metrics, uncertainty sweeps, or effect sizes have been
produced. The current NEURON run also reports an endpoint discrepancy:
`h.t=602.43 ms` for requested `tstop=600 ms`, with adaptive recording vectors
ending at 593.42 ms. The displayed BAC interval ends at 500 ms; investigate
this before analyzing responses near the simulation endpoint.
