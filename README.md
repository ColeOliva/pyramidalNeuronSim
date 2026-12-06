# L5 dendrite–soma coupling under candidate perturbations

## Research question

In the Hay et al. (2011) multicompartment L5b pyramidal-cell model, do
psychedelic-like and anesthetic-like perturbation scenarios change
dendrite–soma coupling in opposite directions? How robust are the results to
uncertainty in the mapping from a drug class to model parameters?

These are model perturbations, not simulations of drug pharmacokinetics or
claims that a drug has a single, established cellular mechanism. The direction
of an effect may be null or fragile; those outcomes are reportable findings.

## Predictions to test

- An anesthetic-like scenario may reduce coupling.
- A psychedelic-like scenario may preserve or increase coupling.
- Neither direction is assumed to be true. Report the fraction of the
  prespecified plausible parameter space supporting each direction, as well as
  null, opposite, and invalid outcomes.

## Evidence and interpretation

The Hay model was constrained against somatic and dendritic recordings and
reproduces back-propagating-action-potential-activated calcium spikes and
perisomatic firing. Suzuki et al. report that general anesthesia disrupts
distal-apical-dendrite-to-soma signaling in mouse L5 pyramidal neurons. This
motivates an anesthetic-like coupling hypothesis, but does not establish which
single-cell conductance change causes it.

Serotonin can suppress Kv7/M-current and excite a subset of mouse medial
prefrontal L5 projection neurons (Stephens et al., 2018). That is not equivalent
to demonstrating the same channel effect for psychedelic drugs. A 2023
bioRxiv preprint reports increased M-current and suppressed intrinsic firing
under psychedelic exposure; it is not peer reviewed. Accordingly, the
psychedelic-like M-current direction is unresolved here. Apical drive,
inhibition, Ih, and calcium changes are candidates to examine, not established
drug-to-parameter mappings.

See [`references.bib`](references.bib) and the evidence notes in each
configuration file. Keep direct experimental findings, model assumptions, and
analyst-selected uncertainty ranges distinguishable in all reports.

## Research sequence

1. **Establish provenance.** Select the specific Hay model set, record the
   upstream URL, immutable revision, file checksums, and license. Preserve
   upstream files unmodified.
2. **Reproduce the baseline.** Run the original somatic step, distal dendritic
   input/calcium-spike, and BAC protocols. Compare traces and measurable
   outcomes with the paper before introducing perturbations.
3. **Freeze the outcome definition.** Specify the stimulation locations,
   timing, intensities, recording site, response window, spike detection,
   calcium measure, and coupling calculation before examining perturbation
   results. Include a rule for zero or near-zero single-input responses.
4. **Validate the implementation.** Add tests for protocol construction,
   metric edge cases, and baseline behavior. Preserve canonical baseline
   outputs for regression checks.
5. **Specify perturbation hypotheses.** For every parameter, record its model
   variable, anatomical compartment, units, direction (including unresolved),
   evidence, uncertainty distribution and bounds, and rationale. Do not assign
   numerical bounds until justified and documented.
6. **Sweep and analyze.** Sample dose and parameter uncertainty jointly with
   a recorded method and seed. Report the sampling design, failed simulations,
   invalid physiology (including depolarization block), effect distributions,
   and sensitivity to individual assumptions.
7. **Compare with independent findings.** Distinguish qualitative agreement
   from validation; document disagreements and limitations.
8. **Package the rerun.** Pin the tested software environment and provide a
   single documented command only after the baseline and sweep are runnable.

## Repository layout

```text
models/hay2011/       Upstream model snapshot; preserve files byte-for-byte
src/                  Protocol, metric, effector, and sweep modules
configs/              Explicit, evidence-linked perturbation hypotheses
notebooks/            Validation and analysis notebooks
results/              Generated outputs and provenance metadata
tests/                Regression and edge-case tests
references.bib        Bibliographic records for cited research
```

The source modules and configs are intentionally scaffolds, not a runnable
simulation yet. In particular, the YAML files are marked `ready: false` and
leave quantitative bounds unset until the selected model variant and evidence
review justify them. Do not interpret the normalized scenario dose as a
physical drug concentration.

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

## Current status

Scaffold only. No Hay model files have been vendored, no environment has been
selected or pinned, and no simulations or effect sizes have been produced.
Next: select and checksum a model set, then reproduce its unmodified baseline.

## References

- Hay et al. (2011), model paper: <https://doi.org/10.1371/journal.pcbi.1002107>
- Hay et al. (2011), ModelDB entry 139653:
  <https://modeldb.science/139653>
- Larkum (2013): <https://doi.org/10.1016/j.tins.2012.11.006>
- Suzuki et al. (2020): <https://doi.org/10.1016/j.cell.2020.01.024>
- Stephens et al. (2018): <https://doi.org/10.3389/fncir.2018.00002>
- Ekins et al. (2023), bioRxiv preprint:
  <https://doi.org/10.1101/2023.10.20.563334>
