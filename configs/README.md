# Perturbation configuration status

The YAML files are hypothesis records, not simulation-ready parameter sets.
Both set `ready: false`; model variables, quantitative ranges, and sampling
distributions remain unset intentionally.

Before setting `ready: true`, each parameter needs:

- a verified mapping to the selected model set and compartment;
- units and a clearly stated dose interpretation;
- direction and quantitative bounds, or an explicit unresolved direction;
- an evidence citation and a note distinguishing direct evidence from analogy;
- a documented uncertainty distribution and its justification.

Do not treat the `[0, 1]` scenario index as a physical concentration. If
plausible evidence supports multiple mechanisms or directions, represent them
as separate hypotheses or model scenarios rather than averaging them into an
unsupported point estimate.
