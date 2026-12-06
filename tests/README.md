# Validation plan

Add focused tests as behavior is implemented:

- protocol construction and timing against the selected upstream scripts;
- spike detection, calcium response, coupling calculation, and zero-response
  edge cases against the prespecified metric definition;
- deterministic sampling and run-manifest completeness for fixed seeds;
- baseline regression checks against saved reference outputs.

The original model's baseline reproduction is the gate before adding drug-like
perturbations.
