# Notebooks

Use notebooks for baseline validation figures and analysis, not as the only
record of simulation logic. Keep reusable protocols, metrics, and sweep code in
`src/`. Record input model-set identity, configuration, random seed, software
environment, and generated output paths in each notebook. Clear stale outputs
before committing and ensure figures can be regenerated from tracked code and
documented inputs.
