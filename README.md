# L5 dendrite–soma coupling under candidate perturbations

This project tests candidate psychedelic-like and anesthetic-like perturbations in the Hay et al. (2011) L5b pyramidal-cell model.
It asks whether these perturbations change dendrite–soma coupling, and whether the direction is robust to uncertain drug-to-model mappings.
Perturbations are hypotheses, not pharmacological predictions; no simulation results are available yet.

## Status

**Scaffold; baseline not yet reproduced.** The Hay model has not been vendored,
the environment is not pinned, and the source modules/configurations are not
yet runnable. No effect sizes or simulation findings are claimed.

## Quickstart

There is no run command yet. The next milestone is to select and checksum a
specific ModelDB variant, then reproduce its unmodified protocols. See
[`models/hay2011/README.md`](models/hay2011/README.md) and
[`docs/PROTOCOL.md`](docs/PROTOCOL.md).

## Results so far

These are literature observations that motivate the question, **not results
from this model**:

| Evidence | What the source reports | Relevance and limit |
|---|---|---|
| Anesthesia | [Suzuki and Larkum (2020)](https://doi.org/10.1016/j.cell.2020.01.024) report that anesthesia disrupts distal-apical-to-soma signaling in mouse L5 pyramidal neurons. | Supports testing reduced coupling; does not identify a specific conductance change as the cause. |
| Serotonin and Kv7/M-current | [Stephens et al. (2018)](https://doi.org/10.3389/fncir.2018.00002) report that Kv7-channel blockade reduces serotonin-driven excitation in a subset of mouse medial prefrontal L5 callosal projection neurons. | A serotonergic mechanism in a selected cell population, not evidence that psychedelic drugs suppress M-current. |
| Psychedelics and excitability | [Ekins et al. (2023), bioRxiv preprint](https://doi.org/10.1101/2023.10.20.563334) report suppressed intrinsic firing and increased spontaneous excitatory event frequency in prefrontal L5 neurons. XE-991 attenuated NBOH-induced spike adaptation and firing suppression at 1 and 10 μM, but not at 100 μM; their conductance model increased maximal M/Kv7 conductance. | A competing acute-excitability hypothesis. The M-current evidence is pharmacological and model-based, not a direct current measurement; the study does not measure dendrite–soma coupling or establish a parameter mapping for the Hay model. |

The anesthetic-like coupling hypothesis is better motivated by direct coupling
observations than the proposed psychedelic-like direction. Both remain to be
tested in this model; null or fragile outcomes are valid findings.

## Project question

In the Hay et al. (2011) multicompartment L5b pyramidal-cell model, do
psychedelic-like and anesthetic-like perturbation scenarios move dendrite–soma
coupling in opposite directions? How robust are the results to uncertainty in
the mapping from drug class to model parameters?

## Project contents

- [`src/`](src/): protocol, metric, effector, and sweep module scaffolds.
- [`configs/`](configs/): evidence-linked, not-yet-runnable hypotheses.
- [`models/hay2011/`](models/hay2011/): provenance instructions; upstream model
  files are not vendored yet.
- [`notebooks/`](notebooks/): validation and analysis guidance.
- [`results/`](results/): output manifest guidance; generated outputs are
  excluded from Git.
- [`tests/`](tests/): validation plan.
- [`references.bib`](references.bib): bibliographic records.
- [`docs/PROTOCOL.md`](docs/PROTOCOL.md): research sequence and reproducibility
  rules.

## References

- Hay et al. (2011), model paper: <https://doi.org/10.1371/journal.pcbi.1002107>
- Hay et al. (2011), ModelDB entry 139653: <https://modeldb.science/139653>
- Larkum (2013): <https://doi.org/10.1016/j.tins.2012.11.006>
- Suzuki and Larkum (2020): <https://doi.org/10.1016/j.cell.2020.01.024>
- Stephens et al. (2018): <https://doi.org/10.3389/fncir.2018.00002>
- Ekins et al. (2023), bioRxiv preprint: <https://doi.org/10.1101/2023.10.20.563334>
