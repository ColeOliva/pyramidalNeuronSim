# L5 dendrite–soma coupling under candidate perturbations

This project tests candidate psychedelic-like and anesthetic-like perturbations in the Hay et al. (2011) L5b pyramidal-cell model.
It asks whether these perturbations change dendrite–soma coupling, and whether the direction is robust to uncertain drug-to-model mappings.
The Figure 4A BAC protocol reproduces three somatic spikes with a distal apical response; drug-like perturbations have not been simulated.

## Status

**Baseline reproduced; perturbation study not started.** ModelDB 139653 is
pinned to a revision with checksums. The BAC environment is dependency-pinned
and tested on Ubuntu 26.04 WSL2 with Python 3.14.4; the coupling, effector, and
sweep modules/configurations remain scaffolds.

## Quickstart

In Ubuntu/WSL, install the compiler and venv support once:

```bash
sudo apt update
sudo apt install -y g++ make python3-venv
```

From the repository root in WSL, reproduce the baseline figure:

```bash
bash scripts/run_bac.sh
```

The script creates a pinned Python environment if needed, compiles mechanisms
in a temporary copy, and writes the figure, traces, and run manifest to
`results/bac_baseline/`. The upstream ModelDB snapshot stays unchanged. See
[`models/hay2011/README.md`](models/hay2011/README.md) and
[`docs/PROTOCOL.md`](docs/PROTOCOL.md).

## Results so far

### Baseline simulation

The ModelDB Figure 4A BAC protocol ran with NEURON 9.0.2 and the
`L5PCbiophys3` model:

- Three somatic threshold crossings were recorded at 297.94, 307.65, and
  325.69 ms.
- Distal apical voltage at 620 μm peaked at +6.42 mV during 300–350 ms.
- The voltage traces qualitatively match the upstream ModelDB Figure 4A demo
  image. This is a baseline reproduction, not evidence about drug-like
  perturbations.
- The run requested `tstop=600 ms`; NEURON reported `h.t=602.43 ms`, while the
  adaptive recording vectors ended at 593.42 ms. The plotted window ends at
  500 ms, but endpoint behavior needs investigation before relying on late-run
  measurements.

The figure, raw traces, and run manifest are generated locally in the
Git-ignored `results/bac_baseline/` directory. They are not committed.

### Literature context

These observations motivate the question, **not results from the Hay model**:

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
- [`models/hay2011/`](models/hay2011/): pinned ModelDB snapshot and checksums.
- [`src/reproduce_bac.py`](src/reproduce_bac.py): headless baseline runner.
- [`scripts/run_bac.sh`](scripts/run_bac.sh): WSL setup and run command.
- [`requirements-bac.txt`](requirements-bac.txt): pinned baseline environment.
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
