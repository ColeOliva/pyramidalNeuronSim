# L5 dendrite–soma coupling under candidate perturbations

![Side-by-side real NEURON BAC firing comparison: baseline, anesthetic decoupling, psychedelic Im decrease, and tonic background drive saturation](assets/bac_comparison.gif)

This project tests candidate psychedelic-like and anesthetic-like perturbations in the Hay et al. (2011) L5b pyramidal-cell model.
It asks whether these perturbations change dendrite–soma coupling, and whether the direction is robust to uncertain drug-to-model mappings.

## Interactive Neuron Explorer

Launch the standalone 3D-projected, real-NEURON replay viewer locally (uses precomputed `642`-segment `cell1.asc` simulations across all 10 scenarios, 5 doses, and 4 modes — zero backend required).

**Start (from the repository root):**

```bash
# WSL / Linux / macOS (use 8080 if 8000 is already in use)
python3 -m http.server 8080 --directory docs/viz
```

```powershell
# Windows PowerShell (no WSL required once docs/viz/ is generated)
python -m http.server 8080 --directory docs/viz
```

Then open **http://localhost:8080/** in your browser. Controls include scenario toggles (`Baseline`, `Anesthetic`, `Psychedelic`), `BAC / BAP / EPSP / CaBurst` protocol mode switches, dose slider, drag-to-rotate 3D arbor, trunk zoom, play/pause (`Space`), speed (`0.25×–2×`), click-to-scrub oscilloscope, ghost baseline overlay, and live `v1.0.0` metric cards.

**Stop:**

- If running in a foreground terminal: press **`Ctrl+C`**.
- If running in the background:

```bash
# WSL / Linux / macOS
pkill -f "http.server 8080"
```

```powershell
# Windows PowerShell (if started via WSL)
wsl pkill -f "http.server 8080"
```

**Public hosting (GitHub Pages):** in repository **Settings → Pages**, set the source to branch `main` and folder `/docs`, then share `<your-pages-url>/viz/`.

To regenerate the viewer bundle and hero GIF from NEURON in WSL:

```bash
~/.venv-neuron-bac/bin/python -m src.export_viz_data --out-dir docs/viz --workers 6
~/.venv-neuron-bac/bin/python -m src.render_hero_gif
```

## Status

**Study pipeline complete (Steps 1–8); exploratory sweep finished (330/330 valid sets; 1,320 NEURON runs).**
ModelDB 139653 is pinned to a revision with verified checksums. All baseline
protocols, frozen `v1.0.0` metrics, validated scenarios, 30/30 tests, and a
single-command rerun script ([`scripts/run_study.sh`](scripts/run_study.sh))
are complete. See [`docs/FINDINGS.md`](docs/FINDINGS.md) for the full
comparison and limitations: in these exploratory scenarios, psychedelic-like and
anesthetic-like perturbations do **not** move dendrite–soma coupling in simple,
robust opposite directions.

## Quickstart

In Ubuntu/WSL, install the compiler and venv support once:

```bash
sudo apt update
sudo apt install -y g++ make python3-venv
```

To reproduce the entire study (baseline suite + 30 tests + 330-set sweep +
plots + manifests) in a single WSL command:

```bash
bash scripts/run_study.sh
```

Or run individual stages directly:

```bash
bash scripts/run_bac.sh
```

To run the full baseline protocol suite (`BAP`, `EPSP`, `CaBurst`, `BAC`, and
`Step_current_firing.hoc` presets) with cached MOD compilation and exact
`tstop` recording:

```bash
~/.venv-neuron-bac/bin/python -m src.protocols --output-dir results/baseline_validation
```

To run the validation test suite (30 tests covering signal math, validity
gates, zero-response guards, upstream HOC parity, NEURON baseline regression,
effector identity/physics, sweep LHS determinism, and manifest completeness):

```bash
~/.venv-neuron-bac/bin/python -m unittest discover -s tests -v
```

To reproduce the exploratory sweep (330 4-protocol sets across 10 scenarios,
`seed=20261218`, ~95 s on 6 workers):

```bash
~/.venv-neuron-bac/bin/python -m src.sweep --dose-levels 0.0 0.25 0.5 0.75 1.0 --n-samples 8 --seed 20261218 --workers 6 --output-dir results/exploratory_sweep
```

The upstream runner compiles mechanisms in a temporary copy and writes the
figure, traces, and run manifest to `results/bac_baseline/`. The ModelDB
snapshot stays unchanged. See [`models/hay2011/README.md`](models/hay2011/README.md)
and [`docs/PROTOCOL.md`](docs/PROTOCOL.md).

## Results so far

### Baseline simulation

All upstream `BAC_firing.hoc` modes and `Step_current_firing.hoc` presets were
reproduced with NEURON 9.0.2 and `L5PCbiophys3` + `cell1.asc`:

| Protocol | Somatic spikes | Distal peak (620 μm) | Endpoint (`h.t` / recorded) |
|---|---:|---:|---:|
| `BAP` (1.9 nA soma pulse) | 1 (`297.94 ms`) | `-37.03 mV` | `600.00 / 600.00 ms` |
| `EPSP` (0.5 nA distal input) | 0 | `-59.58 mV` | `600.00 / 600.00 ms` |
| `CaBurst` (1.5 nA distal input) | 1 (`321.18 ms`) | `+7.46 mV` | `600.00 / 600.00 ms` |
| `BAC` (paired, `BACdt=5 ms`) | 3 (`297.94`, `307.65`, `325.69 ms`) | `+6.42 mV` | `600.00 / 600.00 ms` |
| `Step` (`0.619 / 0.793 / 1.507 nA`) | `22 / 27 / 39` (`APCount`, `-10 mV`) | — | `3000.00 / 3000.00 ms` |

- The upstream HOC scripts overshoot `tstop` under adaptive `CVode`
  (`h.t=602.43 ms` / `3016.21 ms`; recorded `t` ending at `593.42 ms` in
  `BAC_firing.hoc`). `src/protocols.py` resolves this via
  `cvode.event(tstop)` plus exact post-run state appending
  (`cvode_exact_tstop`), preserving interior adaptive points and matching
  upstream spike times bit-for-bit.
- Baseline `v1.0.0` coupling metrics ([`src/metrics.py`](src/metrics.py),
  frozen before any perturbation runs): `delta_spike_synergy = +2`,
  `delta_soma_depol_area_mV_ms = +310.71`,
  `delta_distal_depol_area_mV_ms = +1355.68` (`620 μm`),
  `delta_hotzone_depol_area_mV_ms = +1678.74` (`776.87 μm` passive hot-zone
  readout), `epsp_transfer_ratio = 0.165`, `bap_invasion_ratio = 0.298`,
  `delta_hotzone_cai_integral_mM_ms = 0.0235 mM·ms` (`13.6×` larger than at
  `620 μm`). All validity gates pass (`status = "valid"`).

Generated figures, traces, and manifests live locally in Git-ignored
`results/bac_baseline/` and `results/baseline_validation/`. These are baseline
reproduction values, not evidence about drug-like perturbations.

### Exploratory perturbation sweep (seed `20261218`)

All 330 `(BAP, EPSP, BAC, CaBurst)` sets completed with `status = "valid"`
(`0` solver failures, `0` invalid physiology). Outputs live locally in
Git-ignored `results/exploratory_sweep/`. **These are exploratory model
sensitivity outcomes using analyst-selected ranges, not measured drug effects.**

| Scenario (`dose = 1.0` medians) | `BAP / EPSP / BAC / CaB` spikes | `ΔN_syn` | `ΔA_soma` (mV·ms) | `ΔA_hotzone` (mV·ms) | `ΔCa²⁺_hz` (mM·ms) | `EPSP` tr / `bAP` inv |
|---|---:|---:|---:|---:|---:|---:|
| Baseline (`dose = 0`) | `1 / 0 / 3 / 1` | `+2.0` | `+310.7` | `+1678.7` | `+0.02354` | `0.165 / 0.298` |
| `anesthetic_combined_decoupling` | `1 / 0 / 1 / 0` | `+0.0` | `+58.5` | `+86.1` | `-0.00030` | `0.152 / 0.158` |
| `anesthetic_ca_down` | `1 / 0 / 2 / 0` | `+1.0` | `+277.6` | `+1481.0` | `+0.01349` | `0.165 / 0.286` |
| `anesthetic_dendritic_shunt` | `1 / 0 / 2 / 0` | `+1.0` | `+279.8` | `+1460.7` | `+0.02094` | `0.144 / 0.184` |
| `anesthetic_ih_down` | `1 / 0 / 3 / 1` | `+2.0` | `+318.7` | `+1795.5` | `+0.02526` | `0.173 / 0.230` |
| `anesthetic_ih_up` | `1 / 0 / 2 / 1` | `+1.0` | `+327.0` | `+1505.9` | `+0.02177` | `0.158 / 0.315` |
| `psychedelic_im_down` | `1 / 0 / 3 / 1.5` | `+2.0` | `+225.1` | `+1805.7` | `+0.02383` | `0.165 / 0.302` |
| `psychedelic_im_up` | `1 / 0 / 2 / 1` | `+1.0` | `+239.2` | `+1456.1` | `+0.02223` | `0.165 / 0.293` |
| `psychedelic_bg_drive` | `2.5 / 0 / 3 / 2` | `+0.5` | `-225.3` | `-158.8` | `+0.00030` | `0.169 / 0.528` |
| `psychedelic_im_down_plus_drive` | `3 / 0 / 3 / 2` | `+0.0` | `-180.4` | `-132.2` | `+0.00004` | `0.169 / 0.540` |
| `psychedelic_im_up_plus_drive` | `2 / 0 / 2 / 1` | `+0.0` | `-198.4` | `-183.2` | `+0.00027` | `0.169 / 0.512` |

Key takeaways:

- **No simple opposite-direction law:** the direction of the psychedelic-like
  branch depends entirely on the assumed mechanism (`Im` down vs `Im` up vs
  tonic distal drive).
- **Decoupling is dominated by shunting and `Ca_HVA`:** inside
  `anesthetic_combined_decoupling`, tonic distal shunt (`ρ = -0.73` to `-0.92`)
  and `Ca_HVA` decrease (`ρ = +0.43` to `+0.83`) drive decoupling far more
  strongly than `Ca_LVAst` (`ρ = +0.02` to `+0.48`); `anesthetic_ih_down`
  slightly *increases* hot-zone synergy (`+1795.5 mV·ms`).
- **Tonic drive produces saturation, not stronger coincidence synergy:** the
  `single_input_baseline_shifted` flag triggered in `21/33` (`bg_drive`),
  `26/33` (`im_down_plus_drive`), and `17/33` (`im_up_plus_drive`) runs
  because `BAP` alone triggered the dendritic Ca²⁺ plateau (`bap_invasion_ratio`
  `0.298 → 0.51–0.54`, `2–3` spikes), collapsing *paired* supralinear synergy
  to `~0` or negative values.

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

- [`src/protocols.py`](src/protocols.py): cached ModelDB loader, `BAC`/`BAP`/`EPSP`/`CaBurst` and `Step_current_firing.hoc` runners, exact-`tstop` `CVode` handling, and passive hot-zone/`[Ca²⁺]` observers.
- [`src/metrics.py`](src/metrics.py): frozen `v1.0.0` unbiased coupling metrics, zero/near-zero guards, and validity gating.
- [`src/effectors.py`](src/effectors.py): validated YAML scenario loader, deterministic sampler, and NEURON-safe perturbation builder (zero-dose exact identity).
- [`src/sweep.py`](src/sweep.py): seeded stratified-dose LHS sweep runner, failure-preserving CSV/JSON manifest writer, Spearman sensitivity, and summary plots.
- [`configs/`](configs/): validated `ready: true` exploratory scenario definitions (separate hypotheses for competing directions).
- [`models/hay2011/`](models/hay2011/): pinned ModelDB snapshot and checksums.
- [`src/reproduce_bac.py`](src/reproduce_bac.py): headless baseline runner.
- [`scripts/run_study.sh`](scripts/run_study.sh) and [`scripts/run_bac.sh`](scripts/run_bac.sh): full-study and upstream Figure 4A rerun commands.
- [`requirements-bac.txt`](requirements-bac.txt): pinned study environment (17 packages incl. `neuron==9.0.2`, `PyYAML==6.0.5`).
- [`docs/viz/`](docs/viz/index.html): interactive 3D-projected real-NEURON web viewer (5.5 MB gzipped bundle across 10 scenarios × 5 doses × 4 modes).
- [`assets/bac_comparison.gif`](assets/bac_comparison.gif): side-by-side 2×2 animated comparison GIF.
- [`src/export_viz_data.py`](src/export_viz_data.py) and [`src/render_hero_gif.py`](src/render_hero_gif.py): viewer bundle and hero GIF generators.
- [`docs/FINDINGS.md`](docs/FINDINGS.md): structured findings, literature comparison, sensitivity summary, and limitations.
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
