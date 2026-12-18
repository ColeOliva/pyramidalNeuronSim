# Exploratory study findings and limitations

## Scope and answer

This report summarizes the completed exploratory sensitivity sweep (`seed = 20261218`)
in the Hay et al. (2011) `L5PCbiophys3` (`cell1.asc`) model using frozen
`v1.0.0` coupling metrics ([`../src/metrics.py`](../src/metrics.py)).

**Project question:** Do psychedelic-like and anesthetic-like perturbation
scenarios move dendrite–soma coupling in opposite directions, and how robust is
that direction to uncertainty in the drug-to-model mapping?

**Answer (for this single-cell model and exploratory ranges):** **No — there is
no simple, mapping-independent opposite-direction law.** Anesthetic-like
decoupling scenarios that reduce apical calcium conductance or add distal
shunting robustly reduce coupling. By contrast, psychedelic-like scenarios
diverge across competing parameter mappings (`Im` down vs `Im` up vs tonic
distal drive), and `Ih` decrease moves hot-zone synergy slightly *up* rather
than down.

All parameter bounds are labeled `analyst_selected_exploratory_sensitivity` in
[`../configs/`](../configs/). These results describe mechanistic sensitivity of
the Hay model, **not** measured drug concentrations, receptor occupancies, or
validated pharmacological models.

## Sweep provenance

- **Model snapshot:** ModelDB 139653, revision
  `50a4aab3ce5c295ad16a134c5d9261b7cc3fbe58`, `L5PCbiophys3`, `cell1.asc`
  (all 54 upstream files verified byte-for-byte unchanged via SHA-256).
- **Metric specification:** `METRIC_SPEC_VERSION = "1.0.0"` (frozen before any
  perturbation runs).
- **Sampling:** stratified-dose Latin Hypercube Sampling (`dose_levels =
  [0.0, 0.25, 0.5, 0.75, 1.0]`, `n_samples = 8` per non-zero dose,
  `include_caburst = true`, `cvode_exact_tstop`, `workers = 6`).
- **Config digests:**
  - `configs/psychedelic_like.yaml`:
    `9a86d835086d4fb0703e3c0157c6efa288a5e88859c44d69386e2afb2fb7c79c`
  - `configs/anesthetic_like.yaml`:
    `2ffc6a2f6d25fd1dec8cb3d1c7868afeb553f2b523adcc38a183e4b3c2798c46`
- **Completeness:** `330/330` 4-protocol sets (`1,320` NEURON simulations)
  finished in `94.665 s` with `status_counts = {"valid": 330}` (0 solver
  failures, 0 invalid physiology runs, 0 dropped rows).
- **Environment:** WSL2 Linux `6.18.58.1`, Python `3.14.4`, NEURON `9.0.2`,
  NumPy `2.5.5`, Matplotlib `3.11.2`, PyYAML `6.0.5`.
- **Local generated artifacts** (Git-ignored under `results/exploratory_sweep/`):
  - `sweep_results.csv` (`a61a73a91c925abc3eef0db06175bb38376fb6be578cbd20a4c3839062a32aa9`)
  - `dose_response_coupling.png` (`7fc9e6dba614d5dd5dd656d766c3d9954278ac85500d554a250651a0e4efabdb`)
  - `scenario_effect_distributions.png` (`e7aeb67f0975bf783f0e3dfb2638b8a2d2b48b0d4172dd17f4915f4db3f79d2f`)
  - `parameter_sensitivity.png` (`51ea93b4a2bf24ee03c5bea55799d478f2dbee189c2458bcdb5c718bda2500a5`)

## Quantitative summary (`dose = 1.0` medians vs `dose = 0.0`)

| Scenario | `BAP / EPSP / BAC / CaB` spikes | `ΔN_syn` | `ΔA_soma` (mV·ms) | `ΔA_hotzone` (mV·ms) | `ΔCa²⁺_hz` (mM·ms) | `EPSP` tr / `bAP` inv |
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

### Sensitivity structure (valid non-zero runs, Spearman ρ)

- **`anesthetic_ca_down`:** apical `Ca_HVA` dominates over `Ca_LVAst` on
  `ΔA_soma` (`ρ = +0.96` vs `+0.33`), `ΔA_hotzone` (`+0.95` vs `+0.29`), and
  `ΔCa²⁺_hz` (`+0.99` vs `+0.63`).
- **`anesthetic_combined_decoupling`:** tonic distal shunt (`ρ = -0.73` to
  `-0.92`) and `Ca_HVA` (`+0.43` to `+0.83`) account for the bulk of
  decoupling; `Ca_LVAst` is weaker (`+0.02` to `+0.48`).
- **`psychedelic_im_down_plus_drive` & `psychedelic_im_up_plus_drive`:** tonic
  distal current strongly drives the collapse in `ΔCa²⁺_hz` (`ρ = -0.99` and
  `-0.96`) via `BAP`-alone plateau saturation.

## Comparison with independent literature

This table distinguishes qualitative consistency from validation; **none** of
these comparisons validate the model as a pharmacological assay.

| Source | Reported observation | Model behavior | Agreement / tension |
|---|---|---|---|
| Suzuki & Larkum (2020) | Anesthesia disrupts distal-apical-to-soma signaling in mouse L5 pyramidal neurons (mechanism not isolated). | `anesthetic_combined_decoupling`, `anesthetic_ca_down`, and `anesthetic_dendritic_shunt` all lower `ΔN_syn`, `CaBurst`, and hot-zone `[Ca²⁺]` synergy. | **Qualitatively consistent** with shunting and `Ca_HVA` reduction as plausible single-cell mechanisms. **Tension:** `anesthetic_ih_down` slightly *increases* hot-zone and `[Ca²⁺]` synergy (`+1795.5 mV·ms`, `+0.02526 mM·ms`) while lowering `bAP` invasion (`0.230`). |
| Stephens et al. (2018) | Kv7 blockade reduces 5-HT-evoked excitation in a subset of mouse mPFC L5 callosal neurons (serotonergic analogy, not psychedelic exposure). | `psychedelic_im_down` preserves `ΔN_syn = +2`, nudges `CaBurst` up (`1 → 1.5`), and raises hot-zone area synergy (`+1805.7 mV·ms`), while lowering `ΔA_soma` (`+225.1 mV·ms`). | **Mixed:** shows modest dendritic facilitation consistent with reduced M-current, without raising somatic supralinear spike synergy above baseline. |
| Ekins et al. (2023), bioRxiv preprint (not peer reviewed) | Reduced intrinsic firing and increased sEPSC frequency in PFC L5 neurons; XE991 attenuated NBOH-related suppression/adaptation at 1–10 μM; conductance model *increased* M/Kv7 conductance. | `psychedelic_im_up` reduces every synergy metric (`ΔN_syn` `+2 → +1`, `ΔA_soma` `+310.7 → +239.2`, `ΔA_hotzone` `+1678.7 → +1456.1`). `psychedelic_bg_drive` boosts `CaBurst` (`1 → 2`) and `bAP` invasion (`0.298 → 0.528`), but collapses *paired* synergy via saturation (`single_input_baseline_shifted` in `21/33` runs). | **Important nuance:** if acute psychedelics primarily *increase* `Im` (as in Ekins' model), coupling moves in the **same direction** as anesthetic decoupling rather than opposite to it. If increased spontaneous drive dominates instead, distal plateaus saturate so `BAP` alone triggers bursting—losing coincidence specificity rather than amplifying BAC synergy. |

## Key limitations

1. **Single parameter set and morphology:** only `L5PCbiophys3` with `cell1.asc`
   was tested. Other Hay parameter sets (`L5PCbiophys1/2/4`) or morphologies
   (`cell2.asc`, `cell3.asc`) may shift thresholds and sensitivity rankings.
2. **Anatomical placement of `Im`:** in `L5PCbiophys3`, `Im` is inserted
   exclusively in `apical` sections, not `somatic`, `basal`, or `axonal`.
   Perisomatic/axonal Kv7 effects reported in cortical studies are not
   represented here.
3. **Current-based probe and tonic extensions:** the upstream `epsp` mechanism
   is a current injection (not conductance-based AMPA/NMDA), and the added
   tonic distal drive (`IClamp`) and distal shunt (`SEClamp` at `-72.0 mV`) are
   deterministic single-site proxies at `620 μm` rather than distributed
   conductance-based synaptic bombardment.
4. **Fixed pairing protocol:** only `BACdt = 5 ms` and the canonical `1.9 nA` /
   `0.5 nA` intensities were swept. Stronger or weaker probe amplitudes could
   change where saturation occurs in `psychedelic_bg_drive`.
5. **Analyst-selected uncertainty ranges:** uniform bounds reflect exploratory
   sensitivity spans rather than empirically measured dose–response curves or
   receptor-occupancy-calibrated drug actions.
6. **Single-cell scope:** network-level neuromodulation, disinhibition,
   interneuron recruitment (e.g., SST/Martinotti tuft inhibition), and
   intracellular second-messenger cascades are outside this model.

## Reproducing everything

Run the full pipeline (baseline suite + 30 tests + 330-set sweep + plots +
manifests) from WSL with a single command:

```bash
bash scripts/run_study.sh
```

Override worker count or random seed via environment variables:

```bash
WORKERS=8 SEED=20261218 bash scripts/run_study.sh
```
