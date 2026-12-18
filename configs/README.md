# Perturbation configuration status

Both [`psychedelic_like.yaml`](psychedelic_like.yaml) and
[`anesthetic_like.yaml`](anesthetic_like.yaml) are validated and set
`ready: true` (`schema_version: "1.0.0"`). Every quantitative range is
explicitly labeled `bounds_basis: analyst_selected_exploratory_sensitivity` —
these are **exploratory scenario bounds**, not measured drug concentrations,
receptor occupancies, or validated pharmacological parameters.

Competing mechanisms and directions are kept as separate named scenarios rather
than averaged together:

- `psychedelic_like.yaml`: `psychedelic_im_down` (Stephens et al. 2018
  serotonergic analogy), `psychedelic_im_up` (Ekins et al. 2023 preprint
  model), `psychedelic_bg_drive` (built-in `IClamp` tonic distal current
  proxy), plus the two joint exploratory combinations.
- `anesthetic_like.yaml`: `anesthetic_ih_down`, `anesthetic_ih_up`
  (opposite-direction sign control), `anesthetic_ca_down` (`Ca_HVA` and
  `Ca_LVAst` sampled independently), `anesthetic_dendritic_shunt` (built-in
  `SEClamp` tonic shunt at `-72.0 mV`, matching baseline distal rest
  `-71.91 mV`), plus `anesthetic_combined_decoupling`.

Do not treat the `[0, 1]` scenario index as a physical concentration. At
`dose = 0.0`, [`../src/effectors.py`](../src/effectors.py) is an exact identity
leaving the upstream Hay et al. (2011) model unchanged.
