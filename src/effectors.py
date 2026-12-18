"""Evidence-linked mappings from normalized scenario dose to Hay model changes.

Loads and validates ``configs/*.yaml`` scenario definitions, samples parameter
uncertainty deterministically, and builds NEURON-safe ``perturbation_fn`` hooks
compatible with ``src.protocols.run_bac_protocol`` and ``run_step_protocol``.

Key invariants:
- Normalized ``dose`` in ``[0.0, 1.0]`` is a scenario index, NOT a physical
  drug concentration or receptor occupancy.
- Competing directions (e.g., ``Im`` decrease vs ``Im`` increase) are kept as
  separate named scenarios rather than averaged together.
- At ``dose == 0.0``, perturbations are an exact identity (no scaling applied,
  no extension point processes created).
- Point-process handles created by extensions (``IClamp``, ``SEClamp``) are
  returned by ``perturbation_fn(cell)`` so ``src.protocols`` keeps them alive
  for the duration of ``h.run()``.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
import hashlib
import math
from pathlib import Path
from typing import Any, Callable, Literal

import numpy as np
import yaml


SUPPORTED_MODES = (
    "fractional_scale",
    "additive_tonic_current",
    "additive_tonic_shunt",
)
SUPPORTED_DISTRIBUTIONS = ("uniform",)
SUPPORTED_COMPARTMENTS = ("apical", "somatic", "basal", "axonal", "all")

ParameterMode = Literal[
    "fractional_scale",
    "additive_tonic_current",
    "additive_tonic_shunt",
]


@dataclass(frozen=True)
class ParameterSpec:
    """Validated specification of one perturbable model parameter or extension."""

    name: str
    mode: ParameterMode
    model_mechanism: str
    model_variable: str
    compartment: str
    units: str
    direction: str
    evidence_tier: str
    evidence: dict[str, str]
    lower: float
    upper: float
    distribution: str
    rationale: str
    target_distance_um: float | None = None
    reversal_mV: float | None = None


@dataclass(frozen=True)
class ScenarioSpec:
    """One named, self-contained perturbation hypothesis inside an effector config."""

    effector: str
    name: str
    label: str
    description: str
    parameters: tuple[ParameterSpec, ...]


@dataclass(frozen=True)
class EffectorConfig:
    """Validated top-level YAML effector configuration."""

    effector: str
    schema_version: str
    ready: bool
    model_variant: str
    bounds_basis: str
    dose_kind: str
    dose_range: tuple[float, float]
    scenarios: tuple[ScenarioSpec, ...]
    config_path: str
    config_sha256: str

    def get_scenario(self, name: str) -> ScenarioSpec:
        for scenario in self.scenarios:
            if scenario.name == name:
                return scenario
        available = [s.name for s in self.scenarios]
        raise KeyError(
            f"Scenario {name!r} not found in {self.effector!r}; available: {available}"
        )


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _require_finite_float(raw: Any, label: str) -> float:
    if isinstance(raw, bool) or not isinstance(raw, (int, float)):
        raise ValueError(f"{label} must be a finite number, got {raw!r}")
    val = float(raw)
    if not math.isfinite(val):
        raise ValueError(f"{label} must be finite, got {raw!r}")
    return val


def _validate_parameter(raw: dict[str, Any], scenario_name: str) -> ParameterSpec:
    name = str(raw["name"])
    ctx = f"{scenario_name}.{name}"
    mode = str(raw.get("mode", ""))
    if mode not in SUPPORTED_MODES:
        raise ValueError(f"{ctx}: unsupported mode {mode!r}; expected {SUPPORTED_MODES}")

    vrange = raw.get("value_range")
    if not isinstance(vrange, dict):
        raise ValueError(f"{ctx}: missing value_range dict")
    lower = _require_finite_float(vrange.get("lower"), f"{ctx}.value_range.lower")
    upper = _require_finite_float(vrange.get("upper"), f"{ctx}.value_range.upper")
    if lower > upper:
        raise ValueError(f"{ctx}: lower ({lower}) > upper ({upper})")

    dist = str(vrange.get("distribution", ""))
    if dist not in SUPPORTED_DISTRIBUTIONS:
        raise ValueError(
            f"{ctx}: unsupported distribution {dist!r}; expected {SUPPORTED_DISTRIBUTIONS}"
        )

    compartment = str(raw.get("compartment", ""))
    target_dist: float | None = None
    reversal_mV: float | None = None

    if mode == "fractional_scale":
        if compartment not in SUPPORTED_COMPARTMENTS:
            raise ValueError(
                f"{ctx}: unsupported compartment {compartment!r}; "
                f"expected {SUPPORTED_COMPARTMENTS}"
            )
        if lower < -1.0:
            raise ValueError(
                f"{ctx}: fractional_scale lower bound {lower} < -1.0 would produce "
                "negative conductance at dose=1.0"
            )
    elif mode == "additive_tonic_current":
        target_dist = _require_finite_float(
            raw.get("target_distance_um"), f"{ctx}.target_distance_um"
        )
    elif mode == "additive_tonic_shunt":
        target_dist = _require_finite_float(
            raw.get("target_distance_um"), f"{ctx}.target_distance_um"
        )
        reversal_mV = _require_finite_float(
            raw.get("reversal_mV"), f"{ctx}.reversal_mV"
        )
        if lower < 0.0:
            raise ValueError(
                f"{ctx}: additive_tonic_shunt lower bound {lower} < 0.0 nS is invalid"
            )

    evidence = raw.get("evidence") or {}
    if not isinstance(evidence, dict) or not evidence:
        raise ValueError(f"{ctx}: must include non-empty evidence mapping")

    return ParameterSpec(
        name=name,
        mode=mode,  # type: ignore[arg-type]
        model_mechanism=str(raw["model_mechanism"]),
        model_variable=str(raw["model_variable"]),
        compartment=compartment,
        units=str(raw["units"]),
        direction=str(raw["direction"]),
        evidence_tier=str(raw["evidence_tier"]),
        evidence={str(k): str(v) for k, v in evidence.items()},
        lower=lower,
        upper=upper,
        distribution=dist,
        rationale=str(raw["rationale"]),
        target_distance_um=target_dist,
        reversal_mV=reversal_mV,
    )


def load_effector_config(
    path: Path, *, allow_not_ready: bool = False
) -> EffectorConfig:
    """Load and validate an effector YAML configuration file."""
    resolved = path.resolve()
    if not resolved.is_file():
        raise FileNotFoundError(f"Config file not found: {resolved}")

    raw = yaml.safe_load(resolved.read_text(encoding="utf-8"))
    if not isinstance(raw, dict):
        raise ValueError(f"Config root must be a YAML mapping: {resolved}")

    ready = bool(raw.get("ready", False))
    if not ready and not allow_not_ready:
        raise ValueError(f"Config {resolved.name} has ready: false")

    effector = str(raw["effector"])
    dose_cfg = raw.get("dose")
    if not isinstance(dose_cfg, dict) or not isinstance(dose_cfg.get("range"), list):
        raise ValueError(f"{effector}: invalid dose specification")
    d_lo = _require_finite_float(dose_cfg["range"][0], f"{effector}.dose.range[0]")
    d_hi = _require_finite_float(dose_cfg["range"][1], f"{effector}.dose.range[1]")
    if d_lo != 0.0 or d_hi != 1.0:
        raise ValueError(
            f"{effector}: expected normalized dose range [0.0, 1.0], got [{d_lo}, {d_hi}]"
        )

    raw_scenarios = raw.get("scenarios")
    if not isinstance(raw_scenarios, list) or not raw_scenarios:
        raise ValueError(f"{effector}: must define at least one scenario")

    seen_names: set[str] = set()
    scenarios: list[ScenarioSpec] = []
    for item in raw_scenarios:
        if not isinstance(item, dict):
            raise ValueError(f"{effector}: scenario entry must be a mapping")
        s_name = str(item["name"])
        if s_name in seen_names:
            raise ValueError(f"{effector}: duplicate scenario name {s_name!r}")
        seen_names.add(s_name)
        raw_params = item.get("parameters")
        if not isinstance(raw_params, list) or not raw_params:
            raise ValueError(f"{effector}.{s_name}: must define at least one parameter")
        params = tuple(_validate_parameter(p, s_name) for p in raw_params)
        scenarios.append(
            ScenarioSpec(
                effector=effector,
                name=s_name,
                label=str(item.get("label", s_name)),
                description=str(item.get("description", "")),
                parameters=params,
            )
        )

    return EffectorConfig(
        effector=effector,
        schema_version=str(raw.get("schema_version", "")),
        ready=ready,
        model_variant=str(raw.get("model_variant", "")),
        bounds_basis=str(raw.get("bounds_basis", "")),
        dose_kind=str(dose_cfg.get("kind", "")),
        dose_range=(d_lo, d_hi),
        scenarios=tuple(scenarios),
        config_path=str(resolved),
        config_sha256=_sha256_file(resolved),
    )


def sample_scenario_parameters(
    scenario: ScenarioSpec, rng: np.random.Generator
) -> dict[str, float]:
    """Sample one parameter dictionary from a scenario's uncertainty ranges."""
    sampled: dict[str, float] = {}
    for p in scenario.parameters:
        if p.distribution == "uniform":
            sampled[p.name] = float(rng.uniform(p.lower, p.upper))
        else:
            raise ValueError(f"Unsupported distribution {p.distribution!r} for {p.name}")
    return sampled


def compute_applied_values(
    scenario: ScenarioSpec,
    dose: float,
    sampled_params: dict[str, float],
) -> dict[str, float]:
    """Compute effective parameter values (multipliers or additive strengths) at ``dose``."""
    dose_f = _require_finite_float(dose, "dose")
    if dose_f < 0.0 or dose_f > 1.0:
        raise ValueError(f"dose must be in [0.0, 1.0], got {dose_f}")

    expected = {p.name for p in scenario.parameters}
    extra = set(sampled_params) - expected
    missing = expected - set(sampled_params)
    if missing or extra:
        raise ValueError(
            f"sampled_params mismatch for {scenario.name}: "
            f"missing={sorted(missing)}, extra={sorted(extra)}"
        )

    applied: dict[str, float] = {}
    for p in scenario.parameters:
        raw_val = _require_finite_float(sampled_params[p.name], p.name)
        if p.mode == "fractional_scale":
            scale = 1.0 + dose_f * raw_val
            if scale < 0.0:
                raise ValueError(
                    f"{p.name}: computed negative conductance scale {scale} "
                    f"(dose={dose_f}, delta={raw_val})"
                )
            applied[p.name] = float(scale)
        elif p.mode == "additive_tonic_current":
            applied[p.name] = float(dose_f * raw_val)
        elif p.mode == "additive_tonic_shunt":
            g_nS = float(dose_f * raw_val)
            if g_nS < 0.0:
                raise ValueError(f"{p.name}: negative shunt conductance {g_nS} nS")
            applied[p.name] = g_nS
    return applied


def build_perturbation_fn(
    scenario: ScenarioSpec,
    dose: float,
    sampled_params: dict[str, float],
    *,
    tstop_ms: float = 600.0,
) -> tuple[Callable[[Any], list[Any]], dict[str, float]]:
    """Build a NEURON ``perturbation_fn(cell)`` returning live point-process handles."""
    applied = compute_applied_values(scenario, dose, sampled_params)
    dose_f = float(dose)

    def _apply(cell: Any) -> list[Any]:
        # Strict identity at dose == 0.0: never touch parameters or insert extensions.
        if dose_f == 0.0:
            return []

        from neuron import h
        from src.protocols import locate_max_diam_site

        handles: list[Any] = []
        for p in scenario.parameters:
            eff = applied[p.name]
            if p.mode == "fractional_scale":
                if eff == 1.0:
                    continue
                sec_list = getattr(cell, p.compartment)
                var_name = p.model_variable
                n_modified = 0
                for sec in sec_list:
                    if not hasattr(sec, var_name):
                        # Only modify sections where the mechanism exists.
                        continue
                    for seg in sec:
                        current = float(getattr(seg, var_name))
                        setattr(seg, var_name, current * eff)
                        n_modified += 1
                if n_modified == 0:
                    raise RuntimeError(
                        f"Parameter {p.name!r} ({var_name}) was not found on any "
                        f"segment in compartment {p.compartment!r}"
                    )
            elif p.mode == "additive_tonic_current":
                if eff == 0.0:
                    continue
                assert p.target_distance_um is not None
                sec, site = locate_max_diam_site(cell, h, "apic", p.target_distance_um)
                stim = h.IClamp(sec(site.x))
                stim.delay = 0.0
                stim.dur = float(tstop_ms)
                stim.amp = eff
                handles.append(stim)
            elif p.mode == "additive_tonic_shunt":
                if eff == 0.0:
                    continue
                assert p.target_distance_um is not None
                assert p.reversal_mV is not None
                sec, site = locate_max_diam_site(cell, h, "apic", p.target_distance_um)
                clamp = h.SEClamp(sec(site.x))
                clamp.dur1 = float(tstop_ms)
                clamp.amp1 = float(p.reversal_mV)
                clamp.rs = 1000.0 / eff  # 1 / (eff nS) = 1000 / eff MOhm
                handles.append(clamp)
        return handles

    return _apply, applied


def describe_config_summary(config: EffectorConfig) -> dict[str, Any]:
    """Return a JSON-serializable summary suitable for run manifests."""
    return {
        "effector": config.effector,
        "schema_version": config.schema_version,
        "ready": config.ready,
        "model_variant": config.model_variant,
        "bounds_basis": config.bounds_basis,
        "config_path": config.config_path,
        "config_sha256": config.config_sha256,
        "dose": {"kind": config.dose_kind, "range": list(config.dose_range)},
        "scenarios": [asdict(s) for s in config.scenarios],
    }
