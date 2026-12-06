"""Reproduce the Hay et al. (2011) Figure 4A BAC-firing protocol."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import neuron
import numpy as np
from neuron import h, load_mechanisms


MODEL_REVISION = "50a4aab3ce5c295ad16a134c5d9261b7cc3fbe58"
MODEL_DIRECTORY = (
    "models/hay2011/139653-" + MODEL_REVISION
)
TIME_WINDOW_MS = (260.0, 500.0)
SPIKE_WINDOW_MS = (285.0, 350.0)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _headless_hoc(source: str) -> str:
    """Keep the upstream model and stimuli; replace only GUI setup and plots."""
    gui_load = 'load_file("nrngui.hoc")'
    if source.count(gui_load) != 1:
        raise ValueError("Expected exactly one upstream nrngui.hoc load")

    plot_marker = "//======================= plot settings"
    simulation_marker = "//============================= simulation"
    if source.count(plot_marker) != 1 or source.count(simulation_marker) != 1:
        raise ValueError("Unexpected upstream BAC_firing.hoc layout")

    hoc = source.replace(gui_load, 'load_file("stdrun.hoc")', 1)
    plot_start = hoc.index(plot_marker)
    simulation_start = hoc.index(simulation_marker, plot_start)
    hoc = hoc[:plot_start] + hoc[simulation_start:]

    plot_calls = "\nvsoma.plot(gV,tvec)"
    if hoc.count(plot_calls) != 1:
        raise ValueError("Expected exactly one upstream voltage plotting block")
    return hoc[: hoc.index(plot_calls)] + "\n"


def _get_hoc_vector(name: str) -> np.ndarray:
    vector = getattr(h, name)
    return np.asarray(vector.to_python(), dtype=float)


def _record_data(model_directory: Path) -> tuple[dict[str, np.ndarray], dict]:
    original_hoc = model_directory / "simulationcode" / "BAC_firing.hoc"
    source = original_hoc.read_text(encoding="utf-8")
    headless_text = _headless_hoc(source)

    with tempfile.TemporaryDirectory(prefix="l5coupling-bac-") as temp:
        work_model = Path(temp) / "model"
        shutil.copytree(model_directory, work_model)

        headless_hoc = work_model / "simulationcode" / "BAC_firing_headless.hoc"
        headless_hoc.write_text(headless_text, encoding="utf-8")

        nrnivmodl = Path(sys.prefix) / "bin" / "nrnivmodl"
        if not nrnivmodl.is_file():
            raise FileNotFoundError(
                "nrnivmodl is not installed in the active Python environment: "
                + str(nrnivmodl)
            )
        build = subprocess.run(
            [str(nrnivmodl), "mod"],
            cwd=work_model,
            check=False,
            capture_output=True,
            text=True,
        )
        if build.returncode:
            sys.stderr.write(build.stdout)
            sys.stderr.write(build.stderr)
            raise RuntimeError("Failed to compile the upstream MOD mechanisms")

        if not load_mechanisms(str(work_model)):
            raise RuntimeError("Could not load the compiled Hay model mechanisms")

        original_directory = Path.cwd()
        try:
            os.chdir(work_model / "simulationcode")
            if h.load_file(str(headless_hoc)) != 1:
                raise RuntimeError("NEURON failed to load the headless BAC protocol")

            data = {
                "time_ms": _get_hoc_vector("tvec"),
                "soma_mV": _get_hoc_vector("vsoma"),
                "distal_apical_mV": _get_hoc_vector("vdend"),
                "proximal_apical_mV": _get_hoc_vector("vdend2"),
                "soma_current_nA": _get_hoc_vector("isoma"),
                "distal_input_current_nA": _get_hoc_vector("isyn"),
            }

            lengths = {len(vector) for vector in data.values()}
            if len(lengths) != 1 or not lengths or not all(
                np.all(np.isfinite(vector)) for vector in data.values()
            ):
                raise RuntimeError(
                    "Recorded protocol vectors are mismatched or non-finite"
                )
            if np.any(np.diff(data["time_ms"]) <= 0):
                raise RuntimeError("Recorded time vector is not strictly increasing")

            t = data["time_ms"]
            soma = data["soma_mV"]
            in_spike_window = (t >= SPIKE_WINDOW_MS[0]) & (
                t <= SPIKE_WINDOW_MS[1]
            )
            indices = np.flatnonzero(
                in_spike_window[1:]
                & (soma[:-1] < 0.0)
                & (soma[1:] >= 0.0)
            ) + 1
            spike_times = t[indices]
            dendritic_window = (t >= 300.0) & (t <= 350.0)
            distal_peak = float(
                np.max(data["distal_apical_mV"][dendritic_window])
            )
            if len(spike_times) != 3 or distal_peak <= 0.0:
                raise RuntimeError(
                    "BAC validation failed: expected three somatic spikes and a "
                    "positive distal dendritic regenerative response; observed "
                    f"{len(spike_times)} spikes and {distal_peak:.2f} mV"
                )

            observations = {
                "simulator_time_ms": float(h.t),
                "requested_stop_time_ms": float(h.tstop),
                "samples": len(t),
                "somatic_spike_count_285_350_ms": int(len(spike_times)),
                "somatic_spike_times_ms": [float(value) for value in spike_times],
                "distal_peak_300_350_ms_mV": distal_peak,
                "somatic_peak_mV": float(np.max(data["soma_mV"])),
                "proximal_peak_mV": float(np.max(data["proximal_apical_mV"])),
                "recorded_time_range_ms": [float(t[0]), float(t[-1])],
            }
            if h.t > h.tstop or t[-1] < h.tstop:
                observations["termination_note"] = (
                    "The solver time or adaptive recording endpoint does not match "
                    "the requested tstop; the plotted 260-500 ms BAC response is "
                    "within the recorded interval. Investigate before analyzing "
                    "responses near the simulation endpoint."
                )
            return data, observations
        finally:
            os.chdir(original_directory)


def _write_outputs(output_directory: Path, data: dict[str, np.ndarray], observations: dict) -> None:
    output_directory.mkdir(parents=True, exist_ok=True)
    csv_path = output_directory / "bac_fig4a_traces.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as output:
        writer = csv.writer(output)
        writer.writerow(data.keys())
        writer.writerows(zip(*data.values()))

    time = data["time_ms"]
    figure, (voltage_axis, current_axis) = plt.subplots(
        2,
        1,
        sharex=True,
        figsize=(9, 6),
        gridspec_kw={"height_ratios": [3, 1]},
    )
    voltage_axis.plot(time, data["soma_mV"], color="black", label="Soma")
    voltage_axis.plot(
        time,
        data["distal_apical_mV"],
        color="red",
        label="Apical, 620 μm",
    )
    voltage_axis.plot(
        time,
        data["proximal_apical_mV"],
        color="blue",
        label="Apical, 400 μm",
    )
    voltage_axis.set_xlim(*TIME_WINDOW_MS)
    voltage_axis.set_ylim(-92, 52)
    voltage_axis.set_ylabel("Membrane voltage (mV)")
    voltage_axis.legend(loc="upper right", frameon=False)
    voltage_axis.set_title("BAC firing — Hay et al. (2011), Figure 4A protocol")
    voltage_axis.spines[["top", "right"]].set_visible(False)

    current_axis.plot(
        time,
        data["soma_current_nA"],
        color="black",
        label="Somatic pulse",
    )
    current_axis.plot(
        time,
        data["distal_input_current_nA"],
        color="red",
        label="Distal EPSP-like input",
    )
    current_axis.set_xlim(*TIME_WINDOW_MS)
    current_axis.set_xlabel("Time (ms)")
    current_axis.set_ylabel("Current (nA)")
    current_axis.legend(loc="upper right", frameon=False)
    current_axis.spines[["top", "right"]].set_visible(False)
    figure.tight_layout()
    png_path = output_directory / "bac_fig4a.png"
    figure.savefig(png_path, dpi=180)
    plt.close(figure)

    model_directory = Path(__file__).resolve().parents[1] / MODEL_DIRECTORY
    source_hoc = model_directory / "simulationcode" / "BAC_firing.hoc"
    manifest = {
        "modeldb_accession": 139653,
        "modeldb_revision": MODEL_REVISION,
        "model_variant": "L5PCbiophys3; constrained for BAC and step-current firing",
        "protocol": "simulationcode/BAC_firing.hoc (Figure 4A)",
        "source_hoc_sha256": _sha256(source_hoc),
        "headless_adapter": (
            "Temporary copy only: nrngui.hoc replaced by stdrun.hoc; "
            "Graph/Shape setup and plot calls removed. Stimuli, model, solver, "
            "and recording declarations are unchanged."
        ),
        "environment": {
            "platform": platform.platform(),
            "python": platform.python_version(),
            "neuron": neuron.__version__,
            "numpy": np.__version__,
            "matplotlib": matplotlib.__version__,
            "compiler": subprocess.run(
                ["g++", "--version"],
                check=True,
                capture_output=True,
                text=True,
            ).stdout.splitlines()[0],
        },
        "observations": observations,
        "outputs": {
            "figure": png_path.name,
            "traces": csv_path.name,
            "figure_sha256": _sha256(png_path),
            "traces_sha256": _sha256(csv_path),
        },
    }
    (output_directory / "bac_fig4a_run.json").write_text(
        json.dumps(manifest, indent=2) + "\n",
        encoding="utf-8",
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "results" / "bac_baseline",
        help="Directory for the figure, traces, and run manifest",
    )
    args = parser.parse_args()
    repository = Path(__file__).resolve().parents[1]
    model_directory = repository / MODEL_DIRECTORY
    if not model_directory.is_dir():
        parser.error(f"ModelDB snapshot not found: {model_directory}")

    data, observations = _record_data(model_directory)
    _write_outputs(args.output_dir.resolve(), data, observations)
    print(json.dumps(observations, indent=2))
    print(f"Figure: {args.output_dir.resolve() / 'bac_fig4a.png'}")


if __name__ == "__main__":
    main()
