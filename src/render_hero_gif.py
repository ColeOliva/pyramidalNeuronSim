"""Render a dark-mode 2x2 animated GIF comparing real NEURON BAC replays."""

from __future__ import annotations

import base64
import gzip
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.colors as mcolors
from matplotlib.collections import LineCollection
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image


CMAP_STOPS = [
    (0.00, "#0b1033"),
    (0.14, "#1c3f7a"),
    (0.26, "#1c7293"),
    (0.48, "#9e2a7d"),
    (0.68, "#ea580c"),
    (0.83, "#f59e0b"),
    (1.00, "#fef3c7"),
]
NEURO_CMAP = mcolors.LinearSegmentedColormap.from_list("neuro_plasma", CMAP_STOPS)


def _load_gz(path: Path) -> dict:
    with gzip.open(path, "rb") as fh:
        return json.loads(fh.read().decode("utf-8"))


def _decode_seg_v(b64: str, n_frames: int, n_seg: int, v_min: float, v_max: float) -> np.ndarray:
    raw = np.frombuffer(base64.b64decode(b64), dtype=np.uint8).reshape((n_frames, n_seg))
    return v_min + (raw.astype(np.float32) / 255.0) * (v_max - v_min)


def render_gif(viz_dir: Path, out_gif: Path) -> None:
    data_dir = viz_dir / "data"
    meta = json.loads((data_dir / "meta.json").read_text(encoding="utf-8"))
    morph = json.loads((data_dir / "morphology.json").read_text(encoding="utf-8"))
    base = _load_gz(data_dir / "baseline.json.gz")
    anes = _load_gz(data_dir / "anesthetic_combined_decoupling.json.gz")
    im_dn = _load_gz(data_dir / "psychedelic_im_down.json.gz")
    bg_dr = _load_gz(data_dir / "psychedelic_bg_drive.json.gz")

    times = np.asarray(meta["times_ms"], dtype=float)
    n_frames = len(times)
    n_seg = int(meta["n_segments"])
    v_min = float(meta["v_quant_min"])
    v_max = float(meta["v_quant_max"])

    panels = [
        (
            "Baseline (Hay 2011)",
            "BAC: 3 spikes · ΔN_syn = +2",
            "#cbd5e1",
            base["modes"]["BAC"],
            base["metrics"],
        ),
        (
            "Anesthetic: Combined decoupling",
            "Shunt + Ca↓ + Ih↓ · ΔN_syn = 0",
            "#38bdf8",
            anes["doses"]["1.00"]["modes"]["BAC"],
            anes["doses"]["1.00"]["metrics"],
        ),
        (
            "Psychedelic: Im ↓ (analogy)",
            "Apical Im -45% · ΔN_syn = +2",
            "#fb923c",
            im_dn["doses"]["1.00"]["modes"]["BAC"],
            im_dn["doses"]["1.00"]["metrics"],
        ),
        (
            "Psychedelic: BG drive (saturated)",
            "BAP alone=3 spk · ΔN_syn = 0 (confound!)",
            "#fbbf24",
            bg_dr["doses"]["1.00"]["modes"]["BAC"],
            bg_dr["doses"]["1.00"]["metrics"],
        ),
    ]

    # Precompute 2D line segments and linewidths (skip soma edge; draw ellipse).
    rot_y = 0.12
    cos_y, sin_y = np.cos(rot_y), np.sin(rot_y)
    segs_xy = []
    seg_indices = []
    lws = []
    for e in morph["edges"]:
        if e[8] == 0:
            continue
        x0 = e[0] * cos_y + e[2] * sin_y
        x1 = e[3] * cos_y + e[5] * sin_y
        segs_xy.append([(x0, e[1]), (x1, e[4])])
        seg_indices.append(int(e[7]))
        lws.append(max(0.75, min(3.4, float(e[6]) * 0.42)))
    seg_indices_arr = np.asarray(seg_indices, dtype=int)

    # Pre-decode voltage matrices
    decoded_panels = []
    for title, sub, color, rep, metrics in panels:
        mat = _decode_seg_v(rep["seg_v_b64"], n_frames, n_seg, v_min, v_max)
        decoded_panels.append((title, sub, color, rep, mat))

    # Active frame indices covering 293.5 -> 365 ms (every 2nd core frame for smooth compact GIF).
    active_idx = [i for i, t in enumerate(times) if 293.5 <= t <= 360.0]
    frame_indices = active_idx[::2]
    if frame_indices[-1] != active_idx[-1]:
        frame_indices.append(active_idx[-1])

    fig = plt.figure(figsize=(10.2, 6.8), dpi=96, facecolor="#070b14")
    gs = fig.add_gridspec(2, 2, left=0.03, right=0.97, top=0.86, bottom=0.125, wspace=0.10, hspace=0.28)

    morph_axes = []
    trace_axes = []
    lcs = []
    soma_dots = []
    playheads = []
    base_soma = np.asarray(base["modes"]["BAC"]["soma_mV"])

    bx = morph["bounds"]["x"]
    by = morph["bounds"]["y"]
    x_lim = (bx[0] - 25, bx[1] + 25)
    y_lim = (by[0] - 35, by[1] + 35)

    for idx, (title, sub, color, rep, mat) in enumerate(decoded_panels):
        sub_gs = gs[idx // 2, idx % 2].subgridspec(1, 2, width_ratios=[0.78, 1.38], wspace=0.08)
        ax_m = fig.add_subplot(sub_gs[0], facecolor="#060911")
        ax_m.set_xlim(*x_lim)
        ax_m.set_ylim(*y_lim)
        ax_m.set_aspect("equal", adjustable="box")
        ax_m.set_xticks([])
        ax_m.set_yticks([])
        for sp in ax_m.spines.values():
            sp.set_edgecolor("#1e2d48")
            sp.set_linewidth(0.8)

        lc = LineCollection(segs_xy, linewidths=lws, capstyle="round", joinstyle="round")
        ax_m.add_collection(lc)
        sd = ax_m.scatter([0.0], [0.0], s=32, zorder=5, edgecolors="#ffffff", linewidths=0.4)
        lcs.append(lc)
        soma_dots.append(sd)
        morph_axes.append(ax_m)

        # Compact synced trace inset
        ax_t = fig.add_subplot(sub_gs[1], facecolor="#090f1d")
        ax_t.set_xlim(292, 360)
        ax_t.set_ylim(-90, 48)
        if idx != 0:
            ax_t.plot(times, base_soma, color="#94a3b8", lw=0.7, ls=":", alpha=0.45)
        ax_t.plot(times, rep["distal_mV"], color="#fb7185", lw=1.1, alpha=0.9)
        ax_t.plot(times, rep["hotzone_mV"], color="#f59e0b", lw=1.0, ls="--", alpha=0.95)
        ax_t.plot(times, rep["soma_mV"], color="#f8fafc", lw=1.25)
        ph = ax_t.axvline(times[frame_indices[0]], color="#ffffff", lw=1.0, alpha=0.8)
        playheads.append(ph)
        ax_t.set_yticks([-80, -40, 0, 40])
        ax_t.tick_params(axis="both", labelsize=6.5, colors="#64748b", length=2, pad=2)
        ax_t.set_xticks([300, 320, 340])
        for sp in ax_t.spines.values():
            sp.set_edgecolor("#1e2d48")
            sp.set_linewidth(0.8)
        trace_axes.append(ax_t)

        # Panel header above both sub-axes
        ax_m.text(
            0.0,
            1.13,
            title,
            transform=ax_m.transAxes,
            color=color,
            fontsize=8.9,
            fontweight="bold",
            va="bottom",
            ha="left",
        )
        ax_m.text(
            0.0,
            1.03,
            sub,
            transform=ax_m.transAxes,
            color="#94a3b8",
            fontsize=7.3,
            va="bottom",
            ha="left",
        )

    suptitle = fig.suptitle(
        "Hay et al. (2011) L5b BAC Firing — t = 293.5 ms",
        color="#f8fafc",
        fontsize=11.5,
        fontweight="bold",
        y=0.96,
    )
    # Bottom colorbar + legend
    cax = fig.add_axes([0.22, 0.058, 0.56, 0.017])
    sm = plt.cm.ScalarMappable(
        norm=mcolors.Normalize(vmin=v_min, vmax=v_max), cmap=NEURO_CMAP
    )
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
    cb.outline.set_edgecolor("#1e2d48")
    cb.set_ticks([-90, -70, -40, 0, 40])
    cb.ax.tick_params(labelsize=7.2, colors="#94a3b8", length=2)
    cb.set_label(
        "Membrane voltage (mV)  ·  white = soma, coral = 620 μm, amber dashed = 777 μm Ca²⁺ hot zone",
        color="#cbd5e1",
        fontsize=7.6,
        labelpad=3,
    )

    pil_frames: list[Image.Image] = []
    for fi in frame_indices:
        t = times[fi]
        suptitle.set_text(f"Hay et al. (2011) L5b BAC Firing  —  t = {t:5.1f} ms")
        for idx, (_title, _sub, _color, _rep, mat) in enumerate(decoded_panels):
            row = mat[fi]
            norm_v = np.clip((row[seg_indices_arr] - v_min) / (v_max - v_min), 0.0, 1.0)
            lcs[idx].set_color(NEURO_CMAP(norm_v))
            soma_nv = float(np.clip((row[0] - v_min) / (v_max - v_min), 0.0, 1.0))
            soma_dots[idx].set_facecolors([NEURO_CMAP(soma_nv)])
            playheads[idx].set_xdata([t, t])

        fig.canvas.draw()
        buf = np.asarray(fig.canvas.buffer_rgba())
        pil_frames.append(Image.fromarray(buf).convert("P", palette=Image.Palette.ADAPTIVE, colors=128))

    plt.close(fig)
    out_gif.parent.mkdir(parents=True, exist_ok=True)
    # Pause slightly on final frame before looping.
    durations = [65] * len(pil_frames)
    durations[-1] = 900
    pil_frames[0].save(
        out_gif,
        save_all=True,
        append_images=pil_frames[1:],
        duration=durations,
        loop=0,
        optimize=True,
    )
    print(f"Saved {out_gif} ({len(pil_frames)} frames, {out_gif.stat().st_size / 1024.0:.1f} KB)")


def main() -> None:
    repo = Path(__file__).resolve().parents[1]
    render_gif(repo / "docs" / "viz", repo / "assets" / "bac_comparison.gif")


if __name__ == "__main__":
    main()
