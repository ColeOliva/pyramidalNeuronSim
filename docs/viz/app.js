(() => {
  "use strict";

  const MODE_INFO = {
    BAC: { label: "BAC", desc: "Paired: 1.9 nA somatic pulse (295 ms) + 0.5 nA distal EPSP (300 ms)" },
    BAP: { label: "BAP", desc: "Soma pulse only (295 ms) — watch tonic drive saturate the tuft!" },
    EPSP: { label: "EPSP", desc: "Subthreshold distal input only (300 ms, 0.5 nA) at 620 μm" },
    CaBurst: { label: "CaBurst", desc: "3× distal EPSP only (300 ms, 1.5 nA) — pure dendritic Ca²⁺ plateau" },
  };

  const SHORT_LABELS = {
    anesthetic_combined_decoupling: "Combined",
    anesthetic_ca_down: "Ca²⁺ ↓",
    anesthetic_dendritic_shunt: "Shunt",
    anesthetic_ih_down: "Ih ↓",
    anesthetic_ih_up: "Ih ↑",
    psychedelic_im_down: "Im ↓",
    psychedelic_im_up: "Im ↑",
    psychedelic_bg_drive: "BG drive",
    psychedelic_im_down_plus_drive: "Im ↓ + drive",
    psychedelic_im_up_plus_drive: "Im ↑ + drive",
  };

  // Precompute 256-entry voltage colormap (-90 mV indigo -> -72 slate -> -30 rose -> +5 amber -> +45 incandescent gold)
  const COLOR_STOPS = [
    [0.00, [11, 16, 51]],
    [0.14, [28, 63, 122]],
    [0.26, [28, 114, 147]],
    [0.48, [158, 42, 125]],
    [0.68, [234, 88, 12]],
    [0.83, [245, 158, 11]],
    [1.00, [254, 243, 199]],
  ];
  const CMAP = new Array(256);
  for (let i = 0; i < 256; i++) {
    const u = i / 255;
    let c0 = COLOR_STOPS[0];
    let c1 = COLOR_STOPS[COLOR_STOPS.length - 1];
    for (let j = 0; j < COLOR_STOPS.length - 1; j++) {
      if (u >= COLOR_STOPS[j][0] && u <= COLOR_STOPS[j + 1][0]) {
        c0 = COLOR_STOPS[j];
        c1 = COLOR_STOPS[j + 1];
        break;
      }
    }
    const f = c1[0] > c0[0] ? (u - c0[0]) / (c1[0] - c0[0]) : 0;
    const r = Math.round(c0[1][0] + f * (c1[1][0] - c0[1][0]));
    const g = Math.round(c0[1][1] + f * (c1[1][1] - c0[1][1]));
    const b = Math.round(c0[1][2] + f * (c1[1][2] - c0[1][2]));
    CMAP[i] = `rgb(${r},${g},${b})`;
  }

  const state = {
    meta: null,
    morph: null,
    baseline: null,
    cache: new Map(),
    scenario: "baseline",
    mode: "BAC",
    doseIdx: 0,
    frame: 0,
    playing: false,
    speed: 0.5,
    showGhost: true,
    rotY: 0.12,
    zoomTrunk: false,
    decoded: new Map(),
    lastTick: 0,
    rafId: null,
    loadToken: 0,
  };

  const el = {
    neuronCanvas: document.getElementById("neuron-canvas"),
    traceCanvas: document.getElementById("trace-canvas"),
    hudClock: document.getElementById("hud-clock"),
    loading: document.getElementById("loading-overlay"),
    loadingText: document.getElementById("loading-text"),
    scenarioTitle: document.getElementById("neuron-scenario-title"),
    modeBadge: document.getElementById("neuron-mode-badge"),
    groupBase: document.getElementById("group-baseline"),
    groupAnes: document.getElementById("group-anesthetic"),
    groupPsych: document.getElementById("group-psychedelic"),
    modeGroup: document.getElementById("mode-group"),
    modeCaption: document.getElementById("mode-caption"),
    doseSlider: document.getElementById("dose-slider"),
    doseReadout: document.getElementById("dose-readout"),
    appliedReadout: document.getElementById("applied-readout"),
    timeSlider: document.getElementById("time-slider"),
    stimMarkers: document.getElementById("stim-markers"),
    btnPlay: document.getElementById("btn-play"),
    btnResetTime: document.getElementById("btn-reset-time"),
    btnZoom: document.getElementById("btn-zoom"),
    btnResetRot: document.getElementById("btn-reset-rot"),
    speedSelect: document.getElementById("speed-select"),
    chkGhost: document.getElementById("chk-ghost"),
    shiftBanner: document.getElementById("shift-banner"),
    shiftText: document.getElementById("shift-banner-text"),
    scenarioDesc: document.getElementById("scenario-desc"),
    mDn: document.getElementById("m-dn"),
    mDnSub: document.getElementById("m-dn-sub"),
    mAsoma: document.getElementById("m-asoma"),
    mAsomaSub: document.getElementById("m-asoma-sub"),
    mAhz: document.getElementById("m-ahz"),
    mAhzSub: document.getElementById("m-ahz-sub"),
    mCa: document.getElementById("m-ca"),
    mCaSub: document.getElementById("m-ca-sub"),
    mTr: document.getElementById("m-tr"),
  };

  async function fetchJsonGz(url) {
    const resp = await fetch(url);
    if (!resp.ok) throw new Error(`HTTP ${resp.status} for ${url}`);
    const bytes = new Uint8Array(await resp.arrayBuffer());
    // Detect gzip magic bytes (0x1f 0x8b) so servers that auto-decompress
    // (Content-Encoding: gzip) do not trigger a double-decompression error.
    if (bytes.length >= 2 && bytes[0] === 0x1f && bytes[1] === 0x8b) {
      if (typeof DecompressionStream === "undefined") {
        throw new Error("Browser does not support DecompressionStream('gzip').");
      }
      const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream("gzip"));
      const text = await new Response(stream).text();
      return JSON.parse(text);
    }
    return JSON.parse(new TextDecoder("utf-8").decode(bytes));
  }

  function decodeB64(b64, key) {
    if (state.decoded.has(key)) return state.decoded.get(key);
    const bin = atob(b64);
    const out = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i++) out[i] = bin.charCodeAt(i);
    state.decoded.set(key, out);
    return out;
  }

  function setLoading(show, text) {
    if (text) el.loadingText.textContent = text;
    el.loading.classList.toggle("hidden", !show);
  }

  function currentDoseKey() {
    const d = state.meta.dose_levels[state.doseIdx];
    return d.toFixed(2);
  }

  function getActiveBundle() {
    if (state.scenario === "baseline" || state.doseIdx === 0) {
      return {
        label: "Baseline (unperturbed)",
        applied: {},
        metrics: state.baseline.metrics,
        replay: state.baseline.modes[state.mode],
        key: `baseline|${state.mode}`,
        isBaseline: true,
        description: "Unperturbed Hay et al. (2011) L5PCbiophys3 baseline (cell1.asc).",
      };
    }
    const scData = state.cache.get(state.scenario);
    if (!scData) return null;
    const dk = currentDoseKey();
    const dEntry = scData.doses[dk];
    return {
      label: scData.label,
      applied: dEntry.applied,
      metrics: dEntry.metrics,
      replay: dEntry.modes[state.mode],
      key: `${state.scenario}|${dk}|${state.mode}`,
      isBaseline: false,
      description: scData.description,
    };
  }

  function buildUI() {
    // Baseline pill
    const baseBtn = document.createElement("button");
    baseBtn.type = "button";
    baseBtn.className = "pill-btn base";
    baseBtn.dataset.scenario = "baseline";
    baseBtn.textContent = "Baseline";
    baseBtn.addEventListener("click", () => selectScenario("baseline"));
    el.groupBase.appendChild(baseBtn);

    for (const s of state.meta.scenarios) {
      const btn = document.createElement("button");
      btn.type = "button";
      const cls = s.effector === "anesthetic_like" ? "anes" : "psych";
      btn.className = `pill-btn ${cls}`;
      btn.dataset.scenario = s.name;
      btn.textContent = SHORT_LABELS[s.name] || s.name;
      btn.title = s.label;
      btn.addEventListener("click", () => selectScenario(s.name));
      (cls === "anes" ? el.groupAnes : el.groupPsych).appendChild(btn);
    }

    for (const m of state.meta.modes) {
      const btn = document.createElement("button");
      btn.type = "button";
      btn.className = "seg-btn";
      btn.dataset.mode = m;
      btn.textContent = MODE_INFO[m].label;
      btn.addEventListener("click", () => {
        state.mode = m;
        syncControls();
        renderAll();
      });
      el.modeGroup.appendChild(btn);
    }

    el.timeSlider.max = String(state.meta.times_ms.length - 1);
    el.timeSlider.value = String(state.frame);

    // Stimulus timing ticks along scrubber
    const t0 = state.meta.times_ms[0];
    const t1 = state.meta.times_ms[state.meta.times_ms.length - 1];
    const pct = (t) => `${((t - t0) / (t1 - t0)) * 100}%`;
    el.stimMarkers.innerHTML =
      `<span class="stim-tick soma" style="left:${pct(295)}">▲ soma 295</span>` +
      `<span class="stim-tick epsp" style="left:${pct(300)};top:0">▲ EPSP 300</span>`;
  }

  async function selectScenario(name) {
    const token = ++state.loadToken;
    const prevScenario = state.scenario;
    const prevDoseIdx = state.doseIdx;

    if (name !== "baseline" && !state.cache.has(name)) {
      const metaEntry = state.meta.scenarios.find((s) => s.name === name);
      setLoading(true, `Loading ${SHORT_LABELS[name] || name} (${metaEntry.size_kb} KB)…`);
      try {
        const data = await fetchJsonGz(`data/${metaEntry.file}`);
        if (token !== state.loadToken) return; // superseded by newer click
        state.cache.set(name, data);
      } catch (err) {
        if (token !== state.loadToken) return;
        // Restore previous valid state rather than stranding the UI on a missing scenario.
        state.scenario = prevScenario;
        state.doseIdx = prevDoseIdx;
        setLoading(false);
        el.shiftBanner.classList.remove("hidden");
        el.shiftText.textContent =
          `Could not load ${SHORT_LABELS[name] || name} (${err.message}). ` +
          `Is the local server still running?`;
        return;
      }
    }

    if (token !== state.loadToken) return;
    state.scenario = name;
    if (name === "baseline") {
      state.doseIdx = 0;
    } else if (state.doseIdx === 0) {
      state.doseIdx = 4; // Jump straight to dose = 1.00 so users immediately see the effect!
    }
    setLoading(false);
    syncControls();
    renderAll();
  }

  function formatDelta(val, baseVal, digits = 1, unit = "") {
    if (val == null || baseVal == null) return "";
    const d = val - baseVal;
    const sign = d > 0 ? "+" : "";
    const cls = Math.abs(d) < 1e-6 ? "" : d > 0 ? "up" : "down";
    return { text: `${sign}${d.toFixed(digits)}${unit} vs base`, cls };
  }

  function syncControls() {
    document.querySelectorAll(".pill-btn").forEach((b) => {
      b.classList.toggle("active", b.dataset.scenario === state.scenario);
    });
    document.querySelectorAll(".seg-btn").forEach((b) => {
      b.classList.toggle("active", b.dataset.mode === state.mode);
    });

    el.doseSlider.value = String(state.doseIdx);
    el.doseSlider.disabled = state.scenario === "baseline";
    el.doseReadout.textContent = state.meta.dose_levels[state.doseIdx].toFixed(2);
    el.modeBadge.textContent = MODE_INFO[state.mode].label;
    el.modeCaption.textContent = MODE_INFO[state.mode].desc;

    const bundle = getActiveBundle();
    if (!bundle) return;
    el.scenarioTitle.textContent = bundle.label;
    el.scenarioDesc.innerHTML = `${bundle.description} &middot; <em>Midpoint across analyst-selected exploratory range (<code>v1.0.0</code> metrics).</em>`;

    if (bundle.isBaseline) {
      el.appliedReadout.textContent = "Unperturbed Hay 2011 L5PCbiophys3 baseline";
    } else {
      const parts = Object.entries(bundle.applied).map(([k, v]) => {
        if (k.endsWith("_scale")) return `${k.replace("apical_", "").replace("_scale", "")}: ×${v.toFixed(2)}`;
        if (k.endsWith("_nS")) return `shunt: ${v.toFixed(1)} nS`;
        if (k.endsWith("_nA")) return `drive: +${v.toFixed(3)} nA`;
        return `${k}: ${v}`;
      });
      el.appliedReadout.textContent = parts.join(" · ");
    }

    const m = bundle.metrics;
    const bm = state.baseline.metrics;

    el.mDn.textContent = m.delta_spike_synergy == null ? "—" : `${m.delta_spike_synergy > 0 ? "+" : ""}${m.delta_spike_synergy}`;
    el.mDnSub.textContent = `${m.bap_soma_spike_count} / ${m.epsp_soma_spike_count} / ${m.bac_soma_spike_count} / ${m.caburst_soma_spike_count}`;
    el.mDnSub.className = "m-sub";

    el.mAsoma.textContent = m.delta_soma_depol_area_mV_ms == null ? "—" : `${m.delta_soma_depol_area_mV_ms > 0 ? "+" : ""}${m.delta_soma_depol_area_mV_ms.toFixed(1)}`;
    const ds = formatDelta(m.delta_soma_depol_area_mV_ms, bm.delta_soma_depol_area_mV_ms, 1, " mV·ms");
    el.mAsomaSub.textContent = bundle.isBaseline ? "mV·ms (baseline)" : ds.text;
    el.mAsomaSub.className = `m-sub ${bundle.isBaseline ? "" : ds.cls}`;

    el.mAhz.textContent = m.delta_hotzone_depol_area_mV_ms == null ? "—" : `${m.delta_hotzone_depol_area_mV_ms > 0 ? "+" : ""}${m.delta_hotzone_depol_area_mV_ms.toFixed(0)}`;
    const dh = formatDelta(m.delta_hotzone_depol_area_mV_ms, bm.delta_hotzone_depol_area_mV_ms, 0, " mV·ms");
    el.mAhzSub.textContent = bundle.isBaseline ? "mV·ms (baseline)" : dh.text;
    el.mAhzSub.className = `m-sub ${bundle.isBaseline ? "" : dh.cls}`;

    el.mCa.textContent = m.delta_hotzone_cai_integral_mM_ms == null ? "—" : `${m.delta_hotzone_cai_integral_mM_ms > 0 ? "+" : ""}${m.delta_hotzone_cai_integral_mM_ms.toFixed(4)}`;
    const dc = formatDelta(m.delta_hotzone_cai_integral_mM_ms, bm.delta_hotzone_cai_integral_mM_ms, 4, " mM·ms");
    el.mCaSub.textContent = bundle.isBaseline ? "mM·ms (baseline)" : dc.text;
    el.mCaSub.className = `m-sub ${bundle.isBaseline ? "" : dc.cls}`;

    const etr = m.epsp_transfer_ratio == null ? "—" : m.epsp_transfer_ratio.toFixed(3);
    const binv = m.bap_invasion_ratio == null ? "—" : m.bap_invasion_ratio.toFixed(3);
    el.mTr.textContent = `${etr} / ${binv}`;

    const shifted = Array.isArray(m.flags) && m.flags.includes("single_input_baseline_shifted");
    el.shiftBanner.classList.toggle("hidden", !shifted);
    if (shifted) {
      el.shiftText.textContent =
        `BAP alone fired ${m.bap_soma_spike_count} spike(s) (baseline = 1; bAP invasion ${binv}). ` +
        `Try switching to BAP mode to watch the single pulse saturate the apical Ca²⁺ plateau.`;
    }
  }

  function resizeCanvas(canvas) {
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const rect = canvas.getBoundingClientRect();
    const w = Math.max(100, Math.round(rect.width * dpr));
    const h = Math.max(100, Math.round(rect.height * dpr));
    if (canvas.width !== w || canvas.height !== h) {
      canvas.width = w;
      canvas.height = h;
    }
    return { w, h, dpr, cw: rect.width, ch: rect.height };
  }

  function renderNeuron() {
    const bundle = getActiveBundle();
    if (!bundle || !state.morph) return;
    const { dpr, cw, ch } = resizeCanvas(el.neuronCanvas);
    const ctx = el.neuronCanvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, cw, ch);

    const segBytes = decodeB64(bundle.replay.seg_v_b64, bundle.key);
    const nSeg = state.meta.n_segments;
    const rowOff = state.frame * nSeg;
    const t = state.meta.times_ms[state.frame];
    el.hudClock.textContent = `t = ${t.toFixed(1)} ms`;

    const cosY = Math.cos(state.rotY);
    const sinY = Math.sin(state.rotY);
    const b = state.morph.bounds;

    const yMin = state.zoomTrunk ? -40 : b.y[0] - 25;
    const yMax = state.zoomTrunk ? 920 : b.y[1] + 35;
    const xSpan = state.zoomTrunk ? 360 : (b.x[1] - b.x[0]) + 80;
    const ySpan = yMax - yMin;
    const padX = 28;
    const padY = 28;
    const scale = Math.min((cw - padX * 2) / xSpan, (ch - padY * 2) / ySpan);
    const cx = cw * 0.5;
    const yMid = 0.5 * (yMin + yMax);
    const cy = ch * 0.52;

    const proj = (x, y, z) => {
      const xr = x * cosY + z * sinY;
      return [cx + xr * scale, cy - (y - yMid) * scale];
    };

    ctx.lineCap = "round";
    ctx.lineJoin = "round";

    // Draw dendrites & axon first; draw soma on top.
    const edges = state.morph.edges;
    for (let i = 0; i < edges.length; i++) {
      const e = edges[i];
      const stype = e[8];
      if (stype === 0) continue;
      const q = segBytes[rowOff + e[7]];
      const [x0, y0] = proj(e[0], e[1], e[2]);
      const [x1, y1] = proj(e[3], e[4], e[5]);
      const lw = Math.max(stype === 3 ? 1.5 : 1.05, Math.min(7.5, e[6] * scale * 1.15));

      // Subtle glow for hot depolarized segments (Ca2+ plateau / AP)
      if (q > 125) {
        ctx.strokeStyle = CMAP[q];
        ctx.globalAlpha = 0.28;
        ctx.lineWidth = lw + 3.2;
        ctx.beginPath();
        ctx.moveTo(x0, y0);
        ctx.lineTo(x1, y1);
        ctx.stroke();
        ctx.globalAlpha = 1.0;
      }

      ctx.strokeStyle = CMAP[q];
      ctx.lineWidth = lw;
      ctx.beginPath();
      ctx.moveTo(x0, y0);
      ctx.lineTo(x1, y1);
      ctx.stroke();
    }

    // Soma body
    const somaQ = segBytes[rowOff];
    const [sx, sy] = proj(0, 0, 0);
    const sr = Math.max(6.5, 11.5 * scale);
    if (somaQ > 120) {
      const grad = ctx.createRadialGradient(sx, sy, sr * 0.2, sx, sy, sr * 2.8);
      grad.addColorStop(0, CMAP[somaQ]);
      grad.addColorStop(1, "rgba(245, 158, 11, 0)");
      ctx.fillStyle = grad;
      ctx.beginPath();
      ctx.arc(sx, sy, sr * 2.8, 0, Math.PI * 2);
      ctx.fill();
    }
    ctx.fillStyle = CMAP[somaQ];
    ctx.strokeStyle = "rgba(255,255,255,0.45)";
    ctx.lineWidth = 1.1;
    ctx.beginPath();
    ctx.ellipse(sx, sy, sr * 0.85, sr * 1.15, 0, 0, Math.PI * 2);
    ctx.fill();
    ctx.stroke();

    // Active stimulus pulse rings
    const hasSomaStim = state.mode === "BAC" || state.mode === "BAP";
    const hasEpspStim = state.mode === "BAC" || state.mode === "EPSP" || state.mode === "CaBurst";
    if (hasSomaStim && t >= 295.0 && t <= 303.0) {
      const p = (t - 295.0) / 8.0;
      ctx.strokeStyle = `rgba(255,255,255,${(1 - p) * 0.9})`;
      ctx.lineWidth = 2;
      ctx.beginPath();
      ctx.arc(sx, sy, sr + p * 26, 0, Math.PI * 2);
      ctx.stroke();
    }

    const d620 = state.morph.sites.distal_620;
    const [dx, dy] = proj(d620.xyz[0], d620.xyz[1], d620.xyz[2]);
    if (hasEpspStim && t >= 300.0 && t <= 314.0) {
      const p = (t - 300.0) / 14.0;
      ctx.strokeStyle = `rgba(251,113,133,${(1 - p) * 0.95})`;
      ctx.lineWidth = 2.2;
      ctx.beginPath();
      ctx.arc(dx, dy, 6 + p * 30, 0, Math.PI * 2);
      ctx.stroke();
    }

    // Site labels with live membrane voltage
    const hz = state.morph.sites.hotzone_777;
    const [hx, hy] = proj(hz.xyz[0], hz.xyz[1], hz.xyz[2]);
    const somaV = bundle.replay.soma_mV[state.frame];
    const distV = bundle.replay.distal_mV[state.frame];
    const hzV = bundle.replay.hotzone_mV[state.frame];

    drawMarker(ctx, sx, sy, "#f8fafc", `Soma  ${somaV.toFixed(0)} mV`, 56, 20);
    drawMarker(ctx, dx, dy, "#fb7185", `620 μm  ${distV.toFixed(0)} mV`, 58, 4);
    drawMarker(ctx, hx, hy, "#f59e0b", `777 μm Hz  ${hzV.toFixed(0)} mV`, 62, -10);
  }

  function drawMarker(ctx, x, y, color, label, ox, oy) {
    ctx.fillStyle = color;
    ctx.beginPath();
    ctx.arc(x, y, 3.6, 0, Math.PI * 2);
    ctx.fill();

    ctx.strokeStyle = color;
    ctx.globalAlpha = 0.55;
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.moveTo(x + 4, y);
    ctx.lineTo(x + ox - 4, y + oy);
    ctx.stroke();
    ctx.globalAlpha = 1.0;

    ctx.font = "600 10.5px ui-monospace, SFMono-Regular, Menlo, monospace";
    const tw = ctx.measureText(label).width;
    const lx = x + ox - 2;
    const ly = y + oy;
    ctx.fillStyle = "rgba(7, 11, 20, 0.78)";
    ctx.fillRect(lx - 4, ly - 8, tw + 8, 16);
    ctx.strokeStyle = "rgba(148, 163, 184, 0.2)";
    ctx.lineWidth = 1;
    ctx.strokeRect(lx - 4, ly - 8, tw + 8, 16);
    ctx.fillStyle = color;
    ctx.textBaseline = "middle";
    ctx.fillText(label, lx, ly);
  }

  function renderTraces() {
    const bundle = getActiveBundle();
    if (!bundle) return;
    const { dpr, cw, ch } = resizeCanvas(el.traceCanvas);
    const ctx = el.traceCanvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, cw, ch);

    const times = state.meta.times_ms;
    const tMin = times[0];
    const tMax = times[times.length - 1];
    const padL = 48;
    const padR = 14;
    const padT = 12;
    const padB = 22;
    const gap = 14;
    const plotW = cw - padL - padR;
    const vH = (ch - padT - padB - gap) * 0.72;
    const cTop = padT + vH + gap;
    const cH = (ch - padT - padB - gap) * 0.28;

    const tx = (t) => padL + ((t - tMin) / (tMax - tMin)) * plotW;
    const vy = (v) => padT + ((46 - v) / (46 - -90)) * vH;

    // Subtle horizontal gridlines for voltage
    ctx.strokeStyle = "rgba(148, 163, 184, 0.12)";
    ctx.lineWidth = 1;
    ctx.font = "10px ui-monospace, SFMono-Regular, Menlo, monospace";
    ctx.fillStyle = "#64748b";
    ctx.textAlign = "right";
    ctx.textBaseline = "middle";
    for (const gv of [-80, -40, 0, 40]) {
      const y = vy(gv);
      ctx.beginPath();
      ctx.moveTo(padL, y);
      ctx.lineTo(padL + plotW, y);
      ctx.stroke();
      ctx.fillText(`${gv}`, padL - 6, y);
    }

    // Stimulus timing bands
    if (state.mode === "BAC" || state.mode === "BAP") {
      ctx.fillStyle = "rgba(248, 250, 252, 0.06)";
      ctx.fillRect(tx(295), padT, tx(300) - tx(295), vH);
    }
    if (state.mode === "BAC" || state.mode === "EPSP" || state.mode === "CaBurst") {
      ctx.strokeStyle = "rgba(251, 113, 133, 0.35)";
      ctx.setLineDash([2, 3]);
      ctx.beginPath();
      ctx.moveTo(tx(300), padT);
      ctx.lineTo(tx(300), cTop + cH);
      ctx.stroke();
      ctx.setLineDash([]);
    }

    const drawSeries = (arr, yFn, color, width, dash = [], alpha = 1.0) => {
      ctx.strokeStyle = color;
      ctx.lineWidth = width;
      ctx.globalAlpha = alpha;
      ctx.setLineDash(dash);
      ctx.beginPath();
      for (let i = 0; i < times.length; i++) {
        const px = tx(times[i]);
        const py = yFn(arr[i]);
        if (i === 0) ctx.moveTo(px, py);
        else ctx.lineTo(px, py);
      }
      ctx.stroke();
      ctx.setLineDash([]);
      ctx.globalAlpha = 1.0;
    };

    const baseRep = state.baseline.modes[state.mode];
    if (state.showGhost && !bundle.isBaseline) {
      drawSeries(baseRep.soma_mV, vy, "#f8fafc", 1.1, [2, 3], 0.28);
      drawSeries(baseRep.hotzone_mV, vy, "#f59e0b", 1.1, [2, 3], 0.28);
    }
    drawSeries(bundle.replay.distal_mV, vy, "#fb7185", 1.7);
    drawSeries(bundle.replay.hotzone_mV, vy, "#f59e0b", 1.6, [5, 3]);
    drawSeries(bundle.replay.soma_mV, vy, "#f8fafc", 1.9);

    // [Ca2+] subpanel
    const caAll = bundle.replay.hotzone_cai_uM.concat(baseRep.hotzone_cai_uM);
    const cMin = Math.min(...caAll);
    const cMax = Math.max(cMin + 0.1, Math.max(...caAll) * 1.08);
    const cy = (c) => cTop + ((cMax - c) / (cMax - cMin)) * cH;

    ctx.strokeStyle = "rgba(148, 163, 184, 0.16)";
    ctx.strokeRect(padL, cTop, plotW, cH);
    ctx.fillStyle = "#64748b";
    ctx.fillText(cMax.toFixed(1), padL - 6, cTop + 5);
    ctx.fillText(cMin.toFixed(1), padL - 6, cTop + cH - 4);
    ctx.save();
    ctx.fillStyle = "#22d3ee";
    ctx.textAlign = "left";
    ctx.fillText("[Ca²⁺] μM", padL + 6, cTop + 9);
    ctx.restore();

    if (state.showGhost && !bundle.isBaseline) {
      drawSeries(baseRep.hotzone_cai_uM, cy, "#22d3ee", 1.1, [2, 3], 0.3);
    }
    drawSeries(bundle.replay.hotzone_cai_uM, cy, "#22d3ee", 1.8);

    // X-axis labels
    ctx.textAlign = "center";
    ctx.textBaseline = "top";
    ctx.fillStyle = "#64748b";
    for (let gt = 290; gt <= 390; gt += 20) {
      ctx.fillText(`${gt} ms`, tx(gt), cTop + cH + 5);
    }

    // Playhead
    const px = tx(times[state.frame]);
    ctx.strokeStyle = "rgba(255, 255, 255, 0.78)";
    ctx.lineWidth = 1.4;
    ctx.beginPath();
    ctx.moveTo(px, padT);
    ctx.lineTo(px, cTop + cH);
    ctx.stroke();

    // Live dots on playhead
    for (const [val, yFn, color] of [
      [bundle.replay.soma_mV[state.frame], vy, "#f8fafc"],
      [bundle.replay.distal_mV[state.frame], vy, "#fb7185"],
      [bundle.replay.hotzone_mV[state.frame], vy, "#f59e0b"],
      [bundle.replay.hotzone_cai_uM[state.frame], cy, "#22d3ee"],
    ]) {
      ctx.fillStyle = color;
      ctx.beginPath();
      ctx.arc(px, yFn(val), 3.4, 0, Math.PI * 2);
      ctx.fill();
    }
  }

  function renderAll() {
    el.timeSlider.value = String(state.frame);
    renderNeuron();
    renderTraces();
  }

  function stepLoop(now) {
    if (!state.playing) {
      state.rafId = null;
      return;
    }
    if (!state.lastTick) state.lastTick = now;
    const dtRealSec = Math.min(0.1, Math.max(0, (now - state.lastTick) / 1000.0));
    state.lastTick = now;

    // 1x speed = 35 simulation ms per real second (smooth visual speed for AP propagation)
    const simMsAdvance = dtRealSec * 35.0 * state.speed;
    const times = state.meta.times_ms;
    const targetSimT = times[state.frame] + simMsAdvance;
    if (targetSimT >= times[times.length - 1]) {
      const startIdx = times.findIndex((t) => t >= 294.0);
      state.frame = startIdx >= 0 ? startIdx : 0; // loop smoothly through the active burst
    } else {
      while (state.frame + 1 < times.length && times[state.frame + 1] <= targetSimT) {
        state.frame++;
      }
    }
    try {
      renderAll();
    } catch (err) {
      console.error("Render error during playback:", err);
      setPlaying(false);
      return;
    }
    state.rafId = requestAnimationFrame(stepLoop);
  }

  function setPlaying(on) {
    state.playing = Boolean(on);
    if (state.rafId !== null) {
      cancelAnimationFrame(state.rafId);
      state.rafId = null;
    }
    el.btnPlay.innerHTML = state.playing ? "&#9646;&#9646; Pause" : "&#9654; Play";
    if (state.playing) {
      const times = state.meta && state.meta.times_ms;
      if (times && state.frame >= times.length - 1) {
        const startIdx = times.findIndex((t) => t >= 294.0);
        state.frame = startIdx >= 0 ? startIdx : 0;
      }
      state.lastTick = 0;
      state.rafId = requestAnimationFrame(stepLoop);
    }
  }

  function bindEvents() {
    el.doseSlider.addEventListener("input", () => {
      state.doseIdx = Number(el.doseSlider.value);
      syncControls();
      renderAll();
    });

    el.timeSlider.addEventListener("input", () => {
      setPlaying(false);
      state.frame = Number(el.timeSlider.value);
      renderAll();
    });

    el.btnPlay.addEventListener("click", () => setPlaying(!state.playing));
    el.btnResetTime.addEventListener("click", () => {
      state.frame = 0;
      renderAll();
    });
    el.speedSelect.addEventListener("change", () => {
      state.speed = Number(el.speedSelect.value);
    });
    el.chkGhost.addEventListener("change", () => {
      state.showGhost = el.chkGhost.checked;
      renderTraces();
    });
    el.btnZoom.addEventListener("click", () => {
      state.zoomTrunk = !state.zoomTrunk;
      el.btnZoom.classList.toggle("active", state.zoomTrunk);
      el.btnZoom.textContent = state.zoomTrunk ? "Full arbor" : "Trunk zoom";
      renderNeuron();
    });
    el.btnResetRot.addEventListener("click", () => {
      state.rotY = 0.12;
      renderNeuron();
    });

    // Drag to rotate 3D neuron
    let dragging = false;
    let lastX = 0;
    el.neuronCanvas.addEventListener("pointerdown", (e) => {
      dragging = true;
      lastX = e.clientX;
      el.neuronCanvas.setPointerCapture(e.pointerId);
    });
    el.neuronCanvas.addEventListener("pointermove", (e) => {
      if (!dragging) return;
      state.rotY += (e.clientX - lastX) * 0.008;
      lastX = e.clientX;
      renderNeuron();
    });
    const endDrag = () => { dragging = false; };
    el.neuronCanvas.addEventListener("pointerup", endDrag);
    el.neuronCanvas.addEventListener("pointercancel", endDrag);

    // Click/drag on oscilloscope to scrub time
    let scrubbing = false;
    const scrubTo = (clientX) => {
      const rect = el.traceCanvas.getBoundingClientRect();
      const padL = 48;
      const padR = 14;
      const u = Math.max(0, Math.min(1, (clientX - rect.left - padL) / (rect.width - padL - padR)));
      const times = state.meta.times_ms;
      const target = times[0] + u * (times[times.length - 1] - times[0]);
      let best = 0;
      let bestD = Infinity;
      for (let i = 0; i < times.length; i++) {
        const d = Math.abs(times[i] - target);
        if (d < bestD) { bestD = d; best = i; }
      }
      state.frame = best;
      renderAll();
    };
    el.traceCanvas.addEventListener("pointerdown", (e) => {
      scrubbing = true;
      setPlaying(false);
      el.traceCanvas.setPointerCapture(e.pointerId);
      scrubTo(e.clientX);
    });
    el.traceCanvas.addEventListener("pointermove", (e) => {
      if (scrubbing) scrubTo(e.clientX);
    });
    el.traceCanvas.addEventListener("pointerup", () => { scrubbing = false; });

    window.addEventListener("keydown", (e) => {
      if (e.code === "Space" && e.target.tagName !== "INPUT" && e.target.tagName !== "SELECT") {
        e.preventDefault();
        setPlaying(!state.playing);
      }
    });
    window.addEventListener("resize", renderAll);
  }

  async function init() {
    try {
      const [meta, morph, baseline] = await Promise.all([
        fetch("data/meta.json").then((r) => { if (!r.ok) throw new Error(`HTTP ${r.status}`); return r.json(); }),
        fetch("data/morphology.json").then((r) => { if (!r.ok) throw new Error(`HTTP ${r.status}`); return r.json(); }),
        fetchJsonGz("data/baseline.json.gz"),
      ]);
      state.meta = meta;
      state.morph = morph;
      state.baseline = baseline;
      // Start at 294 ms so the somatic pulse fires almost immediately on play.
      const startIdx = meta.times_ms.findIndex((t) => t >= 294.0);
      state.frame = startIdx >= 0 ? startIdx : 0;

      buildUI();
      bindEvents();
      syncControls();
      renderAll();
      setLoading(false);
      setPlaying(true); // Instant "alive" feeling on page load!
    } catch (err) {
      setLoading(true, `Could not load simulation bundle (${err.message}). Serve docs/viz/ over HTTP (e.g., python -m http.server -d docs/viz 8000).`);
    }
  }

  init();
})();
