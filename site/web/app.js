// FRENKEL // Oxide Percolation & Pinch-the-Gate Lab (2AM Logic)
// Client-side ES module driving crates/frenkel-wasm at 60 fps + WebAudio synthwave & announcer.

import init, {
  OxideGameSession,
  dielectric_catalog,
  run_weibull_lab,
} from "./pkg/frenkel_wasm.js";
import { FrenkelAudioEngine } from "./audio.js";
import { preloadScorecardOwl, renderScorecardPng } from "./scorecard.js";

const MONO = 'ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, "Liberation Mono", "Courier New", monospace';
const MIN_TOX = 1.0;
const MAX_TOX = 8.0;

const audio = new FrenkelAudioEngine();

// Global app state
const state = {
  wasmReady: false,
  wasmBytesRaw: 0,
  catalog: [],
  mode: "game", // "game" | "lab"
  seedHex: "0x2A07",
  seedNum: 0x2a07,
  startLevel: 0,
  autoAdvance: true,

  // Game session & live state
  session: null,
  running: false, // false while waiting at start overlay
  pendingAutoStart: false,
  hasPlayedOnce: false,
  targetToxNm: 3.4,
  snap: null,
  lookaheadV: new Float64Array(180),
  lookaheadLvl: new Uint8Array(180),
  prevDefects: 0,
  prevStageTransitions: 0,
  zapTimestampMs: 0,
  zapOverlayTimer: null,
  owlState: "idle",
  owlRecoverTimer: null,
  owlImage: null,
  keysHeld: { up: false, down: false },

  // Lab state
  lab: {
    dielectric: "sio2",
    mode: "percolation",
    t_ox_nm: 3.0,
    voltage_v: 4.0,
    temperature_k: 360,
    samples: 48,
    c_par_ff: 35,
  },
  labData: null,
  labWorker: null,
  labReqId: 0,
  orbit: { yaw: 0.62, pitch: 0.42, dragging: false, lastX: 0, lastY: 0 },
};

// DOM references
const el = {
  tabGame: document.getElementById("tab-game"),
  tabLab: document.getElementById("tab-lab"),
  tabAbout: document.getElementById("tab-about"),
  panelGame: document.getElementById("panel-game"),
  panelLab: document.getElementById("panel-lab"),
  panelAbout: document.getElementById("panel-about"),
  btnAboutPlay: document.getElementById("btn-about-play"),
  btnAboutLab: document.getElementById("btn-about-lab"),
  btnAudio: document.getElementById("btn-audio-toggle"),
  topbarOwl: document.getElementById("topbar-owl"),

  hudScore: document.getElementById("hud-score"),
  hudMult: document.getElementById("hud-mult"),
  hudStage: document.getElementById("hud-stage"),
  hudKappa: document.getElementById("hud-kappa"),
  hudStageBar: document.getElementById("hud-stage-bar"),
  hudTox: document.getElementById("hud-tox"),
  hudEot: document.getElementById("hud-eot"),
  hudField: document.getElementById("hud-field"),
  hudTraps: document.getElementById("hud-traps"),
  hudDangerBar: document.getElementById("hud-danger-bar"),
  hudCox: document.getElementById("hud-cox"),
  hudLeak: document.getElementById("hud-leak"),
  hudLamp: document.getElementById("hud-fault-lamp"),

  gameCanvas: document.getElementById("game-canvas"),
  stageToast: document.getElementById("stage-toast"),
  startOverlay: document.getElementById("start-overlay"),
  zapOverlay: document.getElementById("zap-overlay"),
  btnStartGame: document.getElementById("btn-start-game"),
  btnRetryGame: document.getElementById("btn-retry-game"),
  btnNewSeedOverlay: document.getElementById("btn-new-seed-overlay"),
  btnShareLinkOverlay: document.getElementById("btn-share-link-overlay"),
  btnSharePngOverlay: document.getElementById("btn-share-png-overlay"),

  zapSeedTag: document.getElementById("zap-seed-tag"),
  zapScore: document.getElementById("zap-score"),
  zapStage: document.getElementById("zap-stage"),
  zapTime: document.getElementById("zap-time"),
  zapClosest: document.getElementById("zap-closest"),
  zapTspot: document.getElementById("zap-tspot"),
  zapRbd: document.getElementById("zap-rbd"),
  zapDefects: document.getElementById("zap-defects"),

  toxFader: document.getElementById("tox-fader"),
  caliperReadout: document.getElementById("caliper-readout"),
  stageButtons: document.querySelectorAll("#stage-buttons .stage-btn"),
  chkAutoAdvance: document.getElementById("chk-auto-advance"),
  inputSeed: document.getElementById("input-seed"),
  btnRandomSeed: document.getElementById("btn-random-seed"),
  btnResetRun: document.getElementById("btn-reset-run"),
  btnCopyLink: document.getElementById("btn-copy-link"),
  btnDownloadPng: document.getElementById("btn-download-png"),

  // Lab elements
  labDielectric: document.getElementById("lab-dielectric"),
  labMode: document.getElementById("lab-mode"),
  labTox: document.getElementById("lab-tox"),
  labVoltage: document.getElementById("lab-voltage"),
  labTemp: document.getElementById("lab-temp"),
  labSamples: document.getElementById("lab-samples"),
  labCpar: document.getElementById("lab-cpar"),
  valLabTox: document.getElementById("val-lab-tox"),
  valLabVoltage: document.getElementById("val-lab-voltage"),
  valLabTemp: document.getElementById("val-lab-temp"),
  valLabSamples: document.getElementById("val-lab-samples"),
  valLabCpar: document.getElementById("val-lab-cpar"),
  btnRunLab: document.getElementById("btn-run-lab"),
  btnLabSeed: document.getElementById("btn-lab-seed"),
  btnLabCopy: document.getElementById("btn-lab-copy"),
  btnLabPng: document.getElementById("btn-lab-png"),

  labKpiBeta: document.getElementById("lab-kpi-beta"),
  labKpiBetaCi: document.getElementById("lab-kpi-beta-ci"),
  labKpiEta: document.getElementById("lab-kpi-eta"),
  labKpiDefects: document.getElementById("lab-kpi-defects"),
  labKpiField: document.getElementById("lab-kpi-field"),
  labKpiLeak: document.getElementById("lab-kpi-leak"),
  labKpiSpot: document.getElementById("lab-kpi-spot"),
  labKpiRbd: document.getElementById("lab-kpi-rbd"),
  labStatus: document.getElementById("lab-status"),
  weibullCanvas: document.getElementById("weibull-canvas"),
  specimenCanvas: document.getElementById("specimen-canvas"),

  toast: document.getElementById("toast"),
};

function clamp(x, lo, hi) {
  return Math.max(lo, Math.min(hi, x));
}

function parseSeedInput(raw) {
  const s = String(raw || "").trim();
  const clean = s.replace(/^0x/i, "");
  let n = Number.parseInt(clean, 16);
  if (!Number.isFinite(n) || n < 0) {
    n = 0x2a07;
  }
  n = (n >>> 0) || 0x2a07;
  return {
    num: n,
    hex: `0x${n.toString(16).toUpperCase().padStart(4, "0")}`,
  };
}

function randomSeed() {
  const arr = new Uint32Array(1);
  crypto.getRandomValues(arr);
  const n = (arr[0] & 0xffff) || 0x2a07;
  return parseSeedInput(n.toString(16));
}

function formatResistance(ohm) {
  if (!Number.isFinite(ohm) || ohm <= 0) return "--";
  if (ohm >= 1e6) return `${(ohm / 1e6).toFixed(2)} MΩ`;
  if (ohm >= 1e3) return `${(ohm / 1e3).toFixed(2)} kΩ`;
  return `${ohm.toFixed(0)} Ω`;
}

function formatLeakage(j) {
  if (!Number.isFinite(j) || j <= 0) return "< 1e-18 A/cm²";
  return `${j.toExponential(1)} A/cm²`;
}

let toastTimer = null;
function showToast(msg) {
  el.toast.textContent = msg;
  el.toast.classList.remove("hidden");
  if (toastTimer) clearTimeout(toastTimer);
  toastTimer = setTimeout(() => el.toast.classList.add("hidden"), 2600);
}

let stageToastTimer = null;
function showStageToast(msg) {
  el.stageToast.textContent = msg;
  el.stageToast.classList.remove("hidden");
  if (stageToastTimer) clearTimeout(stageToastTimer);
  stageToastTimer = setTimeout(() => el.stageToast.classList.add("hidden"), 2300);
}

// ============================================================================
// URL #hash CODEC (Zero-backend reproducible challenge links)
// ============================================================================
function readHashState() {
  const raw = window.location.hash.replace(/^#/, "");
  if (!raw) return;
  const params = new URLSearchParams(raw);
  const m = params.get("m");
  if (m === "lab" || m === "game" || m === "about") {
    state.mode = m;
  }
  if (params.has("s")) {
    const parsed = parseSeedInput(params.get("s"));
    state.seedNum = parsed.num;
    state.seedHex = parsed.hex;
  }
  if (params.has("lv")) {
    state.startLevel = clamp(Number.parseInt(params.get("lv"), 10) || 0, 0, 3);
  }
  if (params.has("aa")) {
    state.autoAdvance = params.get("aa") !== "0";
  }
  if (params.has("d")) {
    const d = params.get("d");
    if (["sio2", "sion", "al2o3", "hfo2_sio2"].includes(d)) {
      state.lab.dielectric = d;
    }
  }
  if (params.has("g")) {
    const g = params.get("g");
    if (g === "percolation" || g === "dbm") state.lab.mode = g;
  }
  if (params.has("t")) state.lab.t_ox_nm = clamp(Number.parseFloat(params.get("t")) || 3.0, 1.0, 6.0);
  if (params.has("v")) state.lab.voltage_v = clamp(Number.parseFloat(params.get("v")) || 4.0, 1.2, 7.0);
  if (params.has("T")) state.lab.temperature_k = clamp(Number.parseFloat(params.get("T")) || 360, 270, 480);
  if (params.has("n")) state.lab.samples = clamp(Number.parseInt(params.get("n"), 10) || 48, 16, 112);
  if (params.has("c")) state.lab.c_par_ff = clamp(Number.parseFloat(params.get("c")) || 35, 5, 250);
}

function writeHashState() {
  const p = new URLSearchParams();
  p.set("m", state.mode);
  p.set("s", state.seedHex);
  if (state.mode === "game") {
    p.set("lv", String(state.startLevel));
    p.set("aa", state.autoAdvance ? "1" : "0");
  } else {
    p.set("d", state.lab.dielectric);
    p.set("g", state.lab.mode);
    p.set("t", state.lab.t_ox_nm.toFixed(1));
    p.set("v", state.lab.voltage_v.toFixed(2));
    p.set("T", String(Math.round(state.lab.temperature_k)));
    p.set("n", String(state.lab.samples));
    p.set("c", String(Math.round(state.lab.c_par_ff)));
  }
  const nextHash = `#${p.toString()}`;
  if (window.location.hash !== nextHash) {
    history.replaceState(null, "", nextHash);
  }
}

function syncControlsFromState() {
  el.inputSeed.value = state.seedHex;
  el.chkAutoAdvance.checked = state.autoAdvance;
  el.stageButtons.forEach((btn) => {
    const lv = Number.parseInt(btn.dataset.level, 10);
    btn.classList.toggle("active", lv === state.startLevel);
  });

  el.labDielectric.value = state.lab.dielectric;
  el.labMode.value = state.lab.mode;
  el.labTox.value = String(state.lab.t_ox_nm);
  el.labVoltage.value = String(state.lab.voltage_v);
  el.labTemp.value = String(state.lab.temperature_k);
  el.labSamples.value = String(state.lab.samples);
  el.labCpar.value = String(state.lab.c_par_ff);
  updateLabSliderLabels();
}

function updateLabSliderLabels() {
  el.valLabTox.textContent = `${Number(el.labTox.value).toFixed(1)} nm`;
  el.valLabVoltage.textContent = `${Number(el.labVoltage.value).toFixed(2)} V`;
  el.valLabTemp.textContent = `${Math.round(Number(el.labTemp.value))} K`;
  el.valLabSamples.textContent = `${Number(el.labSamples.value)}`;
  el.valLabCpar.textContent = `${Math.round(Number(el.labCpar.value))} fF`;
}

function setOwlState(nextState) {
  if (state.owlState === nextState) return;
  state.owlState = nextState;
  if (el.topbarOwl) el.topbarOwl.dataset.owlState = nextState;
}

// ============================================================================
// GAME SESSION LIFECYCLE
// ============================================================================
function resetGameSession(autoStart = false) {
  if (!state.wasmReady) return;
  if (state.zapOverlayTimer) {
    clearTimeout(state.zapOverlayTimer);
    state.zapOverlayTimer = null;
  }
  if (state.owlRecoverTimer) {
    clearTimeout(state.owlRecoverTimer);
    state.owlRecoverTimer = null;
  }
  setOwlState("idle");
  if (state.session) {
    state.session.free();
    state.session = null;
  }

  const defaultToxByStage = [3.4, 3.5, 3.8, 4.4];
  state.targetToxNm = defaultToxByStage[state.startLevel] || 3.4;

  state.session = new OxideGameSession(
    state.seedNum,
    state.startLevel,
    !state.autoAdvance
  );
  state.session.set_thickness_immediate(state.targetToxNm);

  state.snap = JSON.parse(state.session.snapshot_json());
  state.lookaheadV = state.session.lookahead_voltages(3.5, 180);
  state.lookaheadLvl = state.session.lookahead_levels(3.5, 180);
  state.prevDefects = state.snap.defect_count;
  state.prevStageTransitions = 0;
  state.zapTimestampMs = 0;

  setTargetTox(state.targetToxNm, false);
  el.zapOverlay.classList.add("hidden");

  if (autoStart) {
    state.running = true;
    state.hasPlayedOnce = true;
    el.startOverlay.classList.add("hidden");
    audio.startMusic(state.startLevel);
  } else {
    state.running = false;
    el.startOverlay.classList.remove("hidden");
    audio.stopMusic();
  }

  updateHud(state.snap);
  writeHashState();
}

function startLiveRunIfArmed() {
  if (!state.wasmReady || !state.session) {
    state.pendingAutoStart = true;
    if (el.btnStartGame) el.btnStartGame.textContent = "LOADING…";
    return;
  }
  state.pendingAutoStart = false;
  if (el.btnStartGame) el.btnStartGame.textContent = "▶ START";
  if (state.snap && state.snap.broken_down) return;
  if (!state.running) {
    state.running = true;
    state.hasPlayedOnce = true;
    el.startOverlay.classList.add("hidden");
    audio.startMusic(state.snap ? state.snap.level_index : state.startLevel);
  }
}

function canQuickReplayAfterZap() {
  return (
    state.mode === "game" &&
    Boolean(state.snap?.broken_down) &&
    performance.now() - (state.zapTimestampMs || 0) > 450
  );
}

function setTargetTox(nm, triggerStart = true) {
  const clamped = clamp(nm, MIN_TOX, MAX_TOX);
  state.targetToxNm = clamped;
  el.toxFader.value = clamped.toFixed(2);
  el.caliperReadout.textContent = `${clamped.toFixed(2)} nm`;

  if (!state.running && state.session && state.snap && !state.snap.broken_down) {
    state.session.set_thickness_immediate(clamped);
    state.snap = JSON.parse(state.session.snapshot_json());
    updateHud(state.snap);
  }
  if (triggerStart) {
    startLiveRunIfArmed();
  }
}

function updateHud(snap) {
  if (!snap) return;
  el.hudScore.textContent = Math.round(snap.score).toLocaleString("en-US");

  const multStr = snap.broken_down
    ? "⚡ ZAPPED"
    : `${snap.close_cut_multiplier.toFixed(1)}× ${snap.zone_label}`;
  el.hudMult.textContent = multStr;
  el.hudMult.className = "mult-badge";
  if (snap.broken_down) {
    el.hudMult.classList.add("zone-zap");
  } else if (snap.close_cut_multiplier >= 10.0) {
    el.hudMult.classList.add("zone-razor");
  } else if (snap.close_cut_multiplier >= 3.0) {
    el.hudMult.classList.add("zone-close");
  } else if (snap.close_cut_multiplier > 1.05) {
    el.hudMult.classList.add("zone-warm");
  }

  el.hudStage.textContent = `LVL 0${snap.level_index + 1} // ${snap.formula}`;
  el.hudKappa.textContent = `κ = ${snap.kappa_display}`;
  const stagePct =
    snap.next_stage_in_s > 0
      ? clamp(((18.0 - snap.next_stage_in_s) / 18.0) * 100, 0, 100)
      : 100;
  el.hudStageBar.style.width = `${stagePct.toFixed(1)}%`;

  el.hudTox.textContent = `${snap.t_ox_nm.toFixed(2)} nm`;
  el.hudEot.textContent = `EOT ${snap.eot_nm.toFixed(2)} nm`;

  el.hudField.textContent = `${snap.peak_layer_field_mv_cm.toFixed(1)} MV/cm`;
  el.hudTraps.textContent = `${snap.defect_count} TRAPS`;

  const dPct = clamp(snap.danger_ratio * 100, 0, 100);
  el.hudDangerBar.style.width = `${dPct.toFixed(1)}%`;
  el.hudDangerBar.style.background =
    snap.danger_ratio >= 0.92
      ? "#ff4d4d"
      : snap.danger_ratio >= 0.72
      ? "#ffa028"
      : "#3ee0e8";

  el.hudCox.textContent = `${snap.cap_density_uf_cm2.toFixed(2)} µF/cm²`;
  el.hudLeak.textContent = formatLeakage(snap.leakage_a_cm2);

  if (snap.broken_down) {
    const tk = snap.zap ? `${Math.round(snap.zap.t_spot_k)} K` : "ZAP";
    el.hudLamp.textContent = `↻ REPLAY · ${tk}`;
    el.hudLamp.title = "Click to replay immediately";
    el.hudLamp.className = "fault-lamp zapped";
  } else if (state.running) {
    el.hudLamp.textContent = `LIVE · ${snap.elapsed_s.toFixed(1)}s`;
    el.hudLamp.title = "";
    el.hudLamp.className = "fault-lamp live";
  } else {
    el.hudLamp.textContent = "READY // PINCH";
    el.hudLamp.title = "Click to start";
    el.hudLamp.className = "fault-lamp armed";
  }
}

function populateZapOverlay(snap) {
  el.zapSeedTag.textContent = `SEED ${snap.seed_hex}`;
  el.zapScore.textContent = Math.round(snap.score).toLocaleString("en-US");
  el.zapStage.textContent = `LVL 0${snap.level_index + 1} // ${snap.formula}`;
  el.zapTime.textContent = `${snap.elapsed_s.toFixed(2)}s`;
  el.zapClosest.textContent = `${snap.closest_cut_mv_cm.toFixed(1)} MV/cm @ ${snap.closest_cut_t_ox_nm.toFixed(2)} nm`;
  if (snap.zap) {
    el.zapTspot.textContent = `${Math.round(snap.zap.t_spot_k).toLocaleString("en-US")} K${
      snap.zap.melted ? " (MELT)" : ""
    }`;
    el.zapRbd.textContent = formatResistance(snap.zap.r_bd_ohm);
  } else {
    el.zapTspot.textContent = "--";
    el.zapRbd.textContent = "--";
  }
  el.zapDefects.textContent = `${snap.defect_count} (${snap.breakdown_path.length} HOP)`;
}

// ============================================================================
// 60 FPS OSCILLOSCOPE + 2.5D PINCH CAPACITOR RENDERER
// ============================================================================
function syncCanvasDpr(canvas) {
  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  const rect = canvas.getBoundingClientRect();
  const w = Math.max(300, Math.round(rect.width * dpr));
  const h = Math.max(240, Math.round(rect.height * dpr));
  if (canvas.width !== w || canvas.height !== h) {
    canvas.width = w;
    canvas.height = h;
  }
  return { w: rect.width, h: rect.height, dpr };
}

function drawGameCanvas(nowMs) {
  const canvas = el.gameCanvas;
  const { w: W, h: H, dpr } = syncCanvasDpr(canvas);
  const ctx = canvas.getContext("2d");
  ctx.save();
  ctx.scale(dpr, dpr);

  const snap = state.snap;
  ctx.fillStyle = "#0b0e13";
  ctx.fillRect(0, 0, W, H);

  if (!snap) {
    ctx.restore();
    return;
  }

  const isNarrow = W < 580;
  const splitX = isNarrow ? 0 : Math.round(W * 0.39);
  const splitY = isNarrow ? Math.round(H * 0.43) : 0;

  // Waveform plot bounds (right 61% on desktop; bottom 57% above docked prompt on mobile portrait)
  const hwLeft = isNarrow ? 14 : splitX;
  const hwRight = W - (isNarrow ? 14 : 16);
  const hwW = Math.max(80, hwRight - hwLeft);
  const hwTop = isNarrow ? splitY + 24 : 34;
  const hwBot = isNarrow ? H - 52 : H - 34;
  const hwPlotH = Math.max(80, hwBot - hwTop);

  // Subtle oscilloscope graticule
  ctx.strokeStyle = "rgba(35, 42, 54, 0.55)";
  ctx.lineWidth = 1;
  if (isNarrow) {
    const gridStepY = hwPlotH / 4;
    for (let i = 0; i <= 4; i += 1) {
      const gy = hwTop + i * gridStepY;
      ctx.beginPath();
      ctx.moveTo(12, gy);
      ctx.lineTo(W - 12, gy);
      ctx.stroke();
    }
    ctx.strokeStyle = "#232a36";
    ctx.lineWidth = 1.5;
    ctx.beginPath();
    ctx.moveTo(10, splitY);
    ctx.lineTo(W - 10, splitY);
    ctx.stroke();
  } else {
    const gridStepY = hwPlotH / 6;
    for (let i = 0; i <= 6; i += 1) {
      const gy = hwTop + i * gridStepY;
      ctx.beginPath();
      ctx.moveTo(12, gy);
      ctx.lineTo(W - 12, gy);
      ctx.stroke();
    }
  }

  // --------------------------------------------------------------------------
  // RIGHT 61% (DESKTOP) / BOTTOM 57% (MOBILE): SCROLLING VOLTAGE HIGHWAY V(t)
  // --------------------------------------------------------------------------
  // Voltage axis maximum adapts slightly for low-voltage high-k Stage 4 vs Stages 1-3
  const vMaxAxis = snap.level_index === 3 ? 4.8 : 6.8;
  const vToY = (v) => hwTop + hwPlotH * (1 - clamp(v / vMaxAxis, 0, 1.04));

  // Vertical scrolling time graticules (0.5 s divisions across 3.5 s lookahead)
  const horizonS = 3.5;
  const phaseOffset = snap.elapsed_s % 0.5;
  ctx.font = `500 10px ${MONO}`;
  ctx.fillStyle = "#8d97a5";
  for (let tTick = 0.5 - phaseOffset; tTick <= horizonS; tTick += 0.5) {
    if (tTick < 0.05) continue;
    const x = hwLeft + (tTick / horizonS) * hwW;
    ctx.strokeStyle = "rgba(35, 42, 54, 0.65)";
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.moveTo(x, hwTop);
    ctx.lineTo(x, hwBot);
    ctx.stroke();
  }

  // Fixed horizon labels
  for (const sec of [0.5, 1.5, 2.5, 3.5]) {
    const x = hwLeft + (sec / horizonS) * hwW;
    const lx = clamp(x - 14, hwLeft, hwRight - 28);
    ctx.fillText(`+${sec.toFixed(1)}s`, lx, isNarrow ? hwBot + 13 : H - 12);
  }
  // Voltage axis ticks on right margin
  ctx.textAlign = "right";
  const vStep = isNarrow ? 2 : 1;
  for (let vTick = vStep; vTick <= Math.floor(vMaxAxis); vTick += vStep) {
    const y = vToY(vTick);
    ctx.fillStyle = "rgba(141, 151, 165, 0.7)";
    ctx.fillText(`${vTick}V`, hwRight - 4, y - 3);
  }
  ctx.textAlign = "left";

  // Critical breakdown ceiling V_crit(t_ox) & 12x RAZOR EDGE target band!
  // Since field_ratio = max_i(E_i / E_crit,i) is linear in V, V_crit(t_ox) = V / field_ratio.
  const vCritNow =
    snap.field_ratio > 1e-5
      ? snap.voltage_v / snap.field_ratio
      : snap.t_ox_nm * 1.45;
  const yCrit = vToY(vCritNow);
  const yClose = vToY(vCritNow * 0.72);
  const yRazor = vToY(vCritNow * 0.92);

  // Sweet-spot scoring band (72% .. 100% V_crit)
  if (yClose > yCrit) {
    const grad = ctx.createLinearGradient(0, yClose, 0, yCrit);
    grad.addColorStop(0, "rgba(62, 224, 232, 0.06)");
    grad.addColorStop(0.65, "rgba(255, 160, 40, 0.16)");
    grad.addColorStop(1, "rgba(255, 77, 77, 0.22)");
    ctx.fillStyle = grad;
    ctx.fillRect(hwLeft, yCrit, hwW, yClose - yCrit);
  }

  // 72% CLOSE CUT onset dashed cyan line
  ctx.save();
  ctx.setLineDash([5, 5]);
  ctx.strokeStyle = "rgba(62, 224, 232, 0.55)";
  ctx.lineWidth = 1;
  ctx.beginPath();
  ctx.moveTo(hwLeft, yClose);
  ctx.lineTo(hwRight, yClose);
  ctx.stroke();

  // 92% 12x RAZOR EDGE dashed orange line
  ctx.strokeStyle = "rgba(255, 160, 40, 0.75)";
  ctx.beginPath();
  ctx.moveTo(hwLeft, yRazor);
  ctx.lineTo(hwRight, yRazor);
  ctx.stroke();
  ctx.restore();

  // 100% BREAKDOWN CEILING red line (moves dynamically as player pinches t_ox!)
  ctx.save();
  ctx.strokeStyle = "#ff4d4d";
  ctx.lineWidth = 1.5;
  ctx.shadowColor = "rgba(255, 77, 77, 0.65)";
  ctx.shadowBlur = 8;
  ctx.beginPath();
  ctx.moveTo(hwLeft, yCrit);
  ctx.lineTo(hwRight, yCrit);
  ctx.stroke();
  ctx.restore();

  ctx.font = `700 10px ${MONO}`;
  ctx.fillStyle = "#ff4d4d";
  ctx.fillText(
    `▲ ZAP CEILING ${vCritNow.toFixed(2)}V @ ${snap.t_ox_nm.toFixed(2)}nm`,
    hwLeft + (isNarrow ? 6 : 10),
    Math.max(hwTop + 11, yCrit - 5)
  );
  if (yClose - yCrit > 16) {
    ctx.fillStyle = "#ffa028";
    ctx.fillText("12× EDGE", hwLeft + (isNarrow ? 6 : 10), Math.min(hwBot - 5, yClose - 4));
  }

  // Stage transition gate markers scrolling down the highway
  const lvls = state.lookaheadLvl;
  const stageNames = ["LVL 01 // SiO₂", "LVL 02 // SiON", "LVL 03 // Al₂O₃", "LVL 04 // HfO₂/SiO₂"];
  for (let i = 1; i < lvls.length; i += 1) {
    if (lvls[i] !== lvls[i - 1]) {
      const gx = hwLeft + (i / (lvls.length - 1)) * hwW;
      ctx.save();
      ctx.strokeStyle = "#3ee0e8";
      ctx.lineWidth = 2;
      ctx.setLineDash([6, 4]);
      ctx.beginPath();
      ctx.moveTo(gx, hwTop);
      ctx.lineTo(gx, hwBot);
      ctx.stroke();
      ctx.setLineDash([]);
      ctx.fillStyle = "#0b0e13";
      ctx.fillRect(gx + 5, hwTop + 6, 132, 19);
      ctx.strokeRect(gx + 5, hwTop + 6, 132, 19);
      ctx.font = `700 10px ${MONO}`;
      ctx.fillStyle = "#3ee0e8";
      ctx.fillText(stageNames[lvls[i]] || "NEXT STAGE", gx + 9, hwTop + 19);
      ctx.restore();
    }
  }

  // Approaching V(t) oscilloscope waveform trace
  const wave = state.lookaheadV;
  if (wave && wave.length > 1) {
    // Highlight danger lobes exceeding current V_crit(t_ox)
    ctx.save();
    ctx.beginPath();
    let inDanger = false;
    for (let i = 0; i < wave.length; i += 1) {
      const x = hwLeft + (i / (wave.length - 1)) * hwW;
      const y = vToY(wave[i]);
      if (wave[i] > vCritNow) {
        if (!inDanger) {
          ctx.moveTo(x, yCrit);
          inDanger = true;
        }
        ctx.lineTo(x, y);
      } else if (inDanger) {
        ctx.lineTo(x, yCrit);
        inDanger = false;
      }
    }
    if (inDanger) ctx.lineTo(hwRight, yCrit);
    ctx.fillStyle = "rgba(255, 77, 77, 0.22)";
    ctx.fill();
    ctx.restore();

    // Wide neon-orange glow pass
    ctx.save();
    ctx.beginPath();
    for (let i = 0; i < wave.length; i += 1) {
      const x = hwLeft + (i / (wave.length - 1)) * hwW;
      const y = vToY(wave[i]);
      if (i === 0) ctx.moveTo(x, y);
      else ctx.lineTo(x, y);
    }
    ctx.strokeStyle = "rgba(255, 160, 40, 0.28)";
    ctx.lineWidth = isNarrow ? 6 : 8;
    ctx.lineJoin = "round";
    ctx.stroke();

    // Crisp neon-orange core pass
    ctx.strokeStyle = "#ffa028";
    ctx.shadowColor = "rgba(255, 160, 40, 0.85)";
    ctx.shadowBlur = 12;
    ctx.lineWidth = isNarrow ? 2.2 : 2.6;
    ctx.stroke();
    ctx.restore();
  }

  // Vertical Gate Arrival Junction Line at hwLeft
  const vNowY = vToY(snap.voltage_v);
  ctx.strokeStyle = "#232a36";
  ctx.lineWidth = 2;
  ctx.beginPath();
  ctx.moveTo(hwLeft, hwTop - (isNarrow ? 3 : 10));
  ctx.lineTo(hwLeft, hwBot + (isNarrow ? 3 : 10));
  ctx.stroke();

  // Header titles for capacitor vs voltage highway panes
  ctx.font = `700 10px ${MONO}`;
  ctx.fillStyle = "#8d97a5";
  if (isNarrow) {
    ctx.fillText("GATE CAPACITOR // PINCH OR DRAG", 12, 17);
    ctx.fillText("GATE VOLTAGE V(t) // 3.5s", 12, splitY + 15);
  } else {
    ctx.fillText("GATE CAPACITOR // PINCH OR DRAG", 16, 20);
    ctx.fillText("GATE VOLTAGE V(t) // 3.5s", hwLeft + 10, 20);
  }

  // --------------------------------------------------------------------------
  // LEFT 39% (DESKTOP) / TOP 43% (MOBILE): INTERACTIVE PINCHED CAPACITOR
  // --------------------------------------------------------------------------
  const plateThickness = isNarrow ? 21 : 26;
  const capAreaTop = isNarrow ? 26 : 34;
  const capAreaBot = isNarrow ? splitY - 22 : H - 34;
  const capAreaH = Math.max(76, capAreaBot - capAreaTop);
  const midY = capAreaTop + capAreaH * 0.5;

  // Map t_ox (1.0 .. 8.0 nm) to physical gap pixels
  const minGapPx = isNarrow ? 24 : 34;
  const maxGapPx = isNarrow
    ? Math.max(42, capAreaH - 2 * plateThickness - 4)
    : Math.min(216, capAreaH * 0.62);
  const gapFrac = (snap.t_ox_nm - MIN_TOX) / (MAX_TOX - MIN_TOX);
  const gapPx = minGapPx + gapFrac * (maxGapPx - minGapPx);

  const topPlateBottomY = midY - gapPx * 0.5;
  const botPlateTopY = midY + gapPx * 0.5;

  const capLeft = isNarrow ? 54 : 58;
  const capRight = isNarrow ? W - 14 : splitX - 28;
  const capW = Math.max(110, capRight - capLeft);

  // Live glowing bus wire / arrival node feeding V(t) into the Top Gate Electrode
  ctx.save();
  if (!isNarrow) {
    ctx.strokeStyle = snap.broken_down ? "#ff4d4d" : "#ffa028";
    ctx.shadowColor = snap.broken_down ? "rgba(255,77,77,0.8)" : "rgba(255,160,40,0.8)";
    ctx.shadowBlur = 10;
    ctx.lineWidth = 2.2;
    ctx.beginPath();
    ctx.moveTo(hwLeft, vNowY);
    ctx.lineTo(capRight + 12, vNowY);
    ctx.lineTo(capRight + 12, topPlateBottomY - plateThickness * 0.5);
    ctx.lineTo(capRight, topPlateBottomY - plateThickness * 0.5);
    ctx.stroke();
  }

  // Glowing junction node at x = hwLeft
  ctx.fillStyle = "#ffffff";
  ctx.shadowColor = snap.broken_down ? "rgba(255,77,77,0.9)" : "rgba(255,160,40,0.9)";
  ctx.shadowBlur = 8;
  ctx.beginPath();
  ctx.arc(hwLeft, vNowY, isNarrow ? 4.0 : 4.5, 0, Math.PI * 2);
  ctx.fill();
  ctx.restore();

  // 2.5D Isometric Oxide Slab geometry inside [topPlateBottomY .. botPlateTopY]
  const isoDepthX = Math.min(34, capW * 0.18);
  const isoDepthY = Math.min(18, gapPx * 0.22);
  const slabW = capW - isoDepthX - 10;
  const slabX0 = capLeft + 5;
  const slabH = gapPx;

  // Project normalized (fx, fy, fz) in [0,1]^3 to 2D canvas coordinates inside the gap
  const projectVoxel = (fx, fy, fz) => ({
    x: slabX0 + fx * slabW + fy * isoDepthX,
    y: topPlateBottomY + fz * (slabH - isoDepthY) + (1 - fy) * isoDepthY * 0.5,
  });

  // Translucent dielectric slab fill (glows warmer as danger rises!)
  const dGlow = clamp((snap.danger_ratio - 0.5) / 0.5, 0, 1);
  const dielectricTint = snap.broken_down
    ? "rgba(255, 77, 77, 0.14)"
    : dGlow > 0.35
    ? `rgba(255, 160, 40, ${(0.06 + 0.14 * dGlow).toFixed(3)})`
    : "rgba(62, 224, 232, 0.06)";

  const c000 = projectVoxel(0, 0, 0);
  const c100 = projectVoxel(1, 0, 0);
  const c110 = projectVoxel(1, 1, 0);
  const c010 = projectVoxel(0, 1, 0);
  const c001 = projectVoxel(0, 0, 1);
  const c101 = projectVoxel(1, 0, 1);
  const c111 = projectVoxel(1, 1, 1);

  ctx.fillStyle = dielectricTint;
  ctx.beginPath();
  ctx.moveTo(c000.x, c000.y);
  ctx.lineTo(c100.x, c100.y);
  ctx.lineTo(c110.x, c110.y);
  ctx.lineTo(c111.x, c111.y);
  ctx.lineTo(c101.x, c101.y);
  ctx.lineTo(c001.x, c001.y);
  ctx.closePath();
  ctx.fill();

  // In Stage 4 (HfO2 / SiO2), draw the interfacial SiO2 sub-layer near the bottom Si channel!
  if (snap.interfacial_t_nm > 0.05) {
    const ilFrac = clamp(1 - snap.interfacial_t_nm / snap.t_ox_nm, 0.4, 0.92);
    const i0 = projectVoxel(0, 0, ilFrac);
    const i1 = projectVoxel(1, 0, ilFrac);
    const i2 = projectVoxel(1, 1, ilFrac);
    ctx.save();
    ctx.fillStyle = "rgba(255, 160, 40, 0.12)";
    ctx.beginPath();
    ctx.moveTo(i0.x, i0.y);
    ctx.lineTo(i1.x, i1.y);
    ctx.lineTo(c101.x, c101.y);
    ctx.lineTo(c001.x, c001.y);
    ctx.closePath();
    ctx.fill();

    ctx.setLineDash([3, 3]);
    ctx.strokeStyle = "rgba(255, 160, 40, 0.6)";
    ctx.beginPath();
    ctx.moveTo(i0.x, i0.y);
    ctx.lineTo(i1.x, i1.y);
    ctx.lineTo(i2.x, i2.y);
    ctx.stroke();
    ctx.restore();
  }

  // Electric-field flux lines across the dielectric gap
  const nFieldLines = 7;
  ctx.save();
  ctx.strokeStyle = snap.broken_down
    ? "rgba(255, 77, 77, 0.25)"
    : dGlow > 0.45
    ? `rgba(255, 160, 40, ${(0.18 + 0.32 * dGlow).toFixed(2)})`
    : "rgba(62, 224, 232, 0.18)";
  ctx.lineWidth = 1;
  ctx.setLineDash([2, 4]);
  for (let i = 1; i <= nFieldLines; i += 1) {
    const fx = i / (nFieldLines + 1);
    const pTop = projectVoxel(fx, 0.45, 0);
    const pBot = projectVoxel(fx, 0.45, 1);
    ctx.beginPath();
    ctx.moveTo(pTop.x, pTop.y);
    ctx.lineTo(pBot.x, pBot.y);
    ctx.stroke();
  }
  ctx.restore();

  // Isometric wireframe edges of the 3D oxide slab
  ctx.strokeStyle = dGlow > 0.6 ? "rgba(255, 160, 40, 0.55)" : "rgba(42, 168, 176, 0.45)";
  ctx.lineWidth = 1;
  ctx.beginPath();
  ctx.moveTo(c000.x, c000.y);
  ctx.lineTo(c100.x, c100.y);
  ctx.lineTo(c101.x, c101.y);
  ctx.lineTo(c001.x, c001.y);
  ctx.closePath();
  ctx.moveTo(c000.x, c000.y);
  ctx.lineTo(c010.x, c010.y);
  ctx.lineTo(c110.x, c110.y);
  ctx.lineTo(c100.x, c100.y);
  ctx.moveTo(c110.x, c110.y);
  ctx.lineTo(c111.x, c111.y);
  ctx.lineTo(c101.x, c101.y);
  ctx.stroke();

  // Nucleated 3D defect traps inside the oxide slab (sorted back-to-front by Y)
  const [nx, ny] = snap.grid_xy;
  const sortedDefects = [...snap.defects].sort((a, b) => b.y - a.y);
  const voxelRadius = clamp(slabW / (nx * 3.1), 2.6, 5.2);

  for (const d of sortedDefects) {
    const fx = (d.x + 0.5) / nx;
    const fy = (d.y + 0.5) / ny;
    const p = projectVoxel(fx, fy, d.zeta);
    const isFresh = d.age_s < 0.14 && !snap.broken_down;
    const isInterfacial = d.layer === 1;

    ctx.save();
    if (isFresh) {
      ctx.fillStyle = "#ffffff";
      ctx.shadowColor = "#3ee0e8";
      ctx.shadowBlur = 12;
    } else if (isInterfacial) {
      ctx.fillStyle = "#ffa028";
      ctx.shadowColor = "rgba(255, 160, 40, 0.8)";
      ctx.shadowBlur = 7;
    } else {
      ctx.fillStyle = "#3ee0e8";
      ctx.shadowColor = "rgba(62, 224, 232, 0.75)";
      ctx.shadowBlur = 7;
    }

    const s = isFresh ? voxelRadius * 1.35 : voxelRadius;
    ctx.fillRect(p.x - s * 0.5, p.y - s * 0.5, s, s);
    ctx.strokeStyle = "rgba(11, 14, 19, 0.7)";
    ctx.lineWidth = 0.8;
    ctx.strokeRect(p.x - s * 0.5, p.y - s * 0.5, s, s);
    ctx.restore();
  }

  // SPANNING BFS PERCOLATION LIGHTNING FILAMENT ON ZAP!
  // Stepped neon motion grammar: cut / sputter / hold (brand/AESTHETIC.md)
  if (snap.broken_down && snap.breakdown_path && snap.breakdown_path.length > 0) {
    const dtZap = nowMs - (state.zapTimestampMs || nowMs);
    // Hard-stepped sputter sequence during the first 340 ms, then locked hot glow
    const sputterOn =
      dtZap > 340 ||
      dtZap < 70 ||
      (dtZap > 115 && dtZap < 195) ||
      (dtZap > 240 && dtZap < 310);

    if (sputterOn) {
      const kz = Math.max(2, snap.active_nz);
      const pts = [];
      const first = snap.breakdown_path[0];
      pts.push(projectVoxel((first[0] + 0.5) / nx, (first[1] + 0.5) / ny, 0.0));
      for (const [bx, by, bz] of snap.breakdown_path) {
        pts.push(
          projectVoxel((bx + 0.5) / nx, (by + 0.5) / ny, (bz + 0.5) / kz)
        );
      }
      const last = snap.breakdown_path[snap.breakdown_path.length - 1];
      pts.push(projectVoxel((last[0] + 0.5) / nx, (last[1] + 0.5) / ny, 1.0));

      ctx.save();
      ctx.lineCap = "round";
      ctx.lineJoin = "round";

      // Outer red plasma glow
      ctx.beginPath();
      pts.forEach((p, idx) => (idx === 0 ? ctx.moveTo(p.x, p.y) : ctx.lineTo(p.x, p.y)));
      ctx.strokeStyle = "rgba(255, 77, 77, 0.55)";
      ctx.shadowColor = "#ff4d4d";
      ctx.shadowBlur = 22;
      ctx.lineWidth = 11;
      ctx.stroke();

      // Mid neon-orange filament
      ctx.strokeStyle = "#ffa028";
      ctx.lineWidth = 5;
      ctx.stroke();

      // White-hot Landauer QPC core
      ctx.strokeStyle = "#ffffff";
      ctx.lineWidth = 2.2;
      ctx.stroke();

      // Thermal hotspot halo at filament midpoint
      const midPt = pts[Math.floor(pts.length / 2)];
      const hotGrad = ctx.createRadialGradient(midPt.x, midPt.y, 2, midPt.x, midPt.y, 28);
      hotGrad.addColorStop(0, "rgba(255, 255, 255, 0.9)");
      hotGrad.addColorStop(0.35, "rgba(255, 77, 77, 0.55)");
      hotGrad.addColorStop(1, "rgba(255, 77, 77, 0)");
      ctx.fillStyle = hotGrad;
      ctx.beginPath();
      ctx.arc(midPt.x, midPt.y, 28, 0, Math.PI * 2);
      ctx.fill();
      ctx.restore();
    }
  }

  // Top Gate Electrode Plate (+V_G) & Bottom Silicon Channel Plate (GND)
  const drawPlate = (yTop, isTop) => {
    ctx.save();
    ctx.fillStyle = "#161b24";
    ctx.strokeStyle = snap.broken_down
      ? "#ff4d4d"
      : isTop
      ? "#ffa028"
      : "#3ee0e8";
    ctx.lineWidth = 1.6;
    ctx.beginPath();
    ctx.roundRect(capLeft, yTop, capW, plateThickness, 4);
    ctx.fill();
    ctx.stroke();

    // Glowing contact rail facing the oxide
    const railY = isTop ? yTop + plateThickness - 2 : yTop + 2;
    ctx.strokeStyle = isTop ? "#ffa028" : "#3ee0e8";
    ctx.shadowColor = isTop ? "rgba(255,160,40,0.75)" : "rgba(62,224,232,0.75)";
    ctx.shadowBlur = 8;
    ctx.lineWidth = 2.2;
    ctx.beginPath();
    ctx.moveTo(capLeft + 4, railY);
    ctx.lineTo(capLeft + capW - 4, railY);
    ctx.stroke();
    ctx.shadowBlur = 0;

    // Tactile grip lines + plate label
    ctx.font = `700 10px ${MONO}`;
    ctx.fillStyle = isTop ? "#ffa028" : "#3ee0e8";
    const label = isTop
      ? `GATE +${snap.voltage_v.toFixed(2)} V`
      : `Si CHANNEL (0 V) · ${snap.formula}`;
    ctx.fillText(label, capLeft + 10, yTop + (isNarrow ? 14 : 17));
    ctx.restore();
  };

  drawPlate(topPlateBottomY - plateThickness, true);
  drawPlate(botPlateTopY, false);

  // Left Caliper Dimension Readout (t_ox nm)
  const calX = isNarrow ? 26 : 28;
  ctx.save();
  ctx.strokeStyle = "#3ee0e8";
  ctx.lineWidth = 1.3;
  ctx.beginPath();
  ctx.moveTo(calX - 6, topPlateBottomY);
  ctx.lineTo(calX + 16, topPlateBottomY);
  ctx.moveTo(calX - 6, botPlateTopY);
  ctx.lineTo(calX + 16, botPlateTopY);
  ctx.moveTo(calX + 4, topPlateBottomY);
  ctx.lineTo(calX + 4, botPlateTopY);
  ctx.stroke();

  ctx.fillStyle = "#0b0e13";
  ctx.fillRect(4, midY - 10, 46, 20);
  ctx.font = `700 ${isNarrow ? 10 : 11}px ${MONO}`;
  ctx.fillStyle = "#3ee0e8";
  ctx.fillText(`${snap.t_ox_nm.toFixed(1)}nm`, 6, midY + 4);
  ctx.restore();

  // Cluster percolation bridge warning meter under bottom plate
  const meterY = isNarrow
    ? Math.min(splitY - 6, botPlateTopY + plateThickness + 13)
    : Math.min(H - 20, botPlateTopY + plateThickness + 18);
  ctx.font = `600 ${isNarrow ? 9.5 : 10}px ${MONO}`;
  ctx.fillStyle = "#8d97a5";
  const bridgePct = Math.round(snap.cluster_bridge_ratio * 100);
  ctx.fillText(
    isNarrow
      ? `SPAN: ${bridgePct}% (${snap.active_nz} LAYERS · ${snap.defect_count} TRAPS)`
      : `CLUSTER SPAN: ${bridgePct}% (${snap.active_nz} HOP LAYERS · ${snap.defect_count} TRAPS)`,
    capLeft,
    meterY
  );

  ctx.restore();
}

// ============================================================================
// MULTI-DEVICE PINCH, TRACKPAD, DRAG, WHEEL & KEYBOARD CONTROLS
// ============================================================================
function installGameInputHandlers() {
  const canvas = el.gameCanvas;

  // 1. Touchscreen 2-Finger Pinch/Spread + 1-Finger Plate/Band Drag
  let touchMode = null; // "pinch" | "drag"
  let pinchStartDist = 0;
  let pinchStartTox = 3.4;
  let dragStartY = 0;
  let dragStartTox = 3.4;
  let dragInvert = 1; // +1 if dragging up widens, -1 if dragging down widens (bottom plate)

  const touchDist = (t0, t1) => {
    const dx = t0.clientX - t1.clientX;
    const dy = t0.clientY - t1.clientY;
    return Math.hypot(dx, dy);
  };

  canvas.addEventListener(
    "touchstart",
    (e) => {
      e.preventDefault();
      audio.unlock();
      if (state.snap?.broken_down) return;
      const rect = canvas.getBoundingClientRect();
      if (e.touches.length >= 2) {
        touchMode = "pinch";
        pinchStartDist = Math.max(18, touchDist(e.touches[0], e.touches[1]));
        pinchStartTox = state.targetToxNm;
        startLiveRunIfArmed();
      } else if (e.touches.length === 1) {
        touchMode = "drag";
        const t = e.touches[0];
        dragStartY = t.clientY;
        dragStartTox = state.targetToxNm;
        const relX = t.clientX - rect.left;
        const relY = t.clientY - rect.top;
        // Bottom plate pulling DOWN widens; top plate or voltage highway pulling UP widens
        dragInvert =
          rect.width < 580
            ? relY > rect.height * 0.22 && relY < rect.height * 0.43
              ? 1
              : -1
            : relX < rect.width * 0.39 && relY > rect.height * 0.54
            ? 1
            : -1;
        startLiveRunIfArmed();
      }
    },
    { passive: false }
  );

  canvas.addEventListener(
    "touchmove",
    (e) => {
      e.preventDefault();
      if (state.snap?.broken_down) return;
      if (e.touches.length >= 2) {
        if (touchMode !== "pinch") {
          touchMode = "pinch";
          pinchStartDist = Math.max(18, touchDist(e.touches[0], e.touches[1]));
          pinchStartTox = state.targetToxNm;
        }
        const ratio = touchDist(e.touches[0], e.touches[1]) / pinchStartDist;
        setTargetTox(pinchStartTox * ratio, true);
      } else if (e.touches.length === 1 && touchMode === "drag") {
        const dy = e.touches[0].clientY - dragStartY;
        const deltaNm = (dy * dragInvert) * 0.028;
        setTargetTox(dragStartTox + deltaNm, true);
      }
    },
    { passive: false }
  );

  canvas.addEventListener("touchend", () => {
    audio.unlock();
    touchMode = null;
  });

  canvas.addEventListener("click", () => {
    audio.unlock();
    startLiveRunIfArmed();
  });

  // 2. Desktop Mouse Pointer Drag on Plates or Highway Target Band
  let mouseDragging = false;
  canvas.addEventListener("mousedown", (e) => {
    if (e.button !== 0) return;
    audio.unlock();
    if (state.snap?.broken_down) return;
    mouseDragging = true;
    const rect = canvas.getBoundingClientRect();
    dragStartY = e.clientY;
    dragStartTox = state.targetToxNm;
    const relX = e.clientX - rect.left;
    const relY = e.clientY - rect.top;
    dragInvert =
      rect.width < 580
        ? relY > rect.height * 0.22 && relY < rect.height * 0.43
          ? 1
          : -1
        : relX < rect.width * 0.39 && relY > rect.height * 0.54
        ? 1
        : -1;
    startLiveRunIfArmed();
  });

  window.addEventListener("mousemove", (e) => {
    if (!mouseDragging || state.snap?.broken_down) return;
    const dy = e.clientY - dragStartY;
    setTargetTox(dragStartTox + dy * dragInvert * 0.026, true);
  });

  window.addEventListener("mouseup", () => {
    mouseDragging = false;
  });

  // 3. MacBook Trackpad Pinch-to-Zoom (`e.ctrlKey` wheel) + Desktop Mouse Wheel
  const handleScopeWheel = (e) => {
    e.preventDefault();
    audio.unlock();
    if (state.snap?.broken_down) return;
    if (e.ctrlKey) {
      // Trackpad 2-finger pinch: deltaY > 0 is pinch-in (thinner), deltaY < 0 is spread-out (wider)
      const next = state.targetToxNm * Math.exp(-e.deltaY * 0.016);
      setTargetTox(next, true);
    } else {
      const next = state.targetToxNm - e.deltaY * 0.0045;
      setTargetTox(next, true);
    }
  };
  canvas.addEventListener("wheel", handleScopeWheel, { passive: false });
  el.startOverlay.addEventListener("wheel", handleScopeWheel, { passive: false });

  // Safari GestureEvent fallback for trackpad pinch
  let gestureBaseTox = 3.4;
  canvas.addEventListener("gesturestart", (e) => {
    e.preventDefault();
    gestureBaseTox = state.targetToxNm;
  });
  canvas.addEventListener("gesturechange", (e) => {
    e.preventDefault();
    if (typeof e.scale === "number" && !state.snap?.broken_down) {
      setTargetTox(gestureBaseTox * e.scale, true);
    }
  });

  // 4. Vertical Caliper Fader (also quick-restarts if moved after zap grace!)
  el.toxFader.addEventListener("input", () => {
    audio.unlock();
    const val = Number.parseFloat(el.toxFader.value);
    if (canQuickReplayAfterZap()) {
      resetGameSession(true);
    }
    setTargetTox(val, true);
  });

  // 5. Keyboard Fallback (Up/W = spread wider, Down/S = pinch thinner, Space/Enter/R = start/retry)
  window.addEventListener("keydown", (e) => {
    if (state.mode !== "game") return;
    if (document.activeElement === el.inputSeed) return;
    if (e.code === "ArrowUp" || e.code === "KeyW") {
      e.preventDefault();
      audio.unlock();
      state.keysHeld.up = true;
      startLiveRunIfArmed();
    } else if (e.code === "ArrowDown" || e.code === "KeyS") {
      e.preventDefault();
      audio.unlock();
      state.keysHeld.down = true;
      startLiveRunIfArmed();
    } else if (e.code === "Space" || e.code === "Enter" || e.code === "KeyR") {
      // Let focused non-replay buttons handle Enter naturally if tabbed to
      if (
        e.code === "Enter" &&
        document.activeElement &&
        document.activeElement.tagName === "BUTTON" &&
        document.activeElement !== el.btnRetryGame &&
        document.activeElement !== el.btnStartGame
      ) {
        return;
      }
      e.preventDefault();
      audio.unlock();
      if (state.snap?.broken_down || e.code === "KeyR") {
        resetGameSession(true);
      } else {
        startLiveRunIfArmed();
      }
    }
  });

  window.addEventListener("keyup", (e) => {
    if (e.code === "ArrowUp" || e.code === "KeyW") state.keysHeld.up = false;
    if (e.code === "ArrowDown" || e.code === "KeyS") state.keysHeld.down = false;
  });
}

// ============================================================================
// MAIN 60 FPS ANIMATION LOOP
// ============================================================================
let lastFrameMs = performance.now();

function animationTick(nowMs) {
  const rawDt = (nowMs - lastFrameMs) / 1000;
  lastFrameMs = nowMs;
  const dt = clamp(rawDt, 0.001, 0.08);

  if (state.mode === "game" && state.wasmReady && state.session) {
    if (state.keysHeld.up && !state.snap?.broken_down) {
      setTargetTox(state.targetToxNm + 4.8 * dt, true);
    }
    if (state.keysHeld.down && !state.snap?.broken_down) {
      setTargetTox(state.targetToxNm - 4.8 * dt, true);
    }

    if (state.running && state.snap && !state.snap.broken_down) {
      const nextSnap = JSON.parse(state.session.step(dt, state.targetToxNm));
      state.snap = nextSnap;
      state.lookaheadV = state.session.lookahead_voltages(3.5, 180);
      state.lookaheadLvl = state.session.lookahead_levels(3.5, 180);

      if (nextSnap.broken_down) {
        state.running = false;
        state.zapTimestampMs = nowMs;
        // Hard breaker cut on the physical bench neon owl for 180 ms, then sputter back on
        setOwlState("cut");
        if (state.owlRecoverTimer) clearTimeout(state.owlRecoverTimer);
        state.owlRecoverTimer = setTimeout(() => {
          setOwlState("zap-watch");
        }, 180);
        audio.playBreakdownZap();
        populateZapOverlay(nextSnap);
        // Let the player see the lightning snap for 240 ms, then pop the compact replay card & focus Play Again
        state.zapOverlayTimer = setTimeout(() => {
          el.zapOverlay.classList.remove("hidden");
          el.btnRetryGame.focus({ preventScroll: true });
        }, 240);
      } else {
        setOwlState(nextSnap.danger_ratio >= 0.88 ? "sputter" : "idle");
        audio.updateTelemetry(nextSnap.danger_ratio, nextSnap.level_index);
        if (nextSnap.defect_count > state.prevDefects) {
          audio.playTrapTick(
            nextSnap.defect_count - state.prevDefects,
            nextSnap.danger_ratio
          );
        }
        if (nextSnap.stage_transitions > state.prevStageTransitions) {
          const flawless = nextSnap.peak_survived_danger >= 0.65 || nextSnap.score >= 250;
          audio.playStageUp(nextSnap.level_index, flawless);
          showStageToast(
            `${flawless ? "FLAWLESS SCALING // " : ""}STAGE 0${nextSnap.level_index + 1} · ${nextSnap.formula} (κ = ${nextSnap.kappa_display})`
          );
        }
      }
      state.prevDefects = nextSnap.defect_count;
      state.prevStageTransitions = nextSnap.stage_transitions;
      updateHud(nextSnap);
    }

    drawGameCanvas(nowMs);
  } else if (state.mode === "lab" && state.labData) {
    drawSpecimenCanvas();
  }

  requestAnimationFrame(animationTick);
}

// ============================================================================
// MODE 02 // WEIBULL & TDDB LAB (WORKER + PLOTS)
// ============================================================================
function initLabWorker() {
  try {
    const worker = new Worker(new URL("./lab-worker.js", import.meta.url), {
      type: "module",
    });
    worker.addEventListener("message", (ev) => {
      const { id, ok, data, error } = ev.data || {};
      if (id !== state.labReqId) return;
      if (ok && data) {
        applyLabResult(data);
      } else {
        el.labStatus.textContent = "ERROR";
        showToast(error || "Lab sweep failed");
      }
    });
    worker.addEventListener("error", () => {
      state.labWorker = null;
    });
    state.labWorker = worker;
  } catch (_) {
    state.labWorker = null;
  }
}

function triggerLabSweep() {
  if (!state.wasmReady) return;
  state.lab.dielectric = el.labDielectric.value;
  state.lab.mode = el.labMode.value;
  state.lab.t_ox_nm = Number.parseFloat(el.labTox.value);
  state.lab.voltage_v = Number.parseFloat(el.labVoltage.value);
  state.lab.temperature_k = Number.parseFloat(el.labTemp.value);
  state.lab.samples = Number.parseInt(el.labSamples.value, 10);
  state.lab.c_par_ff = Number.parseFloat(el.labCpar.value);
  writeHashState();

  const request = {
    seed: state.seedNum,
    seed_hex: state.seedHex,
    dielectric: state.lab.dielectric,
    t_ox_nm: state.lab.t_ox_nm,
    lateral_cells: state.lab.mode === "dbm" ? 6 : 8,
    voltage_v: state.lab.voltage_v,
    temperature_k: state.lab.temperature_k,
    samples: state.lab.samples,
    mode: state.lab.mode,
    dbm_eta: 1.8,
    c_par_ff: state.lab.c_par_ff,
    i_compliance_ua: 120,
  };

  state.labReqId += 1;
  const reqId = state.labReqId;
  el.labStatus.textContent = "SOLVING…";

  if (state.labWorker) {
    state.labWorker.postMessage({ id: reqId, request });
  } else {
    setTimeout(() => {
      try {
        const res = JSON.parse(run_weibull_lab(JSON.stringify(request)));
        applyLabResult(res);
      } catch (err) {
        el.labStatus.textContent = "ERROR";
        showToast(String(err));
      }
    }, 10);
  }
}

function applyLabResult(data) {
  state.labData = data;
  el.labStatus.textContent = `${data.samples} SAMPLES · ${data.seed_hex}`;
  el.labKpiBeta.textContent = `β̂ = ${data.beta.toFixed(2)}`;
  el.labKpiBetaCi.textContent = `95% CI [${data.beta_bounds[0].toFixed(2)}, ${data.beta_bounds[1].toFixed(2)}]`;
  el.labKpiEta.textContent = `${data.eta_s.toExponential(2)} s`;
  el.labKpiDefects.textContent = `MEAN DEFECTS: ${data.mean_defects.toFixed(1)}`;
  el.labKpiField.textContent = `${data.peak_layer_field_mv_cm.toFixed(1)} MV/cm`;
  el.labKpiLeak.textContent = `J_leak ${formatLeakage(data.leakage_a_cm2)}`;
  el.labKpiSpot.textContent = `${Math.round(data.zap.t_spot_k).toLocaleString("en-US")} K`;
  el.labKpiSpot.className = data.zap.melted ? "kpi-val red-text" : "kpi-val";
  el.labKpiRbd.textContent = `R_BD ${formatResistance(data.zap.r_bd_ohm)} · ${data.zap.discharge_energy_fj.toFixed(0)} fJ`;

  drawWeibullCanvas(data);
  drawSpecimenCanvas();
}

function drawWeibullCanvas(data) {
  const canvas = el.weibullCanvas;
  const { w: W, h: H, dpr } = syncCanvasDpr(canvas);
  const ctx = canvas.getContext("2d");
  ctx.save();
  ctx.scale(dpr, dpr);

  ctx.fillStyle = "#0b0e13";
  ctx.fillRect(0, 0, W, H);

  if (!data || !data.points || data.points.length === 0) {
    ctx.restore();
    return;
  }

  const padL = 56;
  const padR = 54;
  const padT = 24;
  const padB = 42;
  const pw = W - padL - padR;
  const ph = H - padT - padB;

  const log10 = (x) => Math.log(x) / Math.LN10;
  const xs = data.points.map((p) => log10(p.t_bd_s));
  const minX = Math.min(...xs) - 0.25;
  const maxX = Math.max(...xs) + 0.25;
  const minY = -4.6;
  const maxY = 1.8;

  const xToPx = (lx) => padL + ((lx - minX) / Math.max(1e-6, maxX - minX)) * pw;
  const yToPx = (w) => padT + (1 - (w - minY) / (maxY - minY)) * ph;

  // Graticule
  ctx.strokeStyle = "rgba(35, 42, 54, 0.7)";
  ctx.lineWidth = 1;
  ctx.font = `500 10px ${MONO}`;
  ctx.fillStyle = "#8d97a5";

  for (let wy = -4; wy <= 1; wy += 1) {
    const py = yToPx(wy);
    ctx.beginPath();
    ctx.moveTo(padL, py);
    ctx.lineTo(padL + pw, py);
    ctx.stroke();
    ctx.textAlign = "right";
    ctx.fillText(String(wy), padL - 8, py + 3);
  }

  // Right-axis cumulative failure % markers (1%, 10%, 63.2% eta, 95%)
  const pctTicks = [
    [0.01, "1%"],
    [0.1, "10%"],
    [1 - Math.exp(-1), "63.2% η"],
    [0.95, "95%"],
  ];
  ctx.textAlign = "left";
  for (const [f, label] of pctTicks) {
    const w = Math.log(-Math.log(1 - f));
    const py = yToPx(w);
    ctx.save();
    ctx.setLineDash([3, 4]);
    ctx.strokeStyle = label.includes("η") ? "rgba(255,160,40,0.45)" : "rgba(35,42,54,0.45)";
    ctx.beginPath();
    ctx.moveTo(padL, py);
    ctx.lineTo(padL + pw, py);
    ctx.stroke();
    ctx.restore();
    ctx.fillStyle = label.includes("η") ? "#ffa028" : "#8d97a5";
    ctx.fillText(label, padL + pw + 6, py + 3);
  }

  // X ticks
  ctx.textAlign = "center";
  ctx.fillStyle = "#8d97a5";
  const nXTicks = 5;
  for (let i = 0; i <= nXTicks; i += 1) {
    const lx = minX + (i / nXTicks) * (maxX - minX);
    const px = xToPx(lx);
    ctx.beginPath();
    ctx.moveTo(px, padT);
    ctx.lineTo(px, padT + ph);
    ctx.stroke();
    ctx.fillText(`10^${lx.toFixed(1)}`, px, padT + ph + 16);
  }
  ctx.fillText("log₁₀(t_BD [uncalibrated s])", padL + pw * 0.5, H - 6);

  // 95% Wilks confidence cone around (ln eta, 0)
  const lnEta = Math.log(data.eta_s);
  const bLo = data.beta_bounds[0] || data.beta * 0.8;
  const bHi = data.beta_bounds[1] || data.beta * 1.2;
  ctx.save();
  ctx.beginPath();
  const x0 = minX;
  const x1 = maxX;
  const wAt = (lx, b) => b * (lx * Math.LN10 - lnEta);
  ctx.moveTo(xToPx(x0), yToPx(clamp(wAt(x0, bLo), minY, maxY)));
  ctx.lineTo(xToPx(x1), yToPx(clamp(wAt(x1, bHi), minY, maxY)));
  ctx.lineTo(xToPx(x1), yToPx(clamp(wAt(x1, bLo), minY, maxY)));
  ctx.lineTo(xToPx(x0), yToPx(clamp(wAt(x0, bHi), minY, maxY)));
  ctx.closePath();
  ctx.fillStyle = "rgba(62, 224, 232, 0.11)";
  ctx.fill();
  ctx.restore();

  // Fitted MLE Weibull straight line: w = beta * (ln t - ln eta)
  ctx.save();
  ctx.strokeStyle = "#ffa028";
  ctx.shadowColor = "rgba(255, 160, 40, 0.8)";
  ctx.shadowBlur = 10;
  ctx.lineWidth = 2.2;
  ctx.beginPath();
  ctx.moveTo(xToPx(x0), yToPx(clamp(wAt(x0, data.beta), minY, maxY)));
  ctx.lineTo(xToPx(x1), yToPx(clamp(wAt(x1, data.beta), minY, maxY)));
  ctx.stroke();
  ctx.restore();

  // Empirical Benard points in neon-cyan
  ctx.save();
  ctx.fillStyle = "#3ee0e8";
  ctx.shadowColor = "rgba(62, 224, 232, 0.85)";
  ctx.shadowBlur = 7;
  for (const pt of data.points) {
    const px = xToPx(log10(pt.t_bd_s));
    const py = yToPx(pt.weibit);
    if (py < padT - 4 || py > padT + ph + 4) continue;
    ctx.beginPath();
    ctx.arc(px, py, 3.2, 0, Math.PI * 2);
    ctx.fill();
  }
  ctx.restore();

  ctx.strokeStyle = "#232a36";
  ctx.strokeRect(padL, padT, pw, ph);
  ctx.restore();
}

function drawSpecimenCanvas() {
  const data = state.labData;
  const canvas = el.specimenCanvas;
  const { w: W, h: H, dpr } = syncCanvasDpr(canvas);
  const ctx = canvas.getContext("2d");
  ctx.save();
  ctx.scale(dpr, dpr);

  ctx.fillStyle = "#0b0e13";
  ctx.fillRect(0, 0, W, H);
  if (!data) {
    ctx.restore();
    return;
  }

  const [nx, ny, nz] = data.dims;
  const cx = W * 0.5;
  const cy = H * 0.52;
  const scale = Math.min(W, H) * 0.54;
  const { yaw, pitch } = state.orbit;
  const cyaw = Math.cos(yaw);
  const syaw = Math.sin(yaw);
  const cpitch = Math.cos(pitch);
  const spitch = Math.sin(pitch);

  // Project normalized centered coordinates [-0.5, 0.5]^3
  const proj = (ux, uy, uz) => {
    const x1 = ux * cyaw - uy * syaw;
    const y1 = ux * syaw + uy * cyaw;
    const z1 = uz;
    const y2 = y1 * spitch + z1 * cpitch;
    const depth = y1 * cpitch - z1 * spitch;
    return { x: cx + x1 * scale, y: cy + y2 * scale * 0.82, depth };
  };

  // Bounding slab corners
  const corners = [
    [-0.5, -0.5, -0.42],
    [0.5, -0.5, -0.42],
    [0.5, 0.5, -0.42],
    [-0.5, 0.5, -0.42],
    [-0.5, -0.5, 0.42],
    [0.5, -0.5, 0.42],
    [0.5, 0.5, 0.42],
    [-0.5, 0.5, 0.42],
  ].map(([x, y, z]) => proj(x, y, z));

  const edges = [
    [0, 1], [1, 2], [2, 3], [3, 0],
    [4, 5], [5, 6], [6, 7], [7, 4],
    [0, 4], [1, 5], [2, 6], [3, 7],
  ];
  ctx.strokeStyle = "rgba(42, 168, 176, 0.35)";
  ctx.lineWidth = 1;
  for (const [a, b] of edges) {
    ctx.beginPath();
    ctx.moveTo(corners[a].x, corners[a].y);
    ctx.lineTo(corners[b].x, corners[b].y);
    ctx.stroke();
  }

  // Sort defects by depth
  const pathSet = new Set(data.specimen_path.map(([x, y, z]) => `${x},${y},${z}`));
  const items = data.specimen_defects.map(([x, y, z, frac]) => {
    const ux = (x + 0.5) / nx - 0.5;
    const uy = (y + 0.5) / ny - 0.5;
    const uz = ((z + 0.5) / nz - 0.5) * 0.84;
    const p = proj(ux, uy, uz);
    return { p, frac, onPath: pathSet.has(`${Math.round(x)},${Math.round(y)},${Math.round(z)}`) };
  });
  items.sort((a, b) => a.p.depth - b.p.depth);

  for (const it of items) {
    ctx.save();
    if (it.onPath) {
      ctx.fillStyle = "#ffa028";
      ctx.shadowColor = "#ffa028";
      ctx.shadowBlur = 10;
      ctx.fillRect(it.p.x - 4.5, it.p.y - 4.5, 9, 9);
    } else {
      ctx.fillStyle = `rgba(62, 224, 232, ${(0.35 + 0.55 * it.frac).toFixed(2)})`;
      ctx.fillRect(it.p.x - 3, it.p.y - 3, 6, 6);
    }
    ctx.restore();
  }

  // Spanning BFS percolation path polyline
  if (data.specimen_path.length > 0) {
    const pts = data.specimen_path.map(([x, y, z]) =>
      proj((x + 0.5) / nx - 0.5, (y + 0.5) / ny - 0.5, ((z + 0.5) / nz - 0.5) * 0.84)
    );
    ctx.save();
    ctx.beginPath();
    pts.forEach((p, i) => (i === 0 ? ctx.moveTo(p.x, p.y) : ctx.lineTo(p.x, p.y)));
    ctx.strokeStyle = "#ffa028";
    ctx.shadowColor = "#ff4d4d";
    ctx.shadowBlur = 14;
    ctx.lineWidth = 3.2;
    ctx.stroke();
    ctx.strokeStyle = "#ffffff";
    ctx.lineWidth = 1.3;
    ctx.stroke();
    ctx.restore();
  }

  ctx.font = `600 10px ${MONO}`;
  ctx.fillStyle = "#8d97a5";
  ctx.fillText(
    `${data.dims[0]}×${data.dims[1]}×${data.dims[2]} LATTICE · ${data.specimen_defects.length} VOXELS`,
    12,
    H - 12
  );
  ctx.restore();
}

function installSpecimenOrbitHandlers() {
  const c = el.specimenCanvas;
  c.addEventListener("pointerdown", (e) => {
    state.orbit.dragging = true;
    state.orbit.lastX = e.clientX;
    state.orbit.lastY = e.clientY;
    c.setPointerCapture(e.pointerId);
  });
  c.addEventListener("pointermove", (e) => {
    if (!state.orbit.dragging) return;
    const dx = e.clientX - state.orbit.lastX;
    const dy = e.clientY - state.orbit.lastY;
    state.orbit.lastX = e.clientX;
    state.orbit.lastY = e.clientY;
    state.orbit.yaw += dx * 0.012;
    state.orbit.pitch = clamp(state.orbit.pitch + dy * 0.01, -1.1, 1.2);
  });
  c.addEventListener("pointerup", () => {
    state.orbit.dragging = false;
  });
}

// ============================================================================
// X.COM VIRAL CHALLENGE COPY & 1200x675 PNG SCORECARD DOWNLOAD
// ============================================================================
async function copyChallengeLink() {
  writeHashState();
  const url = window.location.href;
  let text = "";
  if (state.mode === "game" && state.snap) {
    const s = state.snap;
    const score = Math.round(s.score).toLocaleString("en-US");
    if (s.broken_down && s.zap) {
      text = `${score} pts on ${s.formula} (${s.closest_cut_mv_cm.toFixed(1)} MV/cm @ ${s.closest_cut_t_ox_nm.toFixed(2)} nm, ${Math.round(s.zap.t_spot_k)} K breakdown) · seed ${s.seed_hex}: ${url}`;
    } else {
      text = `${score} pts on ${s.formula} (${s.closest_cut_mv_cm.toFixed(1)} MV/cm @ ${s.closest_cut_t_ox_nm.toFixed(2)} nm) · seed ${s.seed_hex}: ${url}`;
    }
  } else if (state.labData) {
    const d = state.labData;
    text = `frenkel ${d.formula} ${d.t_ox_nm.toFixed(1)} nm (N=${d.samples}, β̂=${d.beta.toFixed(2)}) · seed ${d.seed_hex}: ${url}`;
  } else {
    text = `frenkel · ${url}`;
  }

  try {
    await navigator.clipboard.writeText(text);
    showToast("Copied link");
  } catch (_) {
    showToast(url);
  }
}

async function exportScorecardPng() {
  try {
    drawGameCanvas(performance.now());
    if (state.labData) {
      drawWeibullCanvas(state.labData);
      drawSpecimenCanvas();
    }
    const blob = await renderScorecardPng({
      mode: state.mode,
      gameSnap: state.snap,
      labData: state.labData,
      gameCanvas: el.gameCanvas,
      weibullCanvas: el.weibullCanvas,
      specimenCanvas: el.specimenCanvas,
      wasmBytesRaw: state.wasmBytesRaw,
      owlImage: state.owlImage,
    });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = `frenkel-${state.mode}-${state.seedHex.toLowerCase()}.png`;
    document.body.appendChild(a);
    a.click();
    a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 4000);
    showToast("Scorecard PNG downloaded");
  } catch (err) {
    showToast(`PNG export error: ${err.message || err}`);
  }
}

// ============================================================================
// UI WIRING & BOOTSTRAP
// ============================================================================
function setMode(nextMode) {
  state.mode =
    nextMode === "lab" ? "lab" : nextMode === "about" ? "about" : "game";
  const isGame = state.mode === "game";
  const isLab = state.mode === "lab";
  const isAbout = state.mode === "about";

  el.tabGame.classList.toggle("active", isGame);
  el.tabGame.setAttribute("aria-selected", String(isGame));
  el.tabLab.classList.toggle("active", isLab);
  el.tabLab.setAttribute("aria-selected", String(isLab));
  el.tabAbout.classList.toggle("active", isAbout);
  el.tabAbout.setAttribute("aria-selected", String(isAbout));

  el.panelGame.classList.toggle("active", isGame);
  el.panelLab.classList.toggle("active", isLab);
  el.panelAbout.classList.toggle("active", isAbout);

  if (!isGame) {
    audio.stopMusic();
    state.running = false;
    if (state.owlRecoverTimer) {
      clearTimeout(state.owlRecoverTimer);
      state.owlRecoverTimer = null;
    }
    setOwlState("idle");
  }
  if (isLab) {
    if (!state.labData) {
      triggerLabSweep();
    } else {
      drawWeibullCanvas(state.labData);
      drawSpecimenCanvas();
    }
  }
  writeHashState();
}

function wireUiEvents() {
  el.tabGame.addEventListener("click", () => setMode("game"));
  el.tabLab.addEventListener("click", () => setMode("lab"));
  el.tabAbout.addEventListener("click", () => setMode("about"));
  el.btnAboutPlay.addEventListener("click", () => setMode("game"));
  el.btnAboutLab.addEventListener("click", () => setMode("lab"));

  el.btnAudio.addEventListener("click", () => {
    const muted = audio.toggleMute();
    el.btnAudio.textContent = muted ? "🔇 MUTED" : "🔊 SOUND ON";
    el.btnAudio.classList.toggle("muted", muted);
    el.btnAudio.setAttribute("aria-pressed", String(muted));
  });

  el.btnStartGame.addEventListener("click", () => {
    audio.unlock();
    startLiveRunIfArmed();
  });

  el.btnRetryGame.addEventListener("click", () => {
    audio.unlock();
    resetGameSession(true);
  });

  el.btnNewSeedOverlay.addEventListener("click", () => {
    audio.unlock();
    const next = randomSeed();
    state.seedNum = next.num;
    state.seedHex = next.hex;
    el.inputSeed.value = next.hex;
    resetGameSession(true);
  });

  // Tapping / clicking the darkened backdrop (or starting a fresh 2-finger/trackpad pinch) replays immediately
  el.zapOverlay.addEventListener("click", (e) => {
    if (e.target === el.zapOverlay && canQuickReplayAfterZap()) {
      audio.unlock();
      resetGameSession(true);
    }
  });
  el.zapOverlay.addEventListener(
    "touchstart",
    (e) => {
      if (
        e.touches.length >= 2 &&
        state.mode === "game" &&
        state.snap?.broken_down &&
        performance.now() - (state.zapTimestampMs || 0) > 650
      ) {
        e.preventDefault();
        audio.unlock();
        resetGameSession(true);
      }
    },
    { passive: false }
  );
  el.zapOverlay.addEventListener(
    "wheel",
    (e) => {
      if (
        e.ctrlKey &&
        state.mode === "game" &&
        state.snap?.broken_down &&
        performance.now() - (state.zapTimestampMs || 0) > 650
      ) {
        e.preventDefault();
        audio.unlock();
        resetGameSession(true);
      }
    },
    { passive: false }
  );

  // Clicking the top-right status lamp starts when armed or replays immediately when zapped
  el.hudLamp.addEventListener("click", () => {
    if (state.snap?.broken_down) {
      audio.unlock();
      resetGameSession(true);
    } else if (!state.running) {
      audio.unlock();
      startLiveRunIfArmed();
    }
  });

  el.stageButtons.forEach((btn) => {
    btn.addEventListener("click", () => {
      audio.unlock();
      state.startLevel = Number.parseInt(btn.dataset.level, 10) || 0;
      el.stageButtons.forEach((b) =>
        b.classList.toggle("active", b === btn)
      );
      resetGameSession(state.hasPlayedOnce);
    });
  });

  el.chkAutoAdvance.addEventListener("change", () => {
    state.autoAdvance = el.chkAutoAdvance.checked;
    resetGameSession(state.running);
  });

  el.inputSeed.addEventListener("change", () => {
    const parsed = parseSeedInput(el.inputSeed.value);
    state.seedNum = parsed.num;
    state.seedHex = parsed.hex;
    el.inputSeed.value = parsed.hex;
    resetGameSession(state.hasPlayedOnce);
  });

  el.btnRandomSeed.addEventListener("click", () => {
    audio.unlock();
    const next = randomSeed();
    state.seedNum = next.num;
    state.seedHex = next.hex;
    el.inputSeed.value = next.hex;
    resetGameSession(state.hasPlayedOnce);
  });

  el.btnResetRun.addEventListener("click", () => {
    audio.unlock();
    resetGameSession(true);
  });

  el.btnCopyLink.addEventListener("click", copyChallengeLink);
  el.btnShareLinkOverlay.addEventListener("click", copyChallengeLink);
  el.btnLabCopy.addEventListener("click", copyChallengeLink);

  el.btnDownloadPng.addEventListener("click", exportScorecardPng);
  el.btnSharePngOverlay.addEventListener("click", exportScorecardPng);
  el.btnLabPng.addEventListener("click", exportScorecardPng);

  // Lab controls
  for (const input of [el.labTox, el.labVoltage, el.labTemp, el.labSamples, el.labCpar]) {
    input.addEventListener("input", updateLabSliderLabels);
    input.addEventListener("change", triggerLabSweep);
  }
  el.labDielectric.addEventListener("change", triggerLabSweep);
  el.labMode.addEventListener("change", triggerLabSweep);
  el.btnRunLab.addEventListener("click", triggerLabSweep);
  el.btnLabSeed.addEventListener("click", () => {
    const next = randomSeed();
    state.seedNum = next.num;
    state.seedHex = next.hex;
    el.inputSeed.value = next.hex;
    triggerLabSweep();
  });
}

async function bootstrap() {
  preloadScorecardOwl().then((img) => {
    state.owlImage = img;
  });
  readHashState();
  syncControlsFromState();
  wireUiEvents();
  installGameInputHandlers();
  installSpecimenOrbitHandlers();

  const wasmUrl = new URL("./pkg/frenkel_wasm_bg.wasm", import.meta.url);
  try {
    const headResp = await fetch(wasmUrl);
    if (!headResp.ok) {
      throw new Error(`HTTP ${headResp.status}`);
    }
    const buf = await headResp.arrayBuffer();
    state.wasmBytesRaw = buf.byteLength;
    await init({ module_or_path: buf });
  } catch (_) {
    await init();
  }

  state.wasmReady = true;
  state.catalog = JSON.parse(dielectric_catalog());
  initLabWorker();

  const autoStart = state.pendingAutoStart;
  state.pendingAutoStart = false;
  if (el.btnStartGame) el.btnStartGame.textContent = "▶ START";
  resetGameSession(autoStart);
  if (state.mode === "lab" || state.mode === "about") {
    setMode(state.mode);
  }

  requestAnimationFrame((t) => {
    lastFrameMs = t;
    animationTick(t);
  });
}

bootstrap().catch((err) => {
  console.error("frenkel WASM bootstrap failed:", err);
  if (el.hudLamp) {
    el.hudLamp.textContent = "WASM LOAD ERR";
    el.hudLamp.className = "fault-lamp zapped";
  }
  showToast(`Failed to load WASM engine: ${err?.message || err}`);
});
