// 1200x675 (2x DPR = 2400x1350) X.com PNG Scorecard Compositor
// Palette: 2AM Logic brand/AESTHETIC.md ("Twin Peaks meets Teenage Engineering")

const MONO = '"JetBrains Mono", "SF Mono", "Menlo", "Consolas", monospace';
const SANS = 'system-ui, -apple-system, "Segoe UI", Roboto, sans-serif';

let cachedOwlPromise = null;

export function preloadScorecardOwl() {
  if (cachedOwlPromise) return cachedOwlPromise;
  cachedOwlPromise = new Promise((resolve) => {
    if (typeof Image === "undefined") {
      resolve(null);
      return;
    }
    const img = new Image();
    img.decoding = "async";
    img.onload = () => resolve(img);
    img.onerror = () => resolve(null);
    img.src = new URL("./brand/owl-hero.webp", import.meta.url).href;
  });
  return cachedOwlPromise;
}

function drawOwlBadge(ctx, owlImg, x, y, w, h) {
  if (owlImg && owlImg.complete && owlImg.naturalWidth > 0) {
    ctx.save();
    ctx.fillStyle = "#0b0e13";
    ctx.strokeStyle = "#232a36";
    ctx.lineWidth = 1.5;
    ctx.beginPath();
    ctx.roundRect(x, y, w, h, 7);
    ctx.fill();
    ctx.stroke();
    ctx.clip();

    const scale = Math.min((w - 4) / owlImg.naturalWidth, (h - 4) / owlImg.naturalHeight);
    const dw = owlImg.naturalWidth * scale;
    const dh = owlImg.naturalHeight * scale;
    ctx.drawImage(owlImg, x + (w - dw) * 0.5, y + (h - dh) * 0.5, dw, dh);
    ctx.restore();
    return;
  }
  drawNeonOwlFallback(ctx, x, y, Math.min(w, h));
}

function drawNeonOwlFallback(ctx, x, y, size) {
  ctx.save();
  ctx.translate(x, y);
  const s = size / 64;
  ctx.scale(s, s);

  ctx.fillStyle = "#0b0e13";
  ctx.strokeStyle = "#232a36";
  ctx.lineWidth = 2;
  ctx.beginPath();
  ctx.roundRect(0, 0, 64, 64, 10);
  ctx.fill();
  ctx.stroke();

  ctx.lineCap = "round";
  ctx.lineJoin = "round";

  // Cyan outer neon glass tube
  ctx.strokeStyle = "#3ee0e8";
  ctx.shadowColor = "rgba(62, 224, 232, 0.85)";
  ctx.shadowBlur = 10;
  ctx.lineWidth = 3.0;
  ctx.beginPath();
  ctx.moveTo(11, 20);
  ctx.lineTo(18, 10);
  ctx.lineTo(25, 18);
  ctx.quadraticCurveTo(32, 15, 39, 18);
  ctx.lineTo(46, 10);
  ctx.lineTo(53, 20);
  ctx.lineTo(50, 44);
  ctx.quadraticCurveTo(45, 54, 32, 55);
  ctx.quadraticCurveTo(19, 54, 14, 44);
  ctx.closePath();
  ctx.stroke();

  // Orange inner brow, beak & whiskers
  ctx.strokeStyle = "#ffa028";
  ctx.shadowColor = "rgba(255, 160, 40, 0.85)";
  ctx.shadowBlur = 8;
  ctx.lineWidth = 2.4;
  ctx.beginPath();
  ctx.moveTo(17, 27);
  ctx.quadraticCurveTo(23.5, 20.5, 30, 27);
  ctx.quadraticCurveTo(23.5, 35, 17, 27);
  ctx.moveTo(34, 27);
  ctx.quadraticCurveTo(40.5, 20.5, 47, 27);
  ctx.quadraticCurveTo(40.5, 35, 34, 27);
  ctx.moveTo(29, 34);
  ctx.lineTo(32, 42);
  ctx.lineTo(35, 34);
  ctx.closePath();
  ctx.stroke();

  // Scarce neon-red glowing eyes
  ctx.fillStyle = "#ff4d4d";
  ctx.shadowColor = "rgba(255, 77, 77, 0.95)";
  ctx.shadowBlur = 12;
  ctx.beginPath();
  ctx.arc(23.5, 27.8, 3.2, 0, Math.PI * 2);
  ctx.arc(40.5, 27.8, 3.2, 0, Math.PI * 2);
  ctx.fill();

  ctx.restore();
}

function formatResistance(ohm) {
  if (!Number.isFinite(ohm) || ohm <= 0) return "—";
  if (ohm >= 1e6) return `${(ohm / 1e6).toFixed(2)} MΩ`;
  if (ohm >= 1e3) return `${(ohm / 1e3).toFixed(2)} kΩ`;
  return `${ohm.toFixed(0)} Ω`;
}

export async function renderScorecardPng({
  mode,
  gameSnap,
  labData,
  gameCanvas,
  weibullCanvas,
  specimenCanvas,
  wasmBytesRaw,
  owlImage,
}) {
  const resolvedOwl =
    owlImage && owlImage.complete && owlImage.naturalWidth > 0
      ? owlImage
      : await preloadScorecardOwl();

  const W = 1200;
  const H = 675;
  const DPR = 2;
  const canvas = document.createElement("canvas");
  canvas.width = W * DPR;
  canvas.height = H * DPR;
  const ctx = canvas.getContext("2d");
  ctx.scale(DPR, DPR);

  // Night-950 ground + subtle instrument graticule
  ctx.fillStyle = "#0b0e13";
  ctx.fillRect(0, 0, W, H);

  ctx.strokeStyle = "rgba(35, 42, 54, 0.45)";
  ctx.lineWidth = 1;
  for (let x = 40; x < W; x += 40) {
    ctx.beginPath();
    ctx.moveTo(x, 0);
    ctx.lineTo(x, H);
    ctx.stroke();
  }
  for (let y = 40; y < H; y += 40) {
    ctx.beginPath();
    ctx.moveTo(0, y);
    ctx.lineTo(W, y);
    ctx.stroke();
  }

  // Outer chassis frame
  ctx.strokeStyle = "#232a36";
  ctx.lineWidth = 2;
  ctx.strokeRect(18, 18, W - 36, H - 36);

  // Header strip
  ctx.fillStyle = "#161b24";
  ctx.fillRect(30, 30, W - 60, 66);
  ctx.strokeStyle = "#232a36";
  ctx.lineWidth = 1;
  ctx.strokeRect(30, 30, W - 60, 66);

  drawOwlBadge(ctx, resolvedOwl, 42, 39, 56, 48);

  ctx.save();
  ctx.font = `800 20px ${SANS}`;
  ctx.fillStyle = "#ffa028";
  ctx.shadowColor = "rgba(255, 160, 40, 0.7)";
  ctx.shadowBlur = 14;
  ctx.fillText("2AM LOGIC", 110, 58);
  ctx.restore();

  ctx.font = `700 20px ${MONO}`;
  ctx.fillStyle = "#232a36";
  ctx.fillText("//", 232, 58);
  ctx.fillStyle = "#ffffff";
  ctx.fillText("frenkel", 264, 58);

  ctx.font = `600 11px ${MONO}`;
  ctx.fillStyle = "#3ee0e8";
  ctx.fillText("NO LATENCY", 362, 57);

  ctx.font = `500 11px ${MONO}`;
  ctx.fillStyle = "#8d97a5";
  ctx.fillText(
    mode === "lab"
      ? "MODE 02 // 3D PERCOLATION & WEIBULL TDDB MONTE CARLO LAB"
      : "MODE 01 // PINCH-THE-GATE 3D OXIDE PERCOLATION SURVIVAL",
    110,
    80
  );

  // Top-right badge
  const kbText = wasmBytesRaw ? `${Math.round(wasmBytesRaw / 1024)} KB WASM` : "RUST → WASM";
  ctx.fillStyle = "#0b0e13";
  ctx.strokeStyle = "#2aa8b0";
  ctx.beginPath();
  ctx.roundRect(W - 270, 46, 224, 34, 4);
  ctx.fill();
  ctx.stroke();
  ctx.font = `700 12px ${MONO}`;
  ctx.fillStyle = "#3ee0e8";
  ctx.textAlign = "center";
  ctx.fillText(`2AM LOGIC // MIT · ${kbText}`, W - 158, 67);
  ctx.textAlign = "left";

  // Left viewport bezel (710 x 495)
  const vx = 30;
  const vy = 110;
  const vw = 716;
  const vh = 492;
  ctx.fillStyle = "#10141b";
  ctx.fillRect(vx, vy, vw, vh);
  ctx.strokeStyle = mode === "game" && gameSnap?.broken_down ? "#ff4d4d" : "#232a36";
  ctx.lineWidth = 1.5;
  ctx.strokeRect(vx, vy, vw, vh);

  if (mode === "game" && gameCanvas) {
    ctx.drawImage(gameCanvas, vx + 6, vy + 34, vw - 12, vh - 42);
    ctx.fillStyle = "#161b24";
    ctx.fillRect(vx + 1, vy + 1, vw - 2, 30);
    ctx.font = `700 11px ${MONO}`;
    ctx.fillStyle = gameSnap?.broken_down ? "#ff4d4d" : "#3ee0e8";
    ctx.fillText(
      gameSnap?.broken_down
        ? "⚡ DIELECTRIC BREAKDOWN // SPANNING BFS PERCOLATION FILAMENT"
        : "LIVE OSCILLOSCOPE // GATE CAPACITOR & APPROACHING V(t) WAVEFORM",
      vx + 12,
      vy + 20
    );
  } else if (weibullCanvas && specimenCanvas) {
    ctx.fillStyle = "#161b24";
    ctx.fillRect(vx + 1, vy + 1, vw - 2, 30);
    ctx.font = `700 11px ${MONO}`;
    ctx.fillStyle = "#3ee0e8";
    ctx.fillText(
      "WEIBULL MLE ln(−ln(1−F)) & 3D SPANNING PERCOLATION SPECIMEN",
      vx + 12,
      vy + 20
    );
    const w1 = Math.floor((vw - 18) * 0.58);
    const w2 = vw - 18 - w1;
    ctx.drawImage(weibullCanvas, vx + 6, vy + 36, w1, vh - 44);
    ctx.drawImage(specimenCanvas, vx + 12 + w1, vy + 36, w2, vh - 44);
  }

  // Right telemetry column (408 x 492)
  const rx = 762;
  const ry = 110;
  const rw = W - 30 - rx;
  const rh = 492;
  ctx.fillStyle = "#161b24";
  ctx.fillRect(rx, ry, rw, rh);
  ctx.strokeStyle = "#232a36";
  ctx.lineWidth = 1;
  ctx.strokeRect(rx, ry, rw, rh);

  // Top accent bar on telemetry column
  ctx.fillStyle = mode === "game" && gameSnap?.broken_down ? "#ff4d4d" : "#ffa028";
  ctx.fillRect(rx, ry, rw, 3);

  // Canonical neon-tube owl ambient bench watermark in top-right of telemetry column
  if (resolvedOwl && resolvedOwl.complete && resolvedOwl.naturalWidth > 0) {
    ctx.save();
    ctx.beginPath();
    ctx.rect(rx + 1, ry + 3, rw - 2, 102);
    ctx.clip();
    ctx.globalCompositeOperation = "lighten";
    ctx.globalAlpha = 0.34;
    const ow = 122;
    const oh = ow * (resolvedOwl.naturalHeight / resolvedOwl.naturalWidth);
    ctx.drawImage(resolvedOwl, rx + rw - ow - 8, ry + 6, ow, oh);
    ctx.restore();
  }

  let rows = [];
  if (mode === "game" && gameSnap) {
    const scoreStr = Math.round(gameSnap.score).toLocaleString("en-US");
    ctx.font = `700 11px ${MONO}`;
    ctx.fillStyle = "#8d97a5";
    ctx.fillText(
      gameSnap.broken_down ? "DIELECTRIC BREAKDOWN // FINAL SCORE" : "LIVE RUN // SCORE",
      rx + 20,
      ry + 32
    );

    ctx.save();
    ctx.font = `800 46px ${MONO}`;
    ctx.fillStyle = "#ffa028";
    ctx.shadowColor = "rgba(255, 160, 40, 0.6)";
    ctx.shadowBlur = 18;
    ctx.fillText(scoreStr, rx + 20, ry + 82);
    ctx.restore();

    const tSpot = gameSnap.zap
      ? `${Math.round(gameSnap.zap.t_spot_k).toLocaleString("en-US")} K · ${formatResistance(gameSnap.zap.r_bd_ohm)}`
      : "INTACT (NO FILAMENT)";

    rows = [
      ["DIELECTRIC STAGE", `${gameSnap.formula} (κ = ${gameSnap.kappa_display})`, "#3ee0e8"],
      ["SURVIVAL TIME", `${gameSnap.elapsed_s.toFixed(2)} s`, "#ffffff"],
      [
        "CLOSEST SURVIVED CUT",
        `${gameSnap.closest_cut_mv_cm.toFixed(1)} MV/cm @ ${gameSnap.closest_cut_t_ox_nm.toFixed(2)} nm`,
        "#ffa028",
      ],
      [
        "FILAMENT LUMPED SPOT",
        tSpot,
        gameSnap.broken_down ? "#ff4d4d" : "#c6cdd6",
      ],
      [
        "NUCLEATED DEFECTS",
        `${gameSnap.defect_count} VOXELS (${gameSnap.active_nz} LAYERS)`,
        "#c6cdd6",
      ],
      ["DETERMINISTIC SEED", gameSnap.seed_hex, "#3ee0e8"],
    ];
  } else if (labData) {
    ctx.font = `700 11px ${MONO}`;
    ctx.fillStyle = "#8d97a5";
    ctx.fillText("WEIBULL MLE SHAPE SLOPE β̂", rx + 20, ry + 32);

    ctx.save();
    ctx.font = `800 44px ${MONO}`;
    ctx.fillStyle = "#ffa028";
    ctx.shadowColor = "rgba(255, 160, 40, 0.6)";
    ctx.shadowBlur = 18;
    ctx.fillText(`β̂ = ${labData.beta.toFixed(2)}`, rx + 20, ry + 82);
    ctx.restore();

    rows = [
      [
        "95% WILKS BOUNDS",
        `[${labData.beta_bounds[0].toFixed(2)}, ${labData.beta_bounds[1].toFixed(2)}] (N = ${labData.samples})`,
        "#3ee0e8",
      ],
      [
        "DIELECTRIC & SOLVER",
        `${labData.formula} · ${labData.mode.toUpperCase()}`,
        "#ffffff",
      ],
      [
        "GEOMETRY & STRESS",
        `t_ox ${labData.t_ox_nm.toFixed(1)} nm · ${labData.voltage_v.toFixed(2)} V · ${labData.temperature_k.toFixed(0)} K`,
        "#c6cdd6",
      ],
      [
        "SCALE η̂ & DEFECTS",
        `${labData.eta_s.toExponential(2)} s · ${labData.mean_defects.toFixed(1)} traps`,
        "#ffa028",
      ],
      [
        "POST-BD LUMPED SPOT",
        `${Math.round(labData.zap.t_spot_k).toLocaleString("en-US")} K · ${formatResistance(labData.zap.r_bd_ohm)}`,
        labData.zap.melted ? "#ff4d4d" : "#c6cdd6",
      ],
      [
        "SEED & PROVENANCE",
        `${labData.seed_hex} · time_calibrated: false`,
        "#3ee0e8",
      ],
    ];
  }

  let yCursor = ry + 106;
  for (const [k, v, color] of rows) {
    ctx.fillStyle = "#0b0e13";
    ctx.strokeStyle = "#232a36";
    ctx.beginPath();
    ctx.roundRect(rx + 18, yCursor, rw - 36, 56, 4);
    ctx.fill();
    ctx.stroke();

    ctx.font = `600 10px ${MONO}`;
    ctx.fillStyle = "#8d97a5";
    ctx.fillText(k, rx + 30, yCursor + 20);

    ctx.font = `700 14px ${MONO}`;
    ctx.fillStyle = color;
    ctx.fillText(v, rx + 30, yCursor + 42);

    yCursor += 63;
  }

  // Footer strip
  ctx.fillStyle = "#161b24";
  ctx.fillRect(30, 614, W - 60, 34);
  ctx.strokeStyle = "#232a36";
  ctx.strokeRect(30, 614, W - 60, 34);

  ctx.font = `700 12px ${MONO}`;
  ctx.fillStyle = "#3ee0e8";
  ctx.fillText("BEAT THIS SEED → https://frenkel.2amlogic.com", 46, 635);

  ctx.font = `500 11px ${MONO}`;
  ctx.fillStyle = "#8d97a5";
  ctx.textAlign = "right";
  ctx.fillText("github.com/2AMLogic/frenkel · #![forbid(unsafe_code)]", W - 46, 635);
  ctx.textAlign = "left";

  return new Promise((resolve, reject) => {
    canvas.toBlob((blob) => {
      if (blob) resolve(blob);
      else reject(new Error("Canvas PNG export failed"));
    }, "image/png");
  });
}
