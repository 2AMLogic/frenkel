// Web Worker executing batch Monte Carlo 3-D percolation / Laplace DBM sweeps
// in crates/frenkel-wasm without blocking the 60 fps oscilloscope UI.

import init, { run_weibull_lab } from "./pkg/frenkel_wasm.js";

let readyPromise = null;

function ensureInit() {
  if (!readyPromise) {
    readyPromise = init();
  }
  return readyPromise;
}

self.addEventListener("message", async (ev) => {
  const { id, request } = ev.data || {};
  try {
    await ensureInit();
    const json = run_weibull_lab(JSON.stringify(request));
    self.postMessage({ id, ok: true, data: JSON.parse(json) });
  } catch (err) {
    self.postMessage({
      id,
      ok: false,
      error: err instanceof Error ? err.message : String(err),
    });
  }
});
