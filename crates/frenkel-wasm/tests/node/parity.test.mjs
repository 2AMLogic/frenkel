import assert from "node:assert/strict";
import fs from "node:fs";
import path from "node:path";
import test from "node:test";
import { createRequire } from "node:module";

const pkgDir = process.env.FRENKEL_WASM_PKG;
assert.ok(pkgDir, "FRENKEL_WASM_PKG environment variable must point to the nodejs wasm-bindgen output directory");

const require = createRequire(import.meta.url);
const wasm = require(path.join(pkgDir, "frenkel_wasm.js"));

test("WASM binary size stays strictly under 250 KB raw", () => {
  const wasmFile = path.join(pkgDir, "frenkel_wasm_bg.wasm");
  const stat = fs.statSync(wasmFile);
  assert.ok(
    stat.size < 250 * 1024,
    `expected frenkel_wasm_bg.wasm < 256000 bytes, got ${stat.size} bytes`
  );
});

test("engine metadata and four-stage dielectric catalog", () => {
  const ver = wasm.engine_version();
  assert.ok(typeof ver === "string" && ver.length > 0);

  const catalog = JSON.parse(wasm.dielectric_catalog());
  assert.equal(catalog.length, 4);
  assert.deepEqual(
    catalog.map((d) => d.id),
    ["sio2", "sion", "al2o3", "hfo2_sio2"]
  );
  for (let i = 1; i < catalog.length; i += 1) {
    assert.ok(
      catalog[i].kappa_bulk > catalog[i - 1].kappa_bulk,
      "dielectric stages should progress monotonically in bulk permittivity"
    );
  }
});

test("OxideGameSession is bit-identical for equal seeds and pinch trajectories", () => {
  const runTrajectory = () => {
    const session = wasm.OxideGameSession.from_seed_hex("0x2A07", 0, false);
    const wave = Array.from(session.lookahead_voltages(3.5, 64));
    const trace = [3.2, 2.4, 1.8, 1.4, 2.8, 4.2, 1.6, 1.25];
    let snap = null;
    for (let i = 0; i < 160; i += 1) {
      const target = trace[i % trace.length];
      snap = JSON.parse(session.step(1 / 60, target));
    }
    session.free();
    return { wave, snap };
  };

  const a = runTrajectory();
  const b = runTrajectory();
  assert.deepEqual(a.wave, b.wave);
  assert.deepEqual(a.snap, b.snap);
});

test("OxideGameSession pinching thinner spikes WKB leakage, nucleates traps, and triggers filament zap", () => {
  const wide = new wasm.OxideGameSession(0x2a07, 0, true);
  wide.set_thickness_immediate(7.5);
  const thin = new wasm.OxideGameSession(0x2a07, 0, true);
  thin.set_thickness_immediate(1.1);

  const sWide0 = JSON.parse(wide.snapshot_json());
  const sThin0 = JSON.parse(thin.snapshot_json());
  assert.ok(
    sThin0.leakage_a_cm2 > sWide0.leakage_a_cm2 * 1e4,
    `thin WKB tunneling leakage (${sThin0.leakage_a_cm2}) must exceed wide (${sWide0.leakage_a_cm2}) by orders of magnitude`
  );

  let sWide = sWide0;
  let sThin = sThin0;
  for (let i = 0; i < 200; i += 1) {
    sWide = JSON.parse(wide.step(1 / 60, 7.5));
    sThin = JSON.parse(thin.step(1 / 60, 1.1));
  }

  assert.equal(sWide.broken_down, false, "wide 7.5 nm gate must survive");
  assert.equal(sThin.broken_down, true, "pinched 1.1 nm gate must zap");
  assert.ok(sThin.breakdown_path.length >= 2, "zap must report spanning BFS breakdown_path");
  assert.equal(sThin.breakdown_path[0][2], 0, "filament starts at top gate electrode z = 0");
  assert.equal(
    sThin.breakdown_path[sThin.breakdown_path.length - 1][2],
    sThin.active_nz - 1,
    "filament reaches bottom Si channel z = active_nz - 1"
  );
  assert.ok(sThin.zap && sThin.zap.t_spot_k > 350, "LumpedSpot Joule temperature must rise on zap");

  wide.free();
  thin.free();
});

test("OxideGameSession bilayer HfO2/SiO2 concentrates field in interfacial SiO2 and rewards close cutting", () => {
  const bilayer = new wasm.OxideGameSession(0x5150, 3, true);
  bilayer.set_thickness_immediate(3.2);
  const snap = JSON.parse(bilayer.snapshot_json());
  assert.ok(snap.eot_nm < snap.t_ox_nm, `high-k EOT (${snap.eot_nm}) must be smaller than physical t_ox (${snap.t_ox_nm})`);
  assert.ok(
    snap.peak_layer_field_mv_cm > 2.2 * snap.avg_field_mv_cm,
    `interfacial SiO2 field (${snap.peak_layer_field_mv_cm}) must exceed 2.2x average field (${snap.avg_field_mv_cm})`
  );
  bilayer.free();

  // Cutting close outscores camping wide by > 8x
  const timid = new wasm.OxideGameSession(0x1337, 0, true);
  timid.set_thickness_immediate(7.8);
  const daring = new wasm.OxideGameSession(0x1337, 0, true);
  daring.set_thickness_immediate(2.0);
  for (let i = 0; i < 30; i += 1) {
    timid.step(1 / 60, 7.8);
    daring.step(1 / 60, 2.0);
  }
  const scoreTimid = JSON.parse(timid.snapshot_json()).score;
  const scoreDaring = JSON.parse(daring.snapshot_json()).score;
  assert.ok(
    scoreDaring > 8 * scoreTimid,
    `close-cut score (${scoreDaring}) must exceed timid wide score (${scoreTimid}) by > 8x`
  );
  timid.free();
  daring.free();
});

test("OxideGameSession auto-advances dielectric stages like Guitar Hero when lock_level is false", () => {
  const session = new wasm.OxideGameSession(0x2a07, 0, false);
  session.set_thickness_immediate(7.8);
  let snap = JSON.parse(session.snapshot_json());
  assert.equal(snap.level_id, "sio2");

  // Advance past 18.5 s at safe 7.8 nm width
  for (let i = 0; i < 200; i += 1) {
    snap = JSON.parse(session.step(0.1, 7.8));
  }
  assert.equal(snap.broken_down, false);
  assert.equal(snap.level_id, "sion");
  assert.equal(snap.stage_transitions, 1);
  session.free();
});

test("run_weibull_lab verifies Weibull monotonicity, electro-thermal spot scaling, DBM mode, and provenance", () => {
  // 1. Determinism
  const reqBase = {
    seed: 0x2a07,
    dielectric: "sio2",
    t_ox_nm: 3.0,
    lateral_cells: 6,
    voltage_v: 4.0,
    temperature_k: 360,
    samples: 36,
    mode: "percolation",
    c_par_ff: 20,
    i_compliance_ua: 80,
  };
  const r1 = JSON.parse(wasm.run_weibull_lab(JSON.stringify(reqBase)));
  const r2 = JSON.parse(wasm.run_weibull_lab(JSON.stringify(reqBase)));
  assert.deepEqual(r1, r2);
  assert.equal(r1.time_calibrated, false);
  assert.ok(r1.beta_bounds[0] <= r1.beta && r1.beta <= r1.beta_bounds[1]);
  assert.ok(r1.eta_bounds_s[0] <= r1.eta_s && r1.eta_s <= r1.eta_bounds_s[1]);
  assert.equal(r1.points.length, 36);
  assert.ok(r1.specimen_path.length >= 6);

  // 2. Higher stress voltage -> shorter t_BD scale eta
  const rHighV = JSON.parse(
    wasm.run_weibull_lab(JSON.stringify({ ...reqBase, voltage_v: 4.7 }))
  );
  assert.ok(
    rHighV.eta_s < r1.eta_s,
    `higher V must shorten Weibull eta: ${rHighV.eta_s} vs ${r1.eta_s}`
  );

  // 3. Thicker t_ox -> steeper Weibull slope beta
  const rThin = JSON.parse(
    wasm.run_weibull_lab(
      JSON.stringify({ ...reqBase, t_ox_nm: 1.5, voltage_v: 2.1, samples: 48 })
    )
  );
  const rThick = JSON.parse(
    wasm.run_weibull_lab(
      JSON.stringify({ ...reqBase, t_ox_nm: 4.5, voltage_v: 6.3, samples: 48 })
    )
  );
  assert.ok(
    rThick.beta > rThin.beta,
    `thicker oxide must increase Weibull slope beta: ${rThick.beta} vs ${rThin.beta}`
  );

  // 4. Higher C_par & compliance current -> hotter spot temperature T_spot and lower R_BD
  const rHighEnergy = JSON.parse(
    wasm.run_weibull_lab(
      JSON.stringify({ ...reqBase, c_par_ff: 240, i_compliance_ua: 450 })
    )
  );
  assert.ok(
    rHighEnergy.zap.t_spot_k > r1.zap.t_spot_k,
    `higher C_par/I_c must raise T_spot: ${rHighEnergy.zap.t_spot_k} vs ${r1.zap.t_spot_k}`
  );
  assert.ok(
    rHighEnergy.zap.r_bd_ohm < r1.zap.r_bd_ohm,
    `higher C_par must widen QPC constriction and lower R_BD: ${rHighEnergy.zap.r_bd_ohm} vs ${r1.zap.r_bd_ohm}`
  );

  // 5. 3-D Laplace Field-Enhanced DBM mode + HfO2/SiO2 bilayer mode
  const rDbm = JSON.parse(
    wasm.run_weibull_lab(
      JSON.stringify({
        ...reqBase,
        mode: "dbm",
        dbm_eta: 2.0,
        lateral_cells: 5,
        t_ox_nm: 2.5,
        samples: 12,
      })
    )
  );
  assert.equal(rDbm.mode, "dbm");
  assert.ok(rDbm.beta > 0 && rDbm.eta_s > 0);
  assert.ok(rDbm.specimen_defects.length >= 5);

  const rBilayer = JSON.parse(
    wasm.run_weibull_lab(
      JSON.stringify({
        ...reqBase,
        dielectric: "hfo2_sio2",
        t_ox_nm: 3.0,
        voltage_v: 2.4,
        samples: 24,
      })
    )
  );
  assert.equal(rBilayer.dielectric_id, "hfo2_sio2");
  assert.ok(rBilayer.eot_nm < rBilayer.t_ox_nm);
});
