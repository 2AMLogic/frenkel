import assert from "node:assert/strict";
import { spawnSync } from "node:child_process";
import fs from "node:fs";
import os from "node:os";
import path from "node:path";
import test from "node:test";
import { fileURLToPath } from "node:url";

const here = path.dirname(fileURLToPath(import.meta.url));
const repoRoot = path.resolve(here, "../../../..");
const siteWebDir = path.join(repoRoot, "site/web");
const checkLinksScript = path.join(repoRoot, "scripts/check-site-links.py");

function makeSyntheticSiteDist(tmpDir) {
  fs.cpSync(siteWebDir, tmpDir, { recursive: true });
  fs.mkdirSync(path.join(tmpDir, "pkg"), { recursive: true });
  fs.writeFileSync(
    path.join(tmpDir, "pkg/frenkel_wasm.js"),
    "export default async function init() {}\n"
  );
  // Minimal 8-byte valid WebAssembly module header (\0asm + version 1)
  fs.writeFileSync(
    path.join(tmpDir, "pkg/frenkel_wasm_bg.wasm"),
    Buffer.from([0x00, 0x61, 0x73, 0x6d, 0x01, 0x00, 0x00, 0x00])
  );
  fs.mkdirSync(path.join(tmpDir, "manual/api/frenkel"), { recursive: true });
  fs.writeFileSync(
    path.join(tmpDir, "manual/index.html"),
    '<!doctype html><html><body><a href="./api/frenkel/index.html">api</a></body></html>\n'
  );
  fs.writeFileSync(
    path.join(tmpDir, "manual/api/frenkel/index.html"),
    "<!doctype html><html><body>frenkel</body></html>\n"
  );
}

function runCheckSiteLinks(distDir) {
  return spawnSync("python3", [checkLinksScript, distDir], {
    encoding: "utf8",
  });
}

test("site/web DOM IDs referenced by app.js all exist in index.html", () => {
  const appJs = fs.readFileSync(path.join(siteWebDir, "app.js"), "utf8");
  const indexHtml = fs.readFileSync(path.join(siteWebDir, "index.html"), "utf8");

  const htmlIds = new Set(
    [...indexHtml.matchAll(/\bid="([^"]+)"/g)].map((m) => m[1])
  );
  const jsIds = [...appJs.matchAll(/document\.getElementById\("([^"]+)"\)/g)].map(
    (m) => m[1]
  );
  assert.ok(jsIds.length > 0, "expected getElementById lookups in site/web/app.js");

  const missing = jsIds.filter((id) => !htmlIds.has(id));
  assert.deepEqual(
    missing,
    [],
    `site/web/app.js references missing HTML IDs: ${missing.join(", ")}`
  );
});

test("site/web/style.css passes start-overlay pointer events through to #game-canvas while keeping #btn-start-game clickable", () => {
  const css = fs.readFileSync(path.join(siteWebDir, "style.css"), "utf8");
  assert.match(
    css,
    /#start-overlay\s*\{[^}]*pointer-events:\s*none\s*;/s,
    "expected #start-overlay to have pointer-events: none so clicks/drags/pinches reach #game-canvas"
  );
  assert.match(
    css,
    /#start-overlay\s+#btn-start-game\s*\{[^}]*pointer-events:\s*auto\s*;/s,
    "expected #start-overlay #btn-start-game to keep pointer-events: auto"
  );
});

test("scripts/check-site-links.py enforces the WASM size limit and rejects missing, HTML-fallback, or gitignored pkg/", () => {
  const tmpBase = fs.mkdtempSync(path.join(os.tmpdir(), "frenkel-site-check-"));
  try {
    const validDir = path.join(tmpBase, "valid");
    makeSyntheticSiteDist(validDir);
    const wasmPath = path.join(validDir, "pkg/frenkel_wasm_bg.wasm");
    fs.truncateSync(wasmPath, 255_999);
    const okRes = runCheckSiteLinks(validDir);
    assert.equal(okRes.status, 0, `expected valid dist to pass, stderr: ${okRes.stderr}`);

    fs.truncateSync(wasmPath, 256_000);
    const limitRes = runCheckSiteLinks(validDir);
    assert.equal(limitRes.status, 1);
    assert.match(
      limitRes.stderr,
      /pkg\/frenkel_wasm_bg\.wasm: 256000 bytes \(>= 256000 byte limit\)/
    );

    // 1. Missing pkg/ (e.g. raw site/web deployed without wasm-bindgen output)
    const missingPkgDir = path.join(tmpBase, "missing-pkg");
    makeSyntheticSiteDist(missingPkgDir);
    fs.rmSync(path.join(missingPkgDir, "pkg"), { recursive: true, force: true });
    const missingRes = runCheckSiteLinks(missingPkgDir);
    assert.equal(missingRes.status, 1);
    assert.match(missingRes.stderr, /pkg\/frenkel_wasm\.js: missing/);
    assert.match(missingRes.stderr, /pkg\/frenkel_wasm_bg\.wasm: missing/);

    // 2. SPA HTML fallback in place of binary .wasm
    const htmlWasmDir = path.join(tmpBase, "html-wasm");
    makeSyntheticSiteDist(htmlWasmDir);
    fs.writeFileSync(
      path.join(htmlWasmDir, "pkg/frenkel_wasm_bg.wasm"),
      "<!doctype html><html></html>"
    );
    const htmlRes = runCheckSiteLinks(htmlWasmDir);
    assert.equal(htmlRes.status, 1);
    assert.match(htmlRes.stderr, /missing \\0asm WebAssembly magic header/);

    // 3. Leftover pkg/.gitignore that would make wrangler skip uploading pkg/
    const gitignoreDir = path.join(tmpBase, "gitignored-pkg");
    makeSyntheticSiteDist(gitignoreDir);
    fs.writeFileSync(path.join(gitignoreDir, "pkg/.gitignore"), "*\n");
    const gitignoreRes = runCheckSiteLinks(gitignoreDir);
    assert.equal(gitignoreRes.status, 1);
    assert.match(gitignoreRes.stderr, /pkg\/\.gitignore/);
  } finally {
    fs.rmSync(tmpBase, { recursive: true, force: true });
  }
});
