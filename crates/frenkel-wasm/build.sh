#!/usr/bin/env bash
# Build the WebAssembly package of frenkel-wasm.
#
#   crates/frenkel-wasm/build.sh <web|nodejs> <out-dir>
#
# <target> is a wasm-bindgen target: `web` (ES module for the browser page) or
# `nodejs` (CommonJS for the headless Node parity tests). Needs the
# `wasm32-unknown-unknown` Rust target (`rustup target add wasm32-unknown-unknown`)
# and `wasm-bindgen` at the exact version pinned in crates/frenkel-wasm/Cargo.toml
# (`=0.2.130`). When `wasm-opt` is on PATH and `<target>` is `web`, runs `wasm-opt -Oz`
# on the emitted `_bg.wasm` binary.
set -euo pipefail

target="${1:?usage: build.sh <web|nodejs> <out-dir>}"
out="${2:?usage: build.sh <web|nodejs> <out-dir>}"
case "$target" in
  web|nodejs) ;;
  *) echo "unsupported target '$target' (expected web or nodejs)" >&2; exit 2 ;;
esac

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
root="$(cd "$here/../.." && pwd)"

mkdir -p "$out"
out_abs="$(cd "$out" && pwd)"

cd "$root"
CARGO_PROFILE_RELEASE_OPT_LEVEL=z \
CARGO_PROFILE_RELEASE_PANIC=abort \
  cargo build --release --locked --target wasm32-unknown-unknown -p frenkel-wasm
target_dir="$(cargo metadata --format-version 1 --no-deps |
  python3 -c 'import json,sys; print(json.load(sys.stdin)["target_directory"])')"

wasm-bindgen --target "$target" --out-dir "$out_abs" \
  --remove-name-section --remove-producers-section \
  "$target_dir/wasm32-unknown-unknown/release/frenkel_wasm.wasm"

bg_wasm="$out_abs/frenkel_wasm_bg.wasm"
if command -v wasm-opt >/dev/null 2>&1; then
  tmp_wasm="$out_abs/frenkel_wasm_bg.opt.wasm"
  wasm-opt -Oz --strip-debug \
    --enable-bulk-memory \
    --enable-nontrapping-float-to-int \
    --enable-sign-ext \
    --enable-mutable-globals \
    "$bg_wasm" -o "$tmp_wasm"
  mv "$tmp_wasm" "$bg_wasm"
fi

echo "built $target package in $out_abs"
