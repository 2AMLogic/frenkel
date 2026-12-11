#!/usr/bin/env bash
# Build the public frenkel site into site/dist: the browser physics web toy at
# the root, the manual under manual/ (the mdBook in book/, with the rustdoc
# pages of the workspace at manual/api/), and run the headless Node WASM
# parity tests. Optionally deploy to Cloudflare Pages.
#
#   scripts/deploy-site.sh --build-only    build and test only (CI / pre-deploy)
#   scripts/deploy-site.sh --no-deploy     alias for --build-only
#   scripts/deploy-site.sh                 build, test, and deploy to CF Pages
#   scripts/deploy-site.sh --publish-only  deploy an existing site/dist
#
# The build needs mdbook and python3 on PATH. A missing one is an error, not a
# site without its manual (book/README.md).
#
# Credentials come from CLOUDFLARE_API_TOKEN and CLOUDFLARE_ACCOUNT_ID in the
# environment, or from FRENKEL_CF_ENV_FILE (defaulting to
# ~/.cloudflare/2amlogic/pages-frenkel.env if present, else
# ~/.cloudflare/2amlogic/pages-2amlogic.env).
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
root="$(cd "$here/.." && pwd)"
dist="$root/site/dist"
web="$root/site/web"
mode="all"

for arg in "$@"; do
  case "$arg" in
    --build-only|--no-deploy) mode="build" ;;
    --publish-only) mode="publish" ;;
    -h|--help)
      sed -n '2,18p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
      exit 0
      ;;
    *)
      echo "unknown argument: $arg" >&2
      exit 2
      ;;
  esac
done

need() {
  command -v "$1" >/dev/null 2>&1 || { echo "error: $1 is not on PATH; $2" >&2; exit 1; }
}

build_manual() {
  mdbook build "$root/book" --dest-dir "$dist/manual"
  cargo doc --workspace --no-deps --locked
  local target_dir
  target_dir="$(cargo metadata --format-version 1 --no-deps |
    python3 -c 'import json,sys; print(json.load(sys.stdin)["target_directory"])')"
  mkdir -p "$dist/manual/api"
  cp -R "$target_dir/doc/." "$dist/manual/api/"
}

build() {
  cd "$root"
  [ -f "$web/index.html" ] || { echo "error: missing $web/index.html" >&2; exit 1; }
  need mdbook "it builds the manual in book/ (book/README.md)"
  need python3 "book/resolve-links.py and scripts/check-site-links.py are python3"

  local tmp_node
  tmp_node="$(mktemp -d "${TMPDIR:-/tmp}/frenkel-wasm-node.XXXXXX")"
  trap 'rm -rf "$tmp_node"' RETURN

  "$root/crates/frenkel-wasm/build.sh" nodejs "$tmp_node"
  FRENKEL_WASM_PKG="$tmp_node" node --test "$root"/crates/frenkel-wasm/tests/node/*.test.mjs

  rm -rf "$dist"
  mkdir -p "$dist/pkg"
  cp -R "$web"/. "$dist/"
  "$root/crates/frenkel-wasm/build.sh" web "$dist/pkg"
  rm -f "$dist/pkg/.gitignore" "$dist/pkg/package.json"
  build_manual
  python3 "$root/scripts/check-site-links.py" "$dist"

  local wasm="$dist/pkg/frenkel_wasm_bg.wasm"
  local raw gz size_line
  raw="$(wc -c < "$wasm" | tr -d ' ')"
  gz="$(gzip -9 -c "$wasm" | wc -c | tr -d ' ')"
  size_line="frenkel_wasm_bg.wasm: ${raw} bytes raw, ${gz} bytes gzipped"
  echo "$size_line"
  if [[ -n "${GITHUB_STEP_SUMMARY:-}" ]]; then
    echo "$size_line" >> "$GITHUB_STEP_SUMMARY"
  fi
  echo "site built cleanly in $dist"
}

publish() {
  [ -f "$dist/index.html" ] || { echo "error: $dist/index.html missing; build first" >&2; exit 1; }
  need python3 "scripts/check-site-links.py verifies the built bundle before deploy"
  python3 "$root/scripts/check-site-links.py" "$dist"

  cd "$root"
  local branch
  branch="$(git rev-parse --abbrev-ref HEAD)"
  if [[ "$branch" != "main" ]]; then
    echo "refusing to deploy: not on main (currently on $branch)" >&2
    exit 1
  fi
  if [[ -n "$(git status --porcelain)" ]]; then
    echo "refusing to deploy: working tree is dirty" >&2
    git status --porcelain >&2
    exit 1
  fi

  if [[ -z "${CLOUDFLARE_API_TOKEN:-}" ]]; then
    local env_file="${FRENKEL_CF_ENV_FILE:-}"
    if [[ -z "$env_file" ]]; then
      if [[ -f "$HOME/.cloudflare/2amlogic/pages-frenkel.env" ]]; then
        env_file="$HOME/.cloudflare/2amlogic/pages-frenkel.env"
      else
        env_file="$HOME/.cloudflare/2amlogic/pages-2amlogic.env"
      fi
    fi
    if [[ ! -f "$env_file" ]]; then
      echo "error: CLOUDFLARE_API_TOKEN unset and env file '$env_file' not found" >&2
      exit 1
    fi
    set -a
    # shellcheck disable=SC1090
    . "$env_file"
    set +a
  fi

  : "${CLOUDFLARE_API_TOKEN:?CLOUDFLARE_API_TOKEN not set}"
  : "${CLOUDFLARE_ACCOUNT_ID:?CLOUDFLARE_ACCOUNT_ID not set}"

  npx --yes wrangler@4 pages deploy "$dist" \
    --project-name "${FRENKEL_PAGES_PROJECT:-frenkel}" \
    --branch main
}

case "$mode" in
  build) build ;;
  publish) publish ;;
  all) build; publish ;;
esac
