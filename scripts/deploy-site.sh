#!/usr/bin/env bash
# Build the public frenkel browser physics web toy into site/dist, run the
# headless Node WASM parity tests, and optionally deploy to Cloudflare Pages.
#
#   scripts/deploy-site.sh --build-only    build and test only (CI / pre-deploy)
#   scripts/deploy-site.sh --no-deploy     alias for --build-only
#   scripts/deploy-site.sh                 build, test, and deploy to CF Pages
#   scripts/deploy-site.sh --publish-only  deploy an existing site/dist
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
      sed -n '2,14p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
      exit 0
      ;;
    *)
      echo "unknown argument: $arg" >&2
      exit 2
      ;;
  esac
done

build() {
  cd "$root"
  [ -f "$web/index.html" ] || { echo "error: missing $web/index.html" >&2; exit 1; }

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

  local wasm="$dist/pkg/frenkel_wasm_bg.wasm"
  local raw gz
  raw="$(wc -c < "$wasm" | tr -d ' ')"
  gz="$(gzip -9 -c "$wasm" | wc -c | tr -d ' ')"
  echo "frenkel_wasm_bg.wasm: ${raw} bytes raw, ${gz} bytes gzipped"
  if (( raw >= 256000 )); then
    echo "error: $wasm is ${raw} bytes (>= 256000 byte limit)" >&2
    exit 1
  fi
  echo "site built cleanly in $dist"
}

publish() {
  [ -f "$dist/index.html" ] || { echo "error: $dist/index.html missing; build first" >&2; exit 1; }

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
