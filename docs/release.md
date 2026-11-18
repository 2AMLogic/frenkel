# Releasing frenkel

A frenkel release is a **tagged GitHub release**. Nothing is published to
crates.io or PyPI (every crate has `publish = false`); publishing to a
registry is a separate decision for when the repository goes public. The
workflow is `.github/workflows/release.yml`. It needs no secrets beyond the
built-in `GITHUB_TOKEN`, which only the final job can use to write.

## What the workflow builds

| Artifact | Targets |
|----------|---------|
| `frenkel-cli-<target>.tar.gz` (the `frenkel-cli` binary and `LICENSE`) | `aarch64-apple-darwin`, `x86_64-unknown-linux-gnu` |
| `frenkel-<version>-cp39-abi3-<platform>.whl` (`crates/frenkel-py`) | the same two targets |
| `SHA256SUMS` | every file above |

Linux arm64, Windows and Intel macOS are not built. Linux arm64 waits until a
free hosted runner exists for this repository.

The wheels are **abi3** wheels (CPython 3.9 and later), one per target rather
than one per interpreter. The abi3 feature is passed on the build command line
(`--features pyo3/abi3-py39`), so `crates/frenkel-py/Cargo.toml` and
`cargo test --workspace` do not change. The Linux wheel is built in maturin's
manylinux container.

## Cutting a release

1. **Bump the version.** Set `version` under `[workspace.package]` in
   `Cargo.toml` and let `Cargo.lock` follow (`cargo check --workspace`).
2. **Update `CHANGELOG.md`.** Rename `## [Unreleased]` to
   `## [X.Y.Z] - YYYY-MM-DD` and add a fresh empty `## [Unreleased]` above it.
   The text of the `X.Y.Z` section becomes the release notes.
3. **Merge** both changes to `main` through the usual PR.
4. **Dry run** (optional but recommended before the first tag). In the
   Actions tab choose *Release* → *Run workflow* on `main`, or run
   `gh workflow run release.yml`. It runs CI and builds every artifact, which
   stay available as workflow artifacts. It creates no release.
5. **Tag** the merge commit and push the tag:
   `git tag vX.Y.Z && git push origin vX.Y.Z`. A tag with a hyphen
   (`v0.1.0-rc1`) makes a pre-release.
6. **Check the draft.** The workflow runs the full CI as a gate, then builds,
   then creates a **draft** release. Before publishing, check the notes, that
   both archives, both wheels and `SHA256SUMS` are attached, and that
   `sha256sum -c SHA256SUMS` passes on the downloaded files.
7. **Publish** the draft by hand.

## What stops a release

On a tag run the workflow fails, before building anything, if

- the tag without its `v` differs from the workspace version in `Cargo.toml`, or
- `CHANGELOG.md` has no non-empty `## [X.Y.Z]` section for it.

It also fails if any CI job fails (it runs `ci.yml` as a reusable workflow).
Fix the cause, delete the tag (`git push origin :refs/tags/vX.Y.Z`) and tag
again. A failed run leaves no release behind, because the release job runs last.
