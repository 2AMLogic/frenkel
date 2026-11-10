//! Embeds the commit the CLI was built from (`FRENKEL_CLI_COMMIT`), for the
//! sweep manifest. `git rev-parse HEAD`, then the `FRENKEL_COMMIT`
//! environment variable, then `unknown`; it never fails the build (a source
//! tarball has no `.git`).

use std::process::Command;

fn git(args: &[&str]) -> Option<String> {
    let out = Command::new("git").args(args).output().ok()?;
    if !out.status.success() {
        return None;
    }
    let s = String::from_utf8(out.stdout).ok()?.trim().to_owned();
    (!s.is_empty()).then_some(s)
}

fn main() {
    println!("cargo:rerun-if-env-changed=FRENKEL_COMMIT");
    println!("cargo:rerun-if-changed=build.rs");
    // HEAD is a symbolic ref whose own file does not change when the branch
    // advances, so watch the ref it points at and packed-refs too. Paths
    // come from git, so a linked worktree (`.git` is a file) resolves.
    for p in ["HEAD", "packed-refs"] {
        if let Some(path) = git(&["rev-parse", "--git-path", p]) {
            println!("cargo:rerun-if-changed={path}");
        }
    }
    if let Some(r) = git(&["symbolic-ref", "-q", "HEAD"]) {
        if let Some(path) = git(&["rev-parse", "--git-path", &r]) {
            println!("cargo:rerun-if-changed={path}");
        }
    }
    let commit = git(&["rev-parse", "HEAD"])
        .or_else(|| {
            std::env::var("FRENKEL_COMMIT")
                .ok()
                .filter(|s| !s.is_empty())
        })
        .unwrap_or_else(|| "unknown".to_owned());
    println!("cargo:rustc-env=FRENKEL_CLI_COMMIT={commit}");
}
