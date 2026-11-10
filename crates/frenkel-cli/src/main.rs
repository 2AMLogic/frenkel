//! Command-line front end for frenkel: `frenkel-cli run <input.toml>`,
//! `frenkel-cli sweep` and `frenkel-cli validate`.

use std::path::PathBuf;
use std::process::ExitCode;

use frenkel_cli::run::{run_text_threads, write_report};
use frenkel_cli::sweep;
use frenkel_cli::validate::{validate, write_validation, Format};
use frenkel_cli::CliError;

const USAGE: &str = "usage: frenkel-cli run <input.toml> [-o DIR] [--threads N]\n       \
                     frenkel-cli sweep <sweep.toml> -o DIR [--threads N]\n       \
                     frenkel-cli sweep --from-manifest DIR/manifest.json -o NEW_DIR [--threads N]\n       \
                     frenkel-cli validate [-o DIR] [--threads N] [--format md|json]\n       \
                     frenkel-cli --version";

struct RunArgs {
    input: Option<PathBuf>,
    out: PathBuf,
    threads: Option<usize>,
    format: Format,
}

fn parse_args(args: &[String], validating: bool) -> Result<RunArgs, CliError> {
    let usage = |m: &str| CliError::Usage(format!("{m}\n{USAGE}"));
    let mut input = None;
    let mut out = PathBuf::from(".");
    let mut threads = None;
    let mut format = Format::Markdown;
    let mut it = args.iter();
    while let Some(a) = it.next() {
        match a.as_str() {
            "-o" | "--out" => {
                out = it
                    .next()
                    .ok_or_else(|| usage("-o needs a directory"))?
                    .into();
            }
            "--threads" => {
                let v = it.next().ok_or_else(|| usage("--threads needs a number"))?;
                let n: usize = v
                    .parse()
                    .ok()
                    .filter(|n| *n > 0)
                    .ok_or_else(|| usage("--threads must be a positive integer"))?;
                threads = Some(n);
            }
            "--format" if validating => {
                format = match it.next().map(String::as_str) {
                    Some("md") => Format::Markdown,
                    Some("json") => Format::Json,
                    _ => return Err(usage("--format must be md or json")),
                };
            }
            s if s.starts_with('-') => return Err(usage(&format!("unknown option `{s}`"))),
            s if validating => return Err(usage(&format!("unexpected argument `{s}`"))),
            s => {
                if input.replace(PathBuf::from(s)).is_some() {
                    return Err(usage("more than one input file"));
                }
            }
        }
    }
    if !validating && input.is_none() {
        return Err(usage("missing input file"));
    }
    Ok(RunArgs {
        input,
        out,
        threads,
        format,
    })
}

/// `frenkel-cli sweep`: a sweep file, or `--from-manifest` for a replay.
fn sweep_command(args: &[String]) -> Result<(), CliError> {
    let usage = |m: &str| CliError::Usage(format!("{m}\n{USAGE}"));
    let mut file = None;
    let mut manifest = None;
    let mut out = None;
    let mut threads = None;
    let mut it = args.iter();
    while let Some(a) = it.next() {
        match a.as_str() {
            "-o" | "--out" => {
                out = Some(PathBuf::from(
                    it.next().ok_or_else(|| usage("-o needs a directory"))?,
                ));
            }
            "--from-manifest" => {
                manifest = Some(PathBuf::from(
                    it.next()
                        .ok_or_else(|| usage("--from-manifest needs a path"))?,
                ));
            }
            "--threads" => {
                let v = it.next().ok_or_else(|| usage("--threads needs a number"))?;
                threads = Some(
                    v.parse::<usize>()
                        .ok()
                        .filter(|n| *n > 0)
                        .ok_or_else(|| usage("--threads must be a positive integer"))?,
                );
            }
            s if s.starts_with('-') => return Err(usage(&format!("unknown option `{s}`"))),
            s => {
                if file.replace(PathBuf::from(s)).is_some() {
                    return Err(usage("more than one sweep file"));
                }
            }
        }
    }
    let out = out.ok_or_else(|| usage("sweep needs -o DIR"))?;
    let mut progress = |line: &str| eprintln!("{line}");
    match (file, manifest) {
        (Some(_), Some(_)) => Err(usage("give a sweep file or --from-manifest, not both")),
        (None, None) => Err(usage("missing sweep file")),
        (Some(f), None) => {
            let plan = sweep::plan_from_file(&f)?;
            let (_, outcome) = sweep::execute(&plan, &out, threads, &mut progress)?;
            if outcome.failed.is_empty() {
                Ok(())
            } else {
                Err(CliError::Run(format!(
                    "{} of {} run(s) failed: {}",
                    outcome.failed.len(),
                    plan.runs.len(),
                    outcome
                        .failed
                        .iter()
                        .map(|(id, _)| id.as_str())
                        .collect::<Vec<_>>()
                        .join(", ")
                )))
            }
        }
        (None, Some(m)) => {
            let r = sweep::replay(&m, &out, threads, &mut progress)?;
            for line in &r.mismatches {
                eprintln!("mismatch: {line}");
            }
            if r.mismatches.is_empty() {
                eprintln!("replay reproduces every recorded output hash");
                Ok(())
            } else {
                Err(CliError::Run(format!(
                    "replay: {} difference(s) from the manifest",
                    r.mismatches.len()
                )))
            }
        }
    }
}

fn run(args: &[String]) -> Result<(), CliError> {
    match args.first().map(String::as_str) {
        Some("--version" | "-V") => {
            println!("frenkel {}", frenkel::version());
            Ok(())
        }
        Some("run") => {
            let a = parse_args(&args[1..], false)?;
            let input = a.input.as_ref().expect("checked by parse_args");
            let text = std::fs::read_to_string(input)
                .map_err(|e| CliError::Io(format!("{}: {e}", input.display())))?;
            let report = run_text_threads(&text, a.threads)?;
            write_report(&report, &a.out)
        }
        Some("sweep") => sweep_command(&args[1..]),
        Some("validate") => {
            let a = parse_args(&args[1..], true)?;
            let v = match a.threads {
                None => validate(a.format)?,
                Some(n) => rayon::ThreadPoolBuilder::new()
                    .num_threads(n)
                    .build()
                    .map_err(|e| CliError::Run(format!("thread pool: {e}")))?
                    .install(|| validate(a.format))?,
            };
            write_validation(&v, a.format, &a.out)?;
            if v.failed > 0 {
                return Err(CliError::Run(format!(
                    "validation: {} check(s) failed; see {}",
                    v.failed,
                    a.out.join(a.format.file_name()).display()
                )));
            }
            Ok(())
        }
        _ => Err(CliError::Usage(USAGE.to_owned())),
    }
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match run(&args) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}
