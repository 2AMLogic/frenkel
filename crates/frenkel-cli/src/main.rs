//! Command-line front end for frenkel: `frenkel-cli run <input.toml>`.

use std::path::PathBuf;
use std::process::ExitCode;

use frenkel_cli::run::{run_text, write_report};
use frenkel_cli::CliError;

const USAGE: &str = "usage: frenkel-cli run <input.toml> [-o DIR] [--threads N]\n       \
                     frenkel-cli --version";

struct RunArgs {
    input: PathBuf,
    out: PathBuf,
    threads: Option<usize>,
}

fn parse_args(args: &[String]) -> Result<RunArgs, CliError> {
    let usage = |m: &str| CliError::Usage(format!("{m}\n{USAGE}"));
    let mut input = None;
    let mut out = PathBuf::from(".");
    let mut threads = None;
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
            s if s.starts_with('-') => return Err(usage(&format!("unknown option `{s}`"))),
            s => {
                if input.replace(PathBuf::from(s)).is_some() {
                    return Err(usage("more than one input file"));
                }
            }
        }
    }
    Ok(RunArgs {
        input: input.ok_or_else(|| usage("missing input file"))?,
        out,
        threads,
    })
}

fn run(args: &[String]) -> Result<(), CliError> {
    match args.first().map(String::as_str) {
        Some("--version" | "-V") => {
            println!("frenkel {}", frenkel::version());
            Ok(())
        }
        Some("run") => {
            let a = parse_args(&args[1..])?;
            let text = std::fs::read_to_string(&a.input)
                .map_err(|e| CliError::Io(format!("{}: {e}", a.input.display())))?;
            let report = match a.threads {
                None => run_text(&text)?,
                Some(n) => rayon::ThreadPoolBuilder::new()
                    .num_threads(n)
                    .build()
                    .map_err(|e| CliError::Run(format!("thread pool: {e}")))?
                    .install(|| run_text(&text))?,
            };
            write_report(&report, &a.out)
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
