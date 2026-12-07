//! The `threads` option of `run` and `validate`: what each value means,
//! decided once for both. The design is in `docs/design/m6-cli.md`.

use crate::error::CliError;

/// Runs `op` on `threads` workers and returns what it returns.
///
/// `None` runs `op` directly, on the global pool. `Some(n)` for a positive
/// `n` builds one dedicated pool of `n` workers and runs `op` there; the
/// pool is dropped when `op` returns. `Some(0)` is refused before `op` runs.
/// No path changes what `op` computes.
///
/// # Errors
///
/// [`CliError::Run`] for `threads == Some(0)` or if the pool cannot be
/// built; otherwise any [`CliError`] from `op`.
pub(crate) fn run_on<T: Send>(
    threads: Option<usize>,
    op: impl FnOnce() -> Result<T, CliError> + Send,
) -> Result<T, CliError> {
    match threads {
        None => op(),
        Some(0) => Err(CliError::Run(
            "threads must be a positive integer".to_owned(),
        )),
        Some(n) => rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .map_err(|e| CliError::Run(format!("thread pool: {e}")))?
            .install(op),
    }
}

#[cfg(test)]
mod tests {
    use std::sync::atomic::{AtomicBool, Ordering};

    use super::run_on;
    use crate::error::CliError;

    #[test]
    fn a_positive_count_runs_the_operation_on_a_pool_of_that_size() {
        for n in [1, 2, 4] {
            let workers = run_on(Some(n), || Ok(rayon::current_num_threads())).unwrap();
            assert_eq!(workers, n);
        }
    }

    #[test]
    fn none_runs_the_operation_on_the_global_pool() {
        let global = rayon::current_num_threads();
        let workers = run_on(None, || Ok(rayon::current_num_threads())).unwrap();
        assert_eq!(workers, global);
    }

    #[test]
    fn zero_is_refused_before_the_operation_runs() {
        let ran = AtomicBool::new(false);
        let e = run_on(Some(0), || {
            ran.store(true, Ordering::SeqCst);
            Ok(())
        })
        .unwrap_err();
        assert_eq!(e.to_string(), "threads must be a positive integer");
        assert!(!ran.load(Ordering::SeqCst));
    }

    #[test]
    fn the_operation_error_is_returned_unchanged_on_either_path() {
        let refuse = || -> Result<(), CliError> { Err(CliError::Invalid("refused".to_owned())) };
        for threads in [None, Some(2)] {
            let e = run_on(threads, refuse).unwrap_err();
            assert!(
                matches!(e, CliError::Invalid(ref m) if m == "refused"),
                "{e}"
            );
        }
    }
}
