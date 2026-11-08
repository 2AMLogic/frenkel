//! Investigation of the Type II, q = 0.5, n = 30 coverage shortfall (issue #237).
//!
//! ```text
//! RAYON_NUM_THREADS=2 cargo run --release --example m11_type_ii_investigation
//! ```
//!
//! For each extra seed it runs Type II, q = 0.5, n = 30 at β = 2 and β = 5 with
//! 10 000 replicates on the *same* uniform stream (stream key and seed shared;
//! only the inverse transform differs), so a β dependence cannot come from
//! sampling noise. Seeds are `assumed` test inputs.

use frenkel::rng::{run_samples, stream, uniform};
use frenkel::stats::weibull::Weibull;
use frenkel::stats::weibull_coverage::{classify, type_ii_failures, Outcome, ETA};

const SEEDS: [u64; 4] = [0x5eed_0001, 0x5eed_0002, 0x5eed_0003, 0x5eed_0004];
const REPLICATES: u32 = 10_000;
const N: usize = 30;
const Q: f64 = 0.5;

fn run(seed: u64, beta: f64) -> (u32, u32, u32) {
    let w = Weibull::new(beta, ETA).expect("valid");
    let out = run_samples(0, u64::from(REPLICATES), |r| {
        let mut rng = stream(seed, r, 0);
        let mut x: Vec<f64> = (0..N)
            .map(|_| w.quantile(uniform(&mut rng) + f64::EPSILON / 4.0))
            .collect();
        x.sort_by(f64::total_cmp);
        let k = type_ii_failures(N, Q);
        let stop = x[k - 1];
        let mut c = vec![false; N];
        for (v, f) in x.iter_mut().zip(&mut c).skip(k) {
            *v = stop;
            *f = true;
        }
        classify(&(x, c), beta)
    })
    .expect("index range");
    let (mut b, mut e, mut err) = (0, 0, 0);
    for o in out {
        match o {
            Outcome::Fitted {
                covers_beta,
                covers_eta,
                ..
            } => {
                b += u32::from(covers_beta);
                e += u32::from(covers_eta);
            }
            _ => err += 1,
        }
    }
    (b, e, err)
}

fn main() {
    let (mut tb, mut te) = ([0u32; 2], [0u32; 2]);
    for seed in SEEDS {
        for (i, beta) in [2.0, 5.0].into_iter().enumerate() {
            let (b, e, err) = run(seed, beta);
            tb[i] += b;
            te[i] += e;
            println!(
                "seed {seed:#x} beta {beta}: cover beta {:.4} cover eta {:.4} errors {err}",
                f64::from(b) / f64::from(REPLICATES),
                f64::from(e) / f64::from(REPLICATES)
            );
        }
    }
    let t = f64::from(REPLICATES) * SEEDS.len() as f64;
    for (i, beta) in [2.0, 5.0].into_iter().enumerate() {
        println!(
            "pooled beta {beta}: cover beta {:.4} cover eta {:.4}",
            f64::from(tb[i]) / t,
            f64::from(te[i]) / t
        );
    }
}
