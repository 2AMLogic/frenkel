//! M10 memory accounting (issue #239): which arrays make up the peak memory
//! of one sample.
//!
//! ```text
//! cargo run --release --example m10_memory_accounting -- PATH LATERAL LAYERS
//! ```
//!
//! `PATH` is as in `m10_integrator_cost` (`timechange`, `nrm`, `hazards`,
//! `hazards-fb`, `percell-tc`), or `percolation` for
//! `percolation::run_sample` alone (the detector and the defect order). The
//! inputs are the same illustrative `Source::Assumed` ones
//! (`docs/data-provenance.md`, the `m10_*` row); one sample, seed 31, one
//! thread, one lattice size per process.
//!
//! A counting global allocator wraps the system allocator. It tracks the live
//! bytes *requested* (allocator capacity, not the pages touched) and keeps a
//! table of the live blocks of 1 MiB or more. When the live total reaches a new
//! maximum through such a block (or through a `realloc` of one), the table is
//! copied; the program prints that copy. So the table is the set of large
//! blocks that were live together at the peak, with their capacity in bytes and
//! bytes per cell. Smaller blocks are only in the total. The library is not
//! changed. The caller-owned temperature field is built before the sample and
//! is reported as the baseline live bytes, not as a library allocation.
//!
//! The capacity of a block is not the same as the resident set: a `Vec` that
//! grows by doubling has untouched capacity that is never paged in. The
//! program therefore prints `VmHWM` (`/proc/self/status`, Linux only) next to
//! the capacity total; the difference is untouched capacity, the executable,
//! stacks and allocator overhead.
//!
//! The allocator is only correct for one thread, which is what this program
//! runs. Neither this program nor its output is part of `cargo test`.

use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::UnsafeCell;

use frenkel::constants::BOLTZMANN;
use frenkel::integrator::{run_sample, ConstantStress, Problem, Stress};
use frenkel::kinetics::thermochemical_e::ThermochemicalE;
use frenkel::kinetics::Drive;
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::{Parameter, Source};
use frenkel::percolation;

const A0: f64 = 0.5e-9;
const T_REF: f64 = 400.0;
const SEED: u64 = 31;
/// Blocks of at least this many bytes are tracked individually.
const BIG: usize = 1 << 20;
const SLOTS: usize = 64;

#[derive(Clone, Copy)]
struct Tracker {
    live: usize,
    peak: usize,
    /// Live blocks of at least `BIG` bytes: (address, bytes); 0 = free slot.
    blocks: [(usize, usize); SLOTS],
    /// The copy of `blocks` taken at the peak, and the live total then.
    at_peak: [(usize, usize); SLOTS],
    live_at_snapshot: usize,
    overflow: bool,
}

struct Counting(UnsafeCell<Tracker>);

// SAFETY: the program is single-threaded (see the module documentation).
unsafe impl Sync for Counting {}

#[global_allocator]
static ALLOC: Counting = Counting(UnsafeCell::new(Tracker {
    live: 0,
    peak: 0,
    blocks: [(0, 0); SLOTS],
    at_peak: [(0, 0); SLOTS],
    live_at_snapshot: 0,
    overflow: false,
}));

impl Tracker {
    fn insert(&mut self, addr: usize, bytes: usize) {
        if bytes < BIG {
            return;
        }
        match self.blocks.iter_mut().find(|b| b.0 == 0) {
            Some(slot) => *slot = (addr, bytes),
            None => self.overflow = true,
        }
    }

    fn remove(&mut self, addr: usize) {
        if let Some(slot) = self.blocks.iter_mut().find(|b| b.0 == addr) {
            *slot = (0, 0);
        }
    }

    fn grew(&mut self, big: bool) {
        if self.live > self.peak {
            self.peak = self.live;
            if big {
                self.at_peak = self.blocks;
                self.live_at_snapshot = self.live;
            }
        }
    }
}

// SAFETY: forwards every call to `System`, only adding bookkeeping that does
// not allocate.
unsafe impl GlobalAlloc for Counting {
    unsafe fn alloc(&self, l: Layout) -> *mut u8 {
        let p = System.alloc(l);
        if !p.is_null() {
            let t = &mut *self.0.get();
            t.live += l.size();
            t.insert(p as usize, l.size());
            t.grew(l.size() >= BIG);
        }
        p
    }

    unsafe fn alloc_zeroed(&self, l: Layout) -> *mut u8 {
        let p = System.alloc_zeroed(l);
        if !p.is_null() {
            let t = &mut *self.0.get();
            t.live += l.size();
            t.insert(p as usize, l.size());
            t.grew(l.size() >= BIG);
        }
        p
    }

    unsafe fn dealloc(&self, p: *mut u8, l: Layout) {
        let t = &mut *self.0.get();
        t.live -= l.size();
        t.remove(p as usize);
        System.dealloc(p, l);
    }

    unsafe fn realloc(&self, p: *mut u8, l: Layout, new: usize) -> *mut u8 {
        let q = System.realloc(p, l, new);
        if !q.is_null() {
            let t = &mut *self.0.get();
            t.remove(p as usize);
            t.live = t.live - l.size() + new;
            t.insert(q as usize, new);
            t.grew(new >= BIG);
        }
        q
    }
}

fn tracker() -> &'static mut Tracker {
    // SAFETY: single-threaded; no reference is held across an allocation.
    unsafe { &mut *ALLOC.0.get() }
}

fn assumed(v: f64, unit: &'static str) -> Parameter {
    Parameter::new(v, unit, Source::Assumed, None)
}

fn law() -> ThermochemicalE {
    let k = BOLTZMANN.value();
    ThermochemicalE::new(
        assumed(1.0, "1/s"),
        assumed(5.0e8, "V/m"),
        assumed(400.0, "K"),
        assumed(k * 2.0e4, "J"),
        assumed(k * 1.0e-6, "C m"),
        assumed(1.0, "1"),
    )
    .expect("law")
}

/// The field rises with the defect count: `E = 6e8 + 0.8e8 n / K` V/m.
struct Rising {
    cells: u32,
}

impl Stress for Rising {
    fn drive(&self, _t: f64, n: u32) -> Drive {
        Drive::new(T_REF)
            .with_field(6.0e8 + 0.8e8 * f64::from(n) / f64::from(self.cells))
            .with_current_density(1.0)
    }
    fn is_state_dependent(&self) -> bool {
        true
    }
    fn is_piecewise_constant(&self) -> bool {
        true
    }
}

/// A linear field ramp: not piecewise constant.
struct Ramp;

impl Stress for Ramp {
    fn drive(&self, t: f64, _: u32) -> Drive {
        Drive::new(T_REF)
            .with_field(6.0e8 + 1.0e8 * t)
            .with_current_density(1.0)
    }
    fn is_piecewise_constant(&self) -> bool {
        false
    }
}

/// `T = T_REF - 20 + 90 / (1 + r^2)`, as in `m10_integrator_cost`.
fn hot_spot(l: &Lattice) -> Vec<f64> {
    let (nx, ny, nz) = l.dims();
    let centre = |n: u32| f64::from(n - 1) / 2.0;
    (0..l.cell_count())
        .map(|c| {
            let (x, y, z) = l.coords(c);
            let r2 = (f64::from(x) - centre(nx)).powi(2)
                + (f64::from(y) - centre(ny)).powi(2)
                + (f64::from(z) - centre(nz)).powi(2);
            T_REF - 20.0 + 90.0 / (1.0 + r2)
        })
        .collect()
}

fn peak_rss_mib() -> Option<f64> {
    let s = std::fs::read_to_string("/proc/self/status").ok()?;
    let kb: f64 = s
        .lines()
        .find(|l| l.starts_with("VmHWM:"))?
        .split_whitespace()
        .nth(1)?
        .parse()
        .ok()?;
    Some(kb / 1024.0)
}

const MIB: f64 = 1_048_576.0;

#[allow(clippy::cast_precision_loss)]
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    if a.len() != 3 {
        eprintln!("usage: PATH LATERAL LAYERS");
        return;
    }
    let kind = a[0].clone();
    let lateral: u32 = a[1].parse().expect("lateral");
    let layers: u32 = a[2].parse().expect("layers");
    let side = f64::from(lateral) * A0;
    let l = Lattice::from_parameters(
        assumed(A0, "m"),
        assumed(side * side, "m^2"),
        assumed(f64::from(layers) * A0, "m"),
    )
    .expect("lattice");
    let cells = l.cell_count();
    let n = f64::from(cells);
    let law = law();
    let constant = ConstantStress(
        Drive::new(T_REF)
            .with_field(6.0e8)
            .with_current_density(1.0),
    );
    let rising = Rising { cells };
    let temps = if kind.starts_with("hazards") || kind == "percell-tc" {
        hot_spot(&l)
    } else {
        Vec::new()
    };
    let stress: &dyn Stress = match kind.as_str() {
        "timechange" | "hazards" => &constant,
        "nrm" | "hazards-fb" => &rising,
        "percell-tc" => &Ramp,
        "percolation" => &constant,
        other => panic!("unknown PATH {other}"),
    };

    // Everything below that is live now is the caller's (the lattice, the
    // temperature field, the problem); it is the baseline.
    let (defects, path, bits) = if kind == "percolation" {
        let base = tracker().live;
        tracker().peak = base;
        tracker().at_peak = tracker().blocks;
        tracker().live_at_snapshot = base;
        let r = percolation::run_sample(&l, NeighbourRule::Face, SEED, 0);
        (
            r.defects,
            "percolation::run_sample".to_string(),
            format!("n_bd bits {:#018x}", r.n_bd.to_bits()),
        )
    } else {
        let mut p = Problem::new(l, NeighbourRule::Face, &law, stress).expect("problem");
        if !temps.is_empty() {
            p = p.with_temperatures(&temps).expect("temperatures");
        }
        let path = format!("{:?}", p.path());
        let base = tracker().live;
        tracker().peak = base;
        tracker().at_peak = tracker().blocks;
        tracker().live_at_snapshot = base;
        let r = run_sample(&p, SEED, 0);
        let bits =
            |x: Option<f64>| x.map_or("none".to_string(), |v| format!("{:#018x}", v.to_bits()));
        (
            r.defects,
            path,
            format!("t_bd bits {}, q_bd bits {}", bits(r.t_bd), bits(r.q_bd)),
        )
    };
    let t = *tracker();
    // The baseline is recomputed from the temperature field, which is the
    // only caller-owned array of size K; the rest is O(1).
    let caller = temps.capacity() * 8;
    println!("{kind} ({path}), {cells} cells, {defects} defects at the end of the sample");
    println!("{bits}");
    println!();
    println!("| block (capacity) | MiB | bytes/cell |");
    println!("|---|---|---|");
    let mut blocks: Vec<(usize, usize)> = t.at_peak.iter().copied().filter(|b| b.0 != 0).collect();
    blocks.sort_by_key(|b| std::cmp::Reverse(b.1));
    let mut big_sum = 0;
    for (_, bytes) in &blocks {
        big_sum += bytes;
        println!(
            "| {bytes} | {:.1} | {:.3} |",
            *bytes as f64 / MIB,
            *bytes as f64 / n
        );
    }
    println!();
    println!(
        "large blocks (>= 1 MiB) live at the peak: {:.1} MiB, of which the caller's \
         temperature field {:.1} MiB",
        big_sum as f64 / MIB,
        caller as f64 / MIB
    );
    println!(
        "live at the snapshot: {:.1} MiB; highest live total: {:.1} MiB; \
         blocks beyond the {SLOTS}-slot table: {}",
        t.live_at_snapshot as f64 / MIB,
        t.peak as f64 / MIB,
        t.overflow
    );
    match peak_rss_mib() {
        Some(m) => println!(
            "VmHWM: {m:.0} MiB; highest live capacity minus VmHWM: {:.0} MiB",
            t.peak as f64 / MIB - m
        ),
        None => println!("VmHWM: n/a"),
    }
}
