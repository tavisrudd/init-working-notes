#[path = "../clock.rs"]
mod clock;
mod controls;
mod input;
mod moments;
#[path = "../random.rs"]
mod random;
use controls::*;
use input::*;
use moments::*;
use std::hint::black_box;

fn bench<const D: usize>(size: usize) {
    let trace = Trace::<D>::new(size, 50000, false);
    let mut m = Summary::new::<D>(1e-6);
    assert!(m.bound <= 1e-6);
    let mut f = Fourier::<D>::new(m.bytes());
    let mut store = vec![Packed::from(trace.start[0]); size];
    let tag = format!("d{D}-{size}");
    // All arms start with storage already allocated. Count construction and 100000 edits.
    clock::measure(
        &format!("apply-{tag}"),
        ["moment", "packed", "fourier"],
        size + 2 * trace.changes.len(),
        |i| {
            let trace = black_box(&trace);
            match i {
                0 => {
                    m.n = 0;
                    m.rows.fill([0; 2]);
                    for &x in &trace.start {
                        m.edit(x, 1)
                    }
                    for &(_, old, new) in &trace.changes {
                        m.edit(old, -1);
                        m.edit(new, 1)
                    }
                    black_box(&m).rows[0][1] as u64
                }
                1 => {
                    for (slot, &x) in store.iter_mut().zip(&trace.start) {
                        *slot = Packed::from(x)
                    }
                    for &(index, _, x) in &trace.changes {
                        store[index] = Packed::from(x)
                    }
                    black_box(&store)[0].value as u64
                }
                _ => {
                    f.rows.fill([0.; 4]);
                    for &x in &trace.start {
                        f.edit(x, 1.)
                    }
                    for &(_, old, new) in &trace.changes {
                        f.edit(old, -1.);
                        f.edit(new, 1.)
                    }
                    black_box(&f).rows[0][1].to_bits()
                }
            }
        },
    );
    let grid = grid::<D>();
    let queries: Vec<_> = (0..128).map(|i| grid[(i * 37) % grid.len()]).collect();
    let run = |i| {
        if i == 4 {
            return tile(black_box(&store), black_box(&queries)).to_bits();
        }
        let mut sum = 0.;
        for &q in black_box(&queries) {
            sum += match i {
                0 => m.query(q),
                1 => packed(&store, q),
                2 => f.query(q).unwrap(),
                _ => exact(&trace.end, q),
            };
        }
        sum.to_bits()
    };
    clock::measure(
        &format!("query-{tag}"),
        ["moment", "packed", "fourier", "scan", "tile"],
        queries.len(),
        run,
    );
    clock::measure(
        &format!("query-long-{tag}"),
        ["moment", "fourier"],
        queries.len() * 128,
        |i| {
            let mut bits = 0u64;
            for _ in 0..128 {
                bits = bits.wrapping_add(run(i * 2))
            }
            bits
        },
    );
}
mod workload;
fn main() {
    clock::header();
    workload::run();
    for size in [1024, 16384, 131072] {
        bench::<1>(size);
        bench::<2>(size);
    }
}
