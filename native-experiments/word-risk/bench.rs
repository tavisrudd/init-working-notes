#[path = "../clock.rs"]
mod clock;
mod source;
mod tree;
use source::*;
use std::hint::black_box;
use tree::*;
fn run(p: &Pair, n: usize, method: usize) -> u64 {
    let x = match method {
        0 => {
            let (v, stats) = overlap(black_box(p), n);
            black_box(stats);
            v
        }
        1 => brute(black_box(p), n),
        2 => full(black_box(p), n),
        _ => unreachable!(),
    };
    (x as u64) ^ ((x >> 64) as u64)
}
fn main() {
    clock::header();
    for (case, p) in CASES.iter().enumerate() {
        for n in [12, 16, 20, 24, 28, 32] {
            let tag = format!("source-{case}-{n}");
            if n <= 20 {
                clock::measure(&tag, ["boxes", "cartesian", "recursive"], 1 << n, |i| {
                    run(p, n, i)
                });
            } else if n <= 28 {
                assert_eq!(brute(p, n), overlap(p, n).0);
                clock::measure(&tag, ["boxes", "cartesian"], 1 << n, |i| run(p, n, i));
            } else {
                clock::measure(&tag, ["boxes"], 1 << n, |i| run(p, n, i));
            }
        }
    }
}
