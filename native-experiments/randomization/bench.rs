#[path = "../clock.rs"]
mod clock;
mod tails;
use std::hint::black_box;
use tails::*;
fn main() {
    clock::header();
    for n in [12usize, 24, 48, 80, 120] {
        let repeats = if n <= 24 { 128 } else { 8 };
        clock::measure(
            &format!("grid-{n}"),
            ["prefix", "direct"],
            repeats * (n / 2 + 1).pow(2),
            |arm| {
                let mut hash = 0u64;
                for _ in 0..repeats {
                    let d = Design::new(black_box(n));
                    for x in 0..=d.k {
                        for y in 0..=d.k {
                            let num = if arm == 0 {
                                d.tail(x, y)
                            } else {
                                d.direct(x, y)
                            };
                            hash = hash.wrapping_mul(1000003) ^ (num as u64) ^ ((num >> 64) as u64);
                        }
                    }
                }
                hash
            },
        );
        clock::measure(&format!("sizes-{n}"), ["three_rules"], n + 1, |_| {
            let d = Design::new(black_box(n));
            (0..=n)
                .map(|m| black_box(risks(&d, m))[1] as u64)
                .fold(0u64, u64::wrapping_add)
        });
    }
}
