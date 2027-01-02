mod blocks;
mod cert;
#[path = "../clock.rs"]
mod clock;
mod search;
use blocks::Blocks;
use cert::*;
use search::*;
use std::hint::black_box;
fn main() {
    clock::header();
    for m in [32, 128, 512, 1024] {
        let batch = match m {
            32 => 256,
            128 => 16,
            _ => 1,
        };
        clock::measure(
            &format!("search-{m}"),
            ["monotone", "all_cuts"],
            batch,
            |i| {
                let mut total = 0u64;
                for _ in 0..batch {
                    let mut b = Blocks::new(black_box(m));
                    let (r, cuts) = radius(&mut b, i == 0);
                    black_box(cuts);
                    total = total.wrapping_add(r.to_bits());
                }
                total
            },
        );
        let mut b = Blocks::new(m);
        let (r, cuts) = radius(&mut b, true);
        let h = 32 * m as u64;
        let settings: Vec<_> = cuts
            .windows(2)
            .map(|w| (b.peak(w[0], w[1]) * h as f64).round() as u64)
            .collect();
        let a = prefixes(&mut b, r);
        let q = law(&center(&b, &a));
        clock::measure(&format!("verify-{m}"), ["adaptive", "grid"], 1, |i| {
            let (lo, hi, count) = check(black_box(&q), &cuts, &settings, h, i == 0);
            black_box(count);
            hi - lo
        });
        clock::measure(&format!("full-{m}"), ["solve_and_verify"], 1, |_| {
            let mut b = Blocks::new(black_box(m));
            let (r, cuts) = radius(&mut b, true);
            let a = prefixes(&mut b, r);
            let q = law(&center(&b, &a));
            let settings: Vec<_> = cuts
                .windows(2)
                .map(|w| (b.peak(w[0], w[1]) * h as f64).round() as u64)
                .collect();
            let (lo, hi, _) = check(&q, &cuts, &settings, h, true);
            hi - lo
        });
    }
}
