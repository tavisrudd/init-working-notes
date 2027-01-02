use super::*;
use model::*;
#[test]
fn counts_and_exact_target() {
    for ratio in [1, 8, 64] {
        for i in 0..=2 {
            let n = 2048;
            let s = simulate(i, ratio, n);
            let p = ratio as f64 / (63 + ratio) as f64;
            let z = (s.bins[0] as f64 - p * n as f64) / (n as f64 * p * (1. - p)).sqrt();
            assert!(z.abs() < 5.);
            if i == 2 {
                assert!(s.depth < 1024 && s.trees > 0);
                continue;
            }
            assert!((s.pairs as f64 / n as f64 - 3969.).abs() < 280.);
            if i == 1 {
                assert!((s.calls as f64 / n as f64 - 2016.).abs() < 160.)
            } else {
                assert_eq!(s.pairs, s.calls)
            }
        }
    }
}

#[test]
fn uniform_pair_support() {
    let mut counts = [[0u32; N]; N];
    let mut q = Oracle::new(45, 1);
    for _ in 0..PAIRS * 2000 {
        let (a, b) = q.pair();
        counts[a][b] += 1;
    }
    for (i, row) in counts.iter().enumerate() {
        for (j, &c) in row.iter().enumerate() {
            if i == j {
                assert_eq!(c, 0)
            } else {
                assert!(c.abs_diff(1000) < 190)
            }
        }
    }
}
