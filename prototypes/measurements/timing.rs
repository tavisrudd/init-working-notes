#[path = "../../native-experiments/clock.rs"]
mod clock;
#[allow(dead_code)]
#[path = "controls.rs"]
mod reference;
use std::hint::black_box;

// Newton on the constrained likelihood equation after clearing denominators.
fn fast(a: u32, b: u32, n: u32) -> f64 {
    let (x, y) = (a as f64 / n as f64, b as f64 / n as f64);
    let mut p = ((x + y - 0.01) * 0.5).clamp(0.000001, 0.989999);
    for _ in 0..8 {
        let q = p + 0.01;
        let u = p * (1. - p);
        let v = q * (1. - q);
        let f = (x - p) * v + (y - q) * u;
        let slope = (x - p) * (1. - 2. * q) + (y - q) * (1. - 2. * p) - v - u;
        let step = f / slope;
        if !step.is_finite() || slope >= 0. || !(0.0..0.99).contains(&(p - step)) {
            break;
        }
        p -= step;
        if step.abs() < 1e-13 {
            let kl = |r: f64, s: f64| {
                let term = |a: f64, b: f64| if a == 0. { 0. } else { a * (a / b).ln() };
                term(r, s) + term(1. - r, 1. - s)
            };
            return (y - x - 0.01).signum()
                * (2. * n as f64 * (kl(x, p) + kl(y, p + 0.01)).max(0.)).sqrt();
        }
    }
    reference::score(x, y, n as f64, true)
}
fn classify<const METHOD: usize>(a: u32, b: u32, n: u32) -> u32 {
    if METHOD == 0 {
        let z = reference::rope::compare(a, n, b, n, 0.01)[2];
        (z >= 0.46) as u32 + (z >= 0.977) as u32
    } else {
        let z = if METHOD == 1 {
            fast(a, b, n)
        } else {
            reference::score(a as f64 / n as f64, b as f64 / n as f64, n as f64, true)
        };
        (z >= -0.0752698620998299) as u32 + (z >= 1.9953933101678245) as u32
    }
}
type Row = [u32; 2];
fn build<const METHOD: usize>(n: u32, dest: &mut [Row]) -> u64 {
    let mut cut = [0, 0];
    let mut sum = 0;
    for a in 0..=n {
        for j in 0..2 {
            while cut[j] <= n && classify::<METHOD>(a, cut[j], n) <= j as u32 {
                cut[j] += 1
            }
        }
        dest[a as usize] = cut;
        sum += (cut[0] + cut[1]) as u64;
    }
    black_box(dest);
    sum
}
fn main() {
    clock::header();
    for n in [64, 256, 1024, 3000, 6250, 16384] {
        let mut bayes = vec![[0; 2]; n as usize + 1];
        let mut lr = bayes.clone();
        let mut oracle = bayes.clone();
        build::<2>(n, &mut oracle);
        clock::measure(
            &format!("build-{n}"),
            ["bayes", "lr"],
            n as usize + 1,
            |j| {
                if j == 0 {
                    build::<0>(black_box(n), &mut bayes)
                } else {
                    build::<1>(black_box(n), &mut lr)
                }
            },
        );
        assert_eq!(lr, oracle);
        let mut seed = 123456789u32;
        let mut rand = || {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            seed
        };
        let input: Vec<_> = (0..1024)
            .map(|_| {
                let a = rand() % (n + 1);
                let w = (n as f64).sqrt() as u32;
                let b = (a + n / 100 + rand() % (4 * w))
                    .saturating_sub(2 * w)
                    .min(n);
                (a, b)
            })
            .collect();
        let read = |row: Row, b: u32| (b >= row[0]) as u32 + (b >= row[1]) as u32;
        for &(a, b) in &input {
            assert_eq!(classify::<0>(a, b, n), read(bayes[a as usize], b));
            assert_eq!(classify::<1>(a, b, n), read(lr[a as usize], b));
        }
        clock::measure(&format!("direct-{n}"), ["bayes", "lr"], input.len(), |j| {
            black_box(&input)
                .iter()
                .map(|&(a, b)| {
                    if j == 0 {
                        classify::<0>(a, b, n) as u64
                    } else {
                        classify::<1>(a, b, n) as u64
                    }
                })
                .sum()
        });
        clock::measure(
            &format!("lookup-{n}"),
            ["bayes", "lr"],
            input.len() * 512,
            |j| {
                let table = if j == 0 { &bayes } else { &lr };
                (0..512)
                    .map(|_| {
                        black_box(&input)
                            .iter()
                            .map(|&(a, b)| read(table[a as usize], b) as u64)
                            .sum::<u64>()
                    })
                    .sum()
            },
        );
    }
}
