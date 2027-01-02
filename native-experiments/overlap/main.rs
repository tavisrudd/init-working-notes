mod layout;
mod profile;
#[allow(dead_code)]
#[path = "../random.rs"]
mod random;
use layout::*;
use profile::*;
use random::Random;
#[cfg(test)]
mod tests;

fn simulate(bits: usize, m: usize, power: usize, group: usize, trials: usize) {
    let mut rng = Random(749631 + (((power * 2 + group) as u64) << 32) + m as u64);
    let t = (group + 1) as f64 * R;
    let load = (1u64 << power) as f64;
    let layouts = ["binary", "geometric", "split"].map(|name| {
        if bits < 6 && name == "split" {
            None
        } else {
            Some(Layout::new(bits, name))
        }
    });
    let mut latent = vec![(0., 0.); m];
    let (mut left, mut right) = (vec![0; m], vec![0; m]);
    let mut errors = [[0usize; 4]; 3];
    for _ in 0..trials {
        for pair in &mut latent {
            let s = -rng.open().ln() / (t * load);
            *pair = (
                s.min(-rng.open().ln() / ((1. - t) * load)),
                s.min(-rng.open().ln() / ((1. - t) * load)),
            );
        }
        for (i, q) in layouts.iter().enumerate() {
            let Some(q) = q else { continue };
            for ((a, b), &(x, y)) in left.iter_mut().zip(&mut right).zip(&latent) {
                *a = q.quantize(x);
                *b = q.quantize(y);
            }
            let stats = Counts::new(q, &left, &right);
            let high = group == 1;
            errors[i][3] += usize::from(stats.plug_in() != high);
            errors[i][0] += usize::from(stats.decision() != high);
            errors[i][1] += usize::from((stats.score(2. * R, load) > stats.score(R, load)) != high);
            if i == 2 {
                errors[i][2] += usize::from(q.tie(&left, &right) != high)
            }
        }
    }
    for (q, e) in layouts.iter().zip(errors) {
        if let Some(q) = q {
            println!(
                "{bits},{m},{power},{group},{trials},{},{},{},{},{},{}",
                q.name,
                q.last + 1,
                e[0],
                e[1],
                if q.name == "split" { e[2] as i64 } else { -1 },
                e[3]
            );
        }
    }
}
fn main() {
    let trials = std::env::args().nth(1).unwrap().parse().unwrap();
    println!(
        "bits,buckets,log2_load,high,trials,layout,states,profile_errors,oracle_errors,tie_errors,plugin_errors"
    );
    for m in [1024, 4096, 16384] {
        for power in [1, 4, 8, 12, 16, 20] {
            for bits in 4..=8 {
                for group in 0..2 {
                    simulate(bits, m, power, group, trials)
                }
            }
        }
    }
}
