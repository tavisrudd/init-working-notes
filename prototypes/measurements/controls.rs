// Integer cutoffs for the same ordered two-binomial experiment.
#[allow(dead_code)]
#[path = "rope.rs"]
pub mod rope;
pub fn score(a: f64, b: f64, n: f64, lr: bool) -> f64 {
    let delta = 0.01;
    let mut l = 0.;
    let mut h = 1. - delta;
    for _ in 0..48 {
        let p = (l + h) * 0.5;
        let q = p + delta;
        let grad = (a - p) / (p * (1. - p)) + (b - q) / (q * (1. - q));
        if grad > 0. {
            l = p
        } else {
            h = p
        }
    }
    let p = (l + h) * 0.5;
    let q = p + delta;
    let excess = b - a - delta;
    if lr {
        let kl = |x: f64, y: f64| {
            let term = |s: f64, t: f64| if s == 0. { 0. } else { s * (s / t).ln() };
            term(x, y) + term(1. - x, 1. - y)
        };
        excess.signum() * (2. * n * (kl(a, p) + kl(b, q)).max(0.)).sqrt()
    } else {
        excess * (n / (p * (1. - p) + q * (1. - q))).sqrt()
    }
}
fn main() {
    let mut args = std::env::args().skip(1);
    let method = args.next().unwrap();
    let n = args.next().unwrap().parse::<u32>().unwrap();
    let levels: Vec<f64> = args.map(|x| x.parse().unwrap()).collect();
    let mut k = vec![0; levels.len()];
    let mut buf = String::new();
    use std::fmt::Write;
    for i in 0..=n {
        let mut last = 0;
        for (cut, &lev) in k.iter_mut().zip(&levels) {
            *cut = last.max(*cut);
            while *cut <= n {
                let z = if method == "bayes" {
                    rope::compare(i, n, *cut, n, 0.01)[2]
                } else {
                    score(
                        i as f64 / n as f64,
                        *cut as f64 / n as f64,
                        n as f64,
                        method == "lr",
                    )
                };
                if z >= lev {
                    break;
                }
                *cut += 1;
            }
            write!(&mut buf, "{} ", cut).unwrap();
            last = *cut;
        }
        buf.push('\n');
    }
    print!("{buf}");
}
