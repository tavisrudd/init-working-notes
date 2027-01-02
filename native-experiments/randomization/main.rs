mod tails;
use tails::*;
#[cfg(test)]
mod tests;
fn main() {
    println!(
        "n,responders,total,full_rejections,balanced_rejections,corrected_rejections,cutoff_ppm"
    );
    for n in (4..=120).step_by(4) {
        let d = Design::new(n);
        for x in 0..=d.k {
            for y in 0..=d.k {
                assert_eq!(d.tail(x, y), d.direct(x, y));
            }
        }
        for m in 0..=n {
            let [a, b, c] = risks(&d, m);
            assert!(a <= d.full / 20 && c <= d.full / 20);
            println!(
                "{n},{m},{},{a},{b},{c},{}",
                d.full,
                cutoff(n).map_or(-1, |v| v as i64)
            );
        }
    }
}
