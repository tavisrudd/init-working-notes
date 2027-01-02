mod source;
mod tree;
use source::*;
use tree::*;
#[cfg(test)]
mod tests;
fn main() {
    println!("case,n,numerator,denominator,blocks,explicit");
    for (case, p) in CASES.iter().enumerate() {
        for n in [12, 16, 20, 24, 28, 29, 30, 31, 32, 34] {
            if case != 2 && (29..=31).contains(&n) {
                continue;
            }
            let (risk, stats) = overlap(p, n);
            if n <= 20 {
                assert_eq!(risk, full(p, n));
                assert_eq!(risk, brute(p, n));
            }
            if n >= 24 {
                assert_eq!(risk, split_at(p, n, n / 2 + 1).0);
            }
            if n == 24 {
                assert_eq!(risk, brute(p, n))
            }
            let denominator = 4u128 << (3 * n);
            println!(
                "{case},{n},{risk},{denominator},{},{}",
                stats.blocks, stats.explicit
            );
        }
    }
}
